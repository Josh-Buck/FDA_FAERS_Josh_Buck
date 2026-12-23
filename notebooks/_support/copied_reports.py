"""Find one patient that several companies reported under different case numbers.

FAERS keeps one report per case number, but companies number cases separately. When a published
patient is reported by every company whose drug is named in the article, the patient counts many times.

Two reports from DIFFERENT companies are taken as one patient under either rule:

Article rule   same published article, age (with its unit), sex and country, and at least half of the
               combined drug list shared. Articles with more than 200 cases are skipped, because in a
               large study different patients can agree on all of these.
Event rule     same full event date, age (with its unit), sex and country, at least half of the combined
               drug list shared, at least one reaction shared, and two or more drugs on both reports.

Matches are joined into groups. In each group the company with the most reports keeps all of its reports
and the others are removed. Reports from one company are never matched with each other: when they agree
on these fields they are often different patients.

Missing fields never count as a match, except that a missing country matches a missing country in the
article rule.
"""
import re

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.sparse.csgraph import connected_components

MIN_SHARED_DRUGS = 0.5   # Jaccard index of the two drug lists
MAX_ARTICLE_CASES = 200
SAME_ARTICLE = 0.55      # cosine similarity of two citations


def article_ids(citation):
    """Number the published articles. Companies write one citation in many ways, so the text is compared
    by its words and years, with rare words counting most, and similar citations are joined."""
    texts = pd.unique(citation.dropna())
    words = [set(re.findall(r'[a-z]{4,}|\d{4}', str(t).lower())) for t in texts]
    codes, _ = pd.factorize(np.array([w for ws in words for w in sorted(ws)], dtype=object))
    rows = np.repeat(np.arange(len(texts)), [len(w) for w in words])
    x = sparse.csr_matrix((np.ones(len(rows)), (rows, codes)), shape=(len(texts), codes.max() + 1))
    rarity = np.log(len(texts) / np.asarray(x.sum(axis=0)).ravel())
    x = x @ sparse.diags(rarity)
    length = np.sqrt(np.asarray(x.multiply(x).sum(axis=1)).ravel())
    x = (sparse.diags(1 / np.where(length > 0, length, 1)) @ x).tocsr()
    x = x[:, rarity > 4]  # words found in more than about 2% of citations add little and are slow
    left, right = [], []
    for start in range(0, len(texts), 2000):
        s = (x[start:start + 2000] @ x.T).tocoo()
        ok = s.data >= SAME_ARTICLE
        left.append(s.row[ok] + start)
        right.append(s.col[ok])
    left, right = np.concatenate(left), np.concatenate(right)
    _, label = connected_components(sparse.csr_matrix((np.ones(len(left)), (left, right)), shape=(len(texts),) * 2), directed=False)
    return citation.map(dict(zip(texts, label)))


def prepare(reports):
    """Add the columns the rules use. `reports` is indexed by PRIMARYID and has AGE, AGE_COD, SEX,
    OCCR_COUNTRY, EVENT_DT, MFR_SNDR, LIT_REF, and DRUGS and REACTIONS joined by '|'."""
    r = reports.copy()
    r['AGE'] = pd.to_numeric(r['AGE'], errors='coerce')
    r['COMPANY'] = r['MFR_SNDR'].fillna('?')
    r['ARTICLE'] = article_ids(r['LIT_REF'])
    r['ARTICLE_CASES'] = r['ARTICLE'].map(r['ARTICLE'].value_counts())
    text = pd.to_numeric(r['EVENT_DT'], errors='coerce').astype('Int64').astype(str)
    r['DATE'] = pd.to_datetime(text.where(text.str.len() == 8), format='%Y%m%d', errors='coerce')
    r['DRUG_SET'] = [frozenset(d.split('|')) if isinstance(d, str) else frozenset() for d in r['DRUGS']]
    r['REACTION_SET'] = [frozenset(d.split('|')) if isinstance(d, str) else frozenset() for d in r['REACTIONS']]
    known = r['AGE'].notna() & r['AGE_COD'].notna() & r['SEX'].isin(['M', 'F'])
    return r[known & (r['DRUG_SET'].str.len() > 0)]


def matches(r, rule, age_gap=0):
    """Pairs of reports from different companies that meet a rule.

    age_gap tests the rule: with an age gap of 1 to 3 the two reports cannot be the same patient, so the
    matches that remain show how often the other fields agree by chance.
    """
    if rule == 'article':
        pool, keys = r[r['ARTICLE'].notna() & (r['ARTICLE_CASES'] <= MAX_ARTICLE_CASES)], ['ARTICLE', 'AGE_COD', 'SEX', 'PLACE']
    else:
        pool, keys = r[r['DATE'].notna() & r['OCCR_COUNTRY'].notna() & (r['DRUG_SET'].str.len() >= 2)], ['DATE', 'AGE_COD', 'SEX', 'PLACE']
    left = pool.assign(PLACE=pool['OCCR_COUNTRY'].fillna('?')).rename_axis('ID').reset_index()[['ID', 'AGE', 'COMPANY', *keys]]
    pairs = left.merge(left.assign(AGE=left['AGE'] - age_gap), on=[*keys, 'AGE'], suffixes=('_1', '_2'))
    pairs = pairs[pairs['COMPANY_1'] != pairs['COMPANY_2']]
    if age_gap == 0:
        pairs = pairs[pairs['ID_1'] < pairs['ID_2']]
    a, b = r['DRUG_SET'].loc[pairs['ID_1']], r['DRUG_SET'].loc[pairs['ID_2']]
    pairs['SHARED_DRUGS'] = [len(x & y) / len(x | y) for x, y in zip(a, b)]
    pairs = pairs[pairs['SHARED_DRUGS'] >= MIN_SHARED_DRUGS]
    if rule == 'event':
        a, b = r['REACTION_SET'].loc[pairs['ID_1']], r['REACTION_SET'].loc[pairs['ID_2']]
        pairs = pairs[np.array([bool(x & y) for x, y in zip(a, b)], dtype=bool)]
    return pairs[['ID_1', 'ID_2', 'SHARED_DRUGS']].reset_index(drop=True)


def copies(r, pairs):
    """Join matches into groups and list the reports to remove. Returns one row per matched report."""
    ids = np.unique(pairs[['ID_1', 'ID_2']].to_numpy())
    i, j = (np.searchsorted(ids, pairs[c]) for c in ('ID_1', 'ID_2'))
    _, group = connected_components(sparse.csr_matrix((np.ones(len(i)), (i, j)), shape=(len(ids),) * 2), directed=False)
    out = pd.DataFrame({'PRIMARYID': ids, 'GROUP': group, 'COMPANY': r['COMPANY'].loc[ids].to_numpy()})
    size = out.groupby(['GROUP', 'COMPANY'])['PRIMARYID'].agg(['size', 'max']).reset_index()
    kept = size.sort_values(['GROUP', 'size', 'max']).drop_duplicates('GROUP', keep='last').set_index('GROUP')['COMPANY']
    out['REMOVE'] = out['COMPANY'] != out['GROUP'].map(kept)  # a tie goes to the company with the newest report
    return out


def accuracy(r, rule):
    """Estimated share of matches that are one patient, from the matches found at a wrong age."""
    found = matches(r, rule)
    wrong = [matches(r, rule, gap) for gap in (1, 2, 3)]
    cases = lambda p: len(np.unique(p[['ID_1', 'ID_2']].to_numpy()))
    # Each wrong-age match is counted once per direction of the age gap; a report can match on either side
    chance_pairs, chance_cases = np.mean([len(w) for w in wrong]) / 2, np.mean([cases(w) for w in wrong]) / 2
    return {'RULE': rule, 'MATCHED_PAIRS': len(found), 'MATCHED_CASES': cases(found),
            'ACCURACY_BY_PAIR_PCT': 100 * (1 - chance_pairs / len(found)), 'ACCURACY_BY_CASE_PCT': 100 * (1 - chance_cases / cases(found))}


def seen_in_main_year(info, main):
    """Reports of another year that repeat a report of the main year, by notebook 02's rules 1 to 3.

    Both tables have DRUGS and REACTIONS joined by '|' and AGE, AGE_COD, SEX, EVENT_DT, OCCR_COUNTRY.
    """
    new, old = ((t.assign(N=t['DRUGS'].str.count(r'\|') + 1, AGE=pd.to_numeric(t['AGE'], errors='coerce'),
                          EVENT_DT=pd.to_numeric(t['EVENT_DT'], errors='coerce')).rename_axis('ID').reset_index()) for t in (info, main))
    exact = ['DRUGS', 'REACTIONS', 'AGE', 'AGE_COD', 'SEX', 'EVENT_DT', 'OCCR_COUNTRY']
    rule1 = new[new['N'] >= 2].dropna(subset=exact).merge(old[exact].dropna().drop_duplicates(), on=exact)['ID']

    known = lambda t: t[t['N'].between(6, 20) & t['AGE_COD'].eq('YR')].dropna(subset=['AGE', 'SEX', 'OCCR_COUNTRY'])
    same = ['OCCR_COUNTRY', 'DRUGS', 'SEX']
    pairs = known(new)[['ID', 'AGE', *same]].merge(known(old)[['AGE', *same]], on=same, suffixes=('', '_OLD'))
    rule3 = pairs.loc[(pairs['AGE'] - pairs['AGE_OLD']).abs() <= 1, 'ID']

    long_new, long_old = new[(new['N'] > 20) & new['OCCR_COUNTRY'].notna()], old[old['N'] > 20]
    shared = drug_overlap(long_new['DRUGS'], long_old['DRUGS'])
    near = (shared.data >= 0.70) & (long_new['OCCR_COUNTRY'].to_numpy()[shared.row] == long_old['OCCR_COUNTRY'].to_numpy()[shared.col])
    return {'exact repeats': set(rule1), 'near-identical long lists': set(long_new['ID'].to_numpy()[shared.row[near]]), 'same patient, 6 to 20 drugs': set(rule3)}


def drug_overlap(left, right):
    """Shared part (Jaccard index) of every two drug lists that have a drug in common."""
    lists = [[d.split('|') for d in s] for s in (left, right)]
    codes = {d: k for k, d in enumerate(sorted({d for s in lists for one in s for d in one}))}
    x, y = (sparse.csr_matrix((np.ones(sum(map(len, s)), np.float32), ([k for k, one in enumerate(s) for _ in one], [codes[d] for one in s for d in one])),
                              shape=(len(s), len(codes))) for s in lists)
    both = (x @ y.T).tocoo()
    size_x, size_y = np.asarray(x.sum(axis=1)).ravel(), np.asarray(y.sum(axis=1)).ravel()
    both.data = both.data / (size_x[both.row] + size_y[both.col] - both.data)
    return both


def look_alikes(cases, overlap=0.5):
    """Links between reports that may be one patient under notebook 21's stricter rule: 6 or more drugs, at
    least half of the combined list shared, same country and sex, ages in years within 1. `cases` is indexed
    by PRIMARYID and has COUNTRY, SEX, AGE_YEARS and DRUGS. Returns two arrays of linked PRIMARYIDs."""
    pool = cases[cases['DRUGS'].str.count(r'\|') >= 5].dropna(subset=['COUNTRY', 'SEX', 'AGE_YEARS'])
    pool = pool.sort_values(['COUNTRY', 'SEX', 'AGE_YEARS'])
    left, right = [], []
    for _, group in pool.groupby(['COUNTRY', 'SEX'], sort=False):
        age, ids = group['AGE_YEARS'].to_numpy(), group.index.to_numpy()
        for s in range(0, len(group), 1000):
            e = min(s + 1000, len(group))
            end = np.searchsorted(age, age[e - 1] + 1, side='right')
            shared = drug_overlap(group['DRUGS'].iloc[s:e], group['DRUGS'].iloc[s:end])
            ok = (shared.col > shared.row) & (shared.data >= overlap) & (age[s + shared.col] - age[s + shared.row] <= 1)
            left.append(ids[s + shared.row[ok]])
            right.append(ids[s + shared.col[ok]])
    return np.concatenate(left), np.concatenate(right)
