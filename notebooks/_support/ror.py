"""Reporting odds ratios for drug pairs, and first-half to second-half replication.

Same method as notebook 03, written with arrays so it can be repeated on subsets of cases:
2x2 table against every other case in the same set, 0.5 added only when a cell is zero,
Yates-corrected chi-square, Benjamini-Hochberg correction, and a signal when
ROR > 2, lower 95% limit > 1 and corrected p < 0.05.
"""
import numpy as np
import pandas as pd
from scipy.stats import chi2 as chi2_dist


def ror_table(pair, serious, total_serious, total_nonserious, min_reports=10):
    """One row per pair. `pair` and `serious` have one entry per case and pair."""
    codes, names = pd.factorize(np.asarray(pair))
    serious = np.asarray(serious)
    n = np.bincount(codes, minlength=len(names))
    a = np.bincount(codes, weights=serious, minlength=len(names))
    keep = n >= min_reports
    n, a, names = n[keep], a[keep], names[keep]
    b = n - a
    c, d = total_serious - a, total_nonserious - b
    zero = (a == 0) | (b == 0) | (c == 0) | (d == 0)
    a, b, c, d = (x + 0.5 * zero for x in (a, b, c, d))

    ror = a * d / (b * c)
    se = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    total = a + b + c + d
    diff = np.abs(a * d - b * c)
    chi2 = total * np.maximum(diff - total / 2, 0) ** 2 / ((a + b) * (c + d) * (a + c) * (b + d))
    p = chi2_dist.sf(chi2, 1)

    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    fdr = np.empty(len(p))
    fdr[order] = np.minimum(np.minimum.accumulate(ranked[::-1])[::-1], 1)

    out = pd.DataFrame({
        'PAIR': names, 'N_EXPOSED': n, 'PCT_SERIOUS': np.bincount(codes, weights=serious)[keep] / n * 100,
        'ROR': ror, 'CI_LOWER': np.exp(np.log(ror) - 1.96 * se), 'CI_UPPER': np.exp(np.log(ror) + 1.96 * se),
        'P_VALUE_FDR': fdr,
    })
    out['SIGNAL'] = (out['ROR'] > 2) & (out['CI_LOWER'] > 1) & (out['P_VALUE_FDR'] < 0.05)
    return out


def compare_halves(pairs, flags, first_half_ids, min_reports=10):
    """Odds ratios in each half, using only that half's cases as the comparison group.

    Returns the two full tables and the pairs with enough reports in both halves.
    """
    in_first = flags['PRIMARYID'].isin(first_half_ids).to_numpy()
    pair_first = pairs['PRIMARYID'].isin(first_half_ids).to_numpy()
    tables = []
    for case_mask, pair_mask in ((in_first, pair_first), (~in_first, ~pair_first)):
        s = flags.loc[case_mask, 'SERIOUS']
        sub = pairs[pair_mask]
        tables.append(ror_table(sub['PAIR'], sub['SERIOUS'], s.sum(), len(s) - s.sum(), min_reports))
    both = tables[0].merge(tables[1], on='PAIR', suffixes=('_H1', '_H2'))
    return tables[0], tables[1], both


def wilson_ci(k, n):
    """95% Wilson interval for a proportion, in percent."""
    z, p = 1.959964, k / n
    centre = (p + z**2 / (2 * n)) / (1 + z**2 / n)
    half = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / (1 + z**2 / n)
    return 100 * (centre - half), 100 * (centre + half)


def drug_cluster_ci(pair, hit, reps=1000, seed=42):
    """95% interval for a proportion of pairs, resampling drugs instead of pairs.

    Pairs that share a drug are not independent, so an ordinary interval is too narrow.
    A pair's weight is the product of how often its two drugs were drawn.
    """
    drugs = pd.Series(np.asarray(pair)).str.split(' + ', regex=False, n=1, expand=True)
    codes, names = pd.factorize(pd.concat([drugs[0], drugs[1]]))
    a, b = codes[:len(drugs)], codes[len(drugs):]
    hit, rng, rates = np.asarray(hit, float), np.random.default_rng(seed), []
    for _ in range(reps):
        w = np.bincount(rng.integers(0, len(names), len(names)), minlength=len(names))
        weight = w[a] * w[b]
        if weight.sum():
            rates.append((weight * hit).sum() / weight.sum())
    return tuple(100 * np.percentile(rates, [2.5, 97.5]))
