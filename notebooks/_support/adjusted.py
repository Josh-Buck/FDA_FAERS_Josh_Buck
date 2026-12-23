"""Odds ratios for drug pairs, adjusted for the kind of report each pair appears on.

1. One logistic model predicts a specified serious outcome from number of drugs, country,
   age group, sex and quarter, using every analyzed case. No drug names are in the model.
2. Each case's prediction is then held fixed (an offset), and one number per pair is fitted:
   how far the pair's outcomes sit above or below what the model expects for those cases.

An adjusted odds ratio of 1 means the pair does no better or worse than its reports predict.
"""
import numpy as np
import pandas as pd
from scipy.stats import norm

DRUG_BINS = [-1, 0, 1, 2, 3, 4, 5, 7, 10, 15, 20, 25, 30, 40, 60, np.inf]
AGE_BINS = [-0.001, 2, 12, 18, 30, 40, 50, 60, 65, 70, 75, 80, 85, 120]
YEARS_PER_UNIT = {'YR': 1, 'DEC': 10, 'MON': 1 / 12, 'WK': 1 / 52.18, 'DY': 1 / 365.25, 'HR': 1 / 8766}
ALL_COVARIATES = ('DRUGS', 'COUNTRY', 'AGE', 'SEX', 'QUARTER', 'DRUGS_BY_COUNTRY')


def covariates(demo, n_drugs, top_countries=30, interact_countries=8):
    """One categorical column per covariate. A missing value is its own level."""
    out = pd.DataFrame({'DRUGS': pd.cut(n_drugs, DRUG_BINS, labels=False).to_numpy()})
    age = (pd.to_numeric(demo['AGE'], errors='coerce') * demo['AGE_COD'].map(YEARS_PER_UNIT)).to_numpy()
    out['AGE'] = pd.cut(age, AGE_BINS, right=False, labels=False)
    out['AGE'] = out['AGE'].fillna(-1).astype(int)
    out['SEX'] = demo['SEX'].where(demo['SEX'].isin(['M', 'F']), 'missing').to_numpy()
    country = demo['OCCR_COUNTRY'].fillna('missing').to_numpy()
    counts = pd.Series(country).value_counts().drop('missing', errors='ignore').index
    out['COUNTRY'] = np.where(np.isin(country, counts[:top_countries]) | (country == 'missing'), country, 'other')
    out['QUARTER'] = demo['QUARTER'].to_numpy()
    big = np.isin(country, counts[:interact_countries])
    out['DRUGS_BY_COUNTRY'] = np.where(big, out['DRUGS'].astype(str) + '_' + country, 'none')
    return out


class CaseModel:
    """Logistic model of the outcome. Cases with identical covariates are grouped, which is exact."""

    def __init__(self, table, use=ALL_COVARIATES):
        table = table[list(use)]
        self.cell = table.groupby(list(use), sort=False).ngroup().to_numpy()
        cells = table.loc[~pd.Series(self.cell).duplicated().to_numpy()].astype(str)
        self.X = np.column_stack([np.ones(len(cells)), pd.get_dummies(cells, drop_first=True).to_numpy(float)])

    def predict(self, serious, cases=None):
        """Log odds of a specified serious outcome for every case, fitted on `cases` (all by default)."""
        cell, y = (self.cell, serious) if cases is None else (self.cell[cases], serious[cases])
        n = np.bincount(cell, minlength=len(self.X)).astype(float)
        a = np.bincount(cell, weights=y, minlength=len(self.X))
        self.beta = fit_logistic(self.X, a, n)
        return (self.X @ self.beta)[self.cell]


def fit_logistic(X, a, n, ridge=1e-3, tolerance=1e-7):
    """Newton's method. The tiny ridge only settles levels that are empty or all one outcome."""
    beta = np.zeros(X.shape[1])
    beta[0] = np.log(a.sum() / (n.sum() - a.sum()))
    penalty = np.full(X.shape[1], ridge)
    penalty[0] = 0
    for _ in range(100):
        p = 1 / (1 + np.exp(-(X @ beta)))
        step = np.linalg.solve((X * (n * p * (1 - p))[:, None]).T @ X + np.diag(penalty), X.T @ (a - n * p) - penalty * beta)
        beta += np.clip(step, -2, 2)
        if np.abs(step).max() < tolerance:
            return beta
    raise RuntimeError("The case model did not converge")


def adjusted_ror_table(code, serious, offset, n_pairs, min_reports=10):
    """One row per pair. `code`, `serious` and `offset` have one entry per case and pair."""
    n = np.bincount(code, minlength=n_pairs)
    a = np.bincount(code, weights=serious, minlength=n_pairs)
    target = np.where(a == 0, 0.5, np.where(a == n, n - 0.5, a))  # same half-report correction as notebook 03
    d, active = np.zeros(n_pairs), n >= min_reports
    for _ in range(60):
        p = 1 / (1 + np.exp(-(offset + d[code])))
        expected = np.bincount(code, weights=p, minlength=n_pairs)
        info = np.bincount(code, weights=p * (1 - p), minlength=n_pairs)
        step = np.where(active, (target - expected) / np.maximum(info, 1e-9), 0)
        d += np.clip(step, -1, 1)
        if np.abs(step).max() < 1e-6:
            break
    else:
        raise RuntimeError("Pair estimates did not converge")
    out = pd.DataFrame({'CODE': np.flatnonzero(active), 'N_EXPOSED': n[active], 'A_SERIOUS_EXPOSED': a[active].astype(int),
                        'PCT_SERIOUS': 100 * a[active] / n[active]})
    base = np.bincount(code, weights=1 / (1 + np.exp(-offset)), minlength=n_pairs)
    out['PCT_EXPECTED'] = 100 * base[active] / n[active]
    d, se = d[active], 1 / np.sqrt(info[active])
    out['ROR'], out['CI_LOWER'], out['CI_UPPER'] = np.exp(d), np.exp(d - 1.96 * se), np.exp(d + 1.96 * se)
    out['CHI2'] = (d / se) ** 2
    p = 2 * norm.sf(np.abs(d / se))
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    fdr = np.empty(len(p))
    fdr[order] = np.minimum(np.minimum.accumulate(ranked[::-1])[::-1], 1)
    out['P_VALUE_FDR'] = fdr
    out['SIGNAL'] = (out['ROR'] > 2) & (out['CI_LOWER'] > 1) & (out['P_VALUE_FDR'] < 0.05)
    return out


def compare_halves(pairs, flags, first_half_ids, model, min_reports=10):
    """Adjusted version of ror.compare_halves. The case model is fitted separately in each half."""
    code, names = pd.factorize(pairs['PAIR'])
    case = pd.Index(flags['PRIMARYID']).get_indexer(pairs['PRIMARYID'])
    serious = flags['SERIOUS'].to_numpy()
    first = flags['PRIMARYID'].isin(first_half_ids).to_numpy()
    tables = []
    for half in (first, ~first):
        offset, rows = model.predict(serious, np.flatnonzero(half)), half[case]
        t = adjusted_ror_table(code[rows], serious[case[rows]], offset[case[rows]], len(names), min_reports)
        t.insert(0, 'PAIR', np.asarray(names)[t.pop('CODE')])
        tables.append(t.drop(columns=['A_SERIOUS_EXPOSED', 'CHI2']))
    return tables[0], tables[1], tables[0].merge(tables[1], on='PAIR', suffixes=('_H1', '_H2'))
