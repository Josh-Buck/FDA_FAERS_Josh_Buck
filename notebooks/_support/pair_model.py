"""The adjusted pair analysis in one call, for repeating it on other cases, drugs or outcomes.

Same steps as notebooks 03b and 16: a case model without drug names, one adjusted odds ratio per pair
(signals and high-confidence signals), and one interaction odds ratio per pair (above or below the product
of the two single-drug effects).
"""
import numpy as np
import pandas as pd

import adjusted as am
import signal_methods as m
from ingredients import shares_ingredient

ABOVE = 'More than product'


def groups_of_risk(log_odds, n=200):
    """200 groups of cases by predicted risk, and the mean prediction of each group."""
    group = pd.qcut(log_odds, n, labels=False, duplicates='drop')
    return group, pd.Series(log_odds).groupby(group).mean().to_numpy()[:, None]


def case_risk(features, y, rows=None):
    """Log odds of the outcome predicted by the case model, for the chosen cases."""
    if rows is None:
        return am.CaseModel(features).predict(y)
    return am.CaseModel(features[rows].reset_index(drop=True)).predict(y[rows])


def interactions(x, y, log_odds, i, j):
    """Interaction odds ratio for chosen pairs of columns: OR, LOWER, UPPER, P."""
    return m.adjusted_effects(x, y, *groups_of_risk(log_odds), i, j)


def analyze(x, y, log_odds, names, min_cases=10):
    """Signals, high-confidence signals and interactions for every pair, indexed by pair name."""
    counts = m.pair_counts(x, y, min_cases=min_cases)
    i, j = counts['I'].to_numpy(), counts['J'].to_numpy()
    pair, case = m.pair_rows(x, i, j)
    t = am.adjusted_ror_table(pair, y[case], log_odds[case], len(counts), min_cases)
    assert (t['CODE'].to_numpy() == np.arange(len(counts))).all()
    same = np.array([shares_ingredient(a, b) for a, b in zip(names[i], names[j])], dtype=bool)
    t['HIGH_CONFIDENCE'] = t['SIGNAL'] & (t['N_EXPOSED'] >= 100) & (t['PCT_SERIOUS'] <= 90) & (t['CI_UPPER'] / t['CI_LOWER'] <= 100) & ~same
    fit = interactions(x, y, log_odds, i, j)
    fit['FDR'], fit['CLASS'] = m.classify_interaction(fit.rename(columns={'OR': 'INTERACTION_OR', 'P': 'INTERACTION_P'}))
    out = pd.concat([t.drop(columns='CODE'), fit.add_prefix('INTERACTION_')], axis=1)
    out['SHARED_INGREDIENT'] = same
    out['ABOVE'] = out['INTERACTION_CLASS'] == ABOVE
    out.index = pd.Index(names[i] + ' + ' + names[j], name='PAIR')
    return out


def p_cutoff(p, fdr):
    """Largest p-value that passed the false discovery rate of 5%."""
    return p[fdr < 0.05].max()
