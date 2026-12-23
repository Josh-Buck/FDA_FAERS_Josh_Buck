"""Checks for signal_methods.py. Run with: python -m pytest notebooks/_support"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import statsmodels.api as sm
from scipy.stats import chi2_contingency
from statsmodels.stats.multitest import multipletests

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import signal_methods as m  # noqa: E402

ROOT = HERE.parents[1]
CASES, SERIOUS = 823_213, 418_587  # totals printed by notebook 03


def test_ror_reproduces_saved_high_confidence_signals():
    saved = pd.read_csv(ROOT / "data/signals/FAERS_DDI_SIGNALS_HIGH_CONFIDENCE.csv")
    got = m.disproportionality(saved["A_SERIOUS_EXPOSED"], saved["N_EXPOSED"], SERIOUS, CASES)
    np.testing.assert_allclose(got["ROR"], saved["ROR"], rtol=1e-9)
    np.testing.assert_allclose(got["ROR_LOWER"], saved["CI_LOWER"], rtol=1e-9)
    np.testing.assert_allclose(got["CHI2"], saved["CHI2"], rtol=1e-9)
    np.testing.assert_allclose(got["P_VALUE"], saved["P_VALUE"], rtol=1e-6)
    got["PAIR"], got["N"], got["A_SERIOUS"] = saved["PAIR"], saved["N_EXPOSED"], saved["A_SERIOUS_EXPOSED"]
    assert m.flag_signals(got)["HIGH_CONFIDENCE"].all()


def test_yates_and_zero_cells_match_scipy():
    a, n = np.array([12, 0, 9]), np.array([20, 15, 9])
    got = m.disproportionality(a, n, 500, 1000)
    for i in range(3):
        t = np.array([[a[i], n[i] - a[i]], [500 - a[i], 500 - n[i] + a[i]]], dtype=float)
        if (t == 0).any():
            t += 0.5
        assert got["CHI2"][i] == pytest.approx(chi2_contingency(t, correction=True)[0])


def test_prr_ceiling_and_matching_value():
    got = m.disproportionality([1000], [1000], SERIOUS, CASES)
    assert got["PRR"][0] < CASES / SERIOUS + 0.01
    assert m.prr_matching_ror(2, SERIOUS / CASES) == pytest.approx(1.326, abs=0.002)


def test_bh_matches_statsmodels_and_skips_missing():
    p = np.array([0.01, 0.2, np.nan, 0.03, 0.5])
    got = m.bh_fdr(p)
    assert np.isnan(got[2])
    np.testing.assert_allclose(got[~np.isnan(p)], multipletests(p[~np.isnan(p)], method="fdr_bh")[1])


def simulate(b3, n=60_000, seed=0):
    rng = np.random.default_rng(seed)
    sick = rng.random(n) < 0.4
    a = rng.random(n) < np.where(sick, 0.3, 0.1)
    b = rng.random(n) < np.where(sick, 0.25, 0.1)
    logit = -0.8 + 1.0 * sick + 0.5 * a + 0.3 * b + b3 * (a & b)
    y = (rng.random(n) < 1 / (1 + np.exp(-logit))).astype(int)
    return a, b, y, sick.astype(int)


def test_interaction_equals_logistic_model():
    a, b, y, _ = simulate(0.6)
    fit = sm.Logit(y, np.column_stack([np.ones(len(y)), a, b, a & b]).astype(float)).fit(disp=0)
    ab = a & b
    got = m.interaction_measures([ab.sum()], [y[ab].sum()], [a.sum()], [y[a].sum()],
                                 [b.sum()], [y[b].sum()], len(y), y.sum()).iloc[0]
    assert np.log(got["INTERACTION_OR"]) == pytest.approx(fit.params[3], abs=1e-5)
    assert np.log(got["OR_A_ONLY"]) == pytest.approx(fit.params[1], abs=1e-5)
    assert got["INTERACTION_P"] == pytest.approx(fit.pvalues[3], rel=1e-3)


def test_adjusted_interaction_equals_case_level_model():
    a, b, y, sick = simulate(0.6)
    x = np.column_stack([np.ones(len(y)), a, b, a & b, sick]).astype(float)
    fit = sm.Logit(y, x).fit(disp=0)
    got = m.adjusted_interaction(np.flatnonzero(a), np.flatnonzero(b), y, sick, 2, np.array([[0.0], [1.0]]))
    assert np.log(got[0]) == pytest.approx(fit.params[3], abs=1e-4)
    assert got[3] == pytest.approx(fit.pvalues[3], rel=1e-2)


def test_drug_never_seen_alone_is_not_estimable():
    got = m.interaction_measures([10], [5], [10], [5], [50], [20], 1000, 400)
    assert not got["ESTIMABLE"][0] and np.isnan(got["INTERACTION_OR"][0])
    assert m.classify_interaction(got)[1][0] == "Not estimable"


def test_pair_counts_match_direct_count():
    rng = np.random.default_rng(1)
    dense = rng.random((300, 12)) < 0.2
    y = rng.integers(0, 2, 300)
    row, col = np.nonzero(dense)
    names = np.array([f"D{i:02d}" for i in range(12)])
    x, cols = m.case_drug_matrix(np.arange(300), np.r_[row, row], np.r_[names[col], names[col]])
    for r in m.pair_counts(x, y).itertuples():
        both = dense[:, r.I] & dense[:, r.J]
        assert r.N_BOTH == both.sum() and r.A_BOTH == y[both].sum()


def test_names_follow_notebook_02():
    intl = m.international_names(ROOT / "notebooks/02_ddi_data_preparation.ipynb")
    assert intl["METOTREXATO"] == "METHOTREXATE"
    table = pd.DataFrame({"DRUGNAME_CLEAN": ["MTX", "METOTREXATO", "ODDITY"], "RXCUI": [6851, 6851, None],
                          "RXNORM_NAME": ["Metotrexato", "Methotrexate", None]})
    assert m.standard_name_map(table, intl) == {"MTX": "METHOTREXATE", "METOTREXATO": "METHOTREXATE",
                                                "ODDITY": "ODDITY"}
    assert m.clean_drug_name(" Humira. (pen)") == "HUMIRA"


def test_label_text():
    vocabulary = {"WARFARIN", "DIGOXIN", "INSULIN", "INSULIN GLARGINE", "POTASSIUM", "KETOCONAZOLE"}
    text = ("Strong CYP3A4 inhibitors (e.g. Ketoconazole) raise exposure. Avoid use with warfarin sodium. "
            "No clinically significant interaction was seen with digoxin. "
            "Monitor potassium. Insulin glargine doses may need to change.")
    assert m.drugs_in_text(text, vocabulary) == {"KETOCONAZOLE": False, "WARFARIN": False, "DIGOXIN": True,
                                                 "INSULIN GLARGINE": False}
    assert m.base_name("Warfarin Sodium") == "WARFARIN"
    assert m.base_name("INFLIXIMAB-DYYB") == "INFLIXIMAB"
    assert m.split_components("LOSARTAN POTASSIUM/HYDROCHLOROTHIAZIDE") == ["LOSARTAN", "HYDROCHLOROTHIAZIDE"]


def test_drug_limit_repeats_notebook_02_draws():
    import random
    cases = {1: [f"C{i:02d}" for i in range(25)], 2: ["C01", "C02"], 3: [f"C{i:02d}" for i in range(30)]}
    random.seed(42)
    for _ in range(2):  # notebook 02 goes through all cases twice
        drawn = {c: random.sample(sorted(d), 20) if len(d) > 20 else d for c, d in cases.items()}
    ids = [c for c, d in cases.items() for _ in d]
    names = [n for d in cases.values() for n in d]
    got_ids, got_names = m.apply_drug_limit(ids, names, names)
    for case, expected in drawn.items():
        assert set(got_names[got_ids == case]) == set(expected)
