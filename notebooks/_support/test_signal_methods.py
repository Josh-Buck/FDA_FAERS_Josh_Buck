"""Checks for signal_methods.py. Run with: python -m pytest notebooks/_support"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import sparse
import statsmodels.api as sm
from scipy.stats import chi2_contingency
from statsmodels.stats.multitest import multipletests

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import signal_methods as m  # noqa: E402

ROOT = HERE.parents[1]
FLAGS = pd.read_csv(ROOT / "data/intermediate/FAERS_OUTCOME_FLAGS.csv")
CASES, SERIOUS = len(FLAGS), int(FLAGS["SERIOUS"].sum())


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
    risk = SERIOUS / CASES
    exposed = m.prr_matching_ror(2, risk) * risk
    assert exposed / (1 - exposed) == pytest.approx(2 * risk / (1 - risk))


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


@pytest.mark.parametrize("interaction", [True, False])
def test_adjusted_effects_equal_case_level_models(interaction):
    a, b, y, sick = simulate(0.6)
    other = np.random.default_rng(2).random(len(y)) < 0.1
    drugs = [a.astype(bool), b.astype(bool), other]
    x = sparse.csr_matrix(np.column_stack(drugs).astype(np.int32))
    i, j = np.array([0, 1, 0]), np.array([1, 2, 2])
    got = m.adjusted_effects(x, y, sick, np.array([[0.0], [1.0]]), i, j, interaction)
    for row, (p, q) in enumerate(zip(i, j)):
        both = drugs[p] & drugs[q]
        terms = [drugs[p], drugs[q], both] if interaction else [both]
        fit = sm.Logit(y, np.column_stack([np.ones(len(y)), *terms, sick]).astype(float)).fit(disp=0)
        k = len(terms)
        assert np.log(got["OR"][row]) == pytest.approx(fit.params[k], abs=1e-5)
        assert np.log(got["UPPER"][row] / got["OR"][row]) == pytest.approx(m.Z * fit.bse[k], rel=1e-4)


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


def test_pair_rows_match_direct_count():
    dense = np.random.default_rng(4).random((200, 9)) < 0.3
    i, j = np.array([0, 5, 2]), np.array([3, 1, 8])
    pair, case = m.pair_rows(sparse.csr_matrix(dense.astype(np.int32)), i, j)
    for k in range(3):
        assert sorted(case[pair == k]) == np.flatnonzero(dense[:, i[k]] & dense[:, j[k]]).tolist()


def test_names_follow_notebook_02():
    active_moiety, synonyms = m.ingredient_rules(ROOT / "notebooks/02_ddi_data_preparation.ipynb")
    assert active_moiety("Warfarin Sodium") == "WARFARIN"
    assert active_moiety("INFLIXIMAB-DYYB") == "INFLIXIMAB"
    assert active_moiety("mycophenolate mofetil") == "MYCOPHENOLIC ACID"
    assert active_moiety("SODIUM CHLORIDE") == "SODIUM CHLORIDE"
    assert synonyms["VALPROATE"] == "VALPROIC ACID"


def test_label_text():
    vocabulary = {"WARFARIN", "DIGOXIN", "INSULIN", "INSULIN GLARGINE", "POTASSIUM", "KETOCONAZOLE"}
    text = ("Strong CYP3A4 inhibitors (e.g. Ketoconazole) raise exposure. Avoid use with warfarin sodium. "
            "No clinically significant interaction was seen with digoxin. "
            "Monitor potassium. Insulin glargine doses may need to change.")
    assert m.drugs_in_text(text, vocabulary) == {"KETOCONAZOLE": False, "WARFARIN": False, "DIGOXIN": True,
                                                 "INSULIN GLARGINE": False}


def test_label_classes():
    text = "Avoid strong CYP3A4 inhibitors. Use with NSAIDs raises bleeding risk. No significant interaction with statins."
    named = m.classes_in_text(text)
    members = m.class_members({"KETOCONAZOLE": ["CYTOCHROME P450 3A4 INHIBITORS [MOA]"], "SIMVASTATIN":
                               ["HMG-COA REDUCTASE INHIBITOR [EPC]"], "IBUPROFEN":
                               ["NONSTEROIDAL ANTI-INFLAMMATORY DRUG [EPC]"]})
    assert set().union(*(members[k] for k in named)) == {"KETOCONAZOLE", "IBUPROFEN"}


def test_class_names_are_not_drug_mentions():
    names = {"NOREPINEPHRINE", "INSULIN", "WARFARIN", "FOLIC ACID"}
    text = "Use with serotonin and norepinephrine reuptake inhibitors, insulin or folic acid antagonists. Warfarin levels may rise."
    assert m.drugs_in_text(text, names) == {"WARFARIN": False}


def test_single_effect_risk_matches_observed_totals():
    a, b, y, sick = simulate(0.6)
    x = sparse.csr_matrix(np.column_stack([a, b]).astype(np.int32))
    risk = m.single_effect_risk(x, y, sick.astype(float), penalty=1e-6)
    assert risk.sum() == pytest.approx(y.sum(), rel=1e-6)
    assert risk[a == 1].sum() == pytest.approx(y[a == 1].sum(), rel=1e-6)


def test_odds_ratio_at_equal_count_is_one_without_a_link():
    rng = np.random.default_rng(3)
    drugs = rng.integers(0, 300, (20000, 2)).astype(str)
    flagged, labeled = rng.random((2, 20000)) < 0.1
    ratio, low, high = m.odds_ratio_at_equal_count(flagged, labeled, rng.integers(10, 1000, 20000), *drugs.T, draws=200)
    assert low < 1 < high and 0.8 < ratio < 1.25
