"""Shared functions for notebooks 16 (interaction), 17 (PRR and IC) and 18 (FDA labels).

Every function works on plain arrays of counts, so the same code runs for either
choice of comparison group (see COMPARISONS).
"""
import ast
import json
import random
import re

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import chi2 as chi2_dist
from scipy.stats import norm

Z = 1.96  # same multiplier as notebook 03

# Which cases are compared. Each notebook has one COMPARISON setting that picks one.
COMPARISONS = {
    # Notebook 02 as it stands: cases with an outcome row only.
    # 1 = DE/LT/HO/DS/CA/RI, 0 = only OT (other serious).
    "SELECTED_VS_OT": "cases with an outcome row; selected serious codes vs OT only",
    # Alternative under review: every deduplicated case.
    # 1 = has any outcome row, 0 = has no outcome row.
    "ANY_OUTCOME_VS_NONE": "all cases; any outcome row vs no outcome row",
}


def bh_fdr(p):
    """Benjamini-Hochberg adjusted p-values. Missing p-values stay missing and are not counted."""
    p = np.asarray(p, dtype=float)
    out = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    m = ok.sum()
    if m == 0:
        return out
    order = np.argsort(p[ok])
    ranked = p[ok][order] * m / np.arange(1, m + 1)
    adjusted = np.minimum(np.minimum.accumulate(ranked[::-1])[::-1], 1.0)
    back = np.empty(m)
    back[order] = adjusted
    out[ok] = back
    return out


# ---------------------------------------------------------------------------
# Two-by-two tables: ROR, PRR, IC
# ---------------------------------------------------------------------------
def disproportionality(a, n_exposed, total_serious, total_cases):
    """ROR, PRR and IC for many exposures at once.

    a = serious cases with the exposure, n_exposed = all cases with the exposure.
    ROR repeats notebook 03: 0.5 is added to all four cells when any cell is zero,
    and the chi-square uses the Yates correction.
    """
    a = np.asarray(a, dtype=float)
    n = np.asarray(n_exposed, dtype=float)
    b = n - a
    c = total_serious - a
    d = (total_cases - total_serious) - b
    ic_a = a.copy()

    add = np.where((a == 0) | (b == 0) | (c == 0) | (d == 0), 0.5, 0.0)
    a, b, c, d = a + add, b + add, c + add, d + add
    total = a + b + c + d

    log_ror = np.log(a) + np.log(d) - np.log(b) - np.log(c)
    se_ror = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)

    log_prr = np.log(a / (a + b)) - np.log(c / (c + d))
    se_prr = np.sqrt(1 / a - 1 / (a + b) + 1 / c - 1 / (c + d))

    row1, row2, col1, col2 = a + b, c + d, a + c, b + d
    diff = np.abs(a * d - b * c)
    chi2_yates = total * np.maximum(diff - np.minimum(total / 2, diff), 0) ** 2 / (row1 * row2 * col1 * col2)

    # Information component with the usual shrinkage of 0.5 (Noren et al. 2013).
    expected = n * total_serious / total_cases
    ic = np.log2((ic_a + 0.5) / (expected + 0.5))
    ic_lower = ic - 3.3 * (ic_a + 0.5) ** -0.5 - 2.0 * (ic_a + 0.5) ** -1.5

    return pd.DataFrame({
        "ROR": np.exp(log_ror),
        "ROR_LOWER": np.exp(log_ror - Z * se_ror),
        "ROR_UPPER": np.exp(log_ror + Z * se_ror),
        "PRR": np.exp(log_prr),
        "PRR_LOWER": np.exp(log_prr - Z * se_prr),
        "PRR_UPPER": np.exp(log_prr + Z * se_prr),
        "IC": ic,
        "IC_LOWER": ic_lower,
        "CHI2": chi2_yates,
        "P_VALUE": chi2_dist.sf(chi2_yates, 1),
    })


def _shares_ingredient(a, b):
    """Notebook 03's same-drug check: a component of one name appears inside the other."""
    parts = [[p.strip() for p in re.split(r"[/\\\\]", name) if len(p.strip()) > 3] for name in (a, b)]
    return any(p in b for p in parts[0]) or any(p in a for p in parts[1])


def flag_signals(table):
    """Signal rule and five quality flags from notebook 03.

    Needs PAIR, N, A_SERIOUS and the output of disproportionality. Returns two
    boolean columns: SIGNAL and HIGH_CONFIDENCE.
    """
    signal = (table["ROR"] > 2) & (table["ROR_LOWER"] > 1) & (bh_fdr(table["P_VALUE"]) < 0.05)
    names = table["PAIR"].str.upper().str.split(" + ", n=1, regex=False)
    clean = (
        (table["A_SERIOUS"] / table["N"] <= 0.9)
        & (table["ROR_UPPER"] / table["ROR_LOWER"] <= 100)
        & ~((table["N"] < 100) & (table["ROR"] > 100))
        & ~table["PAIR"].str.contains("MARVEL AID|VETERIN|ANIMAL|CANINE|FELINE|EQUINE", case=False)
        & ~np.array([_shares_ingredient(a, b) for a, b in names], dtype=bool)
    )
    return pd.DataFrame({"SIGNAL": signal, "HIGH_CONFIDENCE": signal & clean & (table["N"] >= 100)})


def prr_matching_ror(ror, background_risk):
    """PRR that corresponds to a given ROR when the unexposed serious share is background_risk."""
    odds = ror * background_risk / (1 - background_risk)
    return (odds / (1 + odds)) / background_risk


# ---------------------------------------------------------------------------
# Two drugs at once: interaction
# ---------------------------------------------------------------------------
def interaction_measures(n11, a11, n_a, a_a, n_b, a_b, total_cases, total_serious):
    """Joint effect of drugs A and B against the product of their separate effects.

    n = cases, a = serious cases. 11 = both drugs; _a and _b = all cases with that
    drug, including cases that have both.

    INTERACTION_OR is OR(both) / (OR(A only) * OR(B only)), each against cases with
    neither drug. It equals exp(b3) in logit(serious) = b0 + b1*A + b2*B + b3*A*B,
    so no iterative model fitting is needed.
    """
    n11, a11, n_a, a_a, n_b, a_b = [np.asarray(v, dtype=float) for v in (n11, a11, n_a, a_a, n_b, a_b)]
    n10, a10 = n_a - n11, a_a - a11
    n01, a01 = n_b - n11, a_b - a11
    n00 = total_cases - n_a - n_b + n11
    a00 = total_serious - a_a - a_b + a11

    serious = np.stack([a11, a10, a01, a00])
    other = np.stack([n11 - a11, n10 - a10, n01 - a01, n00 - a00])
    if (serious < 0).any() or (other < 0).any():
        raise ValueError("Negative cell: pair counts and single-drug counts come from different case sets")
    # A drug that is never seen without its partner has no separate effect to estimate.
    estimable = (n10 > 0) & (n01 > 0)
    add = np.where((serious == 0).any(axis=0) | (other == 0).any(axis=0), 0.5, 0.0)
    s, o = serious + add, other + add
    logit = np.log(s) - np.log(o)

    b1 = logit[1] - logit[3]
    b2 = logit[2] - logit[3]
    joint = logit[0] - logit[3]
    b3 = joint - b1 - b2
    se = np.sqrt((1 / s + 1 / o).sum(axis=0))
    p = 2 * norm.sf(np.abs(b3 / se))

    # Omega (Noren et al. 2008): observed against an additive baseline, shrunk toward 0.
    odds = np.exp(logit)
    o11, o10, o01, o00 = odds
    g11 = 1 - 1 / (np.maximum(o00, o10) + np.maximum(o00, o01) - o00 + 1)
    omega = np.log2((a11 + 0.5) / (g11 * n11 + 0.5))
    with np.errstate(divide="ignore"):
        omega_lower = omega - norm.ppf(0.975) / (np.log(2) * np.sqrt(a11))

    out = pd.DataFrame({
        "N_A_ONLY": n10, "N_B_ONLY": n01,
        "OR_A_ONLY": np.exp(b1), "OR_B_ONLY": np.exp(b2),
        "OR_BOTH": np.exp(joint),
        "OR_EXPECTED": np.exp(b1 + b2),
        "INTERACTION_OR": np.exp(b3),
        "INTERACTION_LOWER": np.exp(b3 - Z * se),
        "INTERACTION_UPPER": np.exp(b3 + Z * se),
        "INTERACTION_P": p,
        "OMEGA": omega, "OMEGA_LOWER": omega_lower,
    })
    estimates = [c for c in out.columns if not c.startswith("N_")]
    out.loc[~estimable, estimates] = np.nan
    out["ESTIMABLE"] = estimable
    return out


def classify_interaction(table, alpha=0.05):
    """Label each pair by whether the joint effect differs from the product."""
    fdr = bh_fdr(table["INTERACTION_P"])
    label = np.where(fdr >= alpha, "No clear difference from product",
                     np.where(table["INTERACTION_OR"] > 1, "More than product", "Less than product"))
    label = np.where(np.isnan(fdr), "Not estimable", label)
    return fdr, label


def adjusted_interaction(rows_a, rows_b, y, strata, n_strata, design):
    """Interaction odds ratio for one pair, adjusted for case characteristics.

    rows_a, rows_b = case positions with each drug. strata = stratum number of every
    case. design = one row of covariate dummies per stratum. The model is fitted to
    grouped counts, which gives the same estimates as fitting case by case.
    Returns (odds ratio, lower, upper, p), or missing values if it can't be estimated.
    """
    import statsmodels.api as sm
    missing = (np.nan, np.nan, np.nan, np.nan)
    both = np.intersect1d(rows_a, rows_b, assume_unique=True)
    a_only = np.setdiff1d(rows_a, both, assume_unique=True)
    b_only = np.setdiff1d(rows_b, both, assume_unique=True)

    def counts(rows):
        return np.bincount(strata[rows] * 2 + y[rows], minlength=2 * n_strata).reshape(n_strata, 2)

    cells = [counts(both), counts(a_only), counts(b_only)]
    everyone = np.bincount(strata * 2 + y, minlength=2 * n_strata).reshape(n_strata, 2)
    cells.append(everyone - sum(cells))
    if any((c.sum(axis=0) == 0).any() for c in cells):
        return missing
    flags = [(1, 1, 1), (1, 0, 0), (0, 1, 0), (0, 0, 0)]
    x = np.vstack([np.hstack([np.tile([1.0, *f], (n_strata, 1)), design]) for f in flags])
    k = np.vstack(cells)
    keep = k.sum(axis=1) > 0
    x, k = x[keep], k[keep]
    x = x[:, (x != 0).any(axis=0)]
    try:
        fit = sm.GLM(k[:, ::-1], x, family=sm.families.Binomial()).fit()
    except (np.linalg.LinAlgError, ValueError):
        return missing
    beta, se = fit.params[3], fit.bse[3]
    if not fit.converged or not np.isfinite(se) or se > 5:
        return missing
    return np.exp(beta), np.exp(beta - Z * se), np.exp(beta + Z * se), 2 * norm.sf(abs(beta / se))


# ---------------------------------------------------------------------------
# Case-by-drug table, following notebook 02
# ---------------------------------------------------------------------------
def international_names(notebook_02_path):
    """Read the INTL_TO_ENGLISH dictionary out of notebook 02, so it exists in one place."""
    with open(notebook_02_path, encoding="utf-8") as f:
        cells = json.load(f)["cells"]
    for cell in cells:
        source = "".join(cell["source"])
        match = re.search(r"^INTL_TO_ENGLISH\s*=\s*(\{.*?^\})", source, re.S | re.M)
        if cell["cell_type"] == "code" and match:
            return ast.literal_eval(match.group(1))
    raise ValueError("INTL_TO_ENGLISH not found in notebook 02")


def clean_drug_name(name):
    """Same cleaning as standardize_drug_name in notebook 02."""
    if pd.isna(name):
        return None
    name = str(name).upper().strip().replace(".", "").replace(",", "")
    if "(" in name:
        name = name.split("(")[0].strip()
    return name or None


def standard_name_map(rxnorm_map, intl_to_english):
    """Cleaned FAERS name -> display name, built the way notebook 02 builds it."""
    to_id, to_name = {}, {}
    for original, rxcui, rx_name in rxnorm_map[["DRUGNAME_CLEAN", "RXCUI", "RXNORM_NAME"]].itertuples(index=False):
        if pd.notna(rxcui):
            key = str(int(float(rxcui)))
            to_id[original] = key
            if key not in to_name and pd.notna(rx_name):
                to_name[key] = rx_name.upper()
        else:
            to_id[original] = f"UNMAPPED_{original}"
            to_name[f"UNMAPPED_{original}"] = original
    to_name = {k: intl_to_english.get(v, v) for k, v in to_name.items()}
    return {original: to_name.get(key, original) for original, key in to_id.items()}


def apply_drug_limit(case_ids, cleaned_names, standard_names, limit=20, seed=42):
    """Drug list per case after notebook 02's random limit. Returns case ids and names, one row each.

    Notebook 02 draws twice from one seeded generator: first on the cleaned names, then
    on the standardized names. Both draws are repeated here, in the same case order, so
    the second one keeps the same drugs.
    """
    rng = random.Random(seed)

    def long_lists(names):
        rows = pd.DataFrame({"CASE": np.asarray(case_ids), "DRUG": np.asarray(names)}).drop_duplicates()
        size = rows.groupby("CASE")["DRUG"].transform("size")
        return rows[size <= limit], rows[size > limit].sort_values(["CASE", "DRUG"]).groupby("CASE")["DRUG"]

    for _, names in long_lists(cleaned_names)[1]:
        rng.sample(names.tolist(), limit)
    short, long = long_lists(standard_names)
    kept = [(case, name) for case, names in long for name in rng.sample(names.tolist(), limit)]
    kept = pd.concat([short, pd.DataFrame(kept, columns=["CASE", "DRUG"])])
    return kept["CASE"].to_numpy(), kept["DRUG"].to_numpy()


def case_drug_matrix(case_ids, drug_case_ids, drug_names):
    """Sparse 0/1 table: one row per case, one column per drug. Returns (matrix, drug names)."""
    position = pd.Index(case_ids).get_indexer(drug_case_ids)
    keep = position >= 0
    codes, names = pd.factorize(np.asarray(drug_names, dtype=object)[keep], sort=True)
    x = sparse.csr_matrix((np.ones(keep.sum(), dtype=np.int32), (position[keep], codes)),
                          shape=(len(case_ids), len(names)))
    x.data[:] = 1  # a drug listed twice in one case counts once
    return x, np.asarray(names)


def pair_counts(x, y, min_cases=1):
    """Cases and serious cases for every pair of columns that share at least min_cases rows."""
    total = sparse.triu(x.T @ x, k=1).tocoo()
    keep = total.data >= min_cases
    i, j, n = total.row[keep], total.col[keep], total.data[keep]
    xs = x[np.asarray(y) == 1]
    serious = sparse.triu(xs.T @ xs, k=1).tocsr()
    a = np.asarray(serious[i, j]).ravel() if len(i) else np.array([], dtype=int)
    return pd.DataFrame({"I": i, "J": j, "N_BOTH": n, "A_BOTH": a})


# ---------------------------------------------------------------------------
# FDA label text
# ---------------------------------------------------------------------------
SALTS = ["HYDROCHLORIDE", "SODIUM", "PHOSPHATE", "SULFATE", "POTASSIUM", "BESYLATE",
         "MALEATE", "FUMARATE", "MESYLATE", "ACETATE", "DISODIUM", "CALCIUM", "OXIDE", "CITRATE"]
_SALT_RE = re.compile(r"\s+(" + "|".join(SALTS) + r")\s*$")
_BIOSIMILAR_RE = re.compile(r"^(\S*(?:MAB|CEPT|STIM|ALFA|BETA|INSULIN \S+))-[A-Z]{4}$")

# Label words that are also substance names but rarely mean a co-administered drug.
NOT_DRUGS_IN_TEXT = {"WATER", "OXYGEN", "NITROGEN", "AIR", "GLUCOSE", "UREA", "CREATININE", "ALBUMIN",
                     "ALBUMIN HUMAN", "HUMAN", "POTASSIUM", "SODIUM", "CALCIUM", "CHLORIDE", "PROTEIN",
                     "CHOLESTEROL", "LACTOSE", "SUCROSE", "THROMBIN", "PLASMA", "FOOD"}

_NEGATED = re.compile(
    r"\b(no|not|without|neither)\b[^.;]{0,60}\b(clinically (significant|relevant|meaningful|important)|"
    r"significant(ly)?|dos(e|age) adjustment|interaction)|"
    r"\b(did|does|do) not\b[^.;]{0,40}\b(affect|alter|change|influence|interact|increase|decrease|inhibit|induce)|"
    r"\bhad no\b[^.;]{0,40}\beffect", re.I)


def base_name(name):
    """Upper-case name without trailing salts or a biosimilar suffix."""
    name = re.sub(r"\s+", " ", str(name).upper().strip())
    previous = None
    while previous != name:
        previous = name
        name = _SALT_RE.sub("", name).strip()
    match = _BIOSIMILAR_RE.match(name)
    return match.group(1) if match else name


def split_components(name):
    """Names of the ingredients in a combination product written with / or \\."""
    return [base_name(p) for p in re.split(r"[/\\]", str(name)) if len(p.strip()) > 2]


def drugs_in_text(text, vocabulary, longest=4):
    """Names from vocabulary that the text mentions, as {name: True if every mention is negated}.

    Longer names win, so "INSULIN GLARGINE" is not also counted as "INSULIN".
    """
    found = {}
    protected = re.sub(r"\b(e\.g|i\.e|vs|approx|Fig|No)\.", lambda m: m.group(0)[:-1], text)
    for sentence in re.split(r"(?<=[.;!?])\s+(?=[A-Z0-9\[(])", protected):
        negated = bool(_NEGATED.search(sentence))
        words = re.findall(r"[A-Z0-9][A-Z0-9'-]*", sentence.upper())
        i = 0
        while i < len(words):
            step = 1
            for size in range(min(longest, len(words) - i), 0, -1):
                name = " ".join(words[i:i + size])
                if name in vocabulary and name not in NOT_DRUGS_IN_TEXT:
                    found[name] = found.get(name, True) and negated
                    step = size
                    break
            i += step
    return found


def wilson_ci(k, n):
    """Wilson 95% interval for a proportion, as in notebook 08."""
    if n == 0:
        return (np.nan, np.nan)
    z = norm.ppf(0.975)
    p = k / n
    centre = (p + z**2 / (2 * n)) / (1 + z**2 / n)
    margin = z * np.sqrt((p * (1 - p) + z**2 / (4 * n)) / n) / (1 + z**2 / n)
    return centre - margin, centre + margin


def reference_metrics(in_reference, signal, ror, score_columns):
    """Notebook 08's validation metrics for any reference set, plus an AUC per score."""
    from sklearn.metrics import roc_auc_score
    ref = np.asarray(in_reference, dtype=bool)
    pos = np.asarray(signal, dtype=bool)
    neg = np.asarray(ror) < 1.0
    tp, fp = (pos & ref).sum(), (pos & ~ref).sum()
    fn, tn = (neg & ref).sum(), (neg & ~ref).sum()
    rows = []
    for label, k, n in [("Sensitivity (all reference pairs)", tp, ref.sum()),
                        ("Sensitivity (definite calls only)", tp, tp + fn),
                        ("Specificity", tn, tn + fp),
                        ("PPV", tp, tp + fp), ("NPV", tn, tn + fn)]:
        lower, upper = wilson_ci(k, n)
        rows.append({"Metric": label, "Numerator": k, "Denominator": n,
                     "Estimate": k / n if n else np.nan, "CI_Lower": lower, "CI_Upper": upper})
    for name, score in score_columns.items():
        score = np.asarray(score, dtype=float)
        ok = np.isfinite(score)
        value = roc_auc_score(ref[ok], score[ok]) if len(np.unique(ref[ok])) == 2 else np.nan
        rows.append({"Metric": f"AUC ({name})", "Numerator": ref[ok].sum(), "Denominator": ok.sum(),
                     "Estimate": value, "CI_Lower": np.nan, "CI_Upper": np.nan})
    return pd.DataFrame(rows)
