"""Shared functions for notebooks 16 (interaction), 17 (PRR and IC) and 18 (FDA labels)."""
import ast
import json
import re

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import chi2 as chi2_dist
from scipy.stats import norm

Z = 1.96  # same multiplier as notebook 03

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

    expected = n * total_serious / total_cases
    ic, ic_lower = information_component(ic_a, expected)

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


def information_component(observed, expected):
    """IC and its lower 95% limit, with the usual shrinkage of 0.5 (Noren et al. 2013)."""
    ic = np.log2((observed + 0.5) / (expected + 0.5))
    return ic, ic - 3.3 * (observed + 0.5) ** -0.5 - 2.0 * (observed + 0.5) ** -1.5


def shares_ingredient(a, b):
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
        & ~np.array([shares_ingredient(a, b) for a, b in names], dtype=bool)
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


def adjusted_effects(x, y, strata, design, i, j, interaction=True):
    """Adjusted odds ratio for many drug pairs, one full logistic model per pair.

    i, j = column numbers of the two drugs. strata = stratum number of every case.
    design = one row of covariate dummies per stratum, without the intercept.
    interaction=True: the A:B term of  serious ~ A + B + A:B + covariates.
    interaction=False: having both drugs against all other cases, plus covariates.

    Each model is fitted to grouped counts, which gives the same estimates as fitting case
    by case. Newton steps run on all partners of one drug together. Pairs with an empty cell
    or without convergence are returned as missing.
    """
    i, j = np.asarray(i), np.asarray(j)
    n_strata, x = len(design), x.tocsr()
    codes = sparse.csr_matrix((np.ones(len(y), dtype=np.int32), (np.arange(len(y)), strata * 2 + np.asarray(y))),
                              shape=(len(y), 2 * n_strata))
    by_drug = (x.T @ codes).tocsr()
    everyone = np.asarray(codes.sum(axis=0)).ravel()
    covariates = np.hstack([np.ones((n_strata, 1)), design])
    q = covariates.shape[1]
    products = (covariates[:, :, None] * covariates[:, None, :]).reshape(n_strata, q * q)
    # One row per group (both, A only, B only, neither), one column per drug term.
    groups = np.array([[1, 1, 1], [1, 0, 0], [0, 1, 0], [0, 0, 0]] if interaction else [[1], [0]], dtype=float)
    t = groups.shape[1]
    estimate, se = np.full(len(i), np.nan), np.full(len(i), np.nan)
    columns = x.tocsc()

    order = np.argsort(i, kind="stable")
    for block in np.split(order, np.flatnonzero(np.diff(i[order])) + 1):
        a = i[block[0]]
        rows = columns.indices[columns.indptr[a]:columns.indptr[a + 1]]
        both = (x[rows].T @ codes[rows]).tocsr()[j[block]].toarray()
        if interaction:
            cells = np.stack([both, by_drug[a].toarray() - both, by_drug[j[block]].toarray() - both], axis=1)
        else:
            cells = both[:, None, :]
        cells = np.concatenate([cells, everyone - cells.sum(axis=1, keepdims=True)], axis=1).astype(float)
        cells = cells.reshape(len(block), len(groups), n_strata, 2)
        usable = (cells.sum(axis=2) > 0).all(axis=(1, 2))
        block, cells = block[usable], cells[usable]
        if len(block) == 0:
            continue
        serious, n = cells[..., 1], cells.sum(axis=3)
        beta = np.zeros((len(block), t + q))
        done = np.zeros(len(block), dtype=bool)
        for _ in range(60):
            eta = (beta[:, :t] @ groups.T)[:, :, None] + (beta[:, t:] @ covariates.T)[:, None, :]
            p = 1 / (1 + np.exp(-eta))
            w, r = n * p * (1 - p), serious - n * p
            gradient = np.hstack([r.sum(axis=2) @ groups, r.sum(axis=1) @ covariates])
            info = np.empty((len(block), t + q, t + q))
            info[:, :t, :t] = np.einsum("kg,ga,gb->kab", w.sum(axis=2), groups, groups)
            info[:, t:, t:] = (w.sum(axis=1) @ products).reshape(-1, q, q)
            info[:, :t, t:] = np.einsum("ga,kgc->kac", groups, w @ covariates)
            info[:, t:, :t] = info[:, :t, t:].transpose(0, 2, 1)
            step = np.linalg.solve(info, gradient[:, :, None])[:, :, 0]
            done = np.abs(step).max(axis=1) < 1e-8
            if done.all():
                break
            beta += np.clip(step, -2, 2)
        variance = np.linalg.inv(info)[:, t - 1, t - 1]
        good = done & (variance > 0) & (variance < 25)
        estimate[block[good]], se[block[good]] = beta[good, t - 1], np.sqrt(variance[good])

    return pd.DataFrame({"OR": np.exp(estimate), "LOWER": np.exp(estimate - Z * se),
                         "UPPER": np.exp(estimate + Z * se), "P": 2 * norm.sf(np.abs(estimate / se))})


def full_interaction_model(x, y, features, i, j):
    """Interaction OR, lower and upper limit for one pair with every covariate in the model.

    Slow; used to check adjusted_effects. features = one categorical column per covariate.
    """
    columns = [sparse.csr_matrix(pd.get_dummies(features[c].astype(str), drop_first=True).to_numpy(float)) for c in features]
    a, b = [np.asarray(x[:, k].todense()).ravel().astype(float) for k in (i, j)]
    design = sparse.hstack([sparse.csr_matrix(np.column_stack([a * b, a, b, np.ones(len(y))])), *columns]).tocsr()
    beta = np.zeros(design.shape[1])
    small = 1e-6 * np.eye(design.shape[1])  # settles levels that repeat another level
    for _ in range(60):
        p = 1 / (1 + np.exp(-(design @ beta)))
        info = (design.T @ design.multiply((p * (1 - p))[:, None]).tocsr()).toarray() + small
        step = np.linalg.solve(info, design.T @ (y - p))
        beta += np.clip(step, -2, 2)
        if abs(step[0]) < 1e-7:
            break
    se = np.sqrt(np.linalg.inv(info)[0, 0])
    return np.exp(beta[0]), np.exp(beta[0] - Z * se), np.exp(beta[0] + Z * se)


# ---------------------------------------------------------------------------
# Case-by-drug table
# ---------------------------------------------------------------------------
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


def pair_rows(x, i, j):
    """Every (pair, case) match for the pairs of columns i, j. Returns (pair numbers, case numbers)."""
    x = x.tocsr().sorted_indices()
    width = x.shape[1]
    i, j = np.asarray(i, dtype=np.int64), np.asarray(j, dtype=np.int64)
    keys = np.minimum(i, j) * width + np.maximum(i, j)
    order = np.argsort(keys)
    size = np.diff(x.indptr)
    pair, case = [], []
    for s in range(2, size.max() + 1):
        rows = np.flatnonzero(size == s)
        if len(rows) == 0:
            continue
        drugs = x.indices[x.indptr[rows][:, None] + np.arange(s)].astype(np.int64)
        first, second = np.triu_indices(s, 1)
        found = (drugs[:, first] * width + drugs[:, second]).ravel()
        at = np.minimum(np.searchsorted(keys, found, sorter=order), len(keys) - 1)
        match = keys[order[at]] == found
        pair.append(order[at[match]])
        case.append(np.repeat(rows, len(first))[match])
    return np.concatenate(pair), np.concatenate(case)


def single_effect_risk(x, y, risk, min_cases=100, penalty=1.0):
    """Predicted chance of the outcome when every drug has its own effect and no pair has an extra one.

    Logistic model with the case model's predicted log odds and one term per drug that has
    min_cases or more cases. The small ridge penalty keeps rare drugs from getting extreme effects.
    """
    common = np.asarray(x.sum(axis=0)).ravel() >= min_cases
    design = sparse.hstack([np.ones((len(y), 1)), np.asarray(risk)[:, None], x[:, common].astype(float)]).tocsr()
    ridge = np.r_[0, 0, np.full(common.sum(), penalty)]
    beta = np.zeros(design.shape[1])
    beta[1] = 1
    for _ in range(50):
        p = 1 / (1 + np.exp(-(design @ beta)))
        info = (design.T @ sparse.diags(p * (1 - p)) @ design).toarray() + np.diag(ridge)
        step = np.linalg.solve(info, design.T @ (y - p) - ridge * beta)
        beta += np.clip(step, -2, 2)
        if np.abs(step).max() < 1e-6:
            return 1 / (1 + np.exp(-(design @ beta)))
    raise RuntimeError("The single-effect model did not converge")


# ---------------------------------------------------------------------------
# FDA label text
# ---------------------------------------------------------------------------
# Label words that are also substance names but rarely mean a co-administered drug.
NOT_DRUGS_IN_TEXT = {"WATER", "OXYGEN", "NITROGEN", "AIR", "GLUCOSE", "UREA", "CREATININE", "ALBUMIN",
                     "ALBUMIN HUMAN", "HUMAN", "POTASSIUM", "SODIUM", "CALCIUM", "CHLORIDE", "PROTEIN",
                     "CHOLESTEROL", "LACTOSE", "SUCROSE", "THROMBIN", "PLASMA", "FOOD",
                     "INSULIN"}  # labels mean any insulin, so it is matched as a class

# After a drug name, these words turn it into the name of a class ("norepinephrine reuptake inhibitors").
CLASS_WORDS = {"REUPTAKE", "ANTAGONIST", "ANTAGONISTS", "AGONIST", "AGONISTS", "RECEPTOR", "RECEPTORS",
               "SECRETAGOGUE", "SECRETAGOGUES"}

_NEGATED = re.compile(
    r"\b(no|not|without|neither)\b[^.;]{0,60}\b(clinically (significant|relevant|meaningful|important)|"
    r"significant(ly)?|dos(e|age) adjustment|interaction)|"
    r"\b(did|does|do) not\b[^.;]{0,40}\b(affect|alter|change|influence|interact|increase|decrease|inhibit|induce)|"
    r"\bhad no\b[^.;]{0,40}\beffect|\bno (\w+ )?(effect|influence) on\b|"
    r"\bemergency treatment of opioid overdose\b", re.I)


def ingredient_rules(notebook_02_path):
    """Load notebook 02's rules for naming active ingredients, so they exist in one place.

    Returns active_moiety (one ingredient: drops salts and biosimilar suffixes) and SYNONYMS.
    """
    wanted = {"SALT_WORDS", "KEEP", "SYNONYMS", "active_moiety"}
    found = []
    with open(notebook_02_path, encoding="utf-8") as f:
        cells = json.load(f)["cells"]
    for cell in cells:
        source = "".join(cell["source"])
        if cell["cell_type"] == "code" and "def active_moiety" in source:
            for node in ast.parse(source).body:
                name = getattr(node, "name", None) or getattr(getattr(node, "targets", [None])[0], "id", None)
                if name in wanted:
                    found.append(node)
    scope = {"re": re}
    exec(compile(ast.Module(body=found, type_ignores=[]), str(notebook_02_path), "exec"), scope)
    if not wanted <= scope.keys():
        raise ValueError("Ingredient naming rules not found in notebook 02")
    return scope["active_moiety"], scope["SYNONYMS"]


def sentences(text):
    """(sentence, True if it only denies an interaction) for each sentence of a label section."""
    protected = re.sub(r"\b(e\.g|i\.e|vs|approx|Fig|No)\.", lambda m: m.group(0)[:-1], text)
    parts = re.split(r"(?<=[.;!?])\s+(?=[A-Z0-9\[(])", protected)
    return [(part, bool(_NEGATED.search(part))) for part in parts]


def drugs_in_text(text, vocabulary, longest=4):
    """Names from vocabulary that the text mentions, as {name: True if every mention is negated}.

    Longer names win, so "INSULIN GLARGINE" is not also counted as "INSULIN".
    """
    found = {}
    for sentence, negated in sentences(text):
        words = re.findall(r"[A-Z0-9][A-Z0-9'-]*", sentence.upper())
        i = 0
        while i < len(words):
            step = 1
            for size in range(min(longest, len(words) - i), 0, -1):
                name = " ".join(words[i:i + size])
                if name in vocabulary and name not in NOT_DRUGS_IN_TEXT:
                    step = size
                    if i + size < len(words) and words[i + size] in CLASS_WORDS:
                        break
                    found[name] = found.get(name, True) and negated
                    break
            i += step
    return found


# Drug classes that labels name instead of single drugs: pattern in the label text, and words
# that identify the class in openFDA's own class fields.
CLASS_PHRASES = [
    (r"\banticoagulants?\b", ["VITAMIN K ANTAGONIST", "FACTOR XA INHIBITOR", "THROMBIN INHIBITOR", "HEPARIN", "ANTI-COAGULANT"]),
    (r"\b(antiplatelets?|platelet (aggregation )?inhibitors?)\b", ["PLATELET AGGREGATION INHIBITOR", "P2Y12"]),
    (r"\b(NSAIDs?|non-?steroidal anti-?inflammator(y|ies))\b", ["NONSTEROIDAL ANTI-INFLAMMATORY DRUG"]),
    (r"\b(SSRIs?|selective serotonin reuptake inhibitors?)\b", ["SEROTONIN REUPTAKE INHIBITOR"]),
    (r"\b(SNRIs?|serotonin (and|-) ?norepinephrine reuptake inhibitors?)\b", ["SEROTONIN AND NOREPINEPHRINE REUPTAKE INHIBITOR"]),
    (r"\b(MAOIs?|monoamine oxidase inhibitors?)\b", ["MONOAMINE OXIDASE INHIBITOR"]),
    (r"\b(TCAs|tricyclic antidepressants?)\b", ["TRICYCLIC ANTIDEPRESSANT"]),
    (r"\b(opioids?|narcotic analgesics?)\b", ["OPIOID AGONIST"]),
    (r"\bbenzodiazepines?\b", ["BENZODIAZEPINE"]),
    (r"\bbarbiturates?\b", ["BARBITURATE"]),
    (r"\b(gluco)?corticosteroids?\b", ["CORTICOSTEROID"]),
    (r"\b(ACE|angiotensin.converting enzyme) inhibitors?\b", ["ANGIOTENSIN CONVERTING ENZYME INHIBITOR"]),
    (r"\b(ARBs|angiotensin (II|2) (receptor )?(blockers?|antagonists?))\b", ["ANGIOTENSIN 2 RECEPTOR BLOCKER"]),
    (r"\b(beta|\u03b2)[- ](adrenergic )?block(ers?|ing agents?)\b", ["BETA-ADRENERGIC BLOCKER"]),
    (r"\bcalcium channel blockers?\b", ["CALCIUM CHANNEL BLOCKER"]),
    (r"\b(statins?|HMG-CoA reductase inhibitors?)\b", ["HMG-COA REDUCTASE INHIBITOR"]),
    (r"\bloop diuretics?\b", ["LOOP DIURETIC"]),
    (r"\bthiazides?\b", ["THIAZIDE"]),
    (r"\bdiuretics?\b", ["LOOP DIURETIC", "THIAZIDE", "POTASSIUM-SPARING DIURETIC", "ALDOSTERONE ANTAGONIST"]),
    (r"\b(PPIs?|proton pump inhibitors?)\b", ["PROTON PUMP INHIBITOR"]),
    (r"\bH ?2[- ](receptor )?(blockers?|antagonists?)\b", ["HISTAMINE-2 RECEPTOR ANTAGONIST"]),
    (r"\bsulfonylureas?\b", ["SULFONYLUREA"]),
    (r"\binsulins?\b(?! secretagogue)", ["INSULIN ANALOG", "INSULIN [EPC]"]),
    (r"\bmacrolides?\b", ["MACROLIDE ANTIMICROBIAL"]),
    (r"\b(fluoro)?quinolones?\b", ["QUINOLONE ANTIMICROBIAL"]),
    (r"\bazole antifungals?\b", ["AZOLE ANTIFUNGAL"]),
    (r"\btriptans?\b", ["SEROTONIN-1B AND SEROTONIN-1D RECEPTOR AGONIST"]),
    (r"\b(P-?gp|P-glycoprotein)[^.;]{0,30}\binhibitors?\b", ["P-GLYCOPROTEIN INHIBITORS"]),
    (r"\b(P-?gp|P-glycoprotein)[^.;]{0,30}\binducers?\b", ["P-GLYCOPROTEIN INDUCERS"]),
]
for _enzyme, _pattern in [("3A4", "3A4?"), ("2D6", "2D6"), ("2C9", "2C9"), ("2C19", "2C19"), ("2C8", "2C8"),
                          ("1A2", "1A2"), ("2B6", "2B6")]:
    for _word, _class in [("inhibitors?", "INHIBITORS"), ("inducers?", "INDUCERS")]:
        _names = [f"CYTOCHROME P450 {_enzyme} {_class}"] + ([f"CYTOCHROME P450 3A {_class}"] if _enzyme == "3A4" else [])
        CLASS_PHRASES.append((rf"\bCYP ?(450 ?)?{_pattern}\b[^.;]{{0,30}}\b{_word}", _names))
CLASS_PHRASES = [(re.compile(p, re.I), names) for p, names in CLASS_PHRASES]


def classes_in_text(text):
    """Positions in CLASS_PHRASES of the drug classes named in at least one sentence that is not a denial."""
    found = set()
    for sentence, negated in sentences(text):
        if not negated:
            found.update(k for k, (pattern, _) in enumerate(CLASS_PHRASES) if pattern.search(sentence))
    return found


def class_members(ingredient_classes):
    """Ingredients that belong to each entry of CLASS_PHRASES, from openFDA class names."""
    return [{i for i, classes in ingredient_classes.items() if any(n in c for n in names for c in classes)}
            for _, names in CLASS_PHRASES]


def wilson_ci(k, n):
    """Wilson 95% interval for a proportion, as in notebook 08."""
    if n == 0:
        return (np.nan, np.nan)
    z = norm.ppf(0.975)
    p = k / n
    centre = (p + z**2 / (2 * n)) / (1 + z**2 / n)
    margin = z * np.sqrt((p * (1 - p) + z**2 / (4 * n)) / n) / (1 + z**2 / n)
    return centre - margin, centre + margin


def odds_ratio_at_equal_count(flagged, labeled, n, drug_a, drug_b, draws=1000, seed=42):
    """Odds of being flagged, labeled against unlabeled pairs, within ten bands of case count.

    Mantel-Haenszel odds ratio with a 95% interval from resampling drugs. Pairs that share a
    drug are not independent, so an interval that treats pairs as separate would be too narrow.
    Returns (odds ratio, lower, upper).
    """
    flagged, labeled = np.asarray(flagged, dtype=bool), np.asarray(labeled, dtype=bool)
    band = pd.qcut(n, 10, labels=False, duplicates="drop")
    band = np.asarray(band)
    codes, names = pd.factorize(np.r_[np.asarray(drug_a, dtype=object), np.asarray(drug_b, dtype=object)])
    a, b = codes[:len(band)], codes[len(band):]
    kind = band * 4 + flagged * 2 + labeled

    def pooled(weight):
        cell = np.bincount(kind, weights=weight, minlength=4 * (band.max() + 1)).reshape(-1, 4)
        total = np.maximum(cell.sum(axis=1), 1e-9)
        return (cell[:, 3] * cell[:, 0] / total).sum() / (cell[:, 2] * cell[:, 1] / total).sum()

    rng = np.random.default_rng(seed)
    estimates = []
    for _ in range(draws):
        times = np.bincount(rng.integers(0, len(names), len(names)), minlength=len(names)).astype(float)
        estimates.append(pooled(times[a] * times[b]))
    return pooled(np.ones(len(band))), *np.nanpercentile(estimates, [2.5, 97.5])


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
