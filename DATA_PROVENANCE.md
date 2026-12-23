# Data Provenance and Regeneration Plan

Purpose: ensure the analysis can be regenerated on request (for example, if a reviewer asks us to
reproduce results months or a year from now). This documents what to preserve, what can be
re-obtained, and how to rebuild the pipeline end to end.

## 1. Raw data sources

| Source | Where | Re-obtainable? | Action |
|---|---|---|---|
| FAERS Q1-Q4 2025 ASCII | Kept locally, in the folder set by `FAERS_RAW_DIR`. Q1, Q3 and Q4 downloaded 3 February 2026; Q2 by October 2025 | Yes, public FDA portal | Archive the 4 quarterly zips anyway, in case the FDA revises a quarter |
| DrugBank full database XML | Kept locally | Only with a license | Keep your licensed copy; do NOT commit or redistribute. The file header reads version 5.1, exported 4 January 2026 |

FDA FAERS portal: https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html

### FAERS 2024, the separate test year

Downloaded from the portal above on 23 December 2026, for notebook 23 only. 2024 is never mixed into the 2025 results.

| Quarter | File | Bytes | Last changed by FDA | SHA-256 (start) |
|---|---|---|---|---|
| Q1 2024 | https://fis.fda.gov/content/Exports/faers_ascii_2024q1.zip | 67,446,377 | 23 Apr 2024 | 12a086c473666c2c |
| Q2 2024 | https://fis.fda.gov/content/Exports/faers_ascii_2024q2.zip | 67,008,112 | 30 Jul 2024 | 5d4d58828916a382 |
| Q3 2024 | https://fis.fda.gov/content/Exports/faers_ascii_2024q3.zip | 66,785,004 | 30 Oct 2024 | c13ce123e26e12d1 |
| Q4 2024 | https://fis.fda.gov/content/Exports/faers_ascii_2024q4.zip | 68,830,688 | 28 Jan 2025 | 3866a1ccc5b08fcb |

## 2. Reproducibility anchors (CRITICAL: not identically re-obtainable, must preserve)

- **`random.seed(42)`** in notebook 02 makes the 20-drug down-sampling and pair extraction deterministic. Do not change it.
- **RxNorm cache** `data/cache/rxnorm_mapping_cache.json` (64,552 cached API results). The RxNav API evolves over time, so a fresh run a year from now could return different mappings. This cache freezes the exact mappings used. PRESERVE IT. Same for the **ATC cache** `data/cache/atc_mapping_cache.json`.
- If the caches are lost, the drug-name standardization (and therefore pair counts and every downstream number) may shift slightly.

## 3. Environment

- Python 3.9.6; pandas 2.3.3, numpy 2.0.2, scikit-learn 1.6.1, scipy 1.13.1, statsmodels, networkx, matplotlib, seaborn.
- A frozen lock file `requirements-lock.txt` (158 packages, generated 2026-06-04) is committed to the repo so the exact versions are recoverable.

## 4. Pipeline order to regenerate

Only notebook 02 needs the raw FAERS files, including FDA's deleted-case lists.

1. 02, 03, 03b, 05, 06, 07, 08, 09, 10, 11, 13 (adjusted signals, the main version).
2. 06 to 11 and 13 again with `SIGNAL_VERSION=unadjusted`.
3. 04, and 14 for both versions (need the licensed DrugBank reference).
4. 21, 16, 17, 18, 19, 22. Notebook 16 reads the list of repeated patients from 21; 18 and 22 read the output of 16.
5. 02 with `FAERS_YEAR=2024`, then 23 (the 2024 test).
6. 20, which makes the comparison tables from all of the above.

## 5. Verification numbers (corrected run, December 2026)

If a regeneration matches these, it reproduced correctly:
- 1,617,444 reports -> 1,469,305 latest reports per case -> 1,465,808 after removing cases deleted by FDA
- 820,383 cases with an outcome code -> 778,260 after removing repeated reports -> 746,134 after removing copies of one patient reported by several companies
- 106,970 pairs tested
- Adjusted: 2,676 signals, 968 high-confidence
- Unadjusted: 23,875 signals, 4,239 high-confidence
- Above the product of the single-drug effects: 237 of the 968, of which 100 are robust
- 2024 test: 641,743 cases; 44 of 98 robust pairs above the product again

## 6. Earlier version

The results before the December 2026 corrections (226,153 pairs, 52,203 signals, 5,433 high-confidence) are kept on the branch `pre-rerun-2026-12-23`. `results/FAERS_BEFORE_AND_AFTER.csv` compares the two.

## 7. Backup status and checklist

**Already backed up on GitHub (tracked in git, pushed to the remote):**
- `data/cache/` (RxNorm + ATC caches) - the irreplaceable reproducibility anchor; both files are tracked
- `data/signals/`, `results/`, `figures/`, `network/`
- small intermediates: `FAERS_OUTCOME_FLAGS.csv`, `rxnorm_drug_mapping.csv`, `FAERS_INGREDIENT_MAPPING.csv`, `atc_class_summary.csv`
- notebooks, README, `DATA_PROVENANCE.md`, `requirements-lock.txt`
- the `v1-original-outputs` git tag is a pre-reorganization snapshot

**Local-only, must be copied off-machine manually (external drive + cloud):**
- [ ] FAERS Q1-Q4 2025 raw zips (also re-downloadable from the FDA portal)
- [ ] DrugBank full database XML (licensed; keep private, do not commit)
- [ ] Large intermediates (listed in `.gitignore`): regenerable from the raw files and caches with notebook 02 and, for the list of repeated patients, notebook 21
- [ ] `data/validated/` (pair-level DrugBank results from notebook 04): keep private, do not commit
