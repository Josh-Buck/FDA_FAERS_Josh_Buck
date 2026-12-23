# Data sources and how to rebuild the results

This file lists where the data came from, what must be kept, and how to rebuild every result.

## 1. Raw data sources

| Source | Where | Re-obtainable? | Action |
|---|---|---|---|
| FAERS Q1-Q4 2025 ASCII | Kept locally, in the folder set by `FAERS_RAW_DIR`. Q1, Q3 and Q4 downloaded 3 February 2026; Q2 by October 2025 | Yes, public FDA portal | Keep the 4 quarterly zips, in case FDA revises a quarter |
| DrugBank full database XML | Kept locally | Only with a license | Do not commit or redistribute. The file header reads version 5.1, exported 4 January 2026 |

FDA FAERS portal: https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html

### FAERS 2024, the separate test year

Downloaded from the portal above on 23 December 2026, for notebook 23 only. 2024 is never mixed into the 2025 results.

| Quarter | File | Bytes | Last changed by FDA | SHA-256 (start) |
|---|---|---|---|---|
| Q1 2024 | https://fis.fda.gov/content/Exports/faers_ascii_2024q1.zip | 67,446,377 | 23 Apr 2024 | 12a086c473666c2c |
| Q2 2024 | https://fis.fda.gov/content/Exports/faers_ascii_2024q2.zip | 67,008,112 | 30 Jul 2024 | 5d4d58828916a382 |
| Q3 2024 | https://fis.fda.gov/content/Exports/faers_ascii_2024q3.zip | 66,785,004 | 30 Oct 2024 | c13ce123e26e12d1 |
| Q4 2024 | https://fis.fda.gov/content/Exports/faers_ascii_2024q4.zip | 68,830,688 | 28 Jan 2025 | 3866a1ccc5b08fcb |

## 2. What must not change

- **`random.seed(42)`** in notebook 02 fixes the random draw of 20 drugs for cases that list more. Do not change it.
- **RxNorm cache** `data/cache/rxnorm_mapping_cache.json` (64,552 saved answers) and **ATC cache** `data/cache/atc_mapping_cache.json`. The online services change over time, so a new lookup could give other names or classes. Do not delete these files. Without them, the drug names and every number after them may shift slightly.
- **FDA label files** for notebook 18 are downloaded from openFDA, which updates them every week. A later run can give slightly different label results.

## 3. Environment

- `requirements.txt` lists the packages with the versions of the last clean test, on Python 3.13.
- Notebooks 04 and 14 were run with Python 3.9 and older package versions, on the computer that holds the DrugBank file.
- **Clean test, 23 December 2026:** the project was downloaded again and rebuilt from the raw FDA files with these packages, following section 4 except notebooks 04 and 14. All counts, signals and odds ratios of the main results matched the saved files, with tiny rounding differences. The only other changes come from ties. Drugs with equal counts can swap places in hub lists, and two checks in notebook 22 can leave out a different manufacturer or patient profile when two are equally common. No check result changed.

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

## 7. What is in this repository and what is not

**Included:** the saved lookups in `data/cache/`, the signal files, all result tables, figures and network files, and the small intermediate files. The tag `v1-original-outputs` marks an early version.

**Not included:**
- FAERS raw files. Download them from the FDA portal (section 1).
- Large case-level files, listed in `.gitignore`. Notebook 02 rebuilds them, and notebook 21 rebuilds the list of repeated patients.
- The DrugBank XML file, the reference table made from it, and `data/validated/`, which shows which pairs DrugBank lists. DrugBank is licensed and may not be redistributed.
