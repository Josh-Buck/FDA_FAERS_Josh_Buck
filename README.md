# FAERS Drug-Drug Interaction Signal Detection

This project looks for pairs of drugs that are reported together with more severe outcomes than expected, using all four quarters of the FDA Adverse Event Reporting System (FAERS) for 2025. It computes an odds ratio for each pair, tests whether the results repeat within the year, compares them with DrugBank, and describes the network of signals.

This repository covers the thesis analysis. Notebook 01 is a separate course project on Q2 2025 and is not part of it.

**Corrected in December 2026.** Repeated and deleted reports are now removed, drugs are named by active ingredient, and the main results are adjusted for the kind of report each pair appears on. [FAERS_BEFORE_AND_AFTER.csv](results/FAERS_BEFORE_AND_AFTER.csv) lists every main number before and after.

## Two versions of the results

| | Adjusted (main) | Unadjusted (comparison) |
|---|---|---|
| Question | Is the outcome worse than expected for reports like these? | Is the outcome worse than in all other reports? |
| Takes into account | Number of drugs, country, age, sex, quarter | Nothing else |
| Made in | Notebook 03b | Notebook 03 |
| Saved in | `adjusted/` folders | `unadjusted/` folders |
| Signals | 3,084 | 24,114 |
| High-confidence signals | 1,066 | 4,430 |
| Signals when no drug has any effect | 0 | about 8,100 |

Reports that list more drugs also have more severe outcomes (47.0% with one drug, 68.9% with more than 20). Without adjustment, a pair often found on long lists looks like a signal even if neither drug matters. The last row shows this: outcomes were redrawn from the case features alone, so every signal found there is false.

## How the notebooks connect

Each arrow points to a notebook that uses the results of the one above it. Some direct links to earlier notebooks are left out to keep the diagram readable.

```mermaid
flowchart TD
    FAERS[("FDA FAERS<br/>2025 reports")] --> N02["<b>02</b> Cases and drug pairs"]
    N02 --> N03["<b>03</b> Unadjusted signals"]
    N02 --> N03b["<b>03b</b> Adjusted signals (main)"]
    N03 --> N03b
    N03b --> N05["<b>05</b> Drug classes"]
    ATC[("ATC<br/>drug classes")] --> N05
    N02 --> N06["<b>06</b> First half against second half"]
    N06 --> N07["<b>07, 09</b> What repeats, and agreement"]
    N06 --> N08["<b>08</b> Same class or different class"]
    N06 --> N10["<b>10</b> Figures 1 to 3"]
    N05 --> N07
    N05 --> N08
    N05 --> N10
    N05 --> N11["<b>11</b> Networks"] --> N13["<b>13</b> Hubs"]
    DB[("DrugBank<br/>licensed")] --> N14["<b>04, 14</b> Priority list, DrugBank comparison"]
    N06 --> N14
    N07 --> N20["<b>20</b> Both versions side by side"]
    N08 --> N20
    N13 --> N20
    N03b --> N19["<b>19</b> Do the choices matter?"]
    N03b --> N21["<b>21</b> Single drugs or repeated patients?"]
    N03b --> N16["<b>16</b> Pair against single drugs"]
    N21 --> N16
    N03b --> N17["<b>17</b> Other signal measures"]
    LAB[("FDA<br/>drug labels")] --> N18["<b>18</b> FDA label comparison"]
    N16 --> N18

    classDef source fill:#e3ecf0,stroke:#2e6f8e,color:#121212
    classDef core fill:#2e6f8e,stroke:#1d4a60,color:#ffffff
    class FAERS,DB,ATC,LAB source
    class N02,N03,N03b core
```

| Notebook | Question it answers |
|---|---|
| [02](notebooks/02_ddi_data_preparation.ipynb) | Which reports and drug pairs are analyzed? |
| [03](notebooks/03_ror_signal_detection.ipynb) | Which pairs are signals without adjustment? |
| [03b](notebooks/03b_adjusted_signals.ipynb) | Which pairs are signals after adjustment, and what does each rule find when nothing is there? |
| [04](notebooks/04_signal_prioritization_validation.ipynb) | Which signals should be reviewed first? |
| [05](notebooks/05_atc_classification.ipynb) | Which class does each drug belong to? |
| [06](notebooks/06_final_analysis.ipynb) | Do signals from the first half of the year appear again in the second? |
| [07](notebooks/07_corrections_fdr_fix.ipynb) | What kind of signal repeats? |
| [08](notebooks/08_corrections_classes_validation.ipynb) | Are pairs within one drug class different? |
| [09](notebooks/09_corrections_statistical_tests.ipynb) | How strong is the agreement between the halves? |
| [10](notebooks/10_figures.ipynb) | What do the main patterns look like? |
| [11](notebooks/11_network_class_level.ipynb), [13](notebooks/13_network_centrality.ipynb) | How do drugs and classes link together, and which are hubs? |
| [14](notebooks/14_auc_optimization.ipynb) | Are pairs listed in DrugBank more often signals? |
| [15](notebooks/15_seriousness_label_verification.ipynb) | What do the FDA seriousness labels mean? |
| [16](notebooks/16_interaction_vs_single_drug.ipynb) | Is a pair worse than its two drugs separately would predict? |
| [17](notebooks/17_prr_ic_comparison.ipynb) | Do other signal measures (PRR and IC) pick the same pairs? |
| [18](notebooks/18_fda_label_reference.ipynb) | Are interactions named on FDA drug labels more often signals? |
| [19](notebooks/19_sensitivity_checks.ipynb) | Do the results depend on the choices made? |
| [20](notebooks/20_adjusted_vs_unadjusted.ipynb) | How do the two versions differ? |
| [21](notebooks/21_single_drug_and_repeat_checks.ipynb) | Could single drugs or repeated patients explain the signals? |

Notebook 12 is an old version of notebook 11. Do not run it.

## Key results

- **Cases:** 1,465,808 unique cases, of which 778,138 have an outcome code and remain after repeated reports are removed. 50.0% have a specified serious outcome (death, life-threatening, hospitalization, disability, congenital anomaly, required intervention). The others have only "other medically important" events, so both groups are serious reports.
- **Signals:** 111,991 drug pairs tested; 3,084 adjusted signals (2.8%) and 1,066 high-confidence signals. Unadjusted: 24,114 and 4,430.
- **Repeating within the year:** 36.7% of adjusted first-half signals are signals again in the second half (95% interval 28.9 to 44.3), against 2.5% of all pairs. Unadjusted: 55.0% against 21.8%.
- **What repeats:** signals with more reports repeat more often. Signals with larger odds ratios do not.
- **Drug classes:** pairs within one class and across classes do not clearly differ in how often they repeat.
- **Hubs:** Oxygen, treprostinil, vancomycin and piperacillin/tazobactam have the most adjusted signals. These are mostly drugs for very sick patients, so illness still plays a part. Oxygen and treprostinil lead only in reports from the United States.
- **What an adjusted signal does not show:** in made-up data where each drug has its own effect and no pair has a combined effect, the same rule still finds 987 to 1,128 high-confidence signals and many of the same hubs. An adjusted signal or a hub is therefore not evidence of an interaction.
- **Repeated patients:** under a stricter rule for finding one patient reported several times, 794 of the 1,066 high-confidence signals hold. The top hubs do not change.
- **DrugBank:** the size of the odds ratio does not show which pairs DrugBank lists (AUC 0.506, 95% interval 0.491 to 0.521; 0.5 is no information). High-confidence signals are not clearly more likely to be listed than other pairs with a similar number of reports (62.2% against 57.1%; odds ratio 1.26, 95% interval 0.88 to 1.77). A pair that is not listed is not evidence of a new interaction.
- **Pair against single drugs:** of the 1,066 adjusted high-confidence signals, 246 are above what the two drugs would predict separately, 761 show no clear difference, and 59 are below. In made-up data where each drug acts alone, 20 to 37 pass the same test. Of the 246, 87 also hold without adjustment, without reports of more than 20 drugs, and under the stricter rule for repeated patients. These 87 are the best candidates for a combined effect, and many are standard treatment combinations that need a clinical look.
- **Other measures:** all three measures (odds ratio, PRR and IC) flag 1,567 of the 3,084 adjusted signals.
- **FDA labels:** there is no clear link between the signals and interactions named on drug labels (odds ratio 1.29 at a similar number of reports, 95% interval 0.82 to 1.97; AUC 0.50).

## Repository structure

```
notebooks/          Analysis notebooks; shared code in _support/
data/
  raw/              Drug class table (the DrugBank reference is not included)
  intermediate/     Outcome flags and name tables (large files are not included)
  signals/          Odds ratios and signals, unadjusted and ADJUSTED
  validated/        Priority signals compared with DrugBank (made by notebook 04, not included)
  cache/            RxNorm and ATC lookups (do not delete)
results/            Tables shared by both versions; adjusted/ and unadjusted/ for the rest
figures/thesis/     Figures, in the same layout
network/            Gephi files, in the same layout
```

## Data sources

| Source | Access | Use |
|--------|--------|-----|
| [FDA FAERS](https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html) | Public | Q1 to Q4 2025 quarterly files, with the deleted-case lists |
| [NLM RxNorm / RxNav API](https://rxnav.nlm.nih.gov/REST) | Public | Drug names where FDA gives no ingredient |
| [NLM RxClass API](https://rxnav.nlm.nih.gov/RxClassAPIs.html) | Public | ATC drug classes |
| [DrugBank](https://go.drugbank.com/) | Licensed | Reference for known interactions (not redistributed here) |

## Reproducing the analysis

```
pip install pandas numpy scikit-learn scipy statsmodels matplotlib seaborn networkx
```

1. Download the FAERS 2025 ASCII files from the FDA link above. Set the environment variable `FAERS_RAW_DIR` to the folder that holds them.
2. Run notebooks 02, 03, 03b, 05, 06, 07, 08, 09, 10, 11, 13.
3. Run 06 to 11 and 13 again with the environment variable `SIGNAL_VERSION=unadjusted` for the comparison, then run 21, 16, 17, 18, 19 and 20 in that order.
4. With a DrugBank license, run 04, and run 14 for both versions.

Random steps use fixed seeds, and API responses are cached.

## Methods in short

- **Repeated reports:** exact repeats are removed, then near-identical lists of more than 20 drugs from one country (70% shared), then reports with 6 to 20 drugs with the same list, country and sex and an age within one year.
- **Adjusted odds ratio:** a logistic model predicts the outcome of each case from its features, without drug names. Each pair is then compared with that prediction.
- **Signal:** odds ratio above 2, lower 95% limit above 1, and corrected p below 0.05 (Benjamini-Hochberg), with at least 10 reports. High-confidence signals also have at least 100 reports, at most 90% specified serious outcomes, and no shared ingredient.
- **Repeating:** each half of the year is analyzed on its own, and the share of first-half signals found again is compared with the base rate.

## Known limitations

- FAERS is a voluntary system with no count of the people who took each drug. Signals are associations, not proof of harm.
- Adjustment covers only what the reports record. Illness itself is not recorded, so drugs for severe conditions can still stand out. The number of drugs also reflects illness, so some real effects may be removed.
- An odds ratio for a pair does not separate the interaction from the effects of each drug alone. Notebook 16 tests this directly.
- Repeated reports are recognized by similarity. Some may remain, and a few different patients on the same fixed regimen may have been merged.
- Cases with more than 20 drugs are sampled down to 20. Notebook 19 shows how this and other choices change the results.
