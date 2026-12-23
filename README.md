# FAERS Drug-Drug Interaction Signal Detection

This project looks for pairs of drugs that are reported together with more severe outcomes than expected, using all four quarters of the FDA Adverse Event Reporting System (FAERS) for 2025. The main result is a list of pairs whose outcomes are worse than the two drugs would predict separately, called a **combined effect above expected** here. The project also tests whether results repeat within the year and in 2024, compares them with DrugBank and FDA drug labels, and describes the network of signals.

This repository covers the thesis analysis. Notebook 01 is a separate course project on Q2 2025 and is not part of it.

**Corrected in December 2026.** Repeated and deleted reports are now removed, including one patient reported by several companies. Drugs are named by active ingredient, and the main results are adjusted for the kind of report each pair appears on. [FAERS_BEFORE_AND_AFTER.csv](results/FAERS_BEFORE_AND_AFTER.csv) lists the main numbers before and after.

## Two versions of the results

| | Adjusted (main) | Unadjusted (comparison) |
|---|---|---|
| Question | Is the outcome worse than expected for reports like these? | Is the outcome worse than in all other reports? |
| Takes into account | Number of drugs, country, age, sex, quarter | Nothing else |
| Made in | Notebook 03b | Notebook 03 |
| Saved in | `adjusted/` folders | `unadjusted/` folders |
| Signals | 2,676 | 23,875 |
| High-confidence signals | 968 | 4,239 |
| Signals when no drug has any effect | 0 | about 8,100 |

Reports that list more drugs also have more severe outcomes (46.8% with one drug, 68.8% with more than 20). Without adjustment, a pair often found on long lists looks like a signal even if neither drug matters. The last row shows this: outcomes were redrawn from the case features alone, so every signal found there is false.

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
    N03b --> N16["<b>16</b> Pair against single drugs<br/>(main result)"]
    N21 --> N16
    N03b --> N17["<b>17</b> Other signal measures"]
    LAB[("FDA<br/>drug labels")] --> N18["<b>18</b> FDA label comparison"]
    N16 --> N18
    N16 --> N22["<b>22</b> Other explanations?"]
    N22 --> N23["<b>23</b> Test in another year"]
    F24[("FDA FAERS<br/>2024 reports")] --> N23

    classDef source fill:#e3ecf0,stroke:#2e6f8e,color:#121212
    classDef core fill:#2e6f8e,stroke:#1d4a60,color:#ffffff
    class FAERS,F24,DB,ATC,LAB source
    class N02,N03,N03b,N16 core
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
| [16](notebooks/16_interaction_vs_single_drug.ipynb) | Is a pair worse than its two drugs would predict separately? (main result) |
| [17](notebooks/17_prr_ic_comparison.ipynb) | Do other signal measures (PRR and IC) pick the same pairs? |
| [18](notebooks/18_fda_label_reference.ipynb) | Are pairs named on FDA drug labels more often signals? |
| [19](notebooks/19_sensitivity_checks.ipynb) | Do the results depend on the choices made? |
| [20](notebooks/20_adjusted_vs_unadjusted.ipynb) | How do the two versions differ? |
| [21](notebooks/21_single_drug_and_repeat_checks.ipynb) | Could single drugs or repeated patients explain the signals? |
| [22](notebooks/22_checks_of_combined_effects.ipynb) | Could something else explain the combined effects? |
| [23](notebooks/23_combined_effects_in_2024.ipynb) | Do the combined effects appear in another year? |

There is no notebook 12. It was an old version of notebook 11.

## Key results

**Pairs with a combined effect above expected**

- **Main result:** of the 968 adjusted high-confidence signals, 237 are above what the two drugs would predict separately, 676 show no clear difference, and 55 are below. In made-up data where each drug acts alone, 14 to 38 pass the same test. That range covers two separately written versions of the test; the notebooks alone give 14 to 32.
- **Robust pairs:** 100 of the 237 also hold without adjustment, without reports of more than 20 drugs, and under a stricter rule for repeated patients. In the made-up data, 3 to 12 do (3 to 10 in the notebooks alone). These 100 are the best candidates for a combined effect. Many are standard treatment combinations that need a clinical look.
- **Other explanations:** all 100 robust pairs hold after adjusting for the reason for treatment, 98 without their most common manufacturer, and 78 without their most common country. Leaving out babies exposed before birth keeps 99, and leaving out articles cited by more than 200 cases keeps all 100. Counting only drugs the reporter suspected, 63 hold. All of the checks in notebook 22 together leave 42.
- **Another year:** in 2024 reports, kept fully separate, 44 of the 98 robust pairs that could be tested are above expected again (45%), against 3.3% of other pairs. Leaving out 2024 patients who look like a 2025 patient gives 36 of 98 (37%) against 2.8%. Of the 42 pairs that pass every check, 15 also appear again in that version of the test. The typical effect is smaller in 2024 (1.8 against 2.7), as expected for pairs chosen because they were high.
- **What the test can miss:** it finds a planted twofold effect 47% of the time and a threefold effect 84% of the time. A pair that is not on the list has not been shown to be safe.

**Signals in general**

- **Cases:** 1,465,808 unique cases, of which 746,134 have an outcome code and remain after repeated reports are removed. 49.3% have a specified serious outcome (death, life-threatening, hospitalization, disability, congenital anomaly, required intervention). The others have only "other medically important" events, so both groups are serious reports.
- **Signals:** 106,970 drug pairs tested; 2,676 adjusted signals (2.5%) and 968 high-confidence signals. Unadjusted: 23,875 and 4,239.
- **What a signal alone does not show:** in made-up data where each drug acts alone, the same rule still finds 931 to 1,050 high-confidence signals and many of the same hubs. A signal or a hub is therefore not evidence of a combined effect.
- **Repeating within the year:** 37.3% of adjusted first-half signals are signals again in the second half (95% interval 28.9 to 45.1), against 2.3% of all pairs. Unadjusted: 56.3% against 21.7%.
- **What repeats:** signals with more reports repeat more often. Signals with larger odds ratios do not.
- **Drug classes:** pairs within one class and across classes do not clearly differ in how often they repeat.
- **Hubs:** oxygen, treprostinil, vancomycin, sodium chloride and piperacillin/tazobactam have the most adjusted signals. These are mostly drugs for very sick patients, so illness still plays a part. Oxygen and treprostinil lead only in reports from the United States.
- **Repeated patients:** under the stricter rule, 761 of the 968 high-confidence signals hold. The top five hubs do not change.

**Comparison with other sources**

- **DrugBank:** the size of the odds ratio does not show which pairs DrugBank lists (AUC 0.504, 95% interval 0.487 to 0.522; 0.5 is no information). High-confidence signals are not clearly more likely to be listed than other pairs with a similar number of reports (61.4% against 56.9%; odds ratio 1.22, 95% interval 0.85 to 1.77). A pair that is not listed is not evidence of a new interaction.
- **FDA labels:** there is no clear link between the signals and the pairs named on drug labels (odds ratio 1.05 at a similar number of reports, 95% interval 0.62 to 1.71; AUC 0.49). The labels were matched automatically.
- **Other measures:** all three measures (odds ratio, PRR and IC) flag 1,391 of the 2,676 adjusted signals.

## Repository structure

```
notebooks/          Analysis notebooks; shared code in _support/
data/
  raw/              Drug class table (the DrugBank reference is not included)
  intermediate/     Outcome flags and name tables (large files are not included)
  signals/          Odds ratios and signals, unadjusted and ADJUSTED
  interaction/      Pair against single drugs, label comparison, PRR and IC (notebooks 16 to 18)
  validated/        Priority signals compared with DrugBank (made by notebook 04, not included)
  cache/            RxNorm and ATC lookups (do not delete)
results/            Tables shared by both versions; adjusted/ and unadjusted/ for the rest
  earlier_versions/ Main tables from before the corrections
figures/thesis/     Figures, in the same layout
network/            Gephi files, in the same layout
```

## Data sources

| Source | Access | Use |
|--------|--------|-----|
| [FDA FAERS](https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html) | Public | Q1 to Q4 2025 quarterly files, with the deleted-case lists; Q1 to Q4 2024 for the separate test |
| [NLM RxNorm / RxNav API](https://rxnav.nlm.nih.gov/REST) | Public | Drug names where FDA gives no ingredient |
| [NLM RxClass API](https://rxnav.nlm.nih.gov/RxClassAPIs.html) | Public | ATC drug classes |
| [openFDA drug labels](https://open.fda.gov/apis/drug/label/) | Public | Interactions sections of drug labels |
| [DrugBank](https://go.drugbank.com/) | Licensed | Reference for known interactions (not redistributed here) |

## Reproducing the analysis

```
git lfs install
git clone https://github.com/Josh-Buck/FDA_FAERS_Josh_Buck.git
cd FDA_FAERS_Josh_Buck
pip install -r requirements.txt
```

[Git LFS](https://git-lfs.com/) is needed for the saved RxNorm drug names. Without it, two files arrive as short placeholders. [requirements.txt](requirements.txt) lists the tested package versions, which need Python 3.12 or newer.

1. Download the FAERS ASCII files for 2025 and 2024 from the FDA link above. Unzip each quarter into its own folder, named `faers_ascii_2025q1` and so on. Each folder must contain `ASCII/` and `Deleted/`.
2. Set the environment variable `FAERS_RAW_DIR` to the folder that holds them.
3. Run notebooks 02, 03, 03b, 05, 06, 07, 08, 09, 10, 11, 13.
4. Run 06, 07, 08, 09, 10, 11 and 13 again with the environment variable `SIGNAL_VERSION=unadjusted` for the comparison.
5. With a DrugBank license, set the environment variable `DRUGBANK_XML` to the DrugBank XML file. Then run 04, and run 14 for both versions.
6. Run 21, 16, 17, 18, 19 and 22, in that order.
7. Run 02 with `FAERS_YEAR=2024`, then 23.
8. Run 20, which builds the comparison tables from all of the above.

Without steps 1 and 5, this takes about 30 minutes on a computer with 4 cores and 16 GB of memory. Notebook 18 also downloads about 2 GB of drug labels the first time.

Random steps use fixed seeds, and the drug name and class lookups are saved here. A clean rebuild from the raw files gave the same main results ([DATA_PROVENANCE.md](DATA_PROVENANCE.md), section 3).

## Methods in short

- **Repeated reports:** exact repeats are removed, then near-identical lists of more than 20 drugs from one country (70% shared), then reports with 6 to 20 drugs with the same list, country and sex and an age within one year.
- **One patient reported by several companies:** two reports from different companies count as one patient if age, sex and country match, at least half of the drugs are shared, and they either cite the same published article or have the same event date and a shared reaction. This removes 32,126 cases. Checks against details the rules do not use suggest about 99% of the matches are right.
- **Adjusted odds ratio:** a logistic model predicts the outcome of each case from its features, without drug names. Each pair is then compared with that prediction.
- **Signal:** odds ratio above 2, lower 95% limit above 1, and corrected p below 0.05 (Benjamini-Hochberg), with at least 10 reports. High-confidence signals also have at least 100 reports, at most 90% specified serious outcomes, and no shared ingredient.
- **Combined effect above expected:** the odds ratio of the pair is compared with the product of the odds ratios of each drug without the other, with the same adjustment. "Above" means clearly higher after correction for testing many pairs.
- **Made-up data:** outcomes are redrawn so that each drug has its own effect and no pair has a combined effect. Whatever a rule still finds there is a false alarm.
- **Repeating:** each half of the year is analyzed on its own, and the share of first-half signals found again is compared with the base rate.

## Known limitations

- FAERS is a voluntary system with no count of the people who took each drug. Signals are associations, not proof of harm.
- Adjustment covers only what the reports record. Illness itself is not recorded, so drugs for severe conditions can still stand out. The number of drugs also reflects illness, so some real effects may be removed.
- An odds ratio for a pair does not separate a combined effect from the effects of each drug alone. Notebook 16 tests this directly.
- The outcome is overall seriousness, not one specific reaction, so a combined effect does not say what kind of harm occurred.
- A pair can still rest on one unusual source, such as a single large publication or babies exposed before birth. Read the reports behind a pair before drawing conclusions about it.
- Repeated reports are recognized by similarity. Some may remain, and a few different patients may have been merged. Articles cited by more than 200 cases are not searched for copies. Leaving all of these cases out keeps all 100 robust pairs.
- Cases with more than 20 drugs are sampled down to 20. Notebook 19 shows how this and other choices change the results.
