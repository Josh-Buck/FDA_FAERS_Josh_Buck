# FAERS Drug-Drug Interaction Signal Detection

Signal detection for drug-drug interactions (DDIs) in the FDA Adverse Event Reporting System (FAERS), using all four quarters of 2025 data. The analysis computes Reporting Odds Ratios (ROR) for co-prescribed drug pairs, controls the false discovery rate, validates signals against DrugBank, tests temporal stability across the year, and characterizes the interaction network.

This repository covers the thesis analysis (notebooks 02 through 14). Notebook 01 is a separate course-project component on Q2 2025 only and is not part of the thesis pipeline.

## Pipeline at a Glance

```mermaid
flowchart TD
    A["Raw FAERS Q1-Q4 2025<br/>DEMO, DRUG, OUTC tables<br/>7,801,018 drug records"]
    A -->|"notebook 02"| B["CASEID deduplication<br/>1,469,305 unique cases"]
    B --> C["Serious-outcome flag<br/>codes DE/LT/HO/DS/CA/RI<br/>823,213 with outcomes; 50.8% serious"]
    B --> D["RxNorm standardization<br/>64,552 names to 30,575 concepts"]
    D --> E["Drug-pair extraction<br/>pairs with >= 10 co-occurrences<br/>226,153 unique pairs"]
    C --> F["ROR + 95% CI + Yates chi-square<br/>BH-FDR correction + 5 quality flags<br/>notebook 03"]
    E --> F
    F --> G["52,203 signals<br/>5,433 high-confidence"]
    G -->|"notebooks 04, 08"| H["DrugBank validation<br/>28.5% sensitivity; AUC 0.514"]
    G -->|"notebooks 07, 09"| I["Temporal stability, split-half<br/>Pearson r = 0.712; kappa = 0.440"]
    G -->|"notebooks 11, 13"| J["Network centrality<br/>drug-level and class-level hubs"]
    G -->|"notebook 14"| K["AUC optimization experiments"]
```

## How the Notebooks Connect

Run the notebooks from top to bottom. Each arrow points to a notebook that needs the results of the one above it. Some notebooks also read earlier results directly, and the table lists those main inputs.

```mermaid
flowchart TD
    FAERS[("FDA FAERS<br/>2025 reports")] --> N02
    RX[("RxNorm<br/>drug names")] --> N02
    N02["<b>02</b> Cases and drug pairs"] --> N03["<b>03</b> Odds ratios and signals"]
    DB[("DrugBank<br/>licensed")] --> N04
    ATC[("ATC<br/>drug classes")] --> N05
    N03 --> N04["<b>04</b> Priority signals and DrugBank check"]
    N03 --> N05["<b>05</b> Drug classes"]
    N04 --> N06["<b>06</b> Half-year stability"]
    N05 --> N06
    N04 --> N10["<b>10</b> Paper figures"]
    N05 --> N10
    N05 --> N11["<b>11</b> Drug and class networks"]
    N11 --> N13["<b>13</b> Network centrality"]
    N06 --> N07["<b>07</b> Stability of the main signals"]
    N06 --> N14["<b>14</b> AUC experiments"]
    N07 --> N08["<b>08</b> Validation and mixed model"]
    N07 --> N09["<b>09</b> Agreement statistics"]

    classDef source fill:#e3ecf0,stroke:#2e6f8e,color:#121212
    classDef core fill:#2e6f8e,stroke:#1d4a60,color:#ffffff
    class FAERS,RX,DB,ATC source
    class N02,N03 core
```

| Notebook | Question it answers | Main inputs | Main outputs |
|---|---|---|---|
| [02](notebooks/02_ddi_data_preparation.ipynb) | Which patient reports and drug pairs are analyzed? | FAERS files, RxNorm | `FAERS_OUTCOME_FLAGS`, `FAERS_DRUG_PAIRS_RXNORM` (too large to include here) |
| [03](notebooks/03_ror_signal_detection.ipynb) | Which pairs are reported with more serious outcomes than expected? | 02 | `FAERS_DDI_ROR_ALL`, `FAERS_DDI_SIGNALS`, `FAERS_DDI_SIGNALS_HIGH_CONFIDENCE` |
| [04](notebooks/04_signal_prioritization_validation.ipynb) | Which top signals are already known interactions? | 03, DrugBank | `FAERS_DDI_PRIORITY_LIST`, `FAERS_DDI_VALIDATED`, `FAERS_DDI_NOVEL_CLEANED` |
| [05](notebooks/05_atc_classification.ipynb) | Which therapeutic class does each drug belong to? | 03, ATC | `drug_atc_mapping`, `atc_class_summary` |
| [06](notebooks/06_final_analysis.ipynb) | Do signals from the first half of the year appear again in the second? | 02 to 05 | `FAERS_TEMPORAL_STABILITY` |
| [07](notebooks/07_corrections_fdr_fix.ipynb) | How stable are the main signals after FDR correction? | 03 to 06 | `FAERS_TEMPORAL_STABILITY_CORRECTED`, figures 5 and 6 |
| [08](notebooks/08_corrections_classes_validation.ipynb) | Do signals agree with DrugBank, and does drug class matter? | 03 to 07 | `FAERS_VALIDATION_METRICS`, `FAERS_MIXED_EFFECTS_RESULTS` |
| [09](notebooks/09_corrections_statistical_tests.ipynb) | How strong is the agreement, with confidence intervals? | 03 to 07 | Results in the notebook |
| [10](notebooks/10_figures.ipynb) | What do the main patterns look like? | 03 to 05 | Figures 1 to 4 |
| [11](notebooks/11_network_class_level.ipynb) | How do drugs and classes link together? | 03, 05 | Gephi files in `network/` |
| [13](notebooks/13_network_centrality.ipynb) | Which drugs and classes are the most connected? | 11 | `FAERS_DRUG_CENTRALITY`, `FAERS_CLASS_CENTRALITY` |
| [14](notebooks/14_auc_optimization.ipynb) | Can the odds ratio rank known interactions better? | 03, 04, 06 | `FAERS_AUC_OPTIMIZATION_SUMMARY` |

Notebook 12 is an earlier version of the drug network in notebook 11. Skip it, because it overwrites files from notebook 11.

## Key Results

- 1,469,305 deduplicated patient reports across Q1-Q4 2025; 823,213 with outcome data (50.8% serious)
- 226,153 unique drug pairs analyzed (each with >= 10 co-occurrences)
- 52,203 signals (ROR > 2.0, 95% CI lower bound > 1.0, FDR-adjusted p < 0.05)
- 5,433 high-confidence signals (zero quality flags and N >= 100)
- DrugBank validation (full FAERS drug universe): 28.5% sensitivity [28.0%, 28.9%], 53.4% restricted to definitive calls, 56.8% specificity, 22.0% PPV, 84.2% NPV
- Temporal stability (split-half, Q1+Q2 vs Q3+Q4): Pearson r = 0.712, Spearman rho = 0.622, Cohen's kappa = 0.440, replication rate 80.3% among signals
- 300 prioritized signals reviewed: 81 confirmed in DrugBank, 61 cleaned novel candidates

The DrugBank-membership AUC for ROR magnitude is 0.514. This is a real result, not an artifact: FAERS disproportionality and DrugBank capture complementary interaction types (pharmacodynamic safety signals versus pharmacokinetic catalog entries), so ROR magnitude does not rank DrugBank membership. The appropriate summary is the operating-point validation above rather than the AUC. See notebook 14 for the supporting experiments.

## Repository Structure

```
FDA_Project/
  notebooks/        Numbered analysis notebooks (02-14), run in order
  data/
    raw/            Source data (DrugBank reference, ATC mapping)
    intermediate/   Pipeline intermediates (demographics, outcomes, drug pairs)
    signals/        ROR and signal-detection outputs
    validated/      DrugBank validation and novel-signal outputs
    cache/          RxNorm and ATC API caches (do not delete)
  results/          Analysis result tables (temporal stability, validation, centrality)
  figures/thesis/   Publication-ready figures
  network/          Gephi network files
```

## Data Sources

| Source | Access | Use |
|--------|--------|-----|
| [FDA FAERS](https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html) | Public | Q1-Q4 2025 ASCII quarterly extracts |
| [NLM RxNorm / RxNav API](https://rxnav.nlm.nih.gov/REST) | Public | Drug name standardization |
| [NLM RxClass API](https://rxnav.nlm.nih.gov/RxClassAPIs.html) | Public | ATC therapeutic-class mapping |
| [DrugBank](https://go.drugbank.com/) | Licensed | DDI validation reference (not redistributed here) |

## Reproducing the Analysis

### Prerequisites

```
pip install pandas numpy scikit-learn scipy statsmodels matplotlib seaborn networkx
```

### Steps

1. Download the FAERS Q1-Q4 2025 ASCII files from the FDA link above and update the raw data paths in notebook 02.
2. (Optional) Obtain the DrugBank XML release for validation (free academic license).
3. Run the notebooks in numerical order (02 through 14). The RxNorm mapping step queries the RxNav API on first run and caches results to `data/cache/`, so later runs are fast.

Reproducibility: a fixed seed (`random.seed(42)`) makes the one stochastic step (down-sampling patients with more than 20 drugs) deterministic; all other steps are deterministic, and API responses are cached.

## Methods Summary

- Reporting Odds Ratio per pair from a 2x2 table of serious versus non-serious reporting, with a log-normal 95% CI and a Yates-corrected chi-square test
- Benjamini-Hochberg false discovery rate correction across all tested pairs
- Three-criterion signal definition (ROR > 2.0, CI lower bound > 1.0, FDR p < 0.05) plus five quality flags; high-confidence signals carry zero flags and N >= 100
- DrugBank validation over the full FAERS drug universe with salt-stripped, symmetrized name matching
- Temporal stability by split-half re-estimation with Pearson, Spearman, Cohen's kappa, and a mixed-effects model
- Network analysis with degree, betweenness, and eigenvector centrality at the drug and therapeutic-class levels

## Known Limitations

- FAERS is a voluntary reporting system, so results are subject to reporting bias and an unknown exposure denominator
- Disproportionality (ROR) indicates statistical association, not causation
- Confounding by indication is endemic; for example, the most extreme RORs are dominated by drug combinations used in severely ill patients
- A pair-versus-database ROR does not isolate the interaction effect, so it is a coarse DDI proxy
- International drug name variants leave some names unmapped (RxNorm mapped 91.9% of unique strings)
- DrugBank-derived data is not redistributed here due to licensing restrictions
