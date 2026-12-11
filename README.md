# Alzheimer disease combination-therapy model

This repository contains the quantitative systems pharmacology model used to ask what a cerebrospinal fluid tau response can tell us about adding etalanetug to donanemab in early symptomatic Alzheimer disease. Sitagliptin is a secondary exploratory add-on. The clinical observations are published group summaries. All individual-level rows in the outputs are synthetic.

## Reproduce the analysis

Clone or download the repository, open a terminal in its root directory, and run:

```sh
Rscript reproduce.R
```

The command compiles the model, runs the simulations with seed 42, creates Figure 1, reconstructs the four-model comparison in Table 2, and checks all 17 generated CSV files against the supplied reference results. It prints the new directory under `results/reviewed_analysis/`. Numeric comparisons use R's `all.equal` with tolerance `1e-6`. Different versions of R or its numerical libraries can give small differences. The reference source hashes are checked as text.

The reference run used R 4.4.3 on 64-bit Windows, mrgsolve 1.6.1, dplyr 1.2.0 and readr 2.1.5, with an R-compatible C++ compiler. On Windows use the Rtools toolchain for your R release. In R, install missing dependencies with `install.packages(c("mrgsolve", "dplyr", "readr"))`. Full package and platform details are in the [session record](reference_results/session_info.txt).

## What to inspect

| Review question | Files |
| --- | --- |
| What equations, units, dosing schedules, and assumptions were used? | [C++ model](R/reviewed_model.cpp), [analysis and trial inputs](R/reviewed_analysis.R), [dosing events](R/03_dosing_regimens.R), [effective model parameters](reference_results/model_parameters.csv) |
| Which clinical observations calibrated the model, and how did it perform on other trials? | [Clinical coefficients](reference_results/clinical_parameters.csv), [external clinical checks](reference_results/clinical_checks.csv), [PET stopping checks](reference_results/pet_stopping_checks.csv), [fluid biomarker fit](reference_results/fluid_biomarker_fit.csv), [PK checks](reference_results/pk_checks.csv) |
| How much does the predicted add-on effect depend on the assumed role of tau? | [Four-model comparison](reference_results/table2_mapping_comparison.csv), [arm endpoints](reference_results/representative_addons.csv), [transfer scenarios](reference_results/transfer_scenarios.csv), [tissue kinetics sensitivity](reference_results/tissue_kinetics_sensitivity.csv) |
| What varied across the 300 simulated subjects? | [Paired add-on outcomes](reference_results/paired_addons.csv), [summary quantiles](reference_results/paired_summary.csv), [simulated PET measurements](reference_results/pet_subjects.csv) |
| How were the figure and four-model table made? | [Figure code](R/reviewed_figure.R), [reference figure](reference_results/figure1_clinical_checks.png), [table extraction](make_table2.R) |

`reference_results/` contains the outputs from analysis run `run-afd04a87333d` plus the Table 2 extraction. The four original analysis files are identified by their [source hashes](reference_results/source_hashes.csv). After run `run-afd04a87333d`, `R/reviewed_figure.R` was corrected so that the Clarity AD placebo series is drawn in its own color and symbol, and the primary mapping is labeled Reference as in the manuscript. The reference figure and the `reviewed_figure.R` entry in the source hashes come from the corrected code. No numeric output changed. To inspect Table 2 independently, run `Rscript make_table2.R reference_results`; to extract it from another completed run, supply that run's directory instead.

## Interpretation and data provenance

The four clinical mappings were calibrated to the same two 76-week arm means in TRAILBLAZER-ALZ 2. Clarity AD and the GRADUATE placebo groups supplied clinical comparisons. The etalanetug fit used two CSF pTau217 means from Study 103 in dominantly inherited disease. Full, partial and zero transfer to the modeled brain pathway are assumptions. The scenario range describes sensitivity to those choices and does not estimate a clinical confidence interval.

- Donanemab clinical calibration and PET observations: [TRAILBLAZER-ALZ 2](https://doi.org/10.1001/jama.2023.13239), [phase 2 PET analysis](https://doi.org/10.1001/jamaneurol.2022.2793), [FDA Kisunla prescribing information](https://www.accessdata.fda.gov/drugsatfda_docs/label/2025/761248s004lbl.pdf).
- External comparisons: [Clarity AD](https://doi.org/10.1056/NEJMoa2212948), [FDA lecanemab review, including intermediate clinical visits](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2024/761269Orig1s001.pdf), [GRADUATE I and II](https://doi.org/10.1056/NEJMoa2304430).
- Tau biomarker and exposure inputs: [etalanetug Study 103](https://doi.org/10.1186/s13195-026-02047-y), [etalanetug first-in-human PK study](https://doi.org/10.1097/WAD.0000000000000680), [donanemab exposure–response](https://doi.org/10.1002/alz.70491), [FDA Leqembi prescribing information](https://www.accessdata.fda.gov/drugsatfda_docs/label/2024/761269s008lbl.pdf), [FDA Januvia prescribing information](https://www.accessdata.fda.gov/drugsatfda_docs/label/2020/021995s047lbl.pdf).
