# Alzheimer disease combination-therapy model

This repository contains the quantitative systems pharmacology model used to ask what a cerebrospinal fluid tau response can tell us about adding etalanetug to donanemab in early symptomatic Alzheimer disease. Sitagliptin is a secondary exploratory add-on. The clinical observations are published group summaries. All individual-level rows in the outputs are synthetic.

## Manuscript

Aaja Alex, Abhishek Anil, Archana A S, Sayantan Shankar Roy and Anand Srinivasan (Department of Pharmacology, All India Institute of Medical Sciences, Bhubaneswar). *What can cerebrospinal fluid tau tell us about the clinical benefit of adding etalanetug to donanemab? A quantitative systems pharmacology study in early symptomatic Alzheimer disease.* Manuscript prepared for journal submission, December 2026.

Anti-amyloid antibodies slow but do not halt decline in early Alzheimer disease, and a fall in fluid tau has not always meant clinical benefit for anti-tau antibodies. Four clinical mappings calibrated to the same TRAILBLAZER-ALZ 2 outcomes predicted similar lecanemab-placebo differences in Clarity AD (0.371 to 0.381 CDR-SB points versus 0.45 observed), yet projected week-76 etalanetug benefits of zero to 0.046 points (reference mapping, 0.021). Detecting even the largest of these with the CDR-SB alone would need about 53,000 participants per arm, so combination trials will depend on biomarkers that track brain tau pathology.

The manuscript's data availability statement cites commit [48d9484](https://github.com/indand21/qsp_alzheimer/tree/48d9484f22736d83b711bd1e03393ebf9e702051). Later commits change documentation only. The full model equations and the parameter table with sources are in Additional file 1 of the manuscript.

| Manuscript item | Reference output | Code |
| --- | --- | --- |
| Equations 1 to 5 | [effective parameters](reference_results/model_parameters.csv) | [C++ model](R/reviewed_model.cpp), [analysis](R/reviewed_analysis.R) |
| Table 1 | [clinical checks](reference_results/clinical_checks.csv), [arm endpoints](reference_results/representative_addons.csv) | [analysis](R/reviewed_analysis.R) |
| Table 2 | [four-mapping comparison](reference_results/table2_mapping_comparison.csv) | [table extraction](make_table2.R) |
| Figure 1 | [model structure](reference_results/figure1_model_structure.png) | [figure code](R/supplementary_figures.R) |
| Figure 2 | [Clarity AD transfer and add-on increments](reference_results/figure2_clinical_checks.png) | [figure code](R/reviewed_figure.R) |
| Figure 3 | [tau under three transfer assumptions](reference_results/figure3_tau_transfer.png), [time courses](reference_results/tau_transfer_trajectories.csv) | [simulation](R/tau_transfer_trajectories.R), [figure code](R/supplementary_figures.R) |
| Tables S1 and S2 | [effective parameters](reference_results/model_parameters.csv), [clinical coefficients](reference_results/clinical_parameters.csv) | [analysis](R/reviewed_analysis.R) |
| Table S4, Figure S1 | [PET stopping checks](reference_results/pet_stopping_checks.csv), [simulated PET](reference_results/pet_subjects.csv), [figure](reference_results/figureS1_pet_stopping.png) | [analysis](R/reviewed_analysis.R), [figure code](R/supplementary_figures.R) |
| Figure S2 | [Study 103 fit](reference_results/fluid_biomarker_fit.csv), [time course](reference_results/study103_fluid_tau.csv), [week-108 check](reference_results/study103_week108_check.csv), [figure](reference_results/figureS2_fluid_tau_fit.png) | [simulation](R/tau_transfer_trajectories.R), [figure code](R/supplementary_figures.R) |
| Tables S5 to S7 | [transfer scenarios](reference_results/transfer_scenarios.csv), [tissue kinetics](reference_results/tissue_kinetics_sensitivity.csv), [clearance sensitivity](reference_results/etalanetug_pk_sensitivity.csv) | [analysis](R/reviewed_analysis.R) |
| Figure S3 | [paired increments](reference_results/paired_addons.csv), [quantiles](reference_results/paired_summary.csv), [figure](reference_results/figureS3_paired_increments.png) | [figure code](R/supplementary_figures.R) |

## Reproduce the analysis

Clone or download the repository, open a terminal in its root directory, and run:

```sh
Rscript reproduce.R
```

The command compiles the model, runs the simulations with seed 42, reconstructs the four-model comparison in Table 2, simulates the tau time courses, draws manuscript Figures 1 to 3 and supplementary Figures S1 to S3, and checks all 20 generated CSV files against the supplied reference results. It prints the new directory under `results/reviewed_analysis/`. Numeric comparisons use R's `all.equal` with tolerance `1e-6`. Different versions of R or its numerical libraries can give small differences. The reference source hashes are checked as text.

The reference run used R 4.4.3 on 64-bit Windows, mrgsolve 1.6.1, dplyr 1.2.0 and readr 2.1.5, with an R-compatible C++ compiler. On Windows use the Rtools toolchain for your R release. In R, install missing dependencies with `install.packages(c("mrgsolve", "dplyr", "readr"))`. Full package and platform details are in the [session record](reference_results/session_info.txt).

## What to inspect

| Review question | Files |
| --- | --- |
| What equations, units, dosing schedules, and assumptions were used? | Additional file 1 of the manuscript (equations and Table S1), [C++ model](R/reviewed_model.cpp), [analysis and trial inputs](R/reviewed_analysis.R), [dosing events](R/03_dosing_regimens.R), [effective model parameters](reference_results/model_parameters.csv) |
| Which clinical observations calibrated the model, and how did it perform on other trials? | [Clinical coefficients](reference_results/clinical_parameters.csv), [external clinical checks](reference_results/clinical_checks.csv), [PET stopping checks](reference_results/pet_stopping_checks.csv), [fluid biomarker fit](reference_results/fluid_biomarker_fit.csv), [week-108 fluid biomarker check](reference_results/study103_week108_check.csv), [PK checks](reference_results/pk_checks.csv) |
| How much does the predicted add-on effect depend on the assumed role of tau? | [Four-model comparison](reference_results/table2_mapping_comparison.csv), [arm endpoints](reference_results/representative_addons.csv), [transfer scenarios](reference_results/transfer_scenarios.csv), [tissue kinetics sensitivity](reference_results/tissue_kinetics_sensitivity.csv), [tau time courses by brain transfer](reference_results/tau_transfer_trajectories.csv), [Study 103 fluid tau time course](reference_results/study103_fluid_tau.csv) |
| What varied across the 300 simulated subjects? | [Paired add-on outcomes](reference_results/paired_addons.csv), [summary quantiles](reference_results/paired_summary.csv), [simulated PET measurements](reference_results/pet_subjects.csv) |
| How were the figures and four-model table made? | [Figure driver](make_figures.R), [Figure 2 code](R/reviewed_figure.R), [Figures 1, 3 and S1 to S3 code](R/supplementary_figures.R), [tau time-course simulation](R/tau_transfer_trajectories.R), [table extraction](make_table2.R); reference figures: [Figure 1](reference_results/figure1_model_structure.png), [Figure 2](reference_results/figure2_clinical_checks.png), [Figure 3](reference_results/figure3_tau_transfer.png), [Figure S1](reference_results/figureS1_pet_stopping.png), [Figure S2](reference_results/figureS2_fluid_tau_fit.png), [Figure S3](reference_results/figureS3_paired_increments.png) |

`reference_results/` contains the outputs from analysis run `run-afd04a87333d` plus the Table 2 extraction. The four original analysis files are identified by their [source hashes](reference_results/source_hashes.csv). After run `run-afd04a87333d`, `R/reviewed_figure.R` was corrected so that the Clarity AD placebo series is drawn in its own color and symbol, the primary mapping is labeled Reference as in the manuscript, the colors match the other figures, and the output is named for manuscript Figure 2. The reference figure and the `reviewed_figure.R` entry in the source hashes come from the corrected code. No numeric output changed. `tau_transfer_trajectories.csv`, `study103_fluid_tau.csv` and `study103_week108_check.csv` were added afterwards by `R/tau_transfer_trajectories.R`, which reads the fitted parameters of the run and reproduces its transfer-scenario increments and Study 103 fit exactly. It continues the Study 103 dosing through week 108 at 4,500 mg every four weeks and compares the modeled week-108 CSF pTau217 reduction, which was not used in fitting, with the published mean (n = 2); a second row holds the dose at 3,000 mg after week 36. To inspect Table 2 independently, run `Rscript make_table2.R reference_results`; to extract it from another completed run, supply that run's directory instead.

## Interpretation and data provenance

The four clinical mappings were calibrated to the same two 76-week arm means in TRAILBLAZER-ALZ 2. Clarity AD and the GRADUATE placebo groups supplied clinical comparisons. The etalanetug fit used two CSF pTau217 means from Study 103 in dominantly inherited disease; a third, at week 108, was held out as a check. Full, partial and zero transfer to the modeled brain pathway are assumptions. The scenario range describes sensitivity to those choices and does not estimate a clinical confidence interval.

- Donanemab clinical calibration and PET observations: [TRAILBLAZER-ALZ 2](https://doi.org/10.1001/jama.2023.13239), [phase 2 PET analysis](https://doi.org/10.1001/jamaneurol.2022.2793), [FDA Kisunla prescribing information](https://www.accessdata.fda.gov/drugsatfda_docs/label/2025/761248s004lbl.pdf).
- External comparisons: [Clarity AD](https://doi.org/10.1056/NEJMoa2212948), [FDA lecanemab review, including intermediate clinical visits](https://www.accessdata.fda.gov/drugsatfda_docs/nda/2024/761269Orig1s001.pdf), [GRADUATE I and II](https://doi.org/10.1056/NEJMoa2304430).
- Tau biomarker and exposure inputs: [etalanetug Study 103](https://doi.org/10.1186/s13195-026-02047-y), [etalanetug first-in-human PK study](https://doi.org/10.1097/WAD.0000000000000680), [donanemab exposure–response](https://doi.org/10.1002/alz.70491), [FDA Leqembi prescribing information](https://www.accessdata.fda.gov/drugsatfda_docs/label/2024/761269s008lbl.pdf), [FDA Januvia prescribing information](https://www.accessdata.fda.gov/drugsatfda_docs/label/2020/021995s047lbl.pdf).
