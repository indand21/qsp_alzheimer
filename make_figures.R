# Draw manuscript Figures 1 to 3 and Additional file 1 Figures S1 to S3 from one
# completed run. Execute from the repository root after R/tau_transfer_trajectories.R:
#   Rscript make_figures.R reference_results
args <- commandArgs(trailingOnly = TRUE)
directory <- if (length(args)) args[1] else "reference_results"
read_output <- function(name) read.csv(file.path(directory, name), check.names = FALSE)
source("R/reviewed_figure.R")
source("R/supplementary_figures.R")
plot_model_structure(directory)
plot_reviewed(directory, read_output("clinical_checks.csv"), read_output("representative_addons.csv"))
plot_tau_transfer(directory, read_output("tau_transfer_trajectories.csv"), read_output("clinical_parameters.csv"))
plot_pet_stopping(directory, read_output("pet_subjects.csv"), read_output("pet_stopping_checks.csv"))
plot_fluid_fit(directory, read_output("study103_fluid_tau.csv"), read_output("fluid_biomarker_fit.csv"),
               read_output("study103_week108_check.csv"))
plot_paired_increments(directory, read_output("paired_addons.csv"))
message("Wrote six figures to ", directory)
