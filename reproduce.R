# From the repository root, run: Rscript reproduce.R
source("R/reviewed_analysis.R")

# Rebuild the mapping comparison from this run's arm endpoints.
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
status <- system2(rscript, c("make_table2.R", shQuote(final_dir)))
if (status != 0L) stop("Could not rebuild the mapping comparison")

# Time courses for Figure 3 and Figure S2, then all manuscript and supplementary figures.
status <- system2(rscript, c("R/tau_transfer_trajectories.R", shQuote(final_dir)))
if (status != 0L) stop("Could not simulate the tau transfer time courses")
status <- system2(rscript, c("make_figures.R", shQuote(final_dir)))
if (status != 0L) stop("Could not draw the figures")

reference <- "reference_results"
tables <- list.files(reference, pattern = "[.]csv$")
generated <- list.files(final_dir, pattern = "[.]csv$")
if (!setequal(generated, tables)) stop("Generated CSV inventory differs from the reference")

for (name in tables) {
  expected <- read.csv(file.path(reference, name), check.names = FALSE, stringsAsFactors = FALSE)
  actual <- read.csv(file.path(final_dir, name), check.names = FALSE, stringsAsFactors = FALSE)
  differences <- all.equal(expected, actual, tolerance = 1e-6)
  if (!isTRUE(differences)) stop(name, ": ", paste(differences, collapse = "; "))
}
message("Verified ", length(tables), " CSV files against ", reference, ". Run directory: ", final_dir)
