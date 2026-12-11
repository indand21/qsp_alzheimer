# Recreate Table 2 from one completed run. Execute from the archive root.
# Rscript make_table2.R reference_results
args <- commandArgs(trailingOnly = TRUE)
directory <- if (length(args)) args[1] else "reference_results"
read_output <- function(name) read.csv(file.path(directory, name), check.names = FALSE)
clinical <- subset(read_output("clinical_checks.csv"), study == "Clarity AD" & week == 78)
effects <- read_output("representative_addons.csv")
coeff <- read_output("clinical_parameters.csv")
pull_arm <- function(data, arm_name, column) {
  rows <- data[data$arm == arm_name, ]
  stopifnot(!anyDuplicated(rows$mapping), setequal(rows$mapping, coeff$mapping))
  rows[[column]][match(coeff$mapping, rows$mapping)]
}
table2 <- data.frame(mapping = coeff$mapping, plaque = coeff$plaque,
                     tissue_tau = coeff$tissue_tau, inflammation = coeff$inflammation,
                     placebo = pull_arm(clinical, "Placebo", "direct"),
                     lecanemab = pull_arm(clinical, "Lecanemab", "direct"),
                     etalanetug_gain = pull_arm(effects, "Double", "gain"),
                     sitagliptin_gain = pull_arm(effects, "Triple", "gain"))
table2$contrast <- table2$placebo - table2$lecanemab
table2 <- table2[, c("mapping","plaque","tissue_tau","inflammation","placebo",
                     "lecanemab","contrast","etalanetug_gain","sitagliptin_gain")]
write.csv(table2, file.path(directory,"table2_mapping_comparison.csv"), row.names = FALSE)
