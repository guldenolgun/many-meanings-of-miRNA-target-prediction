# Run from the repository root: Rscript run_all.R
# Optional arguments: figure2, cross_axis, appraisal, figure3, targeted, validate.
# Each script runs in a separate environment to prevent variable conflicts.
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(".", mustWork=TRUE)
data_dir <- file.path(root, "data")
output_dir <- file.path(root, "outputs")
if (!file.exists(file.path(root, "scripts", "00_validate_inputs.R"))) {
  stop("Run this script from the repository root (the folder containing run_all.R).")
}
dir.create(output_dir, showWarnings=FALSE, recursive=TRUE)
steps <- c(figure2="01_figure2.R", cross_axis="02_cross_axis.R",
           appraisal="03_claim_specific_appraisal.R", figure3="04_figure3.R",
           targeted="05_targeted_analyses.R")
if (length(args)==0L) args <- names(steps)
if (!all(args %in% c(names(steps), "validate"))) stop("Unknown step: ", paste(setdiff(args,c(names(steps),"validate")),collapse=", "))
run_step <- function(script) {
  message("Running ", script)
  env <- new.env(parent=globalenv())
  env$data_dir <- data_dir
  env$output_dir <- output_dir
  source(file.path(root,"scripts",script), local=env, encoding="UTF-8", keep.source=FALSE)
  invisible(NULL)
}
run_step("00_validate_inputs.R")
if (any(args %in% c("figure2","figure3","targeted")) && !capabilities("tiff")) {
  stop("This R build does not support TIFF graphics. Use a TIFF-enabled R installation.")
}
for (name in unique(args[args!="validate"])) run_step(steps[[name]])
writeLines(capture.output(sessionInfo()),file.path(output_dir,"sessionInfo.txt"))
message("Finished. Outputs: ",output_dir)
