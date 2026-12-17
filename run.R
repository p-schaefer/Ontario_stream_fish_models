# Runs the pipeline in this R session: the numbered steps in R/, in order. Each step skips the work it has already
# finished (done markers in data/interim/done/), so the pipeline can be stopped and run again at any time.
# The supporting analyses in R/support/ run only when named.
#   Rscript run.R              all steps (from this folder)
#   Rscript run.R 02 03        selected steps
#   Rscript run.R S01          a supporting analysis
# PUB_TEST=1 runs the steps on small test windows instead (config test_windows).
# PUB_DRAFT=1 runs a quick version of steps 06 to 10 for draft figures, into data/draft/.

source(file.path("R", "functions.R"))

steps <- sort(list.files("R", pattern = "^[0-9]{2}[a-z]?_.*[.]R$"))
support <- sort(list.files(file.path("R", "support"), pattern = "^S[0-9]{2}_.*[.]R$"))
selected <- commandArgs(trailingOnly = TRUE)
if (length(selected) > 0) {
  steps <- steps[sub("_.*", "", steps) %in% selected]
  support <- support[sub("_.*", "", support) %in% selected]
} else {
  support <- character(0)
}
if (pub_draft) steps <- steps[steps >= "06"]             # draft mode: steps 06 to 10
step_files <- c(file.path("R", steps), file.path("R", "support", support))
if (length(step_files) == 0) stop("no step matches: ", paste(selected, collapse = " "))

for (step_file in step_files) {
  message(format(Sys.time()), "  >>> ", step_file)
  source(step_file)
}
message(format(Sys.time()), "  steps finished: ", paste(sub("_.*", "", basename(step_files)), collapse = " "))
