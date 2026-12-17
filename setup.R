# One-time setup of the software the pipeline needs. Run from this folder:
#   Rscript setup.R            R packages of renv.lock into a private library (renv/library), the WhiteboxTools binary,
#                              and the conda environment of environment.yml if it does not exist yet
#   Rscript setup.R snapshot   (maintainers) write renv.lock: the packages the scripts use, at the versions installed
#                              in the current library (CRAN packages, and ihydro from GitHub)
# After setup, R started in this folder uses the private library (renv writes a .Rprofile that activates it).

if (!file.exists("config.yml")) stop("run setup.R from the publication folder")
repos <- c(CRAN = "https://cloud.r-project.org")
if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv", repos = repos)
mode <- commandArgs(trailingOnly = TRUE)[1]

# ---- Maintainers: write renv.lock -----------------------------------------------------------------------------
if (identical(mode, "snapshot")) {
  # dependencies are found by scanning the scripts (data/ and outputs/ are skipped through .renvignore)
  renv::snapshot(project = ".", lockfile = "renv.lock", library = .libPaths(), type = "implicit",
                 prompt = FALSE, force = TRUE)
  message("renv.lock written: ", length(renv::lockfile_read("renv.lock")$Packages), " packages")
  quit(save = "no")
}

# ---- 1. R and its packages ----------------------------------------------------------------------------------------
if (!file.exists("renv.lock")) stop("renv.lock not found")
lock <- renv::lockfile_read("renv.lock")
if (getRversion() < lock$R$Version) {
  stop("renv.lock was made with R ", lock$R$Version, "; this is R ", getRversion())
}
if (!file.exists(file.path("renv", "activate.R"))) {
  renv::init(project = ".", bare = TRUE, restart = FALSE)      # the private library and its .Rprofile
}
renv::restore(project = ".", lockfile = "renv.lock", prompt = FALSE)
renv::load(project = ".")
message("R packages: ", length(lock$Packages), " from renv.lock in ", renv::paths$library(project = "."))

# ---- 2. WhiteboxTools (used by ihydro and by step 02) ---------------------------------------------------------
if (!whitebox::check_whitebox_binary()) whitebox::install_whitebox()
message("WhiteboxTools: ", whitebox::wbt_version()[1])

# ---- 3. Python environment for the model steps --------------------------------------------------------------
env <- yaml::read_yaml("config.yml")$python_env
conda <- tryCatch(reticulate::conda_binary(), error = function(e) NULL)
if (is.null(conda)) {
  reticulate::install_miniconda()
  conda <- reticulate::conda_binary()
}
if (!env %in% reticulate::conda_list(conda = conda)$name) {
  message("creating the conda environment ", env, " from environment.yml")
  status <- system2(conda, c("env", "create", "-n", env, "-f", "environment.yml"))
  if (status != 0) stop("conda env create failed")
}

# The lightgbmlss commit in the environment should be the one environment.yml asks for
pinned <- sub(".*@", "", grep("LightGBMLSS", readLines("environment.yml"), value = TRUE))
check <- tempfile(fileext = ".py")
writeLines(c("import json, importlib.metadata as m",
             "info = json.loads(m.distribution('lightgbmlss').read_text('direct_url.json') or '{}')",
             "print(info.get('vcs_info', {}).get('commit_id', 'not installed from git'))"), check)
installed <- system2(reticulate::conda_python(env, conda = conda), check, stdout = TRUE)
if (!identical(installed, pinned)) {
  warning("lightgbmlss in ", env, " is ", installed, ", environment.yml pins ", pinned,
          ": recreate the environment (conda env remove -n ", env, ") and rerun setup.R")
}
message("Python environment ", env, ": lightgbmlss ", installed)
message("setup finished; run the pipeline from this folder with Rscript run.R")
