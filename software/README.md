# Source of the GitHub-only packages

The source of the two packages that are not on CRAN or PyPI, at the commits the pipeline was run with, so that the
pipeline can be installed even if the repositories change.

| File | Package | Commit | Installed by |
|---|---|---|---|
| `ihydro-e84440d5a41b45bd407597abb4b158bee22a26fd.tar.gz` | ihydro (R), github.com/p-schaefer/ihydro | e84440d | `renv.lock` (`setup.R`) |
| `LightGBMLSS-53e61a62554721ba33611aadccd1b7d165fb9e9f.tar.gz` | LightGBMLSS fork (Python), github.com/p-schaefer/LightGBMLSS, branch `publication-fixes` | 53e61a6 | `environment.yml` (`setup.R`) |

ihydro is archived on Zenodo (all versions: doi:10.5281/zenodo.25348875; release 0.2.3: doi:10.5281/zenodo.25348876).
The commit above is version 0.2.2.

`setup.R` installs both from GitHub. To install from these files instead:

```
# R
R CMD INSTALL software/ihydro-e84440d5a41b45bd407597abb4b158bee22a26fd.tar.gz
# Python, in the conda environment of environment.yml
pip install software/LightGBMLSS-53e61a62554721ba33611aadccd1b7d165fb9e9f.tar.gz
```
