# Computational environment

The supplied simulation scripts were originally configured for R 4.2.2 on the University of Melbourne's Spartan HPC cluster. The archived `sessionInfo.txt` documents the original R version and operating environment, but does not contain the versions of all analysis packages. Exact historical package versions cannot be inferred from it.

## R packages

Run from the repository root:

```bash
Rscript --vanilla environment/check_packages.R --install
Rscript --vanilla environment/check_packages.R
```

The first command attempts to install missing packages using BiocManager (CRAN and Bioconductor repositories). The second verifies package availability and writes the installed versions and session information to `generated/environment/`. For older R/Bioconductor releases, install compatible package versions if a current release is unavailable. If the installation of a specific package fails, resolve it before running the relevant analysis. Package requirements are listed explicitly in `check_packages.R`.

A local R library can be configured through the standard `R_LIBS_USER` environment variable; no user-specific library path is required by the scripts.

## Python for cPCH (Appendix F.4 only)

The external implementation is available at https://github.com/biyonka/cpch. It is not bundled here. Install the authors' code and its lookup table, then configure a Python environment. For example, from the repository root:

```bash
mkdir -p external
git clone https://github.com/biyonka/cpch external/cpch
python3 -m venv .venv
.venv/bin/python -m pip install -r environment/requirements.txt
export RETICULATE_PYTHON="$PWD/.venv/bin/python"
export CPCH_DIR="$PWD/external/cpch"
```

The supplied `requirements.txt` is the archived Python package list; availability and compatibility depend on your Python version. Use the upstream installation instructions if the archived versions cannot be installed. The original Slurm launcher used Python 3.10.4. Record the external repository revision (`git -C external/cpch rev-parse HEAD`) and Python package versions (`.venv/bin/python -m pip freeze`) for a rerun. The original source revision is not recorded in the supplied archive.

The cPCH driver stages a job-local copy of the external code before removing unused `rpy2` import lines and loading the Python module via reticulate. R and Python random seeds are set explicitly for new runs. The archived results are retained unchanged; an identical historical Python Monte Carlo realization is not guaranteed.
