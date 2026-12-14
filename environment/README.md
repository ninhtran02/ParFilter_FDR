# Computational Environment

The simulations and real-data analyses were
implemented primarily in R.

## R Environment

The simulations were run on the University of
Melbourne's Spartan high-performance computing
cluster using R 4.2.2.

The R version and package information are recorded
in `sessionInfo.txt`.

## Python Environment

The cPCH comparisons in Appendix F.4 were
implemented using the authors' Python code,
accessed from R through the `reticulate` package.

The Python dependencies are recorded in
`requirements.txt`.

The cPCH implementation is available at:
https://github.com/biyonka/cpch

## Reproducibility

The simulation scripts specify the random seeds
used in the experiments.

The scripts for reproducing the results are
provided in the `simulations/` and
`real_data/` directories.
