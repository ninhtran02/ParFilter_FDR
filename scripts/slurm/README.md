# Running the simulations with Slurm

The simulation drivers can be run directly with `Rscript` or on a Slurm cluster. The supplied job scripts retain the original single-task, 5 GB memory and 24- or 48-hour walltime requests. Adapt these requests to the cluster's limits.

## 1. Setup

Copy or clone the repository onto the cluster and `cd` to its root. The job scripts use `SLURM_SUBMIT_DIR`, so submit them **from the repository root**, not from a Slurm subdirectory.

The job scripts default to loading the original Spartan modules (`foss/2022a`, `R/4.2.2`; additionally `Python/3.10.4` for cPCH). On another cluster, configure R and the dependencies yourself and set:

```bash
export PARFILTER_LOAD_MODULES=0
```

If needed, configure a writable personal R library through `R_LIBS_USER`. Install/check packages on the login node using the [environment guide](../../environment/README.md). For cPCH, also set `RETICULATE_PYTHON` and `CPCH_DIR` to the configured Python executable and external code directory before submitting.

## 2. Parameter indices

Every job takes the following four positional integer arguments:

| Argument | Index range | Values |
| --- | --- | --- |
| Covariate setting | 1–3 | 0, 1.5, 3 |
| Signal strength | 1–5 | 0.70, 0.72, 0.74, 0.76, 0.78 |
| Replicability configuration | See below | Ordered pair `(u,n)` |
| Batch | 1–50 | Independent RNG batches, seeded by the driver |

The `(u,n)` lists are indexed in the following order:

| Experiment | Replicability configurations in index order |
| --- | --- |
| Baseline, dependence, cPCH, lambda sensitivity | (2,3), (2,4), (3,4), (2,5), (2,2), (3,3), (4,4), (5,5) |
| Alternative independence | (2,3), (2,4), (2,5), (3,5), (2,2), (3,3), (4,4), (5,5) |
| K sensitivity | (2,2), (3,3), (4,4), (5,5) |
| Eta sensitivity | (2,3), (2,4), (3,4), (2,5) |

The dependence job accepts an optional fifth argument `rho`, defaulting to `-0.8` as specified in Appendix F.3. Separate correlation settings are written to distinct output folders.

Each of 50 batches runs 20 repetitions by default, for a total of 1,000 repetitions per parameter combination. This matches the manuscript's stated repetition count. The originally supplied drivers used 10 repetitions per batch for alternative independence and 40 for K and lambda sensitivity. To reproduce those original batch settings instead, set `PARFILTER_NSIMS=10` or `PARFILTER_NSIMS=40`, respectively. The batch count that generated the archived figures cannot be established from the figures alone. Use a separate `PARFILTER_OUTPUT_DIR` for runs with different repetition counts; do not combine their batches.

## 3. Submit one job first

```bash
mkdir -p logs/baseline
sbatch --output=logs/baseline/slurm-%j.out \
  scripts/slurm/baseline/simulate_baseline.slurm 1 1 1 1
```

For a one-replicate execution check, keep the output separate:

```bash
PARFILTER_NSIMS=1 PARFILTER_OUTPUT_DIR=generated/smoke \
  sbatch --output=logs/baseline/slurm-%j.out \
  scripts/slurm/baseline/simulate_baseline.slurm 1 1 1 1
```

Check the job log for errors and confirm that a `.RD` file was created. Do not treat an execution check as a reproduction of a manuscript figure.

## 4. Submit the full grid

The `submit_*.sh` helpers print their commands by default; they submit jobs only when `--submit` is supplied. A full grid contains 6,000 jobs for eight replicability settings or 3,000 jobs for four settings. Check your cluster's submission and fair-share limits before launching the full grid. You can restrict the loops in a helper to a smaller set of indices if needed.

```bash
# Preview commands without submitting jobs:
bash scripts/slurm/baseline/submit_baseline.sh | head
# Submit the complete baseline grid:
bash scripts/slurm/baseline/submit_baseline.sh --submit
```

| Experiment | Full-grid helper (append `--submit` to submit) |
| --- | --- |
| Baseline | `bash scripts/slurm/baseline/submit_baseline.sh` |
| Alternative independence | `bash scripts/slurm/additional_independence/submit_additional_independence.sh` |
| Dependence | `bash scripts/slurm/dependence/submit_dependence.sh` |
| cPCH | `bash scripts/slurm/cpch/submit_cpch.sh` |
| K sensitivity | `bash scripts/slurm/K_sensitivity/submit_K_sensitivity.sh` |
| Eta sensitivity | `bash scripts/slurm/eta_sensitivity/submit_eta_sensitivity.sh` |
| Lambda sensitivity | `bash scripts/slurm/lambda_sensitivity/submit_lambda_sensitivity.sh` |

For dependence, a different `rho` can be supplied after `--submit`, e.g. `bash scripts/slurm/dependence/submit_dependence.sh --submit -0.8`.

Monitor with `squeue -u "$USER"`. Job logs are written under `logs/` by the helpers. If any job fails, inspect the error and resubmit that batch after resolving the cause. Do not ignore failed competitor fits or interpret them as zero rejections.

## 5. Plot results

Once all 50 batches are available for each setting, run the corresponding script from `scripts/figures/`, from the repository root. For example:

```bash
Rscript --vanilla scripts/figures/baseline/plot_baseline.R
Rscript --vanilla scripts/figures/dependence/plot_dependence.R -0.8
```

If you set `PARFILTER_OUTPUT_DIR` for a simulation run, use the same value when plotting. New outputs are separate from the archived figures in `results/`. The plotting code expects a complete set of batch files for the specified grid.
