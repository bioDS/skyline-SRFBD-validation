# Skyline SRFBD validation

This repository contains the validation code and results for the [ssRanges BEAST 2 package](https://github.com/bioDS/skyline-stratigraphic-ranges). It is based on the validations done for the sRanges package; see the [sRanges material](https://github.com/jugne/sRanges-material) repository.

Trees are simulated with a [fork of TreeSim](https://github.com/bioDS/TreeSim) (`TreeSim_2.4.tar.gz`, installed with `build_sim.sh`) that supports skyline diversification rates. Fossils are simulated with FossilSim 2.3.3.

## Results

The results of the two simulation studies are in the [runs](runs/) folder:

| Run | Study | Skyline intervals | Simulated trees | Inference template |
|-----|-------|-------------------|-----------------|--------------------|
| [`runs/run_27`](runs/run_27/) | Four interval | 4, equal length (start times 0, 1, 2, 3; origin 4) | 200 | [`templates/ssRanges_inference_template_clock_rate.xml`](templates/ssRanges_inference_template_clock_rate.xml) |
| [`runs/run_28`](runs/run_28/) | One interval (equivalent to constant rates) | 1 (start time 0; origin 4) | 200 | [`templates/ssRanges_inference_template_one_int_clock_rate.xml`](templates/ssRanges_inference_template_one_int_clock_rate.xml) |

Both runs were produced with `bash pipeline.sh two --clock`, which uses the clock rate templates. In these analyses the DNA and morphological clock rates are estimated (exponential priors, starting values drawn at random) and the origin is fixed at its true value of 4. Without `--clock`, the clock rates are fixed at 0.01 and the origin is estimated instead.

The validation plots and summary tables for each study are in [`runs/run_27/figures/`](runs/run_27/figures/) and [`runs/run_28/figures/`](runs/run_28/figures/).

### Coverage

`validation_plots.R` discards the first 10% of each chain as burn-in and leaves out replicates whose posterior ESS is below 625. This kept 163 of the 200 replicates in `run_27` and 164 in `run_28`; the excluded replicates are listed in `figures/ruv_removed_low_ess.txt`.

Percentage of retained replicates whose true value lies in the 95% HPD interval (from `figures/HPD_test.csv`):

| Parameter | run_27 (four intervals) | run_28 (one interval) |
|-----------|------------------------:|----------------------:|
| Diversification rate | 92.0, 98.2, 94.5, 92.0 | 92.7 |
| Turnover | 96.9, 96.9, 95.1, 95.1 | 95.7 |
| Sampling proportion | 96.3, 95.7, 95.1, 95.7 | 97.0 |
| Extant sampling probability | 92.6 | 96.3 |
| MRCA age | 96.9 | 97.0 |
| DNA clock rate | 95.7 | 95.7 |
| Morphological clock rate | 96.9 | 97.0 |

For four intervals, values are listed for intervals 1 to 4. The origin is fixed during inference, so its coverage of 100% is not informative. The data were simulated with both clock rates set to 0.01 rather than drawn from their priors, so the clock rate coverage is meaningful but their rank uniformity plots are not expected to be uniform.

### Contents of a run folder

| Path | Contents |
|------|----------|
| `true_rates.csv` | Parameter values used to simulate each tree, with the tree, interval times and number of stratigraphic ranges |
| `out`, `out_oriented` | The simulated trees |
| `simulation.RData` | R workspace saved by `simulate.R` |
| `sim/<i>/` | DNA and morphological data simulated for tree `i` |
| `inf/<i>/` | Inference XML (`ssRanges_inference.xml`), BEAST 2 log (`sRanges.42.log`) and state file for tree `i` |
| `slurm_logs/` | SLURM output for the inference, file-moving and plotting jobs |
| `figures/` | Coverage (QQ) plots, estimate plots, rank uniformity (ECDF) plots, summary tables and `validationPlotEnvironment.RData` |

The BEAST 2 tree files (`inf/<i>/sRanges.42.trees`) are not included because of their size (about 15 GB for the two runs, with several files over GitHub's 100 MB limit). `validation_plots.R` only uses the `.log` files.

### Simulation settings

For each tree, parameters are drawn independently for each skyline interval from:

- diversification rate ~ U(0.7, 0.9)
- turnover ~ U(0.2, 0.8)
- sampling proportion ~ U(0.2, 0.8)
- extant sampling probability ~ U(0.7, 1), one value per tree

The origin is fixed at 4, and both clock rates are 0.01. Simulations with fewer than 5 extant samples or more than 1000 nodes are rejected and redrawn.

## Reproducing the analyses

The pipeline runs on a SLURM cluster. Run it from the repository folder. To reproduce `run_27` and `run_28`:

```bash
bash pipeline.sh two --clock
```

This simulates and analyses 200 trees on four equal-length skyline intervals and 200 trees on one skyline interval, estimating the clock rates with the origin fixed. Each call creates new run folders numbered one above the highest existing `runs/run_NUM`, and records the run numbers, templates and settings in `runs/pipeline_runs.txt`.

The script finishes once the jobs are submitted; the SLURM jobs keep running afterwards. Check progress with `squeue -u $USER`.

### Modes

| Command | Analyses |
|---------|----------|
| `bash pipeline.sh two` | Four interval and one interval |
| `bash pipeline.sh` | Four interval, one interval, and a one interval comparison using the *sRanges* package (`templates/check_single_int.xml`) |
| `bash pipeline.sh both` | Four interval and one interval, each with fixed clock rates **and** with estimated clock rates (four runs) |
| `bash pipeline.sh four [template.xml]` | Four interval only, optionally with a different template |
| `bash pipeline.sh one [template.xml]` | One interval comparison only, using `templates/check_single_int.xml` or the template given |
| `bash pipeline.sh submit 27 28` | No simulation: submit inference and plotting again for existing runs |

### Options

Options can go anywhere on the command line.

| Option | Effect |
|--------|--------|
| `--clock` | Estimate clock rates with the origin fixed, using `templates/ssRanges_inference_template_clock_rate.xml` and `templates/ssRanges_inference_template_one_int_clock_rate.xml`. Applies to `all`, `two` and `four`; it has no effect with `one`, `both` or `submit`. |
| `--ntrees=N` | Simulate `N` trees instead of 200. |
| `--no-move` | Keep finished replicates in place instead of moving them (see below). |

Only one `pipeline.sh` can simulate in the folder at a time, because `simulate.R` picks the next run number. A second call stops with a message; use `both` to run the clock and no-clock analyses together.

### How the pipeline works

For each analysis, `pipeline.sh`:

1. runs `simulate.R`, which simulates the trees, fossils, DNA and morphological data, and writes an inference XML for each tree;
2. submits `run_BEAST_inferences.sh` as a SLURM array job (one task per tree), running BEAST 2 from `ssr.jar` with the package versions set in [`Intellij_module_versions`](Intellij_module_versions/);
3. submits a mover job (`auto_move.sh`) that checks every 10 minutes and moves finished replicate folders to `/mnt/crocodilian-conditioned-analysis`, leaving a symlink in `runs/run_NUM/inf/`. Unfinished or failed replicates stay in place. Turn this off with `--no-move`;
4. once the BEAST array and the mover have finished, submits `validation_plots.R`, which produces QQ plots and rank uniformity plots in the run's `figures/` folder. Clock rates are added to the plots automatically when they appear in the BEAST logs.

`simulate.R` uses four equal-length intervals by default; one interval analyses are run with `--times=0`. All analyses use the DNA and morphological simulation templates in the [templates](templates/) folder.

### Requirements and paths to change

- R 4.5.2 at `/usr/bin/Rscript`, with packages (including `ape`, `beastio` and `geiger`) in `~/Rlibs`. Use another R or library with `RSCRIPT=/path/to/Rscript PIPELINE_RLIBS=/path/to/library bash pipeline.sh ...`.
- FossilSim 2.3.3, loaded by `simulate.R` from `~/R/fossilsim_2.3.3`.
- `auto_move.sh` and `move_completed.sh` in the repository folder, unless `--no-move` is used.
- `wd` in `simulate.R` and `base_dir` in `validation_plots.R` point to the repository folder on the cluster.
- `beast_dir` in `simulate.R` points to the BEAST 2 executable used to simulate the sequence data.
- `JAVA` in `run_BEAST_inferences.sh` points to the Java installation used for inference.
- The mover job's time limit (`MOVER_TIME` in `pipeline.sh`, 7 days) must outlast the BEAST array; lower it if your partition's limit is shorter.


# AI use
Code was edited and documentation written by AI tools such as Claude and ChatGPT, and reviewed manually.
