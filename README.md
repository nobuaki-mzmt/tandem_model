# README

## Article Information

This repository provides access to the data and source code used for the manuscript  
**Body-like coordination emerges in paired termite locomotion**  
**Nobuaki Mizumoto, Sayomi Kamimoto**  
**Paper DOI:** [TBA](XXX)

This study compares the movement coordination between different body parts of single termites and that between leader and followers of paired tandem running, using both empicrical data analysis and mathematical modeling. This repository includes R/C++ scripts for the data and model analysis.  

## Reproduce the revised analysis

Open tandem_model.Rproj in R 4.5.2. On a fresh checkout, run these commands in the project R console to restore the root renv.lock and check the library.

```r
renv::restore()
renv::status()
```

The root lock covers the revised analysis and the original code/ scripts. Dependency discovery excludes the upstream R scripts in data_raw/LDtandem/scripts/. The [smaller environment](./repro/README.md) is optional for running only the revised analysis.

Run these commands from the repository root in PowerShell. Choose unused output directories. Full mode requires a C++17 compiler. Tests used g++ 13.3.0 from Rtools44.

```powershell
./repro/reproduce.ps1 -Mode cached -Output ../tandem-cached -Verify
./repro/reproduce.ps1 -Mode full -Output ../tandem-full -Verify
```

Cached mode reuses the fitted grid. Full mode rebuilds it, tests the R and C++ implementations and checks seven source conversions. Both use the data in this checkout. See the [verification record](./repro/CHECKS.md) for results and limitations. The original scripts and outputs remain available for historical analyses.

## Table of Contents

- `README.md`: this file
- [code](./code): R and C++ scripts for trajectory simulation and analysis.
  - `source.R`: shared labels, geometry and trajectory preparation. Each analysis script loads its own packages.
  - [format_trajectory.R](./code/format_trajectory.R) rebuilds standardized trajectories and distance summaries.
  - `interaction_analysis.R`: R scripts for empirical comparison of movement trajectories.
  - `model_fit.R`: R scripts for model fitting and simulations.
  - `model_plot.R`: R scripts for analysis on the model generated datasets.
  - `model.cpp`: C++ scripts for core part of simulations.
  - `trajectory_example.R`: R scripts for trajectory visualization. Generates data for [trajectory_visualization](./trajectory_visualization)
- [data_raw](./data_raw): raw trajectory data from published studies.
  - `ant-termite/`: tandem running data from Mizumoto et al. (2021, *iScience*), incorporating data from Mizumoto & Dobata (2019, *Science Advances*) and Valentine et al. (2020, *eLife*). Includes *Reticulitermes speratus*, *Coptotermes formosanus*, *Temnothorax rugatulus*, and *Diacamma* sp.
  - `Florida/`: tandem running data from Mizumoto et al. (2024, *Behavioral Ecology*), incorporating data from Mizumoto et al. (2019, *Journal of Animal Behavior*) and Mizumoto et al. (2021, *Proceedings of the Royal Society B*). Includes *C. formosanus* and *C. gestroi*.
  - `Mizumoto-Reiter-2025/`: tandem running data from Mizumoto & Reiter (2025, *Journal of the Royal Society Interface*). Includes *R. speratus* and *C. formosanus*.
  - `solo/`: solo posture data from Mizumoto & Reiter (2025, *Journal of the Royal Society Interface*). Includes *R. speratus* and *C. formosanus*.
- [data_fmt](./data_fmt): processed datasets derived from raw data or simulations.
  - `stan_traj/` contains standardized trajectories from [data_raw](./data_raw). Each file contains two data frames.
    - `df_tra`: trajectory data with columns `name` (video ID), `time` (s; 0.2 s intervals), `x0`, `y0` (leader position), `x1`, `y1` (follower position).
    - `df_ind`: individual body length data with columns `name` (video ID), `bodyLength0` (leader), `bodyLength1` (follower).
  - The original `dis_comp.rda` contains three distance summaries. Rebuild these for the revised interval rule described below.
    - `df_solo`: solo movement data with columns `video` (video ID), `head_dis_total` (total head displacement), `tip_dis_total` (total tip displacement), `species`.
    - `df_pair`: tandem pair data with columns `name` (video ID), `leader_dis_total`, `follower_dis_total`, `total_time`, `tandem_time`, `species`, `study`.
    - `df_tandem_ind`: individual posture of tandem running termites with columns `video` (video ID), `head_dis_total` (total head displacement), `tip_dis_total` (total tip displacement), `species`, and `role`.
  - `te_results.rda`, `te_results_lag.rda`, `te_pause_curve`: transfer entropy results. created in `interaction_analysis.R` saved separately due to computation time.
  - `sim_model_fit.rda`: Model fitted results, generated in `model_fit.R`. saved separately due to computation time.
- [trajectory_visualization](./trajectory_visualization): create the videos for visualizaion
  - `visualization.py`: Python script for generating videos overlaying trajectories, using csv inputs generated by code/`trajectory_example.R`
- [output](./output): store plot outputs and results of statistical analysis

## Rebuild trajectories and distance summaries

Run from the project R console with a new output directory. Sourcing the script defines the functions. The example keeps the distributed files in `data_fmt/` intact.

```r
source("code/format_trajectory.R")
format_trajectories("../tandem-formatted")
df_main <- data_prep("../tandem-formatted/stan_traj")
load("../tandem-formatted/dis_comp.rda")
```

The formatter writes 14 standardized files, including supplementary ant, Florida and individual posture data. `files.csv` maps each output to its trajectory source and gives recording and frame counts. `inputs.csv` records input paths and MD5 checksums, including the body-length table.

The 2019 conversion rounds species means from `body-length.txt` to two decimal places. It swaps roles throughout `168-170518-1` and interpolates only the follower at frame 111522 of `172-170703-4` from raw frames 111521 and 111523. The 2025 Feather indices use 30 Hz. Pair body lengths use the original sampling rate and solo lengths use the 5 Hz samples.

The rebuilt `dis_comp.rda` keeps distances in the original coordinate units. Pair totals include only steps with both endpoints below 2 BL separation, without model warm-up. The original summary also counted steps returning into range. Solo and individual posture totals cover their full recordings. All three tables report eligible interval counts. Pair durations count samples times 0.2 s, and `strict` flags recordings above 75% in range.

Run `source("tests/format_trajectory.R")` to rebuild in a temporary directory and check all 14 files and the 137 focal distance ratios and interval counts. R serialization can change file hashes even when the loaded objects match. Cached mode expects the distributed files. Use full mode if rebuilding the grid from regenerated files in a separate checkout.

## Check trajectory preparation

From the project R console, run `source("tests/source.R")` to compare all 137 recordings with the verified implementation. This check reads the standardized files and writes no outputs.

`data_prep()` in `code/source.R` returns one row per frame, with coordinates in mean body lengths (BL). Group by `name` before calculating lags or leads. Each recording is sorted by time at 0.2 s intervals.

| Column | Meaning |
|---|---|
| `study` | Source study from the recording metadata |
| `tandem` | Valid frame. All solo frames qualify. Pair separation must be strictly below 2 BL. |
| `bout` | Continuous valid bout number within a recording, or zero outside a bout |
| `interval` | Both endpoints of the step ending here are valid |
| `scored` | Current and ten preceding frames are valid, giving a two-second warm-up |
| `scored_interval` | Both endpoints of the step are scored |
| `strict` | More than 75% of the recording's frames are valid |

## Citation

TBA

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Contact

Nobuaki Mizumoto: <nzm0095@auburn.edu>
