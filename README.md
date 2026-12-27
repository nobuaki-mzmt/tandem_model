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
  - `0_format_trajectory.R`: R scripts for formatting all trajectories.
  - `1_interaction_analysis.R`: R scripts for empirical comparison of movement trajectories.
  - `2_model_fit.R`: R scripts for model fitting and simulations.
  - `3_model_plot.R`: R scripts for analysis on the model generated datasets.
  - `2_model_simple.cpp`: C++ scripts for core part of simulations.
  - `4_trajectory_example.R`: R scripts for trajectory visualization. Generates data for [trajectory_visualization](./trajectory_visualization)
- [data_raw](./data_raw): raw trajectory data from published studies.
  - `ant-termite/`: tandem running data from Mizumoto et al. (2021, *iScience*), incorporating data from Mizumoto & Dobata (2019, *Science Advances*) and Valentine et al. (2020, *eLife*). Includes *Reticulitermes speratus*, *Coptotermes formosanus*, *Temnothorax rugatulus*, and *Diacamma* sp.
  - `Florida/`: tandem running data from Mizumoto et al. (2024, *Behavioral Ecology*), incorporating data from Mizumoto et al. (2019, *Journal of Animal Behavior*) and Mizumoto et al. (2021, *Proceedings of the Royal Society B*). Includes *C. formosanus* and *C. gestroi*.
  - `Mizumoto-Reiter-2025/`: tandem running data from Mizumoto & Reiter (2025, *Journal of the Royal Society Interface*). Includes *R. speratus* and *C. formosanus*.
  - `solo/`: solo posture data from Mizumoto & Reiter (2025, *Journal of the Royal Society Interface*). Includes *R. speratus* and *C. formosanus*.
- [data_fmt](./data_fmt): processed datasets derived from raw data or simulations.
  - stan_traj: standardized trajectory datasets generated from [data_raw](./data_raw) by `0_format_trajectory.R`. Files follow the naming convention `stan_trajectory_[study]_[genus]_[species].rda`. Each file contains two data frames:
    - `df_tra`: trajectory data with columns `name` (video ID), `time` (s; 0.2 s intervals), `x0`, `y0` (leader position), `x1`, `y1` (follower position).
    - `df_ind`: individual body length data with columns `name` (video ID), `bodyLength0` (leader), `bodyLength1` (follower).
  - `dis_comp.rda`: comparison of leader-follower and head-tip movement distances, created by `0_format_trajectory.R`. Contains two data frames:
    - `df_solo`: solo movement data with columns `video` (video ID), `head_dis_total` (total head displacement), `tip_dis_total` (total tip displacement), `species`.
    - `df_pair`: tandem pair data with columns `name` (video ID), `leader_dis_total`, `follower_dis_total`, `total_time`, `tandem_time`, `species`, `study`.
    - `df_tandem_ind`: individual posture of tandem running termites with columns `video` (video ID), `head_dis_total` (total head displacement), `tip_dis_total` (total tip displacement), `species`, and `role`.
  - `te_results.rda`, `te_results_lag.rda`, `te_pause_curve`: transfer entropy results. created in `1_interaction_analysis.R` saved separately due to computation time.
  - `sim_model_fit.rda`: Model fitted results, generated in `2_model_fit.R`. saved separately due to computation time.
- [trajectory_visualization](./trajectory_visualization): create the videos for visualizaion
  - `visualization.py`: Python script for generating videos overlaying trajectories, using csv inputs generated by code/`4_trajectory_example.R`
- [output](./output): store plot outputs and results of statistical analysis

## Empirical analysis

From the project R console, run `source("code/1_interaction_analysis.R")` for all 60 solos and 77 pairs at the historical cutoff of 0.20 BL per 0.2 s. Both cutoffs remain under consideration. To reproduce the sensitivity analyses, run all four combinations in separate R environments.

```r
for (strict in c(FALSE, TRUE)) {
  for (threshold in c(0.04, 0.20)) {
    options(tandem.strict = strict, tandem.cutoff = threshold)
    source("code/1_interaction_analysis.R", local = new.env())
  }
}
options(tandem.strict = NULL, tandem.cutoff = NULL)
```

Results go to separate folders such as `output/empirical_strict_0.04/`. Strict selection retains 71 pairs above 75% in range and all solos. Focal pair distances use the standardized tracks and both endpoints of each step. The script reads solo and supplementary summaries from `data_fmt/dis_comp.rda`. The empirical comparisons use all eligible intervals without model warm-up.

Turning angles require two consecutive eligible steps at or above the cutoff for that landmark. The turning ratio is anterior/posterior and the distance ratio is posterior/anterior. In `pause_counts.csv`, FT means only the front moved and TF means only the rear moved. The two-sided test uses one (FT − TF) / total contrast per recording. Only the axis rotation model excludes recordings with fewer than 1% asymmetric intervals. Rotation and mean turning angles are in degrees.

The historical transfer entropy section is disabled by default. Its cached results have not been validated for these selections.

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
