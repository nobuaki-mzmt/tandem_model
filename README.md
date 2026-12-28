# README

## Article Information

This repository provides access to the data and source code used for the manuscript  
**Body-like coordination emerges in paired termite locomotion**  
**Nobuaki Mizumoto, Sayomi Kamimoto**  
Paper DOI pending.

This study compares the movement coordination between different body parts of single termites and that between leaders and followers in tandem pairs using empirical data and mathematical modeling. This repository includes R/C++ scripts for the data and model analysis.

## Reproduce the revised analysis

Open tandem_model.Rproj in R 4.5.2. On a fresh checkout, run these commands in the project R console to restore the root renv.lock and check the library.

```r
renv::restore()
renv::status()
```

The numbered workflow requires Rcpp and a C++17 compiler (tested with g++ 13.3.0 from Rtools44 on Windows). The root lockfile covers the numbered scripts, SVG output and the independent analysis. See [video requirements](#video-overlays) for the optional Python step.

### Numbered workflow

Run from the repository root in a fresh working copy. The following R commands launch a separate R process for each script using the restored library. Step 0 regenerates the standardized files and distance summary. To use the distributed inputs, start at step 1. The model scripts compile step 3 automatically. The tests stop on a discrepancy.

```r
scripts <- c("code/0_format_trajectory.R", "tests/source.R",
             "code/1_interaction_analysis.R", "tests/interaction_analysis.R",
             "code/2_transfer_entropy.R", "tests/transfer_entropy.R",
             "code/4_model_fit.R", "tests/model_fit.R",
             "code/5_model_plot.R", "code/6_trajectory_example.R")
for (script in scripts) {
  message(script)
  stopifnot(system2(file.path(R.home("bin"), "Rscript"), script) == 0)
}
```

Look in `output/empirical`, `output/transfer_entropy`, `output/model_fit` and `output/model_analysis` for regenerated results. Each plot has an editable SVG alongside its PDF or PNG. Step 6 also writes the two trajectory examples and refreshes the CSV inputs for the videos. The older tracked plots and statistics directly under `output/` are historical and can differ from the revised results.

### Independent verification

The [repro workflow](./repro/README.md) independently checks the seven focal trajectory conversions, movement summaries and model benchmarks. It does not rebuild the main figures, ant comparison, TE or videos. Its smaller `revision.lock` is optional. Run these commands in PowerShell using unused output directories. Run cached mode on an untouched checkout before step 0, because serializing the same R objects can change file hashes. Full mode rebuilds the grid and checks the source conversions.

```powershell
./repro/reproduce.ps1 -Mode cached -Output ../tandem-cached -Verify
./repro/reproduce.ps1 -Mode full -Output ../tandem-full -Verify
```

See the [verification record](./repro/CHECKS.md) for the benchmark definitions and limitations. To check a regenerated numbered fit against the reference grid, use `tests/model_fit.R`.

### Video overlays

The two tracking CSVs and example renders are tracked under `trajectory_visualization/`. The original camera files are external. Supply `Cop_for_FM_220522_01_trim.mp4` and `Cop_for_F_220522_01_trim.mp4` at 2000 × 2000 pixels and 60 fps, with the same recording start as the tracking files. The CSV samples are at 5 Hz. The script interpolates positions onto the original frames. The endpoints define half-open windows of 397.8–408.6 s for the pair and 805.8–815.8 s for the solo.

Use Python with OpenCV, pandas and NumPy, plus FFmpeg with libx264 on the PATH. Tested with OpenCV 4.6.0, pandas 1.5.3 and NumPy 1.26.2. Run from the root, replacing the example directory with the folder containing the source videos.

```powershell
python trajectory_visualization/visualization.py --video-dir "D:/path/to/original_video"
```

The default input directory is `trajectory_visualization/original_video`. The default output directory is `output/video`. Each recording generates a full-size overlay and trajectory-only clip, 800 × 800 copies and a final frame. Expect 648 frames for the pair and 600 for the solo. This step generates the component clips for Video S1. The final edited montage is separate.

## Table of Contents

- `README.md`: this file
- [code](./code): R and C++ scripts for trajectory simulation and analysis.
  - `source.R`: shared labels, geometry and trajectory preparation. Each analysis script loads its own packages.
  - `0_format_trajectory.R`: R scripts for formatting all trajectories.
  - `1_interaction_analysis.R`: R scripts for empirical comparison of movement trajectories.
  - `2_transfer_entropy.R`: Directional effective transfer entropy within continuous bouts.
  - `3_model_simple.cpp`: C++ scripts for core part of simulations.
  - `4_model_fit.R`: R scripts for model fitting and simulations.
  - `5_model_plot.R`: R scripts for analysis on the model generated datasets.
  - `6_trajectory_example.R`: R scripts for trajectory visualization. Generates data for [trajectory_visualization](./trajectory_visualization)
- [data_raw](./data_raw): raw trajectory data from published studies.
  - `ant-termite/`: tandem running data from Mizumoto et al. (2021, *iScience*), incorporating data from Mizumoto & Dobata (2019, *Science Advances*) and Valentini et al. (2020, *eLife*). Includes *Reticulitermes speratus*, *Coptotermes formosanus*, *Temnothorax rugatulus*, and *Diacamma* sp.
  - `Florida/`: tandem running data from Mizumoto et al. (2024, *Behavioral Ecology*), incorporating data from Mizumoto et al. (2019, *Journal of Animal Behavior*) and Mizumoto et al. (2021, *Proceedings of the Royal Society B*). Includes *C. formosanus* and *C. gestroi*.
  - `Mizumoto-Reiter-2025/`: tandem running data from Mizumoto & Reiter (2025, *Journal of the Royal Society Interface*). Includes *R. speratus* and *C. formosanus*.
  - `solo/`: solo posture data from Mizumoto & Reiter (2025, *Journal of the Royal Society Interface*). Includes *R. speratus* and *C. formosanus*.
- [data_fmt](./data_fmt): processed datasets derived from raw data or simulations.
  - stan_traj: standardized trajectory datasets generated from [data_raw](./data_raw) by `0_format_trajectory.R`. Files follow the naming convention `stan_trajectory_[study]_[genus]_[species].rda`. Each file contains two data frames:
    - `df_tra`: trajectory data with columns `name` (video ID), `time` (s; 0.2 s intervals), `x0`, `y0` (leader position), `x1`, `y1` (follower position).
    - `df_ind`: individual body length data with columns `name` (video ID), `bodyLength0` (leader), `bodyLength1` (follower).
  - `dis_comp.rda`: comparison of leader-follower and head-tip movement distances, created by `0_format_trajectory.R`. Contains three data frames:
    - `df_solo`: solo movement data with columns `video` (video ID), `head_dis_total` (total head displacement), `tip_dis_total` (total tip displacement), `species`.
    - `df_pair`: tandem pair data with columns `name` (video ID), `leader_dis_total`, `follower_dis_total`, `total_time`, `tandem_time`, `species`, `study`.
    - `df_tandem_ind`: individual posture of tandem running termites with columns `video` (video ID), `head_dis_total` (total head displacement), `tip_dis_total` (total tip displacement), `species`, and `role`.
  - `te_results.rda`, `te_results_lag.rda`, `te_pause_curve.rda`: historical TE results. The original calculations are preserved in Git at `99475b0:code/1_interaction_analysis.R`.
  - `sim_model_fit.rda`: Historical fit cache. The numbered workflow recomputes position RMSE from the standardized trajectories.
- [trajectory_visualization](./trajectory_visualization): input coordinates and example videos
  - `visualization.py`: Python script for generating videos overlaying trajectories, using csv inputs generated by code/`6_trajectory_example.R`
- [output](./output): store plot outputs and results of statistical analysis

## Empirical analysis

Run the empirical analysis from the project R console. Results are written to `output/empirical/`. The second command compares these results with the independently generated reference tables.

```r
source("code/1_interaction_analysis.R")
source("tests/interaction_analysis.R")
```

All 60 solos and 77 pairs enter the analysis. Focal pair distances use the standardized tracks and require both endpoints of a step to be within 2 BL. The script reads solo and supplementary summaries from `data_fmt/dis_comp.rda`. Empirical comparisons use all eligible intervals without model warm-up.

A pause is a displacement below 0.20 BL per 0.2 s step, equivalent to a speed below 1 BL/s. Turning angles require two consecutive eligible steps at or above the cutoff for that landmark. Angles are in radians. The mean turning angle ratio is anterior/posterior (Figs. S2 and S7). Straightness (Figs. S1 and S6) and distance ratios are posterior/anterior.

In `pause_counts.csv`, FT means only the front moved and TF means only the rear moved. The two-sided t-test uses one (FT − TF) / total contrast per recording. The exact two-sided sign test in `pause_sign_test.csv` compares positive and negative contrasts, reporting ties separately. Only the axis rotation model excludes recordings with fewer than 1% asymmetric intervals.

## Transfer entropy

Run `source("code/2_transfer_entropy.R")` separately from the empirical script, followed by `source("tests/transfer_entropy.R")` to verify the results. Outputs go to `output/transfer_entropy/`. Each continuous bout longer than 600 s at 5 Hz contributes one estimate per direction and variable. Events remain separate. Average net effective TE (anterior to posterior minus posterior to anterior) across bouts within each recording before testing the mean against zero. The figure shows recordings, means and 95% t intervals. Tests are two-sided within each species and context. The Holm column adjusts across all variables and groups at each history length. There is no test comparing absolute TE between contexts.

Both histories are fixed at one sample. Each prediction is one step ahead (0.2 s). History length does not measure response delay. Each call uses Shannon effective TE in bits with 100 source resamples, a recorded seed and no internal bootstrap. Position and displacement use the package's 5th and 95th percentile cutoffs. Low motion is binary at <0.20 BL per step.

The heading series uses four quadrants plus a low-motion state. The turn series uses clockwise and counterclockwise rotation plus a state for intervals where either adjacent step is low motion. Both encodings preserve the time grid. With image coordinates increasing downwards, a positive cross product is clockwise. The script stops on an exactly collinear moving turn. No such turn occurred in the eligible data. Interpret these as joint movement states, since low motion contributes to both series.

## Model fitting and examples

Run these scripts from the project root with a C++ compiler available for Rcpp.

```r
source("code/4_model_fit.R")
source("tests/model_fit.R")
source("code/5_model_plot.R")
source("code/6_trajectory_example.R")
```

The reconstructed posterior starts at the first anterior position and continues through separations. Scoring includes every valid position and every step with two valid endpoints, including the start of each bout. The historical pilot in `repro/` has its own scoring window.

The fit in `output/model_fit/` uses the rounded mean of the individual optima (λ = 0.38) for figures. It reports the minimum of the mean RMSE curve separately. The test checks both position and displacement errors on the full grid. The recording summaries and comparisons in `output/model_analysis/` include the same pause contrast as the empirical analysis. Paired differences are model minus observed.

The last script writes two empirical trajectory plots in PDF and SVG formats to `output/` and regenerates the two video input CSVs in `trajectory_visualization/`.

## Check trajectory preparation

From the project R console, run `source("tests/source.R")` to compare all 137 recordings with the verified implementation. This check reads the standardized files and writes no outputs.

`data_prep()` in `code/source.R` returns one row per frame, with coordinates in mean body lengths (BL). Group by `name` before calculating lags or leads. Each recording is sorted by time at 0.2 s intervals.

| Column | Meaning |
|---|---|
| `study` | Source study from the recording metadata |
| `tandem` | Valid frame. All solo frames qualify. Pair separation must be strictly below 2 BL. |
| `bout` | Continuous valid bout number within a recording, or zero outside a bout |
| `interval` | Both endpoints of the step ending here are valid |

## Citation

TBA

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Contact

Nobuaki Mizumoto: <nzm0095@auburn.edu>
