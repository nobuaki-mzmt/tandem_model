# Tandem model reproducibility revision

December 26, 2026. Companion to nobuaki-mzmt/tandem_model at e0622c7e70f9ec556107293d3bdf5b94b9f64c66. This directory runs independently of the numbered scripts in code/. Keep the repository data in place. No old caches, deleted parameter files, global R objects or video files are needed.

## Reproduce on Windows

Run the commands below from the repository root in PowerShell. Use R 4.5.2 with renv installed in the user library. The [root setup](../README.md#reproduce-the-revised-analysis) covers both workflows. The optional revision.lock pins the same 74 versions needed here. For this smaller environment, choose an unused sibling directory.

~~~powershell
$r = "C:/Program Files/R/R-4.5.2/bin/Rscript.exe"
New-Item -ItemType Directory ../tandem-env/library -ErrorAction Stop
& $r --vanilla -e 'renv::restore(project=normalizePath("../tandem-env"), library=normalizePath("../tandem-env/library"), lockfile=normalizePath("repro/revision.lock"), prompt=FALSE)'
~~~

Choose a new output directory for each run.

~~~powershell
./repro/reproduce.ps1 -Mode cached -Library ../tandem-env/library -Output ../tandem-cached -Verify
./repro/reproduce.ps1 -Mode full -Library ../tandem-env/library -Output ../tandem-full -Verify
~~~

Omit -Library to use the checkout's existing Windows renv library if available. The repository defaults to the parent of this script's folder. Use -Repo to select another checkout. Add -Pilot with the path to the external coordination directory containing transfer_scores.csv to compare the December pilot. The pilot is optional.

Results go in tables/ with a sibling checksums.csv. The -Verify switch checks every generated CSV against SHA256SUMS.txt and fails on missing, extra or changed tables. Expect 18 cached or 29 full tables, plus one with -Pilot. The reference tables are in verified/. Git preserves exact bytes under repro/ because the cached grid fingerprints its sources.

Cached mode uses base R, lme4 and car. Full mode also needs arrow, tidyselect and a C++17 compiler. The script looks for Rtools45 then Rtools44 when CXX is unset. Tests used standalone g++ 13.3.0 from Rtools44. Use -Rscript and -Compiler to override executable paths.

Cached mode verifies input and source hashes against full/grid.rds and recalculates parameter selection, uncertainty, primary paths, empirical analyses, tests and diagnostics. If checkout line endings or serialized inputs change, rebuild with full mode. Full mode runs synthetic tests, fits every grid, checks the distributed upstream inputs, and adds body-length, correction and posture diagnostics. Each stage runs in a separate Rscript --vanilla process. The grid is computed from the distributed standardized trajectories. format_trajectory.R independently reconstructs the numeric inputs in memory and fails if they disagree. Original tracking and video-to-Feather conversion are outside this boundary.

## Result map

| Script | Outputs and definitions |
|---|---|
| source.R, build.R, lengths.R, grid.cpp | recordings.csv has one row per recording, actual time span, sample count times 0.2 s, source, normalization, corrections, valid fraction, bout and interval counts. inputs.csv holds input fingerprints. pair_lengths.csv reports the 2019 alternative. |
| format_trajectory.R, corrections.R | provenance.csv compares seven upstream files with their standardized versions before focal-species filtering. roles.csv, roles_by_5min.csv, interpolation.csv and source_lengths.csv document manual edits and original measurements. |
| interaction_analysis.R | empirical.csv reports both interval masks at 0.20 BL per step. angles.csv stores recording-state summaries. motion.csv uses identical scored intervals across measured and reconstructed paths. matched.csv applies the 5 Hz filter decay at 2.5 Hz. |
| model_fit.R | scores.csv holds each recording and rule. medians.csv and by_study.csv summarize these. transfer_intervals.csv and bootstrap_counts.rds give uncertainty and resampling weights in recordings.csv order. |
| statistics.R | paired_tests.csv, pause_sign_test.csv, turns.csv, distance_lmm.csv, angle_lmm.csv, wins.csv, wins_study.csv and diagnostics.pdf. Wins count strictly smaller link errors than filter errors. |
| posture.R | rates.csv, rate_medians.csv and matched_10hz.csv compare 5 and 10 Hz on the same 90 recordings from 2025. landmarks.csv and landmark_means.csv summarize event profiles. straight_spacing.csv and posture.pdf are exploratory checks. |
| test.R, pilot.R | Synthetic boundary, held-out identity and R/C++ agreement tests. Optional pilot_match.csv reports the maximum change in each fitted position error. |

## Measurement and models

One unit is a solo recording or pair. The primary analysis includes 60 solos and 77 pairs. No recording is joined to another. Inputs must be finite, sorted after loading, and uniformly spaced. Irregular times fail validation. A solo frame always qualifies. Both endpoints of a pair displacement must be strictly below 2 BL separation in the same continuous bout. Both empirical and primary model analyses include all eligible frames and intervals from the start of each recording and after reunions. Only the historical pilot check (pilot_window) omits the first ten samples of each bout at 5 Hz. A turn requires two consecutive steps at or above the cutoff for the corresponding landmark.

Distance ratio is rear/front. Turn ratio is front/rear. Low motion means displacement strictly below 0.20 BL per 0.2 s, equivalent to 1 BL/s. The contrast is front alone moving minus rear alone moving as fractions of eligible intervals. The direction is identical to rear alone low minus front alone low. Two-sided one-sample t tests use one contrast per recording against zero, and ratios against one. These are unadjusted diagnostic tests. The two-sided exact sign test counts positive and negative recording contrasts, excluding ties.

Angular rotation is the absolute wrapped axis change in radians. Mean turns, bearing errors and headings also use radians. The 1% asymmetric-state screen applies only to the angular model and uses eligible intervals. The model is rotation_rad ~ state + (1|id) on recording-state means. Distance uses ratio ~ species + context + (1|study) for comparability with the historical analysis. There are only three studies and solo recordings come from one study. Treat the study random effect cautiously. The data do not independently identify study and context across all sources.

All rules start at the first front point. The filter closes a fraction lambda of the remaining gap per update. Delay uses linear interpolation of the measured front path, clamping to its initial point. The link projects the previous rear onto a circle about the current front, using the negative x direction for a zero separation tie. Model states run through separations unless explicitly reset. The initial state is never imported from the measured rear. Position error is sqrt(mean(dx^2 + dy^2)). Vector error uses differences of those errors at adjacent eligible times. Both are in BL. Bearing errors exclude undefined axes.

The 101-point grids span 0 to 1 for lambda, 0 to 2 seconds for delay and 0 to 2 BL for length. Minimize the unweighted mean of recording position RMSEs. The first minimum wins. Vector error is evaluated at the position optimum. Cross uses the other context within species. Within excludes the target from the same context and species. Loss is cross minus within. Bootstrap intervals use 1,000 draws with seed 261226, resampling recordings within species, context and study, preserving study sizes. Each draw recalibrates all rules and leaves every copy of the test ID out of its own training set. The estimand is the median paired difference. These intervals assume independent recordings within strata and do not establish equivalence.

Sensitivity scenarios refit after resetting at each bout, reproducing the pilot window, retaining later bouts only, changing 2019 lengths or subsampling at 2.5 Hz. Later bouts use the original solo references and exclude pairs without usable later bouts. The 10 Hz check is limited to the 2025 input files. At new sample intervals h the matched lambda is 1 - (1 - lambda)^(h/0.2). Displacement errors at different frequencies cover different durations.

## Source decisions

2019 Science Advances inputs are the distributed ant-termite RData files. The manual edits were confirmed by N. Mizumoto on December 26, 2026. Reverse the two role columns throughout R. speratus 168-170518-1. For C. formosanus 172-170703-4 replace only the follower position at frame 111522 by the average of frames 111521 and 111523 before downsampling. The diagnostic projects the original leader-minus-follower axis onto midpoint displacement over in-range 5 Hz intervals with midpoint displacement at least 0.55 mm. It checks spatial roles, without assigning sex.

The local body-length.txt table yields 8.887655 and 5.501865 mm from PixelPerAnt / PixelPerMM averaged over individuals. Baseline uses 8.89 and 5.50 mm. The alternative matches both measurements to each recording by date, colony and run. The likely upstream source is Valentini et al. (2020), doi 10.7554/eLife.55395, Figshare 10.6084/m9.figshare.9786260. File identity with that external archive has not been independently confirmed.

2021 Proceedings B uses the supplied Florida R object and mean pair length, retaining only C. formosanus. 2025 JRSI uses distributed Feather data, head to abdominal tip mean at 5 Hz for solos and the pair mean of head-center plus center-tip lengths averaged at input rate for pairs. Treat stored frame indices as 30 Hz. A 15-minute record contains 27,000 or approximately 26,976 samples, consistent with this clock even where the camera captured at 60 fps. Do not divide the stored indices by 60 again. Original camera settings, arena metadata and any upstream tracking corrections need source records for verification.

## Exploratory posture checks

Female center displacement defines turns of at least π/4 radians or straight changes of at most π/18 radians across two successive 0.4 s vectors, each at least 0.2 BL. Keep a continuous in-range window from -1 to +1 s. Choose largest turns first and straight events chronologically. Enforce nonoverlap within each class. Orient displacements by the incoming direction and reflect turns to the same side. Use 0.2 and 0.4 s steps. Average events within pair before averaging pairs. Male head is a proxy only. These thresholds are exploratory. One pair had no qualifying turn. The four landmarks have not been verified against all source videos.

The separate spacing check uses three preceding steps with successive heading changes below π/18 radians, ending one interval before measuring separation. It uses 2025 records only. Speed bins are 0.5 BL/s wide with a final bin at 6 BL/s or above. Plots require five observations per recording per bin. Both close-pair selection and tracking error can influence this diagnostic.

The numbered workflow runs transfer entropy and the ant comparisons. See the [root instructions](../README.md#numbered-workflow) for their separate checks. This independent workflow does not validate TE, ant comparisons, BOID code or manuscript artwork.
