# Verification record | 2026-12-27

The current verification covers all 60 solos and 77 pairs at 0.20 BL per step. Use README.md for commands and definitions.

## Reproduced

- Before this update, a separate restore into an empty library matched all 74 locked versions on R 4.5.2. renv copied 65 packages from cache and downloaded one binary. R supplied eight recommended packages. With this library, -Verify passed for cached mode without the pilot (17 CSVs) and full mode with the pilot (29 CSVs). Arrow reported missing optional tzdb support. No CSV changed.

- All 137 focal recordings, 1,221,984 frames. All seven source conversions agreed exactly on timestamps, coordinates and lengths. The 2019 recordings include pre-tandem periods and some stored durations exceed one hour. The maximum stored duration is 6,526.8 s. Elapsed time alone cannot establish why the file is longer.
- With the optional pilot, full mode produces 30 CSV files and cached mode produces 19. PDF metadata can vary by run. Repeated clean processes used the same installed packages and checkout.
- The R and C++ tests passed 2,424 comparisons covering straight, turning, stopping and stationary paths, a separation at exactly 2 BL, and both reset options. With the original two-second exclusion for the pilot check only, pilot position errors agree to 5.2e-15 BL or better for every model, recording and calibration. The legacy root-sum-of-squares cache is excluded.
- The original species means are reproducible from 34 and 40 measurements. All 37 pairs have two matched measurements. Using their own lengths changes one displacement comparison.
- The previously disputed C. formosanus solo angular statistic is 646.114 at 0.20 BL per interval. This does not reproduce 356. Pair statistics change under corrected endpoint and exclusion rules.

## Effect of analysis choices

| Pair comparison | N | Link beats filter on position | Link beats filter on displacement |
|---|---:|---:|---:|
| Primary 5 Hz | 77 | 74 | 62 |
| Pair-specific 2019 lengths | 77 | 74 | 63 |
| Reset each bout | 77 | 73 | 54 |
| Historical pilot window | 77 | 76 | 61 |
| After the first bout | 76 | 73 | 61 |
| Refit at 2.5 Hz | 77 | 74 | 74 |

Displacement at 2.5 Hz covers twice the time of a 5 Hz step. The 2019 C. formosanus subset has 7/17 displacement wins at 5 Hz with species lengths and 8/17 with pair lengths. A strong spatial match does not guarantee a dynamic match.

| Solo to pair, link | Median position RMSE (BL) | Median excess vs other-pair calibration (BL) | 95% bootstrap interval for excess |
|---|---:|---:|---:|
| C. formosanus | 0.3063 | 0.0000 | -0.0012 to 0.0046 |
| R. speratus | 0.2966 | 0.0004 | -0.0012 to 0.0067 |

The grid selects 0.92 BL on solos in both species. The intervals measure sampling uncertainty under the stated resampling assumptions. No equivalence margin was imposed.

## Open evidence

- Confirm arena details, colony and repeated-identity relationships, camera metadata and source-video orientation from original records. The 2025 profiles include 2,884 turns in 29 pairs. Rspe_55_FM_460_5 supplied straight events only. Do not infer actual antennal contact from the male head.
- The 0.20 BL threshold follows Fig. 2A. Its biological interpretation remains subject to tracking precision.
- Confirm upstream dataset licensing and accession. A restore without a package cache remains untested. Publication panels, video and manuscript cross-checks remain outside this code run.
