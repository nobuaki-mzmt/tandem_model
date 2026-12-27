# Verification record | 2026-12-27

Base commit e0622c7. Integrated under repro/ without changing legacy analyses. Use README.md for commands and definitions.

## Reproduced

- In the clone, both modes matched all reference CSVs with the pilot. A separate restore into an empty library matched all 74 locked versions on R 4.5.2. renv copied 65 packages from cache and downloaded one binary. R supplied eight recommended packages. With this library, -Verify passed for cached mode without the pilot (17 CSVs) and full mode with the pilot (29 CSVs). Arrow reported missing optional tzdb support. No CSV changed.

- All 137 focal recordings, 1,221,984 frames. All seven source conversions agreed exactly on timestamps, coordinates and lengths. The 2019 recordings include pre-tandem periods and some stored durations exceed one hour. The maximum stored duration is 6,526.8 s. Elapsed time alone cannot establish why the file is longer.
- The clean full rerun reproduced all 29 reference CSV files byte for byte. The cached run reproduced its 18 common CSVs. PDF metadata can vary by run. Repeated clean processes used the same installed packages and checkout.
- The R and C++ tests passed 2,424 comparisons covering straight, turning, stopping and stationary paths, a separation at exactly 2 BL, and both reset options. Pilot position errors agree to 5.2e-15 BL or better for every model, recording and calibration. The legacy root-sum-of-squares cache is excluded.
- The original species means are reproducible from 34 and 40 measurements. All 37 pairs have two matched measurements. Using their own lengths leaves both overall model win counts unchanged.
- The previously disputed C. formosanus solo angular statistic is 646.114 at 0.20 BL per interval. The alternative 0.04 cutoff gives 853.878 with 19 eligible recordings. Neither yields 356. Pair statistics change under corrected endpoint and exclusion rules.

## Effect of analysis choices

| Pair comparison | N | Link beats filter on position | Link beats filter on displacement |
|---|---:|---:|---:|
| Primary 5 Hz | 77 | 76 | 61 |
| Above 75% in tandem | 71 | 70 | 57 |
| Pair-specific 2019 lengths | 77 | 76 | 61 |
| Reset each bout | 77 | 75 | 61 |
| Without warm-up | 77 | 74 | 62 |
| After the first bout | 76 | 75 | 60 |
| Refit at 2.5 Hz | 77 | 76 | 73 |

Displacement at 2.5 Hz covers twice the time of a 5 Hz step. The 2019 C. formosanus subset has only 8/17 displacement wins at 5 Hz under both length definitions. A strong spatial match does not guarantee a dynamic match.

| Solo to pair, link | Median position RMSE (BL) | Median excess vs other-pair calibration (BL) | 95% bootstrap interval for excess |
|---|---:|---:|---:|
| C. formosanus | 0.2850 | 0.0000 | -0.0021 to 0.0040 |
| R. speratus | 0.2836 | 0.0007 | -0.0011 to 0.0072 |

The grid selects 0.92 BL on solos in both species. The intervals measure sampling uncertainty under the stated resampling assumptions. No equivalence margin was imposed.

## Open evidence

- Confirm arena details, colony and repeated-identity relationships, camera metadata and source-video orientation from original records. The 2025 profiles include 2,884 turns in 29 pairs. Rspe_55_FM_460_5 supplied straight events only. Do not infer actual antennal contact from the male head.
- Independently calibrate tracking precision before selecting one low-motion threshold. Both alternatives give positive mean front-only minus rear-only motion fractions in each species and context.
- Confirm upstream dataset licensing and accession. A restore without a package cache remains untested. Publication panels, video and manuscript cross-checks remain outside this code run.
