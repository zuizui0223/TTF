# Albano 2025: cross-GCM agreement of historical temperature residuals

2026-12-09 | exploratory source-only extension of draft PR #161 | source head `81dea39521784bb8160c99d7b8d576dce4764b48`

All 95 cells (47 NAM, 48 EUR) were joined by the original raster row/column
keys across WorldClim 1.4 modern 1960–1990 and three ~22 ka LGM GCMs. No
biological response, original exact GPS or individual identifiers were opened.
Independent JavaScript QR least-squares replay of the same 10 frozen latitude
block folds matched all six original R² and residual SD values to numerical
precision. The accompanying Python reproducer uses the existing frozen OLS
functions and validates the existing six receipts to absolute tolerance 1e-9.

This diagnostic was chosen after the three climate receipts existed. It is
exploratory, not an additional preregistered confirmation. No earlier gate
or frozen TTF-Q outcome is reopened.

| Metric | BIO1 temperature | BIO12 precipitation |
|---|---:|---:|
| CCSM4 OOF R² | 0.785775 | -0.914976 |
| MIROC-ESM OOF R² | 0.878728 | 0.476288 |
| MPI-ESM-P OOF R² | 0.851398 | 0.624921 |
| Residual Pearson r: CCSM4 vs MIROC | 0.917918 | 0.645215 |
| Residual Pearson r: CCSM4 vs MPI | 0.925490 | 0.546761 |
| Residual Pearson r: MIROC vs MPI | 0.861185 | 0.846177 |
| Three residual signs agree | 76/95 | 59/95 |
| Mean-of-three residual SD (°C or mm) | 3.343341 | 136.710278 |
| Ensemble residual variance / mean individual model residual variance | 0.933135 | 0.727731 |
| Within-fold centered residual r: CCSM4 vs MIROC | 0.850956 | 0.579852 |
| Within-fold centered residual r: CCSM4 vs MPI | 0.901505 | 0.373262 |
| Within-fold centered residual r: MIROC vs MPI | 0.825918 | 0.738369 |
| Within-fold centered sign agreement | 59/95 | 45/95 |
| Within-fold centered ensemble residual SD | 1.913351 | 71.800591 |

Within continents, unmodified temperature residual r ranges from 0.628–0.831
(NAM) to 0.927–0.978 (EUR); with fold mean removal, 0.502–0.725 and
0.851–0.952, respectively. Agreement is not uniform in space.
For precipitation, especially after fold centering, the two sensitivity
GCMs agree in NAM (r=0.936) but the primary CCSM4 agrees much less with
them (r=0.308 and 0.168). Report all models, not a favorable subset.

**Positive climate observation:** the historical temperature residual field
under the specified linear current-climate/geography prediction is shared
across these three reconstructions and remains correlated after removing
fold-level mean errors. This disfavors a wholly idiosyncratic single-GCM
error. Precipitation is less robust. Fold-centering uses heldout climate
values descriptively and is NOT an out-of-sample predictor.

**Limits:** shared modern baseline, downscaling, broad GCM physics,
spatial autocorrelation and common OLS misspecification may generate common
residuals. Three GCMs are not three independent biological replicates.
No statistical independence, causal historical mechanism, fitness effect,
adaptation, plasticity, genetic divergence or species-level transfer
is established. The original six-variable source contract is only partially
implemented (BIO1/BIO12); nonlinear spatial and independent cohort checks
are still required. The 44/50 Bontrager STOP and frozen main remain intact.

Replay: `python research/fresh_transplant/albano2025_cross_gcm_residual_agreement_v01.py --output /tmp/albano_agreement.json`.
The numerical values in this report are from the actual independent
JavaScript replay; the new Python implementation has not yet passed CI
at the time of this report.
