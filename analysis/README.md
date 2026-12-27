# Analysis guide

Run `python reproduce.py --figures` from the repository root. The runner isolates generated files from the reference CSVs and checks numerical differences using relative tolerance 1e-7 and absolute tolerance 1e-8. See [numerical checks](NUMERICS.md) for the independent duration checks and differences from historical estimates.

| Script | Purpose |
| --- | --- |
| analysis.py | Self-contained model from the frozen scoring commit. Keep its dependencies unchanged. |
| challenge.py | [Historical sensitivities](CHALLENGES.md), independent point estimates, influence checks and model scores. |
| check_scoring.py | Run the frozen scorer on the four historical comparison months only. |
| historical.py | Load the histograms, calculate shape statistics and fit the winner and duration models. Called by checks.py and stress.py. |
| duration_fit.py | Profile the duration loss and solve for squared drift. |
| decimal_audit.py | Independently minimize the loss and check derived fields and published summaries. |
| checks.py | Compute slopes, matched comparisons and transfer errors. |
| verify.py | Recompute the September board slope and audit the fitted likelihood and duration objective. |
| review.py | Verify the original 18 input chunks, calculate the skewness bound and compare matched dispersion ratios. |
| stress.py | Compare pooled forecasts, change moment weights and count lengths below the fitted delay. |
| profile_check.py | Distinguish positive fitted slopes from strictly increasing profiles. |
| landmarks.py | Verify the board counts and compare conditional results with all eligible games at moves 11 and 41. |
| landmark_reduce.py | Optional reduction of original extended histograms. See the [landmark data notes](../data/landmarks/). |
| figures.py | Render article Figures 1–4 and supplementary Figures S1–S3. |
| mate_clock.py | Compare checkmate timing near 1100 before and after weighting for clock exits. Check support and calculate working errors. |
| endings.py | Checkmate, other win, fixed-weight comparisons, restricted horizon and censoring. |
| ending_reduce.py | Optional reduction from the historical extended histograms to data/endings/. |
| uncertainty.py | Rebuild unclustered influence estimates, audit favorite signs and count eligible games. |
| window_audit.py | Decompose the error from pooling controls before fitting window responses. |
| timing.py | Fit conditional winner models to November and score four earlier months. |
| timing_profile.py | Profile the conditional likelihood over the fitted parameter grid and compare the implied length distributions with the observed data. |
| timing_scales.py | Repeat at other time scales and after matching each group’s observed mean. See [duration diagnostics](TIMING_DIAGNOSTICS.md). |
| validate_timing.py | Compare with numerical integration and verify scores and the 80-point example. |
| timing_u.py | Predict timing slopes at fixed target move counts on mirrored raw gap bins. |
| move_profiles.py | Compare observed shares with fitted curves through moves 1–80. |
| drift_bootstrap.py | Optional September independent-game diagnostic. See [inference](../inference/). |

The logs in `build/` include the sample counts, fit checks, sensitivity results and appendix bounds. The analysis uses aggregate counts. It does not estimate player-level uncertainty for the joint fits.

## Reading the tables

- A group is one month, one time control and one 200-point mean-rating band. A bin additionally specifies the signed rating gap.
- In bands.csv, win and length are drift coefficients per 1,000 rating points. Ratio is length divided by win. Delay and time scale are in plies. Upset and color use full moves.
- In transfer.csv and baseline_check.csv, M and S are absolute errors in the mean and standard deviation in plies. Weight each row by n. Joint uses the win-based drift, free estimates drift from duration and flat pools gaps.
- In checks.csv, slopes are in full moves per 100 rating points. In support_check.csv, strict counts games shorter than the joint delay even after allowing half a ply for rounding.
- In ratios.csv, the observed and predicted values compare the standard deviations of far and near rating-gap bins. Supplementary Section C defines both choices of bins.

See the [mathematical specification](METHOD.md) and the [September audit](../inference/). In ending_slopes.csv, common_mate and common_other use identical full-board weights. The suffix se_independent applies only to unstandardized board, mate and other estimates. The conditional slope is change in White-win share per 100 points of gap. Its change between windows is then regressed on midpoint in hundreds. net_half uses (White wins − Black wins) / (2 × entrants).
