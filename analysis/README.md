# Analysis guide

Run `python reproduce.py --figures` from the repository root. The runner isolates generated files from the reference CSVs and checks numerical differences using relative tolerance 1e-7 and absolute tolerance 1e-8.

| Script | Purpose |
| --- | --- |
| analysis.py | Load the histograms, calculate shape statistics and fit the winner and duration models. Called by checks.py and stress.py. |
| checks.py | Compute slopes, matched comparisons and transfer errors. |
| verify.py | Recompute the September board slope and audit the fitted likelihood and duration objective. |
| review.py | Verify the original 18 input chunks, calculate the skewness bound and compare matched dispersion ratios. |
| stress.py | Compare pooled forecasts, change moment weights and count lengths below the fitted delay. |
| profile_check.py | Distinguish positive fitted slopes from strictly increasing profiles. |
| landmarks.py | Verify the board counts and compare conditional results with all eligible games at moves 11 and 41. |
| landmark_reduce.py | Optional reduction of original extended histograms. See the [landmark data notes](../data/landmarks/). |
| figures.py | Render Figures 1–4. |

The logs in `build/` include the sample counts, fit checks, sensitivity results and appendix bounds. The analysis uses aggregate counts. It does not estimate player-level uncertainty for the joint fits.

## Reading the tables

- A group is one month, one time control and one 200-point mean-rating band. A bin additionally specifies the signed rating gap.
- In bands.csv, win and length are drift coefficients per 1,000 rating points. Ratio is length divided by win. Delay and time scale are in plies. Upset and color use full moves.
- In transfer.csv and baseline_check.csv, M and S are absolute errors in the mean and standard deviation in plies. Weight each row by n. Joint uses the win-based drift, free estimates drift from duration and flat pools gaps.
- In checks.csv, slopes are in full moves per 100 rating points. In support_check.csv, strict counts games shorter than the joint delay even after allowing half a ply for rounding.
- In ratios.csv, the observed and predicted values compare the standard deviations of far and near rating-gap bins. Appendix B defines both choices of bins.
