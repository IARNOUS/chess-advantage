# Conditional fit and duration checks for November 2026

Run these commands after generating timing_fits.csv, from the results directory.

    python ../analysis/timing_profile.py ..
    python ../analysis/timing_scales.py ..

Both scripts require NumPy and the publication copy of analysis/timing.py.
Band codes in the files are lower edges, so 1000 denotes a midpoint of 1100.
All contrasts below refer to 39,206,375 decisive board games with a signed
gap in [−100, 100) and a last full move in 1–80.

## Conditional likelihood

At each of 304 pairs of start displacement s and drift variance q in each
of the 42 band–control cells, we refit the gap coefficient and all eight
ten-move intercepts. For each s we minimized the negative log likelihood
over q, and conversely for q. We retained grid points within 3.84146 units
of twice the minimum negative log likelihood for that cell, or 5.99146 for
pairs in the joint set. These conventional likelihood cutoffs measure
support on the fitted grid. Boundary parameters, coarse spacing, repeated
players, model misspecification and multiple cells preclude interpreting
the sets as calibrated 95% confidence intervals.

At 30 full moves per unit time, the 42 fitted coefficients, intercepts and
likelihoods reproduce the archived fits. The individual support sets omitted
s = 0 in 33 cells and q = 0 in 15. The latter were exactly the five controls
other than 1+0 at each of 1700, 1900 and 2100. One fitted s and 23 fitted q
values were zero. Three q sets contained zero alone on this grid. Neither
parameter's support reached its upper grid limit. All one-dimensional sets
were contiguous on the specified grids.

## Duration diagnostic

The conditional winner model leaves the distribution of lengths unspecified.
We separately checked what lengths the underlying undelayed diffusion would
imply without the empirical White intercepts. Let T be its first exit time
from [−1,1], starting at ±s with equal probability and unit Brownian variance
rate. The independent, game-specific drift has mean m = βx/2 and variance q,
where x is the signed cell mean rating gap in hundreds. If g(d,t) is the
zero-drift first-exit density at the upper boundary starting a distance d
from it, then with D = 1 + qt the total density over both exits is

    f(t|x) = sum over d in (1−s, 1+s) of
             g(d,t) exp[(q d² − m²t)/(2D)] cosh(md/D) / sqrt(D).

The two terms count both starting points even when s = 0. The Gaussian
integral over drift gives the exponential and the two exit directions give
the hyperbolic cosine. No further factor of two is required.

For a scale a in full moves per unit diffusion time we integrated over
((k−1)/a, k/a] for each k from 1 to 80. We divided each gap-specific
distribution by its mass through move 80 and then averaged using November
counts of the occupied move-by-gap cells. Each input gap contributes an
entire predicted length distribution. The observed move serves only to
index its recorded mean gap and count. Pooling the gaps across moves in
each signed bin changed no baseline cumulative probability by more than
0.00000057. Doubling the quadrature order from 8 to 16 changed baseline
cumulative probabilities by less than 0.000000000018. The zero-drift
centered-start check agreed with the independent survival series to 1e−11.

| Time scale | Constant core by 10 | Both components by 10 | Mean with both | Cells too high by 10 with both |
|---|---:|---:|---:|---:|
| 20 | 31.80% | 51.27% | 14.82 | 42 |
| 30 | 17.51% | 33.16% | 22.13 | 42 |
| 45 | 7.91% | 19.50% | 29.14 | 39 |
| Matched mean | 12.82% | 18.25% | 30.03 | 42 |
| Observed | 5.29% | 5.29% | 30.03 | — |

The constant core fixes s = q = 0. Both models were refitted at each fixed
scale. The matched-mean row holds all coefficients estimated at scale 30
fixed and changes the duration scale separately for each model and cell to
match that cell's observed mean through 80 within 1e−8 full moves. With both
components the required scales ranged from 26.3 to 260.7. Rescaling changes
the winner predictions for that model, so this is an in-sample shape check
only. Matching removes 53.5% of the excess probability by move 10 and leaves
12.96 percentage points unexplained. These calculations assess the specified
undelayed process. They do not evaluate every possible time transformation
or establish a behavioral mechanism.

## Output files

- timing_profile.csv gives all 12,768 candidate pairs, nuisance-adjusted
  deviances and joint support flags.
- timing_support.csv gives the 42 fitted cells, profile sets, margins,
  baseline durations and numerical checks.
- timing_duration.csv gives baseline empirical and implied probabilities and
  cumulative distributions by move, band and control.
- timing_scale_summary.csv gives eight pooled comparisons weighted by games.
- timing_scale_cells.csv gives all eight comparisons in each cell. The
  fit_nll column always refers to the conditional fit at fit_scale.
- timing_scale_duration.csv gives the eight pooled curves through move 80.
