# Conditional timing model

This analysis asks whether the signed rating gap has the same predictive weight at all game lengths. The response is the winner of a decisive board game given the observed final move. It estimates no distribution of lengths. All choices are retrospective.

## Reproduction

Run in a writeable working directory with Python 3.11+ and NumPy 2. Pass the repository root in place of ROOT. Keep the three scripts in one directory and use the same working directory throughout.

```sh
python timing.py ROOT
python validate_timing.py ROOT
python timing_u.py ROOT
```

The first command produces timing_fits.csv (November coefficients), timing_test.csv (per-group total negative log likelihoods) and timing_summary.csv (mean negative log likelihoods per target month and time control). The second checks the analytic expression against numerical Gaussian integration, checks the November score equations and recalculates all individual test losses. It also writes timing_illustration.csv with fitted probabilities for an 80-point favorite given a game ended at move 15 or 45, equally averaging favorite colors. The third writes timing_upsets.csv and timing_slopes.csv for the conditional reconstruction. Run `python move_profiles.py` from the same working directory for the figure data.

Optional timing-scale and evaluation-range sensitivities use these commands.

```sh
python timing.py ROOT --scale 20 --prefix early
python timing.py ROOT --scale 45 --prefix late
python timing.py ROOT --lo 11 --hi 50 --prefix narrow
python timing.py ROOT --lo 11 --hi 80 --prefix long
```

## Model and estimation

Take normalized absorbing boundaries −1 and +1 and unit Brownian noise, without the fitted opening delay. Let the starting position be ±s with equal probability, independent of drift V drawn once per game from a normal distribution with mean m and variance q. Use s in 0, 0.05, ..., 0.90 and q in {0, .025, .05, .10, .15, .20, .30, .40, .50, .65, .80, 1, 1.25, 1.5, 2, 3}. Put x equal to the average White-minus-Black rating gap in units of 100 points within the month, control, mean rating band, gap bin and exact full move, pooled over winners. Let m = βx/2. The data record an integer final full move M, the ceiling of half the number of plies. Evaluate the continuous-time odds at u = M/30. This approximates a recorded final move as a point in time and fixes the operational scale, which we vary in sensitivity checks. It does not estimate diffusion time from length dispersion.

The upper exit density under zero drift at distance d from the upper boundary is

$$g(d,u)=\frac{\pi}{4}\sum_{j=1}^\infty j\sin(j\pi d/2)e^{-j^2\pi^2 u/8}.$$

The sine expansion follows by taking the outward probability flux of the absorbing heat kernel on an interval of width 2. For u below 0.2, the code uses an equivalent short-time image expansion for numerical accuracy. At drift V the density acquires a multiplicative factor exp(Vd−V²u/2). With D = 1+qu, averaging that factor gives

$$D^{-1/2}\exp[-m^2u/(2D)]\exp[(md+qd^2/2)/D].$$

The first two factors are common to both outcomes. Summing over the two starts gives

$$F(m)=\sum_{d=1\pm s}g(d,u)\exp[(md+qd^2/2)/D].$$

The log odds are calibrated as

$$\operatorname{logit} P(\mathrm{White}\mid M,x)=\alpha_{\lceil M/10\rceil}+\log F(m)-\log F(-m).$$

Each model has the same eight nuisance intercepts, allowing White's baseline to vary with length. The additive term is an empirical calibration outside the diffusion. At s = q = 0 the gap term is βx for all M. At s = 0, q > 0 it is βx/D. When q = 0, the early exits are dominated by the closer boundary and the term approaches βx(1−s) at short times. It tends to βx at long times. Random starting positions can therefore weaken a gap's influence on early outcomes while random drift can weaken its influence on later outcomes. These are possible statistical explanations. The two parameters cannot be read as measured starting disadvantages, blunder rates, or true skill variation.

Use the seven common mean-rating bands, all eight signed gap bins in [−100,100), and moves 1–80. The training data are 39,206,375 November 2026 games. We optimize grouped binomial log likelihood by Fisher scoring at each grid point per time control and mean-rating band. We compare a constant slope, drift variance alone, start variability alone, both, and eight unconstrained gap slopes by ten-move stratum. The choice of models and tuning grid is exploratory. Parameter estimates transfer without updates to four previously examined months, totaling 149,036,416 games. We weight each game equally for overall mean negative log likelihood, in natural log units. The comparison describes conditional winner probabilities after observing duration. It does not test pregame forecasting accuracy, nor the fit to the marginal duration distribution.

## Mirrored upset timing

For the outer bins [75,100) and [−100,−75), respectively, keep target counts by move, multiply them by predicted White and Black fractions, and form the expected final move conditional on each winner. In a gap bin with White-win probability p and White-win indicator Y,

$$E[M\mid Y=0]-E[M\mid Y=1]=-\frac{\operatorname{Cov}(M,Y)}{p(1-p)}=-\frac{\operatorname{Cov}(M,P(Y=1\mid M))}{p(1-p)}.$$

Use half the difference of these conditional contrasts between the positive and negative gap bins. Regress this balanced difference on band midpoint in hundreds of rating points with equal band weights. Compare the reconstructed slope with the slope measured using the same restricted sample. This uses the target distribution of moves and rating gaps, so it is a conditional reconstruction. Its sample restriction and weights differ from those of the main upset statistic.

## Results

| Model | Test log loss | Gain per million games in nats | Mean reconstructed slope | Mean absolute error in slope |
| --- | ---: | ---: | ---: | ---: |
| Constant gap coefficient | 0.68917041 | 0 | 0.00017 | 0.06758 |
| Random drift | 0.68916554 | 4.86 | 0.02965 | 0.03842 |
| Random start | 0.68915860 | 11.81 | 0.01524 | 0.05329 |
| Both | 0.68915224 | 18.17 | 0.05064 | 0.02101 |
| Separate gap slopes | 0.68915417 | 16.24 | 0.05947 | 0.01775 |

Observed mean mirrored slope was 0.06775 full moves per 100 rating points across the 24 month-control comparisons. Slopes and their absolute errors are equally averaged across comparisons. Both sources of variability together improved log loss over constant gap response in all 24 comparisons but by only 0.00001817 nats per game overall. Changing the unit from 30 to 20 or 45 moves preserved the direction in all 24. Restricting to moves 11–50 gave 22 improvements and a gain of 0.00000718 nats per game. The combined model reduced absolute error in the reconstructed upset slope versus the constant model in 23 of 24 comparisons. Free slopes captured that particular statistic more accurately on average. The differences across conditional models do not uniquely identify a human mechanism.

The time-scale sensitivity matters for interpretation. With 30 moves as the unit, all six training fits at midpoint 1100 selected s > 0 and q = 0. At midpoint 2100, five controls selected positive q and 1+0 selected q = 0. With scale 45, 1+0 at 2100 selected q = 0.05. Boundary estimates are model-dependent shape summaries. Statistical dependence between players and previously inspected months precludes treating the 24 combinations as independent replications.
