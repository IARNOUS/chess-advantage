# Sensitivity checks on the historical results

Run these from the repository root after installing the pinned requirements.

```sh
python inference/verify_tables.py
python analysis/challenge.py
python analysis/check_scoring.py
```

These are exploratory reanalyses of the same five months. The tests overlap. Their counts describe the settings checked and cannot be treated as independent replications. Neither script reads December data.

## Which signs survived?

The first check below uses the published edge and observed mean gap to assign the favorite. It rebuilds the contrasts from the ending histograms, aggregating the full-move distribution separately for each winning color. The reported values are equally weighted means of 30 slopes, in full moves per 100 mean-rating points. Each alternative changes one feature at a time. Positive slopes mean that underdog wins become longer relative to favorite wins as mean rating increases.

| Choice | Board mean | Mate mean | Positive slopes, board and mate |
| --- | ---: | ---: | ---: |
| Published rule, adjusted gap above 50 in magnitude | 0.0717 | 0.0999 | 30/30 each |
| Equal bin weights within each favorite color | 0.0872 | 0.1221 | 30/30 each |
| Full-board weights for both endings | 0.0717 | 0.1000 | 30/30 each |
| Adjusted threshold 25 | 0.0565 | 0.0774 | 30/30 each |
| Adjusted threshold 75 | 0.0865 | 0.1226 | 30/30 each |
| Unadjusted mean gap above 50 in magnitude | 0.0735 | 0.1027 | 30/30 each |
| Only [100,125) and [−125,−100), one bin per color | 0.0908 | 0.1211 | 30/30 each |

Dropping any one or two of the seven rating bands leaves 840 slopes per ending type. All were positive. The smallest were 0.0101 for board wins and 0.0143 for checkmates. A slope describes a fitted linear trend. It does not require every adjacent pair of bands to increase. Thresholds select different populations, so the differences between rows also reflect changes in composition.

Near 1100, the checkmate contrast was negative at all 30 settings using the full-length published rule. In the two mirrored bins alone it was positive in October 2026 at 3+0 (+0.0233 moves). The 50-move clock-weighted estimates remained negative in all settings even when censoring was placed first at ties. At 40 moves the September 2025 estimate at 10+5 was +0.0006, effectively zero. At 60 moves the January 2026 estimate at 1+0 was +0.5299 with only six retained bins. At 70 moves no 1+0 setting qualified. These are distinct conditional comparisons. No alternate horizon replaces the 50-move calculation.

## Uncertainty and support

The script recomputes the 320 September point estimates, including the window denominators, and all 24 clock estimates from aggregate histories of endings. It checks both clock influence functions by perturbing histogram frequencies in three directions per September bin near 1100. It compares the dyadic variance routine to a direct sum over games sharing a participant in 100 synthetic datasets with repeated pairs and color reversal. The paired standard errors imply plausible correlations for all 42 activity contrasts. This diagnostic cannot establish that a particular clustered variance is correct.

The hashes in [challenge.sha256](challenge.sha256) identify the published tables and selected scoring dependencies. They detect changed files, including changes to standard errors that leave the means intact. The checks require original file bytes. Individual activity, exact matched sample membership and the underlying player-level errors require the separate private [September replays](../inference/). The aggregate ending counts combine time forfeits ending in wins and draws. They do not independently recover the earlier count limited to decisive forfeits.

## Predicting winners given game length

The script holds November parameters fixed and scores all five models on the other four months. It uses the image series for both boundary densities at all 80 moves and evaluates their ratio directly. It verifies the grouped log losses and mirrored slopes. The combined model improves on the constant gap slope in 24 of 24 month-control comparisons, but in 149 of 168 comparisons after separating the seven rating bands. It improves on eight free slopes in 20 of 24 and 114 of 168 respectively.

For mirrored raw gap bins [75,100) and [−100,−75), the ratio of the combined model's mean slope to the observed mean is 74.7%. Omitting one month gives 70.8–78.5% and omitting one control gives 69.1–81.6%. These are sensitivity ranges. They are neither uncertainty intervals nor fractions of variance explained. The eight free slopes have smaller mean absolute slope error in each of the four mirrored bin pairs. All these checks supply the actual game lengths to the model.

## Historical scoring test

The frozen scorer copies a self-contained model into a temporary script. Revision 5bbcd8a introduced an import in that model that the copied script could not resolve. The original [frozen model](https://github.com/IARNOUS/chess-advantage/blob/604eaea2c1440b7daa97de7bd955603e70507701/analysis/analysis.py) has been restored byte for byte. The revised fitter for the historical tables is now isolated in [historical.py](historical.py). The scoring test runs the original script in a temporary directory on the four permitted historical transfer months and checks support, slopes and both forecast errors for all 24 comparisons. It does not test archive ingestion or score either prospective prediction. Use the original frozen commit for the actual December evaluation.
