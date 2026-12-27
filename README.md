# How the timing of chess upsets changes with player rating

**Ibrahim Arnous and Timothy Van Ryn** · Embry-Riddle Aeronautical University · Equal contributions

[Read the paper](paper/competitive-advantage.pdf) · [Supplement](paper/supplement.pdf) · [Figures](paper/figures/) · [Result tables](results/) · [Input data](data/) · [Methods](analysis/)

Does an underdog win faster than a favorite? In three-minute chess the five-month median difference was −0.59 moves near 1100 and +0.38 near 2100. The slope was positive in all 30 month and time-control comparisons, including when restricted to checkmates. In one-minute chess, upsets remained shorter at both ratings. These are retrospective comparisons of completed games.

## Find a result

| Question | Where to look |
| --- | --- |
| Which games were included? | [Selection](results/samples.csv) and [record definitions](data/) |
| When did upsets happen? | [Band profiles](results/ending_profiles.csv) and [all slopes](results/ending_slopes.csv) |
| Do checkmate upsets stay shorter near 1100 after clock weighting? | [Before and after weighting by control](results/mate_clock.csv) and [ending definitions](data/endings/) |
| How uncertain are the September estimates? | [Player-adjusted estimates](inference/players.csv), [clock weighting](inference/clock_dyad.csv) and [verification](inference/) |
| How does requiring prior activity change the estimates? | [Matched comparisons](inference/history.csv) |
| How does the rating gap predict wins at different lengths? | [Window contrasts](results/window_endpoints.csv) and [control-specific results](results/landmark_gradients.csv) |
| Why can conditional and net responses differ? | [Denominators](data/landmarks/) and [pooling audit](results/window_decomposition.csv) |
| What can a model with variable starts and drift reproduce? | [Equations](analysis/METHOD.md), [log losses](results/timing_summary.csv), [timing slopes](results/timing_slopes.csv) and [move profiles](results/move_profiles.csv) |
| How well are the conditional model parameters constrained? | [Grid support](results/timing_support.csv), [duration check](results/timing_scale_summary.csv) and [interpretation](analysis/TIMING_DIAGNOSTICS.md) |
| What does the original duration model miss? | [Shape and length](results/bins.csv), [group fits](results/bands.csv), [delay](results/support_check.csv), [spread ratios](results/ratios.csv) and [forecasts](results/baseline_check.csv) |

## Reproduce the paper

Use Python 3.12 in a fresh environment at the repository root.

~~~sh
python -m pip install -r requirements.txt
python reproduce.py --figures
~~~

The runner verifies input hashes, regenerates all 32 result tables from anonymized counts and checks them against the reference CSVs. It writes logs, tables and seven vector figures (four in the article and three in the supplement) to build/. No network connection is needed after installation. The plotting script uses Arial if available in the Windows fonts directory or CHESS_FONT_DIR, otherwise Helvetica. Run `python inference/verify_tables.py` to check the three additional September tables. See [inference](inference/) for the separate player replays and resampling diagnostic. Linked game data are excluded.

**Numerical reproducibility.** A derivative-based solver stabilizes the duration estimates. The runner checks 25 tables directly against the archive. In seven tables it also checks duration-dependent fields against an independent 40-digit calculation and verifies the original fitted losses and reported summaries. Some individual values still differ from the historical CSVs beyond their original tolerances. The runner reports these differences. Use `python check_builds.py build other/build` for a direct comparison of all 32 tables across runs. See [numerical checks](analysis/NUMERICS.md) for the strict historical comparison and fit audit.

The five [Lichess releases](https://database.lichess.org/) contained 461,813,095 records. We used 221,256,883 decisive board games for the original model fits. The common rating bands contain 202,605,460 games. The upset comparison uses 67,494,991 of those with a clear favorite, including 25,871,596 checkmates. Samples overlap across analyses. The counts of 30 settings and 24 transfer comparisons describe consistency and do not assume independent observations.

## Stress tests

Run `python analysis/challenge.py` to check the historical slopes, alternative gap and clock choices, all September player-table points and the model comparisons. See [results and limitations](analysis/CHALLENGES.md). The published player-adjusted errors require private records to recompute.

Run `python analysis/check_scoring.py` to verify the historical scoring path on four earlier months. Revision 5bbcd8a broke a dependency when the scorer copied the model. The original self-contained file has been restored and the numerical refit is now separate. Use the frozen commit for prospective scoring.

## Prospective checks

The [original December protocol](https://github.com/IARNOUS/chess-advantage/tree/604eaea2c1440b7daa97de7bd955603e70507701/december) is unchanged. The [25 December addendum](validation/2026-12-25.md) predicts a mean upset slope of at least +0.050 moves per 100 rating points, separately from the original six-sign test. Both follow inspection of the five historical archives. These public GitHub records have no independent registry timestamp. The historical paper contains no December 2026 outcomes.

The protocol cites the equation numbers in the original frozen version. Its duration-variance formula is now in Section A.3 of the supplement. Byline and contact details in the paper supersede the author order in the dated prediction record.
