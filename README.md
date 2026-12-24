# The Dynamics of Competitive Advantage

**Who Wins and How Long It Takes in 221 Million Chess Games**

Timothy Van Ryn and Ibrahim Arnous · Equal contributions · Research manuscript

[Read the paper](paper/competitive-advantage.pdf) · [Browse the figures](paper/figures/) · [Check the results](results/) · [Inspect the data](data/)

Can the same rating advantage explain who wins a chess game and how long it lasts? We tested a fixed-boundary drift–diffusion model on 221,256,883 decisive games ending on the board. The model predicted more skewed lengths than observed in every one of 3,826 rating-gap bins. In 275 of 289 groups, game length implied a smaller drift coefficient than win rates did.

[December 2026 protocol and scorer](https://github.com/IARNOUS/chess-advantage/tree/604eaea2c1440b7daa97de7bd955603e70507701/december) · Frozen before the complete monthly release. December is excluded from the five-month results.

## Find a result

| Question | Paper | Numerical evidence |
| --- | --- | --- |
| Which games were included? | Table 1 | [Monthly counts](results/samples.csv) |
| How well does the model capture game lengths? | Fig. 1, Table 2 | [Gap bins](results/bins.csv) and [near-equal games](results/near_equal.csv) |
| Do wins and durations imply the same drift? | Fig. 2 | [Group fits](results/bands.csv) |
| Does using the rating gap improve predictions across months? | Fig. 3, Table 3 | [Forecast errors](results/baseline_check.csv) |
| When do upsets take longer? | Fig. 4, Table 4 | [Slopes](results/checks.csv) and [matched groups](results/matched.csv) |
| Does the board gradient extend to games still in progress? | Section 5.2, Table 5 | [Landmark analysis](data/landmarks/) |
| Does the fitted opening delay exclude observed games? | Section 6.1 | [Delay check](results/support_check.csv) |
| Do observed win rates predict the spread of lengths? | Appendix B, Table 6 | [Paired ratios](results/ratios.csv) |

## Reproduce the results

From the repository root, use Python 3.12 in a fresh environment.

```sh
python -m pip install -r requirements.txt
python reproduce.py --figures
```

The command verifies the monthly histograms and landmark counts, recalculates the estimates and compares all twelve CSVs with the archived values. It writes tables, logs and four vector PDFs to `build/`. The analysis runs offline after installation. Omit `--figures` to skip rendering. The figure script uses Arial if available in the Windows fonts directory or a directory set by `CHESS_FONT_DIR`. Otherwise it uses Helvetica.

## Scope and reproducibility

The five [Lichess archives](https://database.lichess.org/) contained 461,813,095 games before filtering. The title count covers the games used in the joint fits. All months had been examined previously. Repeated players and shared platform rules limit the interpretation of these comparisons.

**Selection matters.** The gradient for White's share of board wins was negative in all 30 month-control comparisons. When the denominator includes all eligible games reaching the window, the color-balanced gradient was positive in 25 comparisons and negative in the five one-minute comparisons. These probabilities answer different questions.

The included anonymous counts reproduce the September 2025 board slope in Section 5.1. They cannot reproduce its player-adjusted interval or the separate time-forfeit sensitivity. The raw archive totals are recorded inputs. See [data provenance](data/README.md) and [analysis notes](analysis/README.md) for details.
