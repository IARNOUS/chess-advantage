# December 2026 validation protocol

**Frozen 24 December 2026, before the monthly archive was complete.** No December games or outcome summaries were used to choose these rules. This is a prospective test on the complete monthly release, including games already played by the freeze date. It is a public GitHub protocol. It has no independent registry timestamp.

The [historical analysis](https://github.com/IARNOUS/chess-advantage/tree/fa3ddad9dfb0b79257d0781372316e910d5f1f4b) used five months. We chose the criteria below after examining those months. Use the first public commit containing this protocol, including its scripts and November inputs, for scoring. Report later corrections separately, with both versions if executable.

## One primary prediction

For **each of the six time controls**, a pooled November forecast will have smaller game-count-weighted mean absolute error for December within-bin standard deviation of length than the November joint model. Both errors are in plies. Define the difference as joint minus pooled. All six differences must be strictly positive. Any tie or negative value fails the prediction. Report all six values and counts, even if the prediction fails. No significance test or independence across controls is assumed.

- Use only the complete December 2026 rated standard PGN release from the [Lichess database](https://database.lichess.org/). Record its SHA-256, date retrieved and game counts. No partial month, other month or replacement sample.
- Keep the frozen parser and group filters. Exclude marked bots, tagged tournaments, missing or invalid ratings, unrecognized outcomes and endings outside Normal or Time forfeit. Analyze decisive Normal games with White minus Black rating in [−400,400). Controls are 1+0, 3+0, 3+2, 5+0, 10+0 and 10+5. Use the seven 200-point mean-rating bands spanning [800,2200).
- Gap bins have width 25 in [−200,200) and 50 elsewhere. Retain bins with at least 2,400 games. Require eight retained bins per group including at least one starting at −50, −25, 0 or 25. Require all 42 groups. Report missing support, corrupt input or estimation failure as unevaluable, with the reason. Do not relax filters.
- For each eligible December bin compute the population standard deviation of plies. Use the actual bin mean gap as the sole December predictor input. Joint predictions use the November fitted edge, winner coefficient and joint time scale in results/bands.csv with Eq. (3). The pooled prediction uses the November population standard deviation across all eligible gap bins in the same control and band, including between-bin variation. Weight absolute errors by December bin counts within each control. Neither forecast uses a December fit.

## Secondary predictions

Report each separately, with no composite success rule. Use the same 42 groups. Re-estimate December coefficients for these descriptive checks only.

1. Observed length skewness is below the December win-based model prediction in every eligible bin. Report the numerator and denominator by control.
2. In a strict majority of groups (at least 22 of 42), the nonnegative duration coefficient is below the win coefficient. Report each count.
3. Within each control the unweighted slope of the color-adjusted upset contrast against the seven band midpoints is strictly positive. Report all six slopes in full moves per 100 rating points. This predicts neither a crossover nor a monotone sequence.

The analysis is conditional on board endings. It does not establish a causal mechanism, an independent sample of players or a platform-independent law. Selection checks in the historical data are exploratory and do not change the December criteria.

## Execution

Use a Linux environment with g++, zstd, gzip, Python 3.12, NumPy 2.3.5 and pandas 2.3.3. From the repository root run:

```sh
bash december/run.sh /path/to/lichess_db_standard_rated_2026-12.pgn.zst
```

The parser uses the [historical source](https://github.com/IARNOUS/Emergent-Statistical-Structure-and-Competing-Termination-Dynamics-in-Chess/blob/1ddb8ca80720d4d30f85486606ede7fab4c2df46/src/parse_extended.cpp) with audit streams redirected to /dev/null. Retain build/score-2026-12/score.json, the full tables, archive checksum, counts and protocol commit. Do not post raw player records. The four historical dry runs used the included NPZ files and did not evaluate December.

To check a historical example run `python december/score.py 2025-09 data/2025-09.npz`. No December download is performed by the scoring script.
