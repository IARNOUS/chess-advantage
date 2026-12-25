# September uncertainty

The aggregate runner regenerates [working intervals](../results/working_intervals.csv) from joint winner, length and ending counts. These standard errors assume independent games. Slopes of U use full moves per 100 points of mean rating. The remaining metrics use percentage points per 100 points of signed gap, with one further factor per 100 mean-rating points for slopes. Use the estimate ± 1.96 SE for a pointwise 95% interval.

## Repeat players

[September replay](https://github.com/IARNOUS/Emergent-Statistical-Structure-and-Competing-Termination-Dynamics-in-Chess/actions/runs/51857584087). The compressed September 2025 rated standard file must have SHA-256 b2b22f4c62c198191e370337249dcdbe3cff3f88e74f7c08b707daf6e0018f4d. From this repository on Linux with g++, zstd and the Python dependencies, use a private temporary directory for the following commands.

```sh
set -euo pipefail
repo="$PWD"
tmp=$(mktemp -d)
cd "$tmp"
archive=/path/to/lichess_db_standard_rated_2025-09.pgn.zst
echo "b2b22f4c62c198191e370337249dcdbe3cff3f88e74f7c08b707daf6e0018f4d  $archive" | sha256sum -c -
g++ -O3 -std=c++17 "$repo/inference/replay.cpp" -o scan
zstd -dc "$archive" | ./scan
cp "$repo/results/bands.csv" "$repo/results/bins.csv" .
python "$repo/inference/players.py"
```

Retain only players.csv. The temporary games.bin contains linked, locally numbered players. Keep it private and discard after verification. Replay requires the complete archive, including repeated color-reversed player pairs. Each metric is linearized at the fitted cell means with support, signs and weights fixed. Sum the squared score totals by player, then subtract the squared totals by unordered pair once. Zero covariance is assumed between games that share no player. This does not account for specification search. Controls and contrasts overlap. Report pointwise intervals. The earlier historical pair of gradients used 97.5% coverage for each metric.

## Checkmates, clock exits and prior activity

The [second replay](https://github.com/IARNOUS/Emergent-Statistical-Structure-and-Competing-Termination-Dynamics-in-Chess/actions/runs/51861725895) uses the same verified September archive. From the same private directory with the two reference CSVs, run

```sh
g++ -O3 -std=c++17 "$repo/inference/history.cpp" -o history
zstd -dc "$archive" | ./history
cp "$repo/analysis/mate_clock.py" .
PYTHONPATH="$PWD" python "$repo/inference/history.py"
PYTHONPATH="$PWD" python "$repo/inference/clock_dyad.py"
```

Keep only aggregate history.csv and clock_dyad.csv from this step. Never distribute history.bin. The reader requires all 87,049,890 input records. The history comparison uses September 16–30, pairs the same supported bins with and without an activity requirement, and retains games where each player had at least ten qualifying games on earlier UTC dates in the same rating pool among the six controls. A player’s activity this month is an imperfect proxy for rating reliability. For the checkmate comparison, verify the September point estimates by control against [mate_clock.csv](../results/mate_clock.csv) at horizon 50 before using the player-adjusted errors. The weights adjust only for measured censoring patterns within the groups.

## Duration coefficient diagnostic

Run `python analysis/drift_bootstrap.py .` from the root to regenerate [drift_resamples.csv](drift_resamples.csv) in the current directory. Replicate 0 reproduces the September fit. The next 1,000 rows resample observed winner and ply frequencies within fixed gap bins with the original count and mean gap. The script re-estimates each shared White edge and refits the nonnegative duration model. This is a separate fixed-design simulation. Its percentiles describe the estimator under independent draws and should not be used as a confidence interval for a physical drift.

## Independent checks before updating the manuscript

Run `python inference/check_replay.py /path/to/players.csv`. This compares all 32 equal-control points, checks per-control gradients and verifies the historical dyadic interval. The optional arguments `--source main.tex --output updated.tex` replace the working intervals and methods in the matching LaTeX source after the comparisons pass. The output must be a new file. Render and check all interval-dependent claims before use.
