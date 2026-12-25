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

## Duration coefficient diagnostic

Run `python analysis/drift_bootstrap.py .` from the root to regenerate [drift_resamples.csv](drift_resamples.csv) in the current directory. Replicate 0 reproduces the September fit. The next 1,000 rows resample observed winner and ply frequencies within fixed gap bins with the original count and mean gap. The script re-estimates each shared White edge and refits the nonnegative duration model. This is a separate fixed-design simulation. Its percentiles describe the estimator under independent draws and should not be used as a confidence interval for a physical drift.

## Independent checks before updating the manuscript

Run `python inference/check_replay.py /path/to/players.csv`. This compares all 32 equal-control points, checks per-control gradients and verifies the historical dyadic interval. The optional arguments `--source main.tex --output updated.tex` replace the working intervals and methods in the matching LaTeX source after the comparisons pass. The output must be a new file. Render and check all interval-dependent claims before use.
