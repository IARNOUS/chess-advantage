# September uncertainty

The September 2025 replays each checked the compressed SHA-256 below, read 87,049,890 records and retained 58,699,684 games before the outcome-specific filters. Both checks completed on 27 December 2026. The three published files contain summary statistics only.

| Table | Contents |
| --- | --- |
| [players.csv](players.csv) | 320 estimates with standard errors allowing for repeated players. Use control `all` for the six-control mean. |
| [history.csv](history.csv) | 42 matched activity comparisons. The change is prior10 minus reference. Use `se_difference` for this paired change. |
| [clock_dyad.csv](clock_dyad.csv) | Checkmate timing near 1100 through move 50. The change is weighted minus restricted. |

From the repository root run `python inference/verify_tables.py` with NumPy installed. The checks compare all 32 equal-control points, individual control estimates and the historical 97.5% interval, all 18 control-specific clock points at horizon 50, and the paired differences, candidate bins, support totals and equal-control arithmetic. The aggregate checks cannot reconstruct individual histories or re-estimate clustered errors. That requires the private replays below.

The aggregate runner regenerates [working intervals](../results/working_intervals.csv) from joint winner, length and ending counts. These standard errors assume independent games and serve as a reference. The article uses the player-adjusted tables above for September timing and window contrasts. Slopes of U use full moves per 100 points of mean rating. The remaining metrics use percentage points per 100 points of signed gap, with one further factor per 100 mean-rating points for slopes. Use the estimate ± 1.96 SE for a pointwise 95% interval.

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

Check the new file with `python "$repo/inference/check_replay.py" players.csv`. Retain only players.csv from this step. The temporary games.bin contains linked, locally numbered players. Keep it private and discard after verification. Replay requires the complete archive, including repeated color-reversed player pairs. Each metric is linearized at the fitted cell means with support, signs and weights fixed. Sum the squared score totals by player, then subtract the squared totals by unordered pair once. Zero covariance is assumed between games that share no player. This does not account for specification search. Controls and contrasts overlap. Report pointwise intervals. The earlier historical pair of gradients used 97.5% coverage for each metric.

## Checkmates, clock exits and prior activity

The [second replay](https://github.com/IARNOUS/Emergent-Statistical-Structure-and-Competing-Termination-Dynamics-in-Chess/actions/runs/51861725895) uses the same verified September archive. From the same private directory with the two reference CSVs, run

```sh
g++ -O3 -std=c++17 "$repo/inference/history.cpp" -o history
zstd -dc "$archive" | ./history
cp "$repo/analysis/mate_clock.py" .
PYTHONPATH="$PWD" python "$repo/inference/history.py"
PYTHONPATH="$PWD" python "$repo/inference/clock_dyad.py"
```

Keep only aggregate history.csv and clock_dyad.csv from this step. Never distribute history.bin. The reader requires all 87,049,890 input records. The history comparison uses September 16–30, pairs the same supported bins with and without an activity requirement, and retains games where each player had at least ten qualifying games on earlier UTC dates in the same rating pool among the six controls. Only games with at least one ply count toward prior activity, before the gap and mean-rating filters. The ten earlier games must precede the current UTC date. Both samples use the same full-month favorite signs and precision weights. Each shared bin requires at least 25 restricted wins per color for the ending being analyzed. Counts for slopes omit the midpoint 1500, whose regression weight is zero. Activity selects a subset of games and does not establish rating accuracy. For paired uncertainty, subtract the two game contributions before aggregating by player and unordered pair. Combine the six controls before computing the standard error. Do not average standard errors. For the checkmate comparison, verify the September point estimates by control against [mate_clock.csv](../results/mate_clock.csv) at horizon 50 before using the player-adjusted errors. The weights adjust only for measured censoring patterns within the groups.

After both replays, run `python "$repo/inference/verify_tables.py" "$PWD"` in the private directory. For a separate recount of shared bins and game totals while history.bin is still available, run

```sh
PYTHONPATH="$repo/inference" python -c 'from pathlib import Path; from verify_tables import history; history(Path("history.csv"), Path("history.bin"))'
```

Keep the three CSVs only and discard both temporary binary files.

## Duration coefficient diagnostic

Run `python analysis/drift_bootstrap.py .` from the root to regenerate [drift_resamples.csv](drift_resamples.csv) in the current directory. Replicate 0 reproduces the September fit. The next 1,000 rows resample observed winner and ply frequencies within fixed gap bins with the original count and mean gap. The script re-estimates each shared White edge and refits the nonnegative duration model. This is a separate fixed-design simulation. Its percentiles describe the estimator under independent draws and should not be used as a confidence interval for a physical drift.
