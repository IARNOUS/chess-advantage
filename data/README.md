# Data and provenance

The five NPZ files contain aggregated counts from rated standard games in the [Lichess Open Database](https://database.lichess.org/) (CC0). They contain no account names or game IDs. Each file covers the month in its filename. September 2025, January 2026 and September through November 2026 were all examined retrospectively.

Array suffixes 0 through 5 denote 1+0, 3+0, 3+2, 5+0, 10+0 and 10+5, respectively. Rating gaps are White minus Black. A ply is a turn by one player.

| Array prefix | Fields in order |
| --- | --- |
| n | Selected control count, count in [−400, 400), board wins in that range, board wins in qualifying 50-point rating by gap cells, time forfeits, normal draws, near-equal board wins |
| b | Lower rating band edge, lower gap edge, White win indicator, plies, count, sum of gaps |
| e | Lower 50-point rating edge, plies, count for decisive board games with absolute gap below 50 |
| normal | Same columns as e, including normal draws |
| all | Same columns as normal, including time forfeits |

The b arrays retain gap cells with at least 2,400 decisive board games before applying the group eligibility criteria in Section 3.1. Only the e, normal and all arrays apply the exact near-equal indicator. 

[Extraction records](provenance/provenance.txt) identify the source revisions and counts. [Reducer](provenance/reduce.py) and [historical workflow](provenance/fpreduce.yml.txt) document the earlier conversion of extended histograms. The latter is an inactive record. Rebuilding the inputs would additionally require those source histograms and pandas. No connection to the development repository is needed for the supplied analysis.

The [ending histograms](endings/) separate checkmates, other decisive endings, normal draws and forfeits in the seven common bands. The [landmark counts](landmarks/) support two denominators for each of two ten-move windows. Input hashes for all three collections are in SHA256SUMS.
