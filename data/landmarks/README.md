# Landmark counts

The five CSV files are retrospective reductions of the same [extended histograms](../provenance/provenance.txt) as the main analysis. The [extraction run](https://github.com/IARNOUS/Emergent-Statistical-Structure-and-Competing-Termination-Dynamics-in-Chess/actions/runs/51661696390) wrote [these counts](https://github.com/IARNOUS/Emergent-Statistical-Structure-and-Competing-Termination-Dynamics-in-Chess/tree/a0e21de07a9669226266237b46aa5eda482b8559/risk). The executable [reducer](../../analysis/landmark_reduce.py) expects input/YYYY-MM/*.gz and an existing risk directory. Its only additional dependency is pandas. The published CSVs are sufficient to rerun the analysis offline.

Each month has six controls (base seconds plus increment), seven mean-rating bands and eight gap bins. Band and gap are the lower edges. Start is the first full move of the ten-move window. All outcomes refer to the recorded final move, with full move number equal to the ceiling of half the number of plies.

- **played** includes every eligible game with at least one ply on the landmark move. The count in risk is the denominator, including draws, time forfeits, and games ending beyond the window.
- **ready** additionally includes games with exactly 20 or 80 plies. These boundary games count in the denominator only. The archival record alone cannot tell when the next turn became playable.
- White and black count decisive normal wins in the window. Draw counts normal draws. Clock includes every time-forfeit record, including draws. Later counts games continuing beyond the window. These five counts plus boundary sum to risk. A game can enter both risk sets.

The [analysis](../../analysis/landmarks.py) checks each board numerator against the independent grouping in the original NPZ files. It fits a slope per 100 gap points on the eight equally weighted midpoints. The late-minus-early difference is then regressed on seven equally weighted band midpoints per 100 mean-rating points. Gradients are in percentage points. The conditional column uses W/(W+B), white uses W/N, black uses B/N, net_half uses (W−B)/(2N), and board uses (W+B)/N. The net_half column reverses the gap for Black and averages the two colors. Treat the 30 month-control results as dependent descriptive checks.

[Window slopes](../../results/landmark_profiles.csv) · [Rating gradients](../../results/landmark_gradients.csv)
