# Reproducing the duration fits

Run the following from the repository root with the pinned dependencies.

```sh
python reproduce.py --figures
python inference/verify_tables.py
```

The first command recalculates 32 tables from aggregate inputs. The second checks the separate September inference tables. To compare two completed runs directly, keep their build directories separate and run the following command with their paths.

```sh
python check_builds.py build other/build
```

This comparison covers every cell of all 32 result tables, including all fitted coefficients. Headers, row order and column counts must agree. Numeric comparisons use the original relative tolerance of 1e-7 and absolute tolerance of 1e-8. The additional audit log and PDF metadata are outside this comparison.

## Why the older estimates can differ

The historical fit compared nearby loss values in a ternary search. Around a flat minimum, rounding of those values can reverse the comparison. The variance formula also subtracts nearly equal terms at small drift. A previous Linux run of the older code failed the direct comparison in seven files. The largest discrepancy among the flagged cells in that run was 0.00000215.

The revised solver in [duration_fit.py](duration_fit.py) retains the objective, weights, range and boundary rule from Supplement A. It profiles the delay and time scale for each squared drift u = c². With y = u times the squared adjusted gap in thousands, the mean and variance factors are a = tanh(√y)/√y and b = −2 da/dy. The code uses a power series for √y < 1/8. It solves the scale cubic, constrains the delay to be nonnegative and bisects the derivative of the profiled loss over 0 ≤ u ≤ 100. The zero fit is retained when the improvement is at most 1e-7. The estimator reads no historical coefficients.

## What the checks establish

The historical CSVs in [results](../results/) are preserved. The runner checks their combined SHA-256 before fitting. In sorted filename order, each entry contributes its ASCII filename, a zero byte and the 32 raw bytes of its SHA-256 digest. Preserve original CSV line endings when extracting or cloning.

* Twenty-five tables and all unaffected fields in the other seven compare directly with the historical values.
* [decimal_audit.py](decimal_audit.py) takes the archived bin moments and win-model color offsets, which are checked directly against the new run. It performs 578 searches over c in [0, 10] using 40-digit decimal arithmetic, exponential formulas and golden-section minimization of the loss. These cover 289 groups under the original and equal-bin weighting schemes. No historical duration coefficient initializes the search.
* Each fresh coefficient must agree with that independent minimum within 1e-9. The absolute difference between the historical coefficient's reprofiled loss and the independent minimum must be at most 1e-8. Both solutions must agree with the independent classification at zero and relative to the win coefficient. See `build/duration_audit.csv` for each fit.
* The audit independently reconstructs duration-dependent fields twice, at the archived coefficient for the archive and at the decimal minimum for the fresh run. Both comparisons use the original numeric tolerances. These fields cover fit parameters and ratios in `bands.csv` and `matched.csv`, both weighting schemes in `support_check.csv`, median ratios in `samples.csv` and `checks.csv`, and separate-drift prediction errors in `transfer.csv` and `baseline_check.csv`.
* The runner recalculates the reported duration counts, medians, target support, weighted forecast errors and numbers of comparisons won from both sets of tables. The existing [grid and cubic check](verify.py) also runs on the fresh fits.

The runner prints the number of cells outside direct historical tolerances by file. To require a direct match with the old results in every cell, use `python reproduce.py --strict-archive`. This optional check is expected to fail for the revised estimates. For the historical implementation, use [the previous revision](https://github.com/IARNOUS/chess-advantage/tree/1f26a92e8b1b2219b5c6bec6f5a657b18cfe21c9). Numerical agreement checks computation only. It does not establish model adequacy or provide sampling uncertainty.
