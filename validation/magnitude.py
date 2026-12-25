"""Read the unchanged December score and evaluate a separate size prediction."""
import json, math, sys
from pathlib import Path
d = json.loads(Path(sys.argv[1]).read_text())
controls = ['1+0','3+0','3+2','5+0','10+0','10+5']
if d['month'] != '2026-12' or [r['control'] for r in d['controls']] != controls:
    raise ValueError('Unevaluable. Need the complete December score.')
x = [r['upset_slope'] for r in d['controls']]
if not all(map(math.isfinite,x)) or all(v>0 for v in x) != d['upset']:
    raise ValueError('Unevaluable. Invalid slopes or inconsistent signs.')
mu = math.fsum(x)/6
print(json.dumps(dict(original=d, mean_upset_slope=mu, threshold=0.05,
                      magnitude_passed=mu >= 0.05),indent=2))
