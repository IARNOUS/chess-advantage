"""Check the equal-control window calculation directly from the landmark counts.

Run from any directory. Optional arguments: repository root, output directory.
No individual player records or fitted diffusion parameters are used.
"""
from pathlib import Path
from statistics import mean
import csv
import sys

home = Path(__file__).resolve().parents[1]
if not (home / "data/landmarks").exists():
    home = home / "chess-advantage"
root = Path(sys.argv[1]) if len(sys.argv) > 1 else home
out = Path(sys.argv[2]) if len(sys.argv) > 2 else Path.cwd()
out.mkdir(exist_ok=True, parents=True)
controls = ("60+0", "180+0", "180+2", "300+0", "600+0", "600+5")
levels = range(900, 2200, 200)
gaps = range(-100, 100, 25)
mid = [(g + 12.5) / 100 for g in gaps]

def slope(z):
    # The signed gap midpoints sum to zero. Return pp per 100 points.
    return 100 * sum(x*y for x, y in zip(mid, z)) / sum(x*x for x in mid)

def write(name, rows):
    with (out / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def stage(block):
    # block is a list of six controls, each with eight (W, B, N) triples.
    total = sum(n for a in block for w, b, n in a)
    pooled = sum(w+b for a in block for w, b, n in a)/total
    by_control = [sum(w+b for w,b,n in a)/sum(n for w,b,n in a) for a in block]
    q = [[(w+b)/n for w,b,n in a] for a in block]
    p = [[w/(w+b)-0.5 for w,b,n in a] for a in block]
    beta = list(map(slope, p))
    equal = mean(map(mean, q))
    rate = mean(by_control)
    shortcut = pooled * mean(beta)
    mix_control = (rate - pooled) * mean(beta)
    mix_gap = (equal - rate) * mean(beta)
    cov = mean((mean(a)-equal)*(b-mean(beta)) for a,b in zip(q,beta))
    residual = mean(slope([(v-mean(a))*u for v,u in zip(a,h)]) for a,h in zip(q,p))
    white = mean(slope([w/n for w,b,n in a]) for a in block)
    black = mean(slope([b/n for w,b,n in a]) for a in block)
    exact = (white - black)/2
    assert abs(exact-shortcut-mix_control-mix_gap-cov-residual) < 1e-11
    return dict(pooled_rate=pooled, equal_control_rate=rate, equal_cell_rate=equal,
                conditional=mean(beta), white=white, black=black, net_half=exact,
                shortcut=shortcut, control_mix=mix_control, gap_mix=mix_gap,
                control_covariance=cov, within_control_product=residual)

profiles, summaries = [], []
for file in sorted((root / "data/landmarks").glob("????-??.csv")):
    with file.open() as f:
        counts = {(r['rule'], int(r['start']), r['control'], int(r['band'])+100,
                   int(r['gap'])): tuple(int(r[k]) for k in ('white','black','risk'))
                  for r in csv.DictReader(f)}
    assert len(counts) == 1344
    for rule in ("played","ready"):
        changes = []
        for level in levels:
            v = [stage([[counts[rule,t,c,level,g] for g in gaps] for c in controls])
                 for t in (11,41)]
            delta = {k:v[1][k]-v[0][k] for k in v[0]}
            changes.append(delta)
            for t, row in zip(("11-20","41-50","difference"), [*v,delta]):
                profiles.append(dict(month=file.stem,rule=rule,midpoint=level,stage=t,**row))
        weights = [(level-1500)/100 for level in levels]
        gradient = {k:sum(w*v[k] for w,v in zip(weights,changes))/sum(w*w for w in weights)
                    for k in changes[0]}
        summaries.append(dict(month=file.stem,rule=rule,**gradient))
write('window_endpoints.csv',profiles)
write('window_decomposition.csv',summaries)
with (root / 'results/landmark_gradients.csv').open() as f:
    archived = list(csv.DictReader(f))
for s in summaries:
    values = [r for r in archived if r['month'] == s['month'] and r['rule'] == s['rule']]
    assert len(values) == 6
    for k in ('conditional','white','black','net_half'):
        assert abs(s[k]-mean(float(r[k]) for r in values)) < 1e-11
print('All monthly gradients agree with the six-control averages in the published tables.')
for r in profiles:
    if r['month']=='2025-09' and r['rule']=='played' and r['midpoint'] in (900,2100):
        print(r['midpoint'],r['stage'],*[round(x,6) for x in list(r.values())[4:]])
for r in summaries:
    print(r['month'],r['rule'],*[round(x,6) for x in list(r.values())[5:]])
