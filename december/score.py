"""Score one complete reduced month. All output is written under build/."""
from pathlib import Path
import sys, subprocess, csv, json, shutil, hashlib
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
controls=['1+0','3+0','3+2','5+0','10+0','10+5']
mo=sys.argv[1]
if mo not in ('2026-12','2025-09','2026-01','2026-09','2026-10'):
    raise ValueError('Select December or one of the historical transfer months')
target=Path(sys.argv[2]).resolve()
assert target.name==mo+'.npz' and __debug__
output=ROOT/'build'/('score-'+mo)
output.mkdir(parents=True,exist_ok=True)
shutil.copyfile(target,output/target.name)
model=(ROOT/'analysis/analysis.py').read_text()
# Only the iteration month changes. Raw totals are not inputs to estimation.
start=model.index('raw={')
end=model.index('\n',start)
model=model[:start]+'raw='+repr({mo:0})+model[end:]
model=model.split("print('raw',")[0]
(output/'fit.py').write_text(model)
subprocess.run([sys.executable,'fit.py'],cwd=output,check=True)
def rows(path):
    with path.open() as f:
        return [{k:v if k in ('control','month') else float(v) for k,v in r.items()} for r in csv.DictReader(f)]
def key(x):
    return x['control'],x['band']
train={key(g):g for g in rows(ROOT/'results/bands.csv') if g['month']=='2026-11'}
nov=ROOT/'data/2026-11.npz'
assert hashlib.sha256(nov.read_bytes()).hexdigest() in (ROOT/'data/SHA256SUMS').read_text()
pooled={}
with np.load(nov) as data:
    for i,c in enumerate(controls):
        a=data['b'+str(i)]
        for b in range(800,2200,200):
            part=a[a[:,0]==b]
            n,x=part[:,4],part[:,3]
            pooled[c,b]=np.sqrt(np.average((x-np.average(x,weights=n))**2,weights=n))
groups=[x for x in rows(output/'bands.csv') if key(x) in pooled]
cells=[x for x in rows(output/'bins.csv') if key(x) in pooled]
if {key(g) for g in groups}!=set(pooled):
    raise ValueError('Incomplete common support. Report as unevaluable.')
summary=[]
for c in controls:
    bins=[r for r in cells if r['control']==c]
    g=sorted([r for r in groups if r['control']==c],key=lambda r:r['band'])
    assert len(g)==7 and all(np.isfinite(x['upset']) for x in g)
    errors=[]
    for r in bins:
        v=train[key(r)]
        z=abs(v['win']*(r['gap']+v['edge'])/1000)
        t=np.tanh(z)
        f=2/3-8*z*z/15+34*z**4/105 if z<.01 else (t-z*(1-t*t))/z**3
        errors.append([abs(v['tau_joint']*np.sqrt(f)-r['sd']),abs(pooled[key(r)]-r['sd'])])
    joint,flat=np.average(errors,axis=0,weights=[x['n'] for x in bins])
    slope=np.polyfit([x['band']/100 for x in g],[x['upset'] for x in g],1)[0]
    summary.append(dict(control=c,games=int(sum(x['n'] for x in bins)),bins=len(bins),
        joint_mae=float(joint),pooled_mae=float(flat),difference=float(joint-flat),
        lower_skew=sum(x['skew']<x['skew_pred'] for x in bins),
        lower_coefficient=sum(x['length']<x['win'] for x in g),upset_slope=float(slope)))
report=dict(month=mo,input_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),controls=summary,
    primary=all(x['difference']>0 for x in summary),
    shape=all(x['lower_skew']==x['bins'] for x in summary),
    coefficients=sum(x['lower_coefficient'] for x in summary)>21,
    upset=all(x['upset_slope']>0 for x in summary))
(output/'score.json').write_text(json.dumps(report,indent=2))
print(json.dumps(report,indent=2))
