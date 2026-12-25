"""Audit sample sizes and unclustered working uncertainty from sufficient statistics.
Scores use observed gap signs and weights as fixed. Compare with the separate
September dyad replay. Tested with NumPy 2.3.5. Run in the results directory."""
import numpy as np, sys, csv
from pathlib import Path
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'inference'))
from players import forms, SIZE, CONTROLS
def rows(f):
    with open(f+'.csv') as stream:return list(csv.DictReader(stream))
edge={(r['month'],r['control'],int(r['band'])):float(r['edge']) for r in rows('bands')}
total=used=mate=0
margins=[]
stats=np.zeros((3,SIZE))
cells=0
assert min(float(r['win']) for r in rows('bands'))>0
for mo in sorted({k[0] for k in edge}):
    with np.load(root/f'data/endings/{mo}.npz') as data:
        for i,c in enumerate(CONTROLS):
            b,g,e,w,t,n=data['c'+str(i)].astype('int64').T
            m=(t+1)//2
            if mo=='2025-09':
                cell=(i*7+(b-800)//200)*32+(g+400)//25
                k=cell*50+e*10+w*5+np.searchsorted([10,20,40,50],m)
                for j in range(3):stats[j]+=np.bincount(k,weights=n*m**j,minlength=SIZE)
            for row in rows('bins'):
                band=int(row['band'])
                if row['control']!=c or row['month']!=mo or not 800<=band<2200:continue
                total+=int(row['n'])
                if abs(float(row['gap'])+edge[mo,c,band])<=50:continue
                lo=int(row['bin'])
                hi=lo+(25 if -200<=lo<200 else 50)
                delta=edge[mo,c,band]
                margins.append(lo+delta if float(row['gap'])+delta>0 else -(hi+delta))
                sel=(b==band)&(g==int(row['bin']))&(e<=2)
                assert n[sel].sum()==int(row['n'])
                used+=n[sel].sum()
                mate+=n[sel&(e==1)].sum()
                cells+=1
print('common games, qualifying games, checkmates, nonmates, qualifying bins',total,used,mate,used-mate,cells)
assert len(margins)==1915 and min(margins)>40.54
print("Smallest conservative within-bin adjusted advantage",min(margins))
for kind in ("board","mate","other"):
    z=rows("ending_profiles")
    print(kind, "number shorter at 1100, longer at 2100",
          sum(float(t[kind])<0 for t in z if t["midpoint"]=="1100"),
          sum(float(t[kind])>0 for t in z if t["midpoint"]=="2100"))
out=[]
for metric,(point,a,b) in forms(*stats):
    n,s,q=stats
    sq=a*a*q+2*a*b*s+b*b*n
    var=sq.reshape(6,7,-1).sum(axis=2)
    for label,weight in [('slope',np.arange(-6,7,2)/112),('900',np.eye(7)[0]),('1100',np.eye(7)[1]),('2100',np.eye(7)[6])]:
        est=np.mean(point.reshape(6,7)@weight)
        se=np.sqrt(np.sum(var@weight**2))/6
        print(metric,label,*np.round([est,est-1.96*se,est+1.96*se],5))
        out.append([metric,label,est,se])
with open('working_intervals.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['metric','contrast','estimate','se_independent'])
    w.writerows(out)
