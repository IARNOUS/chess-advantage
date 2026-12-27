"""Post hoc checks of fixed-delay support, duration weights and flat prediction."""
from historical import *
from collections import defaultdict
D=[];R=[];A={};H={}
for g in groups:
 mo=g['month'];t=g['control'];b=g['band'];key=(t,b)
 rows=[r for r in cells if (r['month'],r['control'],r['band'])==(mo,t,b)]
 if (mo,t) not in H:H[mo,t]=np.load(mo+'.npz')['b'+str(tc.index(t))]
 a=H[mo,t];sel=a[a[:,0]==b];assert sel[:,4].sum()==g['n']
 e=sel[sel[:,3]<g['shift_joint'],4].sum()
 rounded=sel[sel[:,3]+.5<g['shift_joint'],4].sum()
 ce=duration(rows,g['edge'],g['win'],balanced=True)[0]
 D.append(dict(month=mo,control=t,band=b,n=g['n'],before=e,strict=rounded,shift=g['shift_joint'],win=g['win'],equal=ce,standard=g['length']))
 if mo=='2026-11':
  n,x=sel[:,4],sel[:,3]
  A[key]=np.average(x,weights=n),np.average((x-np.average(x,weights=n))**2,weights=n)**.5
  continue
 if not 800<=b<2200:continue
for r in cells:
 if r['month']=='2026-11' or not 800<=r['band']<2200:continue
 m,s=A[r['control'],r['band']]
 R.append(dict(month=r['month'],control=r['control'],band=r['band'],bin=r['bin'],n=r['n'],flatM=abs(m-r['mean']),flatS=abs(s-r['sd'])))
with open('transfer.csv') as f:T=list(csv.DictReader(f))
for a,t in zip(R,T,strict=True):
 assert (a['month'],a['control'],a['band'],a['bin'],a['n'])==(t['month'],t['control'],int(t['band']),int(t['bin']),int(t['n']))
 for k in ['jointM','jointS','freeM','freeS']:a[k]=float(t[k])
save('support_check',D);save('baseline_check',R)
print('Pre-delay, strict, total, groups with strict, balanced lower',sum(r['before'] for r in D),sum(r['strict'] for r in D),sum(r['n'] for r in D),sum(r['strict']>0 for r in D),sum(r['equal']<r['win'] for r in D))
for k in ['M','S']:
 print(k,'joint, free, flat',*[avg(R,a+k) for a in ['joint','free','flat']])
 for mod in ['joint','free']:
  strata=[[r for r in R if r['control']==t and r['month']==mo] for mo in raw if mo!='2026-11' for t in tc]
  print(mod,'beats flat',sum(avg(v,mod+k)<avg(v,'flat'+k) for v in strata))
print('ratios',min(r['win'] for r in groups),max(r['win'] for r in groups),max(r['length'] for r in groups))
for size in (10000,50000,100000):
 v=[r for r in cells if r['n']>=size];print('min n',size,len(v),max(r['skew'] for r in v),max(r['skew']-r['skew_pred'] for r in v))
print('KS weighted',avg(cells,'KS'))
