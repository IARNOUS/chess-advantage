"""Independent numerical checks of the profile solver, outcome model, archived gradient and totals."""
import numpy as np, csv,math
def read(f):
 return [{k:(v if k in ('control','month') else float(v)) for k,v in r.items()} for r in csv.DictReader(open(f+'.csv'))]
S=read('samples');G=read('bands');B=read('bins')
assert sum(x['fitN'] for x in S)==sum(x['n'] for x in G)==sum(x['n'] for x in B)
assert next(r for r in S if r['month']=='2026-11' and r['control']=='3+0')['eligible50']==10357554
# Reconstruct the prior historical board gradient using the full-move histograms.
gs=[]
for i in range(6):
 a=np.load('2025-09.npz')['b'+str(i)]
 D=[]
 for b in range(800,2200,200):
  values=[]
  for lower in (11,41):
   p=[]
   for lo in range(-100,100,25):
    moves=(a[:,3]+1)//2
    z=a[(a[:,0]==b)&(a[:,1]==lo)&(moves>=lower)&(moves<lower+10)]
    assert sum(z[:,4])>=25
    p.append(np.average(z[:,2],weights=z[:,4]))
   values.append(np.polyfit(np.arange(-87.5,100,25)/100,p,1)[0])
  D.append(values[1]-values[0])
 gs.append(100*np.polyfit(np.arange(9,22,2),D,1)[0])
print('September 2025 prior board result, pp',gs,np.mean(gs))
assert abs(np.mean(gs)+.331)<.0006
errors=[]
for r in G:
 rows=[q for q in B if all(q[k]==r[k] for k in ['month','control','band'])]
 x,n,m,v,k,w=np.array([[q[t] for q in rows] for t in ['gap','n','mean','var','kurt','white']])
 x=x+r['edge'];p=1/(1+np.exp(-2*r['win']*x/1000))
 assert abs(x@(n*p-w))<.001
 # Check global profile on grid 0 to 30. Third-degree stationary equation for positive tau.
 best=1e30
 for c in np.unique(np.r_[np.arange(0,30.01,.25),r['length'],r['win']]):
  z=np.maximum(abs(c*x/1000),1e-5);u=np.tanh(z)/z
  vv=np.where(z<.001,2/3-8*z*z/15,(u-1/np.cosh(z)**2)/z**2)
  W=n/v;V=n/(k+2)/v**2
  A=u-np.average(u,weights=W)
  for root in np.roots([2*V@vv**2,0,W@A**2-2*V@(vv*v),-W@(A*m)]):
   if root.imag or root.real<=0:continue
   tau=root.real;t=np.average(m-u*tau,weights=W)
   if t<0:continue
   loss=W@(m-u*tau-t)**2+V@(v-tau**2*vv)**2
   best=min(best,loss)
 errors.append(r['loss_free']-best)
print('worst excess weighted loss vs cubic and grid',max(errors))
assert max(errors)<.001
print('sample skew and predicted skew ranges',*[ (min(r[k] for r in B),max(r[k] for r in B)) for k in ['skew','skew_pred']])
print('largest within-cell skew minus prediction',max(r['skew']-r['skew_pred'] for r in B))
print('median KS',np.median([r['KS'] for r in B]))
print('KS range',min(r['KS'] for r in B),max(r['KS'] for r in B))
print('largest absolute fitted Pe',max(abs(r['pe']) for r in B))
print('median SD and mean lengths',np.median([r['sd'] for r in B]),np.median([r['mean'] for r in B]))
print('sum retained',sum(r['n'] for r in B))
