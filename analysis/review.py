"""Independent arithmetic, grouped-model skew bound and matched-bin sensitivity."""
import csv, math, numpy as np, hashlib, json
from pathlib import Path
for f,digest in json.load(open('blobs.json')):
 a,i=f.rsplit('.',1);b=Path(a).read_bytes()[int(i)*470000:(int(i)+1)*470000]
 assert hashlib.sha1(b'blob '+str(len(b)).encode()+bytes(1)+b).hexdigest()==digest
def read(f):
 return [{k:(v if k in ('month','control') else float(v)) for k,v in r.items()} for r in csv.DictReader(open(f+'.csv'))]
B,G,C,S,T=map(read,['bins','bands','checks','samples','transfer'])
def key(r):return r['month'],r['control'],r['band']
D={key(g):g for g in G}
assert len(D)==289 and len(B)==3826
def mix(Z):
 v=(2/(math.pi**2/4+Z**2))**2
 R=1-math.tanh(Z)/Z
 l=2/(1+(1+4*Z**2/math.pi**2)**2*(math.pi**4/96-1))**1.5
 return v,R,l,(l-R**3/4/v**1.5)/(1+R**2/4/v)**1.5
def sd_at(p):
 z=.5*math.log(p/(1-p))
 if abs(z)<.001:return math.sqrt(2/3-8*z**2/15)
 return math.sqrt((math.tanh(z)-z/math.cosh(z)**2)/z**3)
maxz=0
for r in B:
 l=r['bin'];u=l+(25 if -200<=l<200 else 50)
 assert l<=r['gap']<u
 a=D[key(r)]
 maxz=max(maxz,*(abs(a['win']*(x+a['edge'])/1000) for x in [l,u]))
assert maxz<.82
print('maximum endpoint drift',maxz,'observed maximum skewness',max(r['skew'] for r in B))
for bound in [.82,1.]:
 print('bound Z, variance floor, range, single and mixture skewness lower bounds',bound,*mix(bound))
 assert min(mix(bound)[-1]-r['skew'] for r in B)>0
print('largest empirical drift',max(abs(.5*math.log(r['white']/(r['n']-r['white']))) for r in B))
rows=[]
for g in G:
 if not 800<=g['band']<2200:continue
 cells={r['bin']:r for r in B if key(r)==key(g)}
 row=dict(zip(['month','control','band'],key(g)))
 for name,pairs in [('main',[(100,0),(-125,-25)]),('inner',[(75,0),(-100,-25)])]:
  pred=[];obs=[]
  for far,near in pairs:
   f,n=cells[far],cells[near]
   pred.append(sd_at(f['white']/f['n'])/sd_at(n['white']/n['n']))
   obs.append(f['sd']/n['sd'])
  row[name+'Pred']=np.mean(pred);row[name+'Obs']=np.mean(obs)
 rows.append(row)
assert len(rows)==210
with open('ratios.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
for name in ['main','inner']:
 a=np.array([[r[name+'Pred'],r[name+'Obs']] for r in rows])
 print(name,'median predicted, observed ratios',np.median(a,axis=0),'larger than predicted',(a[:,1]>a[:,0]).sum(),'median difference',np.median(a[:,1]-a[:,0]))
 for t in dict.fromkeys(r['control'] for r in rows):
  b=a[[r['control']==t for r in rows]]
  print(t,np.median(b,axis=0),sum(b[:,1]>b[:,0]))
print('all band slopes positive after removing band 1400-1599?')
for sel in [lambda b:b!=1400,lambda b:1000<=b<=2000,lambda b:b!=800,lambda b:b!=2000]:
 slopes=[]
 for r in C:
  a=[g for g in G if g['month']==r['month'] and g['control']==r['control'] and 800<=g['band']<2200 and sel(g['band'])]
  slopes.append(np.polyfit([g['band']/100 for g in a],[g['upset'] for g in a],1)[0])
 print('positive slopes, minimum',sum(np.array(slopes)>0),min(slopes))
print('table 1')
for mo in dict.fromkeys(s['month'] for s in S):
 a=[s for s in S if s['month']==mo];print(mo,*[int(sum(s[k] for s in a)) for k in ['archived','board','fitN']])
print('player-free counts verified')
