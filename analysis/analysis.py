"""Descriptive first-passage validation. Python 3.11+ NumPy. Run inside the archive."""
import numpy as np, csv,math,glob,os
from pathlib import Path
tc=['1+0','3+0','3+2','5+0','10+0','10+5']
raw={'2025-09':87049890,'2026-01':94604722,'2026-09':89616462,'2026-10':95395628,'2026-11':95146393}
def mom(x,n):
 N=n.sum();a=n@x/N;z=x-a
 v=n@(z**2)/N
 return a,v,(n@z**3/N)/v**1.5,(n@z**4/N)/v**2-3
def lm(x,n):
 N=int(n.sum());e=n.cumsum().astype(float);st=e-n
 def comb(z,r):
  y=1
  for i in range(r):y=y*np.maximum(0,z-i)/(i+1)
  return y
 a,b,c,d=[x@(comb(e,r+1)-comb(st,r+1))/N/math.comb(N-1,r) for r in range(4)]
 return (6*c-6*b+a)/(2*b-a),(20*d-30*c+12*b-a)/(2*b-a)
def rel(z):
 z=np.maximum(abs(z),1e-8);t=np.tanh(z);y=z*z
 return t/z,np.where(z<.01,2/3-8*y/15+34*y*y/105,(t-z*(1-t*t))/(z**3))
def shape(z):
 j=np.arange(400);k=2*j+1;r=np.pi**2*k*k/8+z*z/2
 coef=np.pi/2*(-1.)**j*k*np.cosh(z)
 a,b,c,d=[np.sum(coef*math.factorial(i)/r**(i+1)) for i in range(1,5)]
 v=b-a*a
 return (c-3*a*b+2*a**3)/v**1.5,(d-4*a*c+6*a*a*b-3*a**4)/v**2-3
def wins(rows):
 bands,ix=np.unique([r['band'] for r in rows],return_inverse=True);ix=ix.ravel()
 gap=np.array([r['gap'] for r in rows]);w=np.array([r['white'] for r in rows]);n=np.array([r['n'] for r in rows])
 par=np.r_[20.,np.repeat(2.,len(bands))]
 for j in range(100):
  delta=par[0];c=par[1:][ix];z=(gap+delta)/1000
  p=1/(1+np.exp(-2*c*z))
  H=2*np.column_stack([c/1000,np.eye(len(bands))[ix]*z[:,None]])
  step=np.linalg.solve((H.T*(n*p*(1-p)))@H,H.T@(w-n*p))
  par+=step
  if max(abs(step))<1e-9:break
 assert max(abs(step))<1e-7 and min(par[1:])>0
 return par[0],dict(zip(bands,par[1:]))
def duration(group,delta,cwin,balanced=False):
 x,n,m,v,k=np.array([[r[t] for r in group] for t in ['gap','n','mean','var','kurt']])
 if balanced:n=np.ones_like(n)
 wm=n/v;wv=n/((k+2)*v*v)
 def obj(c):
  a,b=rel(c*(x+delta)/1000);a0=np.average(a,weights=wm);m0=np.average(m,weights=wm)
  A=wm@(a-a0)**2;B=wm@((a-a0)*(m-m0));C=wv@(b*b);D=wv@(b*v)
  tau=np.sqrt(D/C)
  for _ in range(10):tau-=(2*C*tau**3+(A-2*D)*tau-B)/(6*C*tau**2+A-2*D)
  shift=m0-tau*a0
  if shift<0:
   shift=0
   for _ in range(10):tau-=(2*C*tau**3+(wm@(a*a)-2*D)*tau-wm@(a*m))/(6*C*tau**2+wm@(a*a)-2*D)
  return wm@(m-shift-tau*a)**2+wv@(v-tau*tau*b)**2,shift,tau
 lo=0;hi=10
 for _ in range(45):
  a=(2*lo+hi)/3;b=(2*hi+lo)/3
  if obj(a)[0]<=obj(b)[0]:hi=b
  else:lo=a
 c=(lo+hi)/2
 if obj(0)[0]<=obj(c)[0]+1e-7:c=0
 free,t0,tau=obj(c);fixed,h,t=obj(cwin)
 assert min(tau,t)>0 and fixed+1e-4>=free and c<9.99
 return c,t0,tau,free,fixed,h,t
def save(name,rows):
 with open(name+'.csv','w',newline='') as f:
  wr=csv.DictWriter(f,fieldnames=rows[0]);wr.writeheader();wr.writerows(rows)
def avg(rows,key):return np.average([r[key] for r in rows],weights=[r['n'] for r in rows])
groups=[];cells=[];equal=[];summary=[]
for mo in raw:
 data=np.load(mo+'.npz')
 for i,control in enumerate(tc):
  tag=dict(month=mo,control=control)
  z,w,d,qual,times,draws,near=map(int,data['n'+str(i)])
  assert d+times+draws==w and w<=z
  ss=dict(**tag,archived=z,under400=w,board=d,eligible50=qual,clock=times,draw=draws,near=near)
  for sel in ['e','normal','all']:
   a=data[sel+str(i)]
   if sel=='e':assert a[:,2].sum()==near
   rows=[]
   for r in np.unique(a[:,0]):
    x,n=a[a[:,0]==r,1:].T
    if n.sum()<2400:continue
    m,v,g,k=mom(x,n);l3,l4=lm(x,n)
    rows.append(dict(**tag,selection=sel,rating=r,n=n.sum(),mean=m,sd=v**.5,cv=v**.5/m,skew=g,kurt=k,L3=l3,L4=l4))
   equal+=rows
   ss[sel+'N']=sum(r['n'] for r in rows)
   for key in ['skew','kurt','L3','L4','cv']:ss[sel+key]=avg(rows,key)
  a=data['b'+str(i)]
  rows=[]
  for band in np.unique(a[:,0]):
   part=a[a[:,0]==band];block=[]
   for low in np.unique(part[:,1]):
    col,x,n,gs=part[part[:,1]==low,2:].T
    N=n.sum();m,v,g,k=mom(x,n)
    assert N>=2400
    counts=[np.bincount((x[col==j]+1)//2,weights=n[col==j],minlength=1+(x.max()+1)//2) for j in [0,1]]
    B,W=counts
    mb,vb,*_=mom(np.arange(len(B)),B);mw,vw,*_=mom(np.arange(len(W)),W)
    ks=max(abs(B.cumsum()/B.sum()-W.cumsum()/W.sum()))
    block.append(dict(**tag,band=band,bin=low,n=N,gap=gs.sum()/N,white=W.sum(),mean=m,var=v,skew=g,kurt=k,diff=mb-mw,weight=1/(vb/(B.sum()-1)+vw/(W.sum()-1)),KS=ks))
   if len(block)>=8 and any(-50<=r['bin']<50 for r in block):rows+=block
  delta,co=wins(rows)
  ss.update(edge=delta,fitN=sum(r['n'] for r in rows),bands=len(co))
  for band,cwin in co.items():
   block=[r for r in rows if r['band']==band]
   c,t0,tau,free,fixed,h,t=duration(block,delta,cwin)
   for r in block:
    pe=cwin*(r['gap']+delta)/1000;mu,var=rel(pe);p3,p4=shape(pe)
    r.update(pe=pe,skew_pred=p3,kurt_pred=p4,mean_pred=h+t*mu,sd_pred=t*var**.5,sd=r['var']**.5)
   row=dict(**tag,band=band,n=sum(r['n'] for r in block),bins=len(block),edge=delta,win=cwin,length=c,ratio=c/cwin,shift=t0,tau=tau,loss_free=free,loss_joint=fixed,shift_joint=h,tau_joint=t,skew=avg(block,'skew'),pred=avg(block,'skew_pred'),ks=avg(block,'KS'))
   for key,sign in [('plus',1),('minus',-1)]:
    f=[r for r in block if sign*(r['gap']+delta)>50]
    row[key]=np.average([r['diff'] for r in f],weights=[r['weight'] for r in f]) if f else np.nan
   row['upset']=(row['plus']-row['minus'])/2;row['color']=(row['plus']+row['minus'])/2
   if sum(abs(r['gap']+delta)>50 for r in block)<3:row['upset']=row['color']=np.nan
   groups.append(row)
  cells+=rows
  g=[r for r in groups if r['month']==mo and r['control']==control]
  ss.update(ratio=np.median([r['ratio'] for r in g]),smaller=sum(r['ratio']<1 for r in g),pred=avg(g,'pred'))
  summary.append(ss)
save('near_equal',equal);save('bins',cells);save('bands',groups);save('samples',summary)
print('raw',sum(raw.values()),'groups',len(groups),'cells',len(cells))
for k in ['archived','under400','board','near','eN','fitN','smaller']:print(k,sum(r[k] for r in summary))
