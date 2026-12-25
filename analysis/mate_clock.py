"""At rating midpoint 1100, checkmate-only U with clock exits treated as censoring.
Run from results/ or via reproduce.py. All contrasts retain full-horizon
checkmate weights. Standard errors include estimation of censoring survival,
but treat the bin weights and favorite assignments as fixed. No player clusters.
"""
from pathlib import Path
import csv, numpy as np
root=Path(__file__).resolve().parents[1]
controls=['1+0','3+0','3+2','5+0','10+0','10+5']
def read(f):
    with open(f+'.csv') as stream: return list(csv.DictReader(stream))
def stats(p,n,e,w,h=None,censor=False):
    # Events at tied plies precede clock exits. Nonmate wins and normal draws
    # are competing events. Censor weights are inverse probability of no prior flag.
    x=(p+1)//2
    c=e==4
    risk=np.bincount(p,weights=n)[::-1].cumsum()[::-1]
    censor_count=np.bincount(p,weights=n*c,minlength=len(risk))
    after=np.r_[risk[1:],0.]
    before=after+censor_count
    if h and (len(risk)<=2*h or risk[2*h]<25):return None
    ipw=np.ones(len(risk))
    if censor:
        ipw[1:]=np.cumprod(before[:-1]/after[:-1])
    d=0.
    residual=np.zeros(len(p))
    for side in [0,1]:
        include=(e==1)&(w==side)
        if h:include&=x<=h
        if n[include].sum()<25:return None
        z=ipw[p]*include
        mu=np.average(x,weights=n*z)
        d+=(1-2*side)*mu
        residual+=(1-2*side)*(x-mu)*z/(n@z)
    # One empirical count at ply t changes all inverse survival weights
    # at subsequent plies. Differentiate the log of their product.
    score=residual.copy()
    if censor:
        a=np.bincount(p,weights=residual*n,minlength=len(risk))
        tail=np.r_[a[:0:-1].cumsum()[::-1],0.]
        common=np.r_[0.,np.cumsum(tail[:-1]*(1/before[:-1]-1/after[:-1]))]
        score+=common[p]+c*np.divide(tail,before,out=np.zeros_like(tail),where=before>0)[p]
    assert abs(n@score)<1e-9
    return d,float(n@(score**2)),score
def main():
    bands=read('bands')
    bins=read('bins')
    ref=read('ending_profiles')
    rows=[]
    for file in sorted((root/'data/endings').glob('*.npz')):
        mo=file.stem
        with np.load(file) as data:
            for i,c in enumerate(controls):
                def select(r):return r['month']==mo and r['control']==c
                edge=float(next(r for r in bands if select(r) and int(r['band'])==1000)['edge'])
                raw=data['c'+str(i)].astype('int64')
                pairs=[]
                for r in bins:
                    if not select(r) or int(r['band'])!=1000:continue
                    g=float(r['gap'])+edge
                    if abs(g)<=50:continue
                    e,w,p,n=raw[(raw[:,0]==1000)&(raw[:,1]==int(r['bin'])),2:].T
                    x=(p+1)//2
                    v0=0.
                    for side in [0,1]:
                        ix=(e==1)&(w==side)
                        total=n[ix].sum()
                        v0+=np.average((x[ix]-np.average(x[ix],weights=n[ix]))**2,weights=n[ix])/(total-1)
                    pairs.append((np.sign(g),1/v0,p,n,e,w))
                for h in [50,60,70]:
                    rec=[]
                    for sign,prec,p,n,e,w in pairs:
                        raw=stats(p,n,e,w,h)
                        if raw is None:continue
                        full=stats(p,n,e,w)
                        adj=stats(p,n,e,w,h,True)
                        delta=adj[0]-raw[0]
                        rec.append([sign,prec,full[0],full[1],raw[0],raw[1],adj[0],adj[1],delta,n@(adj[2]-raw[2])**2,n.sum(),n[e==4].sum(),n[e==1].sum(),n[(e==1)&(p<=2*h)].sum()])
                    if len(rec)<3 or {r[0] for r in rec}!={1,-1}:
                        print('unsupported',mo,c,h,len(rec));continue
                    a=np.array(rec)
                    weights=a[:,1]*a[:,0]/2
                    for sign in [-1,1]:
                        ix=a[:,0]==sign
                        weights[ix]/=a[ix,1].sum()
                    row=dict(month=mo,control=c,horizon=h,available=len(pairs),used=len(a))
                    for j,name in enumerate(['full','restricted','weighted','change']):
                        row[name]=weights@a[:,2+2*j]
                        row[name+'_se_working']=np.sqrt((weights**2)@a[:,3+2*j])
                    for j,name in enumerate(['all_records','clock','mates','mates_to_horizon']):
                        row[name]=int(a[:,10+j].sum())
                    if h==50:
                        assert len(a)==len(pairs)
                        u=next(r for r in ref if select(r) and r['midpoint']=='1100')
                        assert abs(row['full']-float(u['mate']))<1e-9
                    rows.append(row)
    with open('mate_clock.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    for h in (50,60,70):
        for c in controls:
            z=[r for r in rows if r['horizon']==h and r['control']==c]
            if not z:continue
            print(c,h,len(z),sum(r['used']<r['available'] for r in z),
                  *[round(float(np.median([r[k] for r in z])),5) for k in ('full','restricted','weighted','change')],
                  'negative',sum(r['weighted']<0 for r in z), 'weighted range',np.round([min(r['weighted'] for r in z),max(r['weighted'] for r in z)],4))
if __name__=='__main__':main()
