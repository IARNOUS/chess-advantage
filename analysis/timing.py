"""Conditional winner-time model and retrospective transfer to historical months.
Run with Python >= 3.11, NumPy >= 2.0. Argument is publication repository root.
Output files go to current working directory. No raw game or account data.
"""
from pathlib import Path
from itertools import product
import argparse
import csv
import numpy as np

MONTHS=('2026-11','2025-09','2026-01','2026-09','2026-10')
CONTROLS=('1+0','3+0','3+2','5+0','10+0','10+5')
BANDS=range(800,2200,200)
S=np.array([0,.05,.1,.15,.20,.25,.30,.35,.40,.45,.50,.55,.60,.65,.70,.75,.80,.85,.90])
Q=np.array([0,.025,.05,.10,.15,.2,.3,.4,.5,.65,.8,1.,1.25,1.5,2.,3.])
MODELS=('constant','drift','start','both','free')

def extract(data,b,lo=1,hi=80):
    """Use all eight signed gap bins in [-100,100), exact final full move.
    x is the cell mean gap (in hundreds), pooled over both winners.
    """
    d=(data[:,3]+1)//2
    keep=(data[:,0]==b)&(data[:,1]>=-100)&(data[:,1]<100)&(d>=lo)&(d<=hi)
    z=data[keep]
    dates=d[keep]
    assert np.array_equal(np.unique(z[:,1]),np.arange(-100,100,25))
    idx=8*(dates-lo)+(z[:,1]+100)//25
    n,y,gap=[np.bincount(idx,weights=arr,minlength=(hi-lo+1)*8).reshape(-1,8)
             for arr in (z[:,4],z[:,4]*z[:,2],z[:,5])]
    assert n.sum()==z[:,4].sum() and np.all(y<=n)
    x=np.divide(gap,100*n,out=np.zeros_like(n),where=n>0)
    return n,y,x

def first_hit(distance,u):
    """Zero-drift density to upper boundary after starting distance d from +1.
    Use the image series near zero and the sine series elsewhere.
    """
    dist,tt=np.broadcast_arrays(distance,u)
    out=np.zeros_like(dist)
    early=tt<.2
    d=dist[early];t=tt[early]
    for k in range(-4,5):
        a=d+4*k
        out[early]+=a*np.exp(-a*a/(2*t))/np.sqrt(2*np.pi*t**3)
    d=dist[~early];t=tt[~early]
    for k in range(1,25):
        out[~early]+=np.pi*k/4*np.sin(k*np.pi*d/2)*np.exp(-k*k*np.pi**2*t/8)
    assert np.all(out>0)
    return out

def basis(days,scale,s,q):
    u=days[None,:]/scale
    D=1+u*q[:,None]
    a,b=1-s[:,None],1+s[:,None]
    # Gaussian integral for the upper boundary weights; the lower swaps m -> -m.
    A=first_hit(a,u)*np.exp(.5*q[:,None]*a*a/D)
    B=first_hit(b,u)*np.exp(.5*q[:,None]*b*b/D)
    h=(A-B)/(A+B)
    return s[:,None,None],D[:,:,None],h[:,:,None]

def odds(beta,x,pars):
    """Return exact log odds term and derivative w.r.t. beta (twice drift per 100)."""
    s,D,h=pars
    z=beta*x/D
    v=np.tanh(.5*z*s)
    L=z-2*np.arctanh(v*h)
    J=x/D*(1-s*h*(1-v*v)/(1-(v*h)**2))
    return L,J

def fit(data,pars,decoupled=False):
    """Grouped binomial Fisher scoring, profiling out one intercept per 10 moves."""
    n,y,x=data
    count=len(pars[0])
    stages=len(n)//10
    assert len(n)==stages*10
    def group(a):
        return a.reshape(count,stages,-1).sum(axis=2)
    a=np.zeros((count,stages))
    beta=np.full((count,stages if decoupled else 1),.4)
    def repeat(z):
        return (np.repeat(z,10,axis=1) if z.shape[1]>1 else z)[:,:,None]
    def total(z):
        return z if decoupled else z.sum(axis=1,keepdims=True)
    for _ in range(25):
        link,J=odds(repeat(beta),x,pars)
        eta=repeat(a)+link
        p=1/(1+np.exp(-eta))
        residual=y-n*p
        w=n*p*(1-p)
        h0=group(w)
        h1=group(w*J)
        h2=group(w*J*J)
        s0=group(residual)
        s1=group(residual*J)
        step=total(s1-s0*h1/h0)/total(h2-h1*h1/h0)
        da=(s0-h1*step)/h0
        beta+=step
        a+=da
        if max(abs(step).max(),abs(da).max())<1e-8:
            break
    else:
        raise ArithmeticError('Fisher scoring did not converge.')
    eta=repeat(a)+odds(repeat(beta),x,pars)[0]
    ll=group(n*np.logaddexp(0,eta)-y*eta).sum(axis=1)
    return ll,eta,a,beta

def choose(data,days,scale):
    grid=np.array(list(product(S,Q)))
    s,q=grid.T
    def single(pars):return tuple(x[:1] for x in pars)
    pars=basis(days,scale,s,q)
    ll,eta,a,beta=fit(data,pars)
    ll2,e2,a2,b2=fit(data,single(pars),True)
    assert ll2[0]<=ll[0]+1e-6
    masks=[(s==0)&(q==0),s==0,q==0,np.ones_like(q,dtype=bool)]
    ids=[np.flatnonzero(k)[np.argmin(ll[k])] for k in masks]
    settings=list(zip(s[ids].tolist(),q[ids].tolist()))
    return (*[np.concatenate([v[ids],w]) for v,w in ((ll,ll2),(eta,e2),(a,a2))],list(beta[ids])+list(b2),settings+[(0.,0.)])

def save(name,rows):
    with Path(name+'.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        writer.writeheader()
        writer.writerows(rows)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    parser.add_argument('--scale',default=30,type=float)
    parser.add_argument('--lo',default=1,type=int)
    parser.add_argument('--hi',default=80,type=int)
    parser.add_argument('--prefix',default='timing')
    args=parser.parse_args()
    lo,hi,scale=args.lo,args.hi,args.scale
    assert (lo-1)%10==0 and hi%10==0 and hi>=lo and scale>0
    days=np.arange(lo,hi+1)
    files={m:np.load(args.root/'data'/(m+'.npz')) for m in MONTHS}
    params=[];transfers=[];summary=[]
    for i,c in enumerate(CONTROLS):
        arrays={m:f['b'+str(i)] for m,f in files.items()}
        for b in BANDS:
            train=extract(arrays[MONTHS[0]],b,lo,hi)
            loss,eta,a,betas,grid=choose(train,days,scale)
            for j,model in enumerate(MODELS):
                s,q=grid[j]
                row=dict(control=c,band=b,model=model,games=int(train[0].sum()),nll=loss[j],s=s,q=q)
                for w,v in enumerate(a[j]):
                    row['alpha_'+str(lo+10*w)]=v
                for w,v in enumerate(betas[j]):
                    row['beta_'+str(lo+10*w)]=v
                params.append(row)
            gs,gq=np.array(grid).T
            pars=basis(days,scale,gs,gq)
            for m in MONTHS[1:]:
                n,y,x=extract(arrays[m],b,lo,hi)
                beta=np.array([np.broadcast_to(z,(len(days)//10,)) for z in betas])
                logit=np.repeat(a,10,axis=1)[:,:,None]+odds(np.repeat(beta,10,axis=1)[:,:,None],x,pars)[0]
                nll=(n*np.logaddexp(0,logit)-y*logit).sum(axis=(1,2))
                row=dict(month=m,control=c,band=b,games=int(n.sum()))
                row.update({model:val for model,val in zip(MODELS,nll)})
                transfers.append(row)
    save(args.prefix+'_fits',params)
    save(args.prefix+'_test',transfers)
    for c in CONTROLS:
        for m in MONTHS[1:]:
            rows=[r for r in transfers if r['control']==c and r['month']==m]
            assert len(rows)==7
            games=sum(t['games'] for t in rows)
            row=dict(month=m,control=c,games=games)
            for k in MODELS:row[k]=sum(t[k] for t in rows)/games
            summary.append(row)
    save(args.prefix+'_summary',summary)
    print('training',sum(r['games'] for r in params if r['model']=='both'))
    print('transfer',sum(x['games'] for x in summary))
    print('Gain in 1e-6 nats/game vs constant, and comparisons improved')
    for c in [*CONTROLS,'all']:
        rows=[r for r in summary if c=='all' or r['control']==c]
        n=sum(r['games'] for r in rows)
        print(c,*[('%s %.3f %i' % (k,1e6*sum(t['games']*(t['constant']-t[k]) for t in rows)/n,sum(t[k]<t['constant'] for t in rows))) for k in MODELS[1:]])
    for b in BANDS:
        rows=[r for r in transfers if r['band']==b]
        n=sum(r['games'] for r in rows)
        print(b+100,'scores',*[round(1e6*sum(t['constant']-t[k] for t in rows)/n,3) for k in MODELS[1:]],'fits',[(r['s'],r['q']) for r in params if r['model']=='both' and r['band']==b])
    print('overall nats',*[sum(t['games']*t[k] for t in summary)/sum(t['games'] for t in summary) for k in MODELS])

if __name__=='__main__':
    main()
