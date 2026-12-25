"""November grid support and a marginal diagnostic for the uncalibrated process.

Run from results: python ../analysis/timing_profile.py ..
Requires timing.py, data/2026-11.npz, results/timing_fits.csv and NumPy.
Support cutoffs are descriptive. The grouped game likelihood does not account
for repeat players, grid search, boundary parameters or 42 comparisons.
"""
import argparse
import csv
from itertools import product
from pathlib import Path
import sys
import numpy as np

sys.dont_write_bytecode=True
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('root',type=Path)
root=parser.parse_args().root.resolve()
sys.path.insert(0,str(root/'analysis'))
from timing import S,Q,BANDS,CONTROLS,extract,fit,basis,first_hit,save

SCALE=30
MOVES=np.arange(1,81)
LR1=3.841458820694124
LR2=5.991464547107979

def quadrature(order,scale=SCALE):
    """Composite Gauss-Legendre rule, splitting near zero for early exits."""
    z,w=np.polynomial.legendre.leggauss(order)
    edges=np.r_[0.,.00025,.001,.004,.012,MOVES/scale,.2]
    edges=np.unique(edges[(edges>=0)&(edges<=MOVES[-1]/scale)])
    h=.5*np.diff(edges)[:,None]
    return edges[:-1,None]+h*(z+1),h*w,np.searchsorted(edges,MOVES/scale)

def core(s,q,beta,x,weights,rule):
    """Predict M=ceil(30T) conditional on M<=80 for each fixed gap.

    Start at either +s or -s with equal probability, boundary +-1, unit
    Brownian variance rate and independent drift N(beta*x/2,q), no delay.
    Averaging both exit directions over the two starts yields the cosh.
    No empirical intercept enters this duration calculation.
    """
    u,w,end=rule
    D=1+u*q
    m=(.5*beta*x)[None,None,:]
    mass=0
    for d in (1.-s,1.+s):
        # Omitted image-series terms are below double precision near zero.
        ok=(d*d<1360*u)
        p=np.zeros_like(u)
        p[ok]=first_hit(d,u[ok])
        prefactor=w*p*np.exp(.5*q*d*d/D)/np.sqrt(D)
        mass=mass+np.einsum('ij,ijk->ik',prefactor,np.cosh((d/D)[:,:,None]*m)
                    *np.exp((-.5*u/D)[:,:,None]*m**2))
    mass=np.add.reduceat(mass,np.r_[0,end[:-1]],axis=0)
    prob=mass.sum(axis=0)
    assert (mass>=0).all() and (prob>0).all() and (prob<=1+1e-10).all()
    mix=(mass/prob)@(weights/weights.sum())
    assert abs(mix.sum()-1)<1e-11
    return mix

def main():
    with (root/'results'/'timing_fits.csv').open() as f:
        ref={(r['control'],int(r['band'])):r for r in csv.DictReader(f) if r['model']=='both'}
    s,q=np.array(list(product(S,Q))).T
    pars=basis(MOVES,SCALE,s,q)
    profiles=[];cells=[];plot=[]
    coarse,rule=quadrature(8),quadrature(16)
    # Independent check at s=q=beta=0 via the exact survival series.
    k=np.arange(60)[:,None]
    survival=(4/np.pi*(-1.)**k/(2*k+1)*np.exp(-np.pi**2*(2*k+1)**2*MOVES/(8*SCALE))).sum(axis=0)
    null=core(0.,0.,0.,np.array([0.]),np.ones(1),rule)
    assert np.max(abs(null.cumsum()-(1-survival)/(1-survival[-1])))<1e-11
    with np.load(root/'data'/'2026-11.npz') as f:
        for i,c in enumerate(CONTROLS):
            arr=f['b'+str(i)]
            for b in BANDS:
                n,y,x=extract(arr,b)
                loss,_,a,beta=fit((n,y,x),pars)
                j=loss.argmin()
                v=beta[j,0]
                r=ref[c,b]
                assert int(r['games'])==n.sum()
                assert abs(loss[j]-float(r['nll']))<1e-6
                assert s[j]==float(r['s']) and q[j]==float(r['q'])
                assert abs(v-float(r['beta_1']))<1e-7
                assert np.max(abs(a[j]-[float(r[f'alpha_{k}']) for k in MOVES[::10]]))<1e-7
                dev=2*(loss-loss[j])
                grid=dev.reshape(len(S),len(Q))
                ps=grid.min(axis=1);pq=grid.min(axis=0)
                row=dict(control=c,band=b,games=int(n.sum()),s=s[j],q=q[j],beta=v,
                         joint_points=int((dev<=LR2).sum()),lr_origin=dev[0])
                for name,values,profile in [('s',S,ps),('q',Q,pq)]:
                    support=values[profile<=LR1]
                    row.update({name+'_lo':support.min(),name+'_hi':support.max(),
                                name+'_lr0':profile[0],name+'_set':' '.join(map(str,support))})
                for k in range(len(dev)):
                    profiles.append(dict(control=c,band=b,s=s[k],q=q[k],beta=beta[k,0],
                                deviance=dev[k],s_profile=ps[k//len(Q)],q_profile=pq[k%len(Q)],
                                joint_support=int(dev[k]<=LR2)))
                mask=n>0
                args=s[j],q[j],v,x[mask],n[mask]
                pred=core(*args,rule)
                check=core(*args,coarse)
                by_gap=core(s[j],q[j],v,(x*n).sum(0)/n.sum(0),n.sum(0),rule)
                actual=n.sum(1)/n.sum()
                row.update(observed_p10=actual[:10].sum(),core_p10=pred[:10].sum(),
                           observed_mean=actual@MOVES,core_mean=pred@MOVES,
                           quadrature_max_cdf_error=abs((pred-check).cumsum()).max(),
                           gap_pool_max_cdf_change=abs((pred-by_gap).cumsum()).max())
                cells.append(row)
                for m,o,p,co,cp in zip(MOVES,actual,pred,actual.cumsum(),pred.cumsum()):
                    plot.append(dict(control=c,band=b,games=int(n.sum()),move=m,
                                     observed=o,core=p,observed_cdf=co,core_cdf=cp))
    assert len(cells)==42
    save('timing_support',cells)
    save('timing_profile',profiles)
    save('timing_duration',plot)
    print('maximum CDF checks',*[max(r[k] for r in cells) for k in
           ('quadrature_max_cdf_error','gap_pool_max_cdf_change')])
    for b in [None,*BANDS]:
        rows=[r for r in cells if b is None or r['band']==b]
        N=sum(r['games'] for r in rows)
        print('midpoint',b+100 if b else 'all',N,'excl s=0, q=0, origin',
              *[sum(r[k]>t for r in rows) for k,t in [('s_lr0',LR1),('q_lr0',LR1),('lr_origin',LR2)]],
              'observed, core P10 & mean',*[round(sum(r[k]*r['games'] for r in rows)/N,6)
                   for k in ('observed_p10','core_p10','observed_mean','core_mean')],
              'core P10 larger',sum(r['core_p10']>r['observed_p10'] for r in rows))
        if b in [1000,2000]:
            for r in rows:
                print(r['control'],*[r[k] for k in ('s','s_lo','s_hi','q','q_lo','q_hi')])
if __name__=='__main__':
    main()
