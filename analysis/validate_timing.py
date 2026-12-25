"""Numerical sanity checks of the richer conditional timing fit and historical transfers."""
import csv
from pathlib import Path
from itertools import product
import sys
import numpy as np
from timing import basis,odds,first_hit,CONTROLS,MONTHS,BANDS,MODELS,extract
def read(f):
    with Path(f+'.csv').open() as stream:return list(csv.DictReader(stream))
def checks():
    s=np.array([.05,.15,.5,.85,.9,0,.9]);q=np.array([.6,2,.5,2,3,.5,0])
    d=np.array([1,3,5,6,7,12,25,45,80])
    y=np.array([-1.,-.5,0.,.5,1])[None,None,:]
    params=basis(d,30,s,q)
    L,J=odds(.6,y,params)
    numer=(odds(.600001,y,params)[0]-odds(.599999,y,params)[0])/2e-6
    assert np.max(abs(J-numer))<2e-8
    assert np.max(abs(L[-2]-.6*y/(1+.5*d[:,None]/30)))<1e-12
    assert np.all(np.diff(L[-1,:,-1])>0)
    # Numerical integration over random drifts; independent check of odds formula.
    v,w=np.polynomial.hermite.hermgauss(128)
    m=.3*y
    V=m[:,:,:,None]+np.sqrt(2*q[:,None,None,None])*v
    def score(sign):
        total=0
        for dist in (1-s,1+s):
            dist=dist[:,None]
            g=first_hit(dist,d/30)
            tilt=sign*V*dist[:,:,None,None]-.5*V**2*d[None,:,None,None]/30
            total+=g[:,:,None]*(np.exp(tilt)@w)
        return total
    check=np.log(score(1)/score(-1))
    print('max odds error vs quadrature',np.max(abs(check-L)))
    assert np.max(abs(check-L))<1e-8
    # Check image and sine series against one another near the switching point.
    a=np.linspace(.1,1.9,80)
    for t in [.18,.2,.22]:
        g1=sum((a+4*k)*np.exp(-(a+4*k)**2/(2*t))/np.sqrt(2*np.pi*t**3) for k in range(-5,6))
        g2=sum(np.pi*k/4*np.sin(k*np.pi*a/2)*np.exp(-k*k*np.pi**2*t/8) for k in range(1,31))
        assert np.max(abs(g1-g2))<1e-12
def manual(root,prefix):
    train=read(prefix+'_fits')
    target=read(prefix+'_test')
    out=[]
    for m in MONTHS:
        with np.load(root/'data'/(m+'.npz')) as data:
            for i,c in enumerate(CONTROLS):
                a=data['b'+str(i)]
                for b in BANDS:
                    n,y,x=extract(a,b)
                    ref=[r for r in target if r['control']==c and int(r['band'])==b and r['month']==m]
                    params=[r for r in train if r['control']==c and int(r['band'])==b]
                    assert len(params)==5
                    for row in params:
                        name=row['model']
                        s,q=map(float,(row['s'],row['q']))
                        alpha=np.array([float(row['alpha_'+str(day)]) for day in range(1,81,10)]).repeat(10)[:,None]
                        beta=np.array([float(row['beta_'+str(day)] if name=='free' else row['beta_1']) for day in range(1,81,10)]).repeat(10)[:,None]
                        pars=basis(np.arange(1,81),30,np.array([s]),np.array([q]))
                        link,J=odds(beta,x,pars)
                        p=(1/(1+np.exp(-alpha-link[0])))
                        loss=-(y*np.log(p)+(n-y)*np.log1p(-p)).sum()
                        if m==MONTHS[0]:
                            assert abs(loss-float(row['nll']))<1e-8
                            assert abs((y-n*p).reshape(8,-1).sum(1)).max()<1e-5
                            assert abs(((y-n*p)*J[0]).sum())<1e-5
                        else:
                            assert abs(loss-float(ref[0][name]))<1e-8
                    if m==MONTHS[0]:
                        row=next(r for r in params if r['model']=='both')
                        s,q,beta=map(float,(row['s'],row['q'],row['beta_1']))
                        pars=basis(np.array([15,45]),30,np.array([s]),np.array([q]))
                        L=odds(beta,np.array([.8]),pars)[0].ravel()
                        alpha=np.array([float(row['alpha_'+str(t)]) for t in (11,41)])
                        prob=.5*(1/(1+np.exp(-alpha-L))+1/(1+np.exp(alpha-L)))
                        out.append(dict(control=c,band=b,s=s,q=q,prob15=prob[0],prob45=prob[1],delta_pp=100*(prob[1]-prob[0])))
    print('Score gradients and all held-month losses verified independently from coefficient files.')
    for b in BANDS:
        r=[x for x in out if x['band']==b]
        print('midpoint',b+100,'color-balanced 80-point favorite, move 45 minus move 15 (pp)',[round(t['delta_pp'],2) for t in r])
    with open(prefix+'_illustration.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=out[0])
        w.writeheader();w.writerows(out)
if __name__=='__main__':
    checks()
    manual(Path(sys.argv[1]),'timing')
