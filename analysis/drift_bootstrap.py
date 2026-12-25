"""September 2025 fixed-design independent-game resampling diagnostic.
Run python drift_bootstrap.py ROOT, where ROOT contains data/ and results/.
The interval describes an artificial independent-game resampling experiment.
It is neither a repeated-player confidence interval nor a model adequacy test.
"""
import argparse
import csv
from pathlib import Path
import time
import numpy as np

CONTROLS=('1+0','3+0','3+2','5+0','10+0','10+5')

def draws(a,reference,rng,R):
    # Each resample fixes original counts, bin eligibility and bin mean gap.
    # Draw the joint winner by ply histogram so the two fits remain paired.
    group=[]; gaps=[]; counts=[]; values=[]
    for j,r in enumerate(reference):
        A=a[a[:,0]==int(r['band'])]
        for lo in np.unique(A[:,1]):
            y,l,n,g=A[A[:,1]==lo,2:].T
            N=n.sum()
            assert N>=2400
            group.append(j);gaps.append(g.sum()/N);counts.append(N)
            weights=np.vstack((n,rng.multinomial(N,n/N,size=R)))
            # Center about original cell mean for stable moments.
            z=l-n@l/N
            stats=weights@np.stack([y,z,z*z,z**3,z**4],axis=1)
            W,h,h2,h3,h4=stats.T
            h=h/N;h2=h2/N;h3=h3/N;h4=h4/N
            mu=h+n@l/N
            v=h2-h*h
            k=(h4-4*h*h3+6*h*h*h2-3*h**4)/v**2-3
            values.append([W,mu,v,k])
    assert sum(counts)==sum(int(r['n']) for r in reference)
    return np.array(group),np.array(gaps),np.array(counts),*np.array(values).transpose(1,2,0)

def solve(group,gap,n,W,mu,v,k):
    # Columns are gap bins sorted by band. Axis 0 is original, then replicates.
    start=np.r_[0,1+np.flatnonzero(np.diff(group))]
    def sums(a):return np.add.reduceat(a,start,axis=1)
    shape=(len(W),len(start))
    edge=np.full((len(W),1),20.)
    win=np.full(shape,2.)
    for _ in range(40):
        X=2*(gap+edge)/1000
        p=1/(1+np.exp(-X*win[:,group]))
        w=n*p*(1-p)
        E=2*win[:,group]/1000
        r=W-n*p
        H=sums(w*X*X)
        J=sums(w*X*E)
        b=sums(r*X)
        de=(np.sum(E*r,axis=1)-np.sum(b*J/H,axis=1))/(np.sum(w*E*E,axis=1)-np.sum(J*J/H,axis=1))
        dw=(b-J*de[:,None])/H
        edge+=de[:,None];win+=dw
        if max(abs(de).max(),abs(dw).max())<1e-9: break
    else:raise ValueError("winner model convergence")
    assert np.all(win>0)
    x=(gap+edge)/1000
    wm=n/v;wv=n/((k+2)*v*v)
    sw=sums(wm)
    m0=sums(wm*mu)/sw
    def prof(c):
        z=np.maximum(abs(c[:,group]*x),1e-8)
        t=np.tanh(z)
        a=t/z
        b=np.where(z<.01,2/3-8*z*z/15+34*z**4/105,(t-z*(1-t*t))/(z**3))
        a0=sums(wm*a)/sw
        A=sums(wm*(a-a0[:,group])**2)
        B=sums(wm*(a-a0[:,group])*(mu-m0[:,group]))
        C=sums(wv*b*b)
        D=sums(wv*b*v)
        def scale(A,B):
            tau=np.sqrt(D/C)
            for _ in range(10):
                delta=(2*C*tau**3+(A-2*D)*tau-B)/(6*C*tau**2+A-2*D)
                tau-=delta
                if abs(delta).max()<1e-11:break
            return tau
        tau=scale(A,B)
        shift=m0-tau*a0
        if np.any(shift<0):
            tau=np.where(shift<0,scale(sums(wm*a*a),sums(wm*a*mu)),tau)
            shift=np.maximum(shift,0)
        assert np.all(tau>0)
        tau=tau[:,group]
        return sums(wm*(mu-shift[:,group]-tau*a)**2+wv*(v-tau*tau*b)**2)
    left=np.zeros(shape);right=np.full(shape,10.)
    for _ in range(45):
        p=(2*left+right)/3;q=(left+2*right)/3
        first=prof(p)<=prof(q)
        left=np.where(first,left,p);right=np.where(first,q,right)
    c=(left+right)/2
    loss=prof(c)
    zero=prof(np.zeros(shape))
    c=np.where(zero<=loss+1e-7,0.,c)
    assert np.all(c<9.99) and np.all(np.minimum(loss,zero)<=prof(win)+1e-4)
    return edge,win,c

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    parser.add_argument('--draws',default=1000,type=int)
    parser.add_argument('--seed',default=20261225,type=int)
    parser.add_argument('--output',default='drift_resamples.csv')
    args=parser.parse_args()
    t0=time.monotonic()
    rng=np.random.default_rng(args.seed)
    with (args.root/'results'/'bands.csv').open() as f:
        rows=[r for r in csv.DictReader(f) if r['month']=='2025-09']
    assert len(rows)==56 and sum(int(r['n']) for r in rows)==40997273
    ratios=[]
    with np.load(args.root/'data'/'2025-09.npz') as data:
        for i,control in enumerate(CONTROLS):
            ref=sorted((r for r in rows if r['control']==control),key=lambda r:int(r['band']))
            synthetic=draws(data['b'+str(i)],ref,rng,args.draws)
            edge,win,length=solve(*synthetic)
            assert abs(edge[0,0]-float(ref[0]['edge']))<1e-7
            assert np.max(abs(win[0]-np.array([float(r['win']) for r in ref])))<1e-7
            ratio=length/win
            err=np.max(abs(ratio[0]-np.array([float(r['ratio']) for r in ref])))
            print(control,len(ref),'max ratio difference on original data',err,flush=True)
            assert err<1e-4
            ratios.append(ratio)
    R=np.hstack(ratios)
    med=np.median(R,axis=1);zero=np.sum(R==0,axis=1)
    with Path(args.output).open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['replicate','median_ratio','zero_duration_fits','groups_below_one'])
        for i in range(len(R)):writer.writerow([i,med[i],zero[i],np.sum(R[i]<1)])
    print('Replicate 0 is original data. Medians and zero fits:',med[0],zero[0])
    print('Bootstrap SE and 2.5/50/97.5 percentiles:',np.std(med[1:],ddof=1),np.quantile(med[1:],[.025,.5,.975]))
    print('Bootstrap zero count min/median/max:',np.quantile(zero[1:],[0,.5,1]))
    print('Replicates',args.draws,'seed',args.seed,'seconds',round(time.monotonic()-t0,2))

if __name__=='__main__':
    main()
