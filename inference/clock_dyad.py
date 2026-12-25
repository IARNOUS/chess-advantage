"""September 2025 dyadic uncertainty at 1100 for checkmate timing through move 50.
Run beside history.bin (nine <u4 columns), bands.csv, bins.csv, players.py,
and mate_clock.py. The ninth field is ignored. Uses full-horizon mate precision
weights within favorite color. As in mate_clock.stats, IPCW scores include
estimation of censoring survival. Eligibility, signs and precisions are fixed.
"""
import csv
from pathlib import Path
import numpy as np
from players import MONTH, CONTROLS, references, variance
from mate_clock import stats

def analyze():
    bands,bins=references()
    selected={}
    for c in range(len(CONTROLS)):
        j=7*c+1
        for row in bins[j]:
            diff=float(row['gap'])+float(bands[j]['edge'])
            if abs(diff)>50:
                selected[(c,int(row['bin'])+400)]=(np.sign(diff),row)
    path=Path('history.bin')
    assert path.stat().st_size%36==0
    data=np.memmap(path,'<u4',mode='r').reshape(-1,9)
    parts=[]
    for start in range(0,len(data),1000000):
        block=data[start:start+1000000]
        parts.append(block[block[:,3]==1000,:8])
    band=np.concatenate(parts)
    del parts
    assert band[:,2].max()<6 and band[:,4].max()<800
    code=band[:,2]*800+band[:,4]
    by_control=[[] for _ in CONTROLS]
    for (c,g),(sign,row) in selected.items():
        a,b,_,_,_,e,w,p=band[code==800*c+g].T
        assert np.all(a!=b) and max(a.max(),b.max())<=4000000
        assert e.min()>=1 and e.max()<=4 and w.max()<=1
        assert sum_board(e,w)==(int(row['n']),float(row['white']))
        pair=(np.minimum(a,b).astype(np.uint64)<<32)|np.maximum(a,b)
        key=10*p+2*e+w
        counts=np.bincount(key)
        ix=counts.nonzero()[0]
        n=counts[ix]
        p,e,w=ix//10,ix%10//2,ix%2
        x=(p+1)//2
        v=0.
        for side in (0,1):
            k=(e==1)&(w==side)
            assert n[k].sum()>=25
            mu=np.average(x[k],weights=n[k])
            v+=np.average((x[k]-mu)**2,weights=n[k])/(n[k].sum()-1)
        raw=stats(p,n,e,w,50)
        adj=stats(p,n,e,w,50,True)
        assert raw is not None and adj is not None and v>0
        point=np.array([raw[0],adj[0],adj[0]-raw[0]])
        lookup=np.zeros((len(counts),3))
        lookup[ix]=np.column_stack([raw[2],adj[2],adj[2]-raw[2]])
        by_control[c].append((sign,1/v,point,pair,lookup[key]))
    points=[]
    scores=[]
    pairs=[]
    for rows in by_control:
        assert len(rows)>=3 and {r[0] for r in rows}=={-1,1}
        point=np.zeros(3)
        sc,pk=[],[]
        for sign,precision,estimate,pair,score in rows:
            coef=.5*sign*precision/sum(r[1] for r in rows if r[0]==sign)
            point+=coef*estimate
            sc.append(coef*score)
            pk.append(pair)
        points.append(point)
        scores.append(np.concatenate(sc))
        pairs.append(np.concatenate(pk))
    for i,control in enumerate(CONTROLS+['all','outside bullet']):
        group=slice(i,i+1) if i<6 else slice(i-6,6)
        point=np.mean(points[group],axis=0)
        pair=np.concatenate(pairs[group])
        order=np.argsort(pair)
        pair=pair[order]
        score=np.concatenate(scores[group])[order]/len(points[group])
        assert np.max(np.abs(score.sum(axis=0)))<1e-7
        for label,estimate,s in zip(['restricted','weighted','change'],point,score.T):
            v=variance(pair,s)
            assert np.isfinite(v) and v>=0
            yield [MONTH,control,1100,50,label,estimate,np.sqrt(v)]

def sum_board(e,w):
    return np.count_nonzero(e<=2),w[e<=2].sum()

if __name__=='__main__':
    assert __debug__
    output=list(analyze())
    with open('clock_dyad.csv','w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['month','control','midpoint','horizon','metric','estimate','se'])
        writer.writerows(output)
