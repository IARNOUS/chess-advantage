"""Conditional dyadic sandwich SEs for September 2025. Requires NumPy.

Run with games.bin, bins.csv, bands.csv in the working directory.
Only players.csv is written. Codes for controls follow CONTROLS below.
Each little-endian uint32 record contains two anonymous nonnegative player
indices, control, band lower edge, signed gap lower edge + 400, ending
(1 mate / 2 other decisive / 3 draw / 4 clock), White-win flag and plies.
Uses original eligibility, White edge, favorite signs and fixed moment weights.
No finite-sample multiplier. A pair is unordered even on color reversal.
"""
import csv
import os
import numpy as np

CONTROLS = ['1+0','3+0','3+2','5+0','10+0','10+5']
MONTH = '2025-09'
NGRP, NGAP, NTAG = 42, 32, 50
SIZE = NGRP * NGAP * NTAG
MASK = (1 << 32) - 1

def read():
    assert os.path.getsize('games.bin') % 32 == 0
    raw = np.memmap('games.bin', '<u4', mode='r').reshape(-1,8)
    code = np.empty(len(raw),dtype=np.int32)
    moves = np.empty(len(raw),dtype=np.uint32)
    pair = np.empty(len(raw),dtype=np.uint64)
    counts, sums, squares = np.zeros((3,SIZE))
    for start in range(0,len(raw),1_000_000):
        section=slice(start,start+1_000_000)
        x,y,c,r,g,e,w,t = raw[section].T
        assert max(x.max(),y.max())<=4_000_000 and not np.any(x==y)
        assert c.max()<6 and r.min()>=800 and r.max()<2200 and not np.any(r%200)
        assert g.max()<800 and not np.any(g%25) and e.min()>=1 and e.max()<=4
        assert w[e<=2].max(initial=0)<=1
        m=(t+1)//2
        window=np.searchsorted([10,20,40,50],m)
        cell=(c*7+(r-800)//200)*NGAP+g//25
        z=cell*NTAG+e*10+(w*(e<=2))*5+window
        code[section]=z
        moves[section]=m
        pair[section]=(np.minimum(x,y).astype(np.uint64)<<32) | np.maximum(x,y)
        counts += np.bincount(z,minlength=SIZE)
        sums += np.bincount(z,weights=m,minlength=SIZE)
        squares += np.bincount(z,weights=m.astype(float)**2,minlength=SIZE)
    return pair,code,moves,counts,sums,squares

def references():
    def group(row):
        return 7*CONTROLS.index(row['control'])+(int(row['band'])-800)//200
    def readrows(name):
        with open(name+'.csv') as f:
            for r in csv.DictReader(f):
                if r['month']==MONTH and 800<=int(r['band'])<2200:
                    yield r
    bands={group(r):r for r in readrows('bands')}
    bins=[[] for j in range(NGRP)]
    for r in readrows('bins'):
        bins[group(r)].append(r)
    assert len(bands)==NGRP
    return bands,bins

def forms(n,s,q):
    """Represent each plug-in influence as a * final move + b."""
    bands,bins=references()
    ref=np.arange(SIZE).reshape(NGRP,NGAP,5,2,5)
    u={}
    for name,ends in [('U',[1,2]),('U_mate',[1]),('U_other',[2])]:
        point=np.zeros(NGRP)
        a,b=np.zeros((2,SIZE))
        for j,rows in enumerate(bins):
            weights={1:[],-1:[]}
            for row in rows:
                adjusted=float(row['gap'])+float(bands[j]['edge'])
                if abs(adjusted)<=50:
                    continue
                g=(int(row['bin'])+400)//25
                ix=ref[j,g,ends]
                cnt=n[ix].sum(axis=(0,2))
                if name=='U':
                    assert cnt.sum()==float(row['n']) and cnt[1]==float(row['white'])
                elif min(cnt)<25:
                    continue
                assert min(cnt)>1
                mu=s[ix].sum(axis=(0,2))/cnt
                v=q[ix].sum(axis=(0,2))/cnt-mu**2
                denom=(v/(cnt-1)).sum()
                assert denom>0
                weight=1/denom
                if name=='U':
                    assert abs(weight/float(row['weight'])-1)<1e-8
                    weight=float(row['weight'])
                weights[1 if adjusted>0 else -1].append((weight,ix,cnt,mu))
            if not all(weights.values()) or sum(map(len,weights.values()))<3:
                point[j]=np.nan
                continue
            for sign,block in weights.items():
                total=sum(t[0] for t in block)
                for weight,ix,cnt,mu in block:
                    f=.5*sign*weight/total
                    point[j]+=f*(mu[0]-mu[1])
                    for k in [0,1]:
                        loc=ix[:,k,:]
                        a[loc]=f*(1-2*k)/cnt[k]
                        b[loc]=-mu[k]*a[loc]
            if name=='U':
                assert abs(point[j]-float(bands[j]['upset']))<1e-8
        u[name]=(point,a,b)
    u['U_mate_minus_other']=tuple(x-y for x,y in zip(u['U_mate'],u['U_other']))
    yield from u.items()
    x=np.arange(-87.5,100,25)/100
    for name in ('conditional','net_half','white','black'):
        point=np.zeros(NGRP)
        a,b=np.zeros((2,SIZE))
        for j in range(NGRP):
            for k,coef in enumerate(100*x/(x@x)):
                loc=ref[j,k+12]
                for window,sign in [(1,-1),(3,1)]:
                    ix=loc[:,:,window]
                    target=np.zeros((5,2))
                    if name in ('conditional','white'):
                        target[1:3,1]=1
                    elif name=='black':
                        target[1:3,0]=1
                    else:
                        target[1:3,:]=[-.5,.5]
                    inc=loc[1:3,:,window].ravel() if name=='conditional' else loc[:,:,window:].ravel()
                    den=n[inc].sum()
                    assert den>0
                    pred=(n[ix]*target).sum()/den
                    point[j]+=coef*sign*pred
                    b[inc]-=coef*sign*pred/den
                    b[ix]+=coef*sign*target/den
        yield name,(point,a,b)

def variance(pair,score):
    """Sum player score squares minus sum unordered pair score squares."""
    if not len(score): return 0.
    starts=np.r_[0,np.flatnonzero(pair[1:]!=pair[:-1])+1]
    agg=np.add.reduceat(score,starts)
    unique=pair[starts]
    n=int((unique & MASK).max())+1
    left=np.bincount((unique>>32).astype(np.intp),weights=agg,minlength=n)
    left+=np.bincount((unique & MASK).astype(np.intp),weights=agg,minlength=n)
    return float(np.sum(left**2)-np.sum(agg**2))

def evaluate(pair,code,moves,metric,params):
    point,a,b=params
    active=(a!=0)|(b!=0)
    take=active[code]
    cat=code[take]
    key=pair[take]
    score=a[cat]*moves[take]+b[cat]
    groups=cat//(NTAG*NGAP)
    assert np.abs(np.bincount(groups,weights=score)).max(initial=0)<1e-7
    del cat,take
    grad=np.arange(-6,7,2)/112.
    contrasts={'slope':grad, '900':np.eye(7)[0], '1100':np.eye(7)[1],
               '2100':np.eye(7)[6], '2100-1100':np.eye(7)[6]-np.eye(7)[1]}
    # Keep full support fixed. Unsupported estimates are NA, never imputed.
    for label,weight in contrasts.items():
        per=np.array([sum(v*w for v,w in zip(row,weight) if w!=0) for row in point.reshape(6,7)])
        idx=np.flatnonzero(weight[groups%7]!=0)
        ctrl=groups[idx]//7
        pk=key[idx]
        sc=score[idx]*weight[groups[idx]%7]
        for j,control in enumerate(CONTROLS+['all','outside bullet']):
            p=per[j-6:].mean() if j>=6 else per[j]
            v=np.nan
            if np.isfinite(p):
                if j==6:
                    v=variance(pk,sc)/36
                elif j==7:
                    keep=ctrl!=0
                    v=variance(pk[keep],sc[keep])/25
                else:
                    keep=ctrl==j
                    v=variance(pk[keep],sc[keep])
            yield [metric,control,label,p,np.sqrt(v) if v>=0 else np.nan]
        del idx,ctrl,pk,sc

def main():
    assert __debug__
    pair,code,moves,n,s,q=read()
    order=np.argsort(pair)
    pair,code,moves=pair[order],code[order],moves[order]
    del order
    output=[]
    for metric,params in forms(n,s,q):
        output.extend(evaluate(pair,code,moves,metric,params))
    with open('players.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['metric','control','contrast','estimate','se'])
        w.writerows(output)

if __name__=='__main__':
    main()
