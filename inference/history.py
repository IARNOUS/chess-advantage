"""September, days 16-30. Fixed full-month signs and precision weights.
Paired September sensitivities for board and checkmate timing separately.
Run with history.bin, bands.csv, bins.csv and players.py in this private directory.
"""
import csv, os
import numpy as np
from players import variance, references, CONTROLS
def main():
    assert __debug__ and os.path.getsize("history.bin") % 36 == 0
    raw=np.memmap("history.bin","<u4",mode="r").reshape(-1,9)
    bands,bins=references()
    # [group,gap,ending,White win,eligibility]
    shape=(42,32,2,2,3)
    ncell=np.prod(shape)
    stats=np.zeros((3,ncell))
    pairs=[];codes=[];moves=[]
    for offset in range(0,len(raw),1000000):
        chunk=raw[offset:offset+1000000]
        a,b,c,r,g,k,w,t,h=chunk[chunk[:,5]<=2].T
        assert (a!=b).all() and np.all(h<3)
        f=np.minimum(a,b).astype('uint64')<<32 | np.maximum(a,b)
        code=((((c*7+(r-800)//200)*32+g//25)*2+k-1)*2+w)*3+h
        m=(t+1)//2
        for j in range(3):stats[j]+=np.bincount(code,weights=m.astype(float)**j,minlength=ncell)
        ok=h>=1
        pairs.append(f[ok]);codes.append(code[ok]);moves.append(m[ok])
    key=np.concatenate(pairs);order=np.argsort(key)
    key=key[order];code=np.concatenate(codes)[order];moves=np.concatenate(moves)[order]
    del order,pairs,codes
    ids=np.arange(ncell).reshape(shape)
    n,s,q=stats
    out=[]
    for metric,numends in [('board',2),('mate',1)]:
        coefs=np.zeros((2,2,ncell))
        pts=np.full((2,42),np.nan)
        sizes=np.zeros((2,42),dtype=int)
        support=np.zeros((42,2),dtype=int)
        for j,refs in enumerate(bins):
            cells={1:[],-1:[]}
            for r in refs:
                gap=float(r['gap'])+float(bands[j]['edge'])
                if abs(gap)<=50:continue
                support[j,0]+=1
                ix=ids[j,(int(r['bin'])+400)//25,:numends]
                N=n[ix].sum((0,2))
                if metric=='board':assert N.sum()==int(r['n']) and N[1]==float(r['white'])
                if n[ix[:,:,2]].sum(axis=0).min()<25:continue
                support[j,1]+=1
                avg=s[ix].sum((0,2))/N
                v=(q[ix].sum((0,2))/N-avg**2)/(N-1)
                prec=1/v.sum()
                if metric=='board':assert abs(prec/float(r['weight'])-1)<1e-8
                cells[1 if gap>0 else -1].append((prec,ix))
            if not all(cells.values()) or support[j,1]<3:continue
            pts[:,j]=0.
            for sign,block in cells.items():
                tot=sum(a for a,i in block)
                for prec,ix in block:
                    for split in (0,1):
                        for side in (0,1):
                            sel=ix[:,side,(1+split):].ravel()
                            cnt=n[sel].sum()
                            sizes[split,j]+=int(cnt)
                            mean=s[sel].sum()/cnt
                            w=.5*sign*(1-2*side)*prec/tot
                            pts[split,j]+=w*mean
                            coefs[split,0,sel]=w/cnt
                            coefs[split,1,sel]=-w*mean/cnt
        grp=code//(32*12)
        active=coefs[0,0,code]!=0
        for contrast,wt in [('slope',np.arange(-6,7,2)/112),('1100',np.eye(7)[1]),('2100',np.eye(7)[6])]:
            w=wt[grp%7]
            idx=np.flatnonzero(active&(w!=0))
            groups=grp[idx]//7
            cw=code[idx]
            scores=(coefs[:,0,cw]*moves[idx]+coefs[:,1,cw])*w[idx]
            assert np.max(abs(scores.sum(1)))<1e-7
            pair=key[idx]
            for i,c in enumerate(CONTROLS+['all']):
                mask=np.ones(42,dtype=bool) if i==6 else np.arange(42)//7==i
                use=mask & (np.tile(wt,6)!=0)
                divisor=6 if i==6 else 1
                it=(groups==i) if i<6 else slice(None)
                estimates=pts[:,use]@np.tile(wt,6)[use]/divisor
                n0,n1=sizes[:,use].sum(1)
                total,kept=support[use].sum(0)
                row=[metric,c,contrast,total,kept,n0,n1]
                for point,score in [(estimates[0],scores[0]),(estimates[1],scores[1]),(estimates[1]-estimates[0],scores[1]-scores[0])]:
                    v=variance(pair[it],score[it]) if np.isfinite(point) else np.nan
                    row.extend([point,np.sqrt(v)/divisor if v>=0 else np.nan])
                out.append(row)
    with open('history.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow('metric control contrast total_bins shared_bins late_month_n prior10_n reference se_reference prior10 se_prior10 difference se_difference'.split())
        w.writerows(out)
    for r in out:
        if r[1]=='all': print(r)
if __name__=='__main__':main()
