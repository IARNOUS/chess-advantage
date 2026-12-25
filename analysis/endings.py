"""Follow-up checks on the same fitted gap bins and the 42 common groups."""
import numpy as np
from pathlib import Path
import csv,math
root=Path(__file__).resolve().parents[1]
def load(f):
    with open(f+'.csv') as stream:
        return [{k:v if k in ('month','control') else float(v) for k,v in r.items()} for r in csv.DictReader(stream)]
def write(f,records):
    with open(f+'.csv','w',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=records[0]);w.writeheader();w.writerows(records)
ctrl=['1+0','3+0','3+2','5+0','10+0','10+5']
bands=range(800,2200,200)
G={(r['month'],r['control'],r['band']):r for r in load('bands')}
B={}
for r in load('bins'):
    B.setdefault((r['month'],r['control'],r['band']),[]).append(r)
def estimate(x,n):
    N=n.sum()
    if N<25:return None
    mean=np.average(x,weights=n)
    return mean,float((n@(x-mean)**2)/(N*(N-1)))
def collapse(rows):
    if len(rows)<3 or set(x[0] for x in rows)!={1,-1}:return np.nan,np.nan
    ans=var=0.
    for y in (1,-1):
        a=np.array([z[1:] for z in rows if z[0]==y])
        w=1/a[:,1]
        ans+=y*np.average(a[:,0],weights=w)/2
        var+=1/(4*w.sum())
    return ans,var
def slope(v):
    a=np.arange(-6,7,2)/112
    return a@v
types=['board','mate','other','restricted','censored','common_board','common_mate','common_other']
P=[];S=[];D=[]
for file in sorted((root/'data/endings').glob('*.npz')):
    mo=file.stem
    with np.load(file) as data:
        for i,c in enumerate(ctrl):
            raw=data['c'+str(i)].astype('int64')
            mat=[]
            total=early=pool=zero=0
            for b in bands:
                key=mo,c,b
                g=G[key]
                block=raw[raw[:,0]==b]
                bins={s:[] for s in types}
                for r in B[key]:
                    kind,white,ply,n=block[block[:,1]==r['bin'],2:].T
                    x=(ply+1)//2
                    board=kind<=2
                    assert sum(n[board])==r['n'] and sum(n[board&(white==1)])==r['white']
                    total+=sum(n[board])
                    early+=sum(n[board&(ply+.5<g['shift_joint'])])
                    pool+=sum(n)
                    if abs(r['gap']+g['edge'])<=50:continue
                    sign=1 if r['gap']+g['edge']>0 else -1
                    sizes={}
                    for name,k in [('board',board),('mate',kind==1),('other',kind==2)]:
                        vals=[estimate(x[k&(white==y)],n[k&(white==y)]) for y in (0,1)]
                        if any(v is None for v in vals):continue
                        (m0,v0),(m1,v1)=vals
                        sizes[name]=(sign,m0-m1,v0+v1)
                        bins[name].append(sizes[name])
                    if len(sizes)==3:
                        for name,v in sizes.items():bins['common_'+name].append((v[0],v[1],sizes['board'][2]))
                    if 'board' not in sizes:continue
                    # Treat clock exits as right censoring, with all normal results
                    # (including draws) as events. Events precede censoring at ties.
                    # Restrict both comparisons to board outcomes by move 50.
                    L=np.bincount(ply,weights=n)
                    E=np.bincount(ply[kind<4],weights=n[kind<4],minlength=len(L))
                    risk=np.cumsum(L[::-1])[::-1]
                    surv=np.r_[1,np.cumprod(1-np.divide(E,risk,out=np.zeros_like(E),where=risk>0))[:-1]]
                    factor=surv[ply]/risk[ply]
                    keep=board&(x<=50)
                    q=[keep&(white==y) for y in (0,1)]
                    if not all(sum(n[k])>=25 for k in q):continue
                    if len(risk)<=100 or risk[100]<25:
                        zero+=1;continue
                    for name,weight in [('restricted',n),('censored',n*factor)]:
                        d0,d1=[np.average(x[k],weights=weight[k]) for k in q]
                        bins[name].append((sign,d0-d1,sizes['board'][2]))
                meta=dict(month=mo,control=c,midpoint=b+100)
                for name in types:
                    est,v=collapse(bins[name])
                    meta[name]=est
                    meta[name+'_bins']=len(bins[name])
                    if name in ['board','mate','other']:meta[name+'_se']=math.sqrt(v)
                assert abs(meta['board']-g['upset'])<1e-9
                P.append(meta);mat.append(meta)
            for name in types:
                vals=[r[name] for r in mat]
                se=math.sqrt(np.sum((np.arange(-6,7,2)/112)**2*np.array([r[name+'_se']**2 for r in mat]))) if name in ['board','mate','other'] else np.nan
                S.append(dict(month=mo,control=c,ending=name,slope=slope(vals),se_independent=se,u1100=vals[1],u2100=vals[6],nbins=sum(r[name+'_bins'] for r in mat)))
            D.append(dict(month=mo,control=c,board=total,early=early,all_records=pool,short_support=zero))
write('ending_profiles',P);write('ending_slopes',S);write('early_support',D)
for name in types:
    rows=[r for r in S if r['ending']==name]
    v=np.array([r['slope'] for r in rows])
    print(name,'valid',sum(np.isfinite(v)),sum(v>0),np.round([np.nanmin(v),np.nanmedian(v),np.nanmax(v),np.nanmean(v)],5))
    if name not in ['board','mate','other']:continue
    for a in (rows[:6],rows[1:6],rows):
        est=np.mean([r['slope'] for r in a]);se=math.sqrt(sum(r['se_independent']**2 for r in a))/len(a)
        print(len(a),np.round([est,est-1.96*se,est+1.96*se],5))
    print('per control',[(c,round(np.median([r['slope'] for r in rows if r['control']==c]),4)) for c in ctrl])
print('support',*[sum(v[k] for v in D) for k in ['board','early','all_records','short_support']])
