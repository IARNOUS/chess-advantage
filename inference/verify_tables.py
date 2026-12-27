"""Independent checks on the three September summary tables. No identifiers in output."""
from pathlib import Path
from math import isfinite, isclose
import sys, csv, itertools
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'inference'))
import check_replay
C=check_replay.controls
R=ROOT/'results'
def need(ok,label):
    if not ok: raise ValueError(label)
def close(x,y):
    need(isclose(float(x),float(y),abs_tol=1e-9,rel_tol=1e-9),f'Mismatch {x} vs {y}')
def read(p):
    with open(p, newline='',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def indexed(p,keys,expected,fields):
    rows=read(p)
    need(rows and len(rows)==len(expected),p.name+' row count')
    need(all(set(r)==set(fields.split()) and None not in r.values() for r in rows),p.name+' columns')
    d={tuple(r[k] for k in keys.split()):r for r in rows}
    need(set(d)==set(expected),p.name+' keys')
    return d
def interval(x,s):
    need(isfinite(x) and isfinite(s) and s>0,'invalid point or standard error')
    return x-1.96*s,x+1.96*s
def show(key,x,s,old=None):
    a,b=interval(x,s)
    label=lambda l,h:'positive' if l>0 else 'negative' if h<0 else 'includes zero'
    note=''
    if old is not None and label(a,b)!=label(*interval(*old)):note=' SIGN STATUS CHANGED'
    print(key, '%.7f [%.7f, %.7f]'%(x,a,b),label(a,b)+note)
def players(p):
    indexed(p,'metric control contrast',list(itertools.product(check_replay.metrics,C+['all','outside bullet'],check_replay.contrasts)),'metric control contrast estimate se')
    old,new=check_replay.check(p)
    for key in old:show(' '.join(key),*new[key],old[key])
    print('PASS 320 rows, 32 working points, individual controls, historical dyadic interval')
def clock(p):
    K=['restricted','weighted','change']
    d=indexed(p,'control metric',list(itertools.product(C+['all','outside bullet'],K)),'month control midpoint horizon metric estimate se')
    refs=[r for r in read(R/'mate_clock.csv') if r['month']=='2025-09' and r['horizon']=='50']
    ref={r['control']:r for r in refs}
    need(len(refs)==6 and set(ref)==set(C),'clock references')
    x=lambda c,k:float(d[c,k]['estimate'])
    for (c,k),r in d.items():
        need((r['month'],r['midpoint'],r['horizon'])==('2025-09','1100','50'),'clock scope')
        interval(x(c,k),float(r['se']))
        if c in C:close(x(c,k),ref[c][k])
        else:
            controls=C if c=='all' else C[1:]
            close(x(c,k),np.mean([x(t,k) for t in controls]))
        close(x(c,'change'),x(c,'weighted')-x(c,'restricted'))
    show('Weighted 10+5',x('10+5','weighted'),float(d['10+5','weighted']['se']),(float(ref['10+5']['weighted']),float(ref['10+5']['weighted_se_working'])))
    print('PASS 18 clock reference points and both control averages')
counts='total_bins shared_bins late_month_n prior10_n'.split()
values='reference prior10 difference'.split()
def support(binary):
    # Recompute support directly from the non-identifying fields, split by winner.
    z=np.memmap(binary,'<u4',mode='r').reshape(-1,9)
    A=np.zeros((6,7,32,2,2,3),dtype=np.int64)
    for start in range(0,len(z),500000):
        a=z[start:start+500000,2:]
        c,r,g,e,w,t,h=a[(a[:,3]<=2)&(a[:,6]>0)].astype('int64').T
        np.add.at(A,(c,(r-800)//200,g//25,e-1,w,h),1)
    bands={(r['control'],r['band']):float(r['edge']) for r in read(R/'bands.csv') if r['month']=='2025-09'}
    mask=np.zeros((6,7,32),bool)
    for row in read(R/'bins.csv'):
        b=int(row['band']);c=row['control']
        if row['month']=='2025-09' and 800<=b<2200 and abs(float(row['gap'])+bands[c,row['band']])>50:
            mask[C.index(c),(b-800)//200,(int(row['bin'])+400)//25]=True
    result={}
    for m,n in [('board',2),('mate',1)]:
        both=A[:,:,:,:n].sum(axis=3)
        ok=mask & (both[...,2].min(axis=-1)>=25)
        hist=both.sum(axis=3)*ok[...,None]
        for k,bands_used in [('slope',[0,1,2,4,5,6]),('1100',[1]),('2100',[6])]:
            for i,c in enumerate(C):
                result[m,c,k]=(mask[i,bands_used].sum(),ok[i,bands_used].sum(),hist[i,bands_used,:,1:].sum(),hist[i,bands_used,:,2].sum())
    return result
def history(p,binary=None):
    keys=list(itertools.product(['board','mate'],C+['all'],['slope','1100','2100']))
    d=indexed(p,'metric control contrast',keys,'metric control contrast total_bins shared_bins late_month_n prior10_n reference se_reference prior10 se_prior10 difference se_difference')
    truth=support(binary) if binary else None
    bands={(r['control'],r['band']):float(r['edge']) for r in read(R/'bands.csv') if r['month']=='2025-09'}
    eligible={c:[] for c in C}
    for row in read(R/'bins.csv'):
        c=row['control']
        b=int(row['band'])
        if row['month']=='2025-09' and 800<=b<2200 and abs(float(row['gap'])+bands[c,row['band']])>50:
            eligible[c].append(b+100)
    for (m,c,k),r in d.items():
        row=tuple(int(r[f]) for f in counts)
        total,shared,n0,n1=row
        need(total>=shared>=3*(6 if k=='slope' else 1)*(6 if c=='all' else 1) and n0>=n1>=50*shared,'support '+str((m,c,k)))
        if c in C:
            expected=sum(b!=1500 if k=='slope' else b==int(k) for b in eligible[c])
            need(total==expected,'candidate bins disagree with full-month data')
        if m=='mate':
            base=d['board',c,k]
            need(total==int(base['total_bins']) and all(int(r[f])<=int(base[f]) for f in counts[1:]),'nested support')
        if truth is not None and c!='all':need(row==truth[m,c,k],'binary count disagreement')
        for f in values:interval(float(r[f]),float(r['se_'+f]))
        close(r['difference'],float(r['prior10'])-float(r['reference']))
        if c=='all':
            for f in counts:need(int(r[f])==sum(int(d[m,t,k][f]) for t in C),'support totals')
            for f in values:close(r[f],np.mean([float(d[m,t,k][f]) for t in C]))
            print(m,k,'bins shared/total',shared,total,'prior10/all',n1,n0)
            for f in values:show('  '+f,float(r[f]),float(r['se_'+f]))
    print('PASS 42 paired changes, support and equal-control arithmetic', 'with binary recount' if truth is not None else '(aggregate only)')
if __name__=='__main__':
    root=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'inference'
    failed=[]
    if not __debug__:sys.exit('Run without -O')
    for f,fn in [('players.csv',players),('history.csv',history),('clock_dyad.csv',clock)]:
        try:fn(root/f)
        except Exception as ex:failed.append(f);print(f,'FAILED',ex)
    if failed:sys.exit(1)
