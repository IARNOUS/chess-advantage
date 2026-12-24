"""Reduce extended histograms, retaining every eligible game at each landmark."""
import sys, csv, pandas as pd
from pathlib import Path
mo=sys.argv[1]
parts=[]
for path in sorted(Path('input',mo).glob('*.gz')):
    d=pd.read_csv(path)
    assert set(d.cause)<=set(['normal_decisive_nonmate','checkmate','board_draw','clock'])
    d=d[d.rating.between(800,2199)&d.gap.between(-100,99)].copy()
    d['band']=d.rating//200*200
    d['board']=d.cause.isin(['normal_decisive_nonmate','checkmate'])
    for start in [11,41]:
        end=2*(start+9)
        for rule in ['ready','played']:
            v=d[d.plies>=2*(start-1)+(rule=='played')].copy()
            inside=(v.plies<=end)&(v.plies>2*(start-1))
            v['risk']=v['count']
            v['white']=v['count']*(inside&v.board&(v.result=='1-0'))
            v['black']=v['count']*(inside&v.board&(v.result=='0-1'))
            v['draw']=v['count']*(inside&(v.cause=='board_draw'))
            v['clock']=v['count']*(inside&(v.cause=='clock'))
            v['later']=v['count']*(v.plies>end)
            v['boundary']=v['count']*(v.plies==2*(start-1))
            u=v.groupby(['control','band','gap'])[['risk','white','black','draw','clock','later','boundary']].sum().reset_index()
            u['rule']=rule
            u['start']=start
            parts.append(u)
out=pd.concat(parts).groupby(['rule','start','control','band','gap']).sum().reset_index()
assert len(out)==2*2*6*7*8 and (out.risk==out[['white','black','draw','clock','later','boundary']].sum(axis=1)).all()
out.insert(0,'month',mo)
out.to_csv('risk/'+mo+'.csv',index=False)
print(mo,len(out),out.risk.sum())
