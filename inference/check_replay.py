"""Verify the September point estimates before using any player-adjusted interval.

Usage: python inference/check_replay.py /private/path/to/players.csv
Optional --source path/to/main.tex --output path/to/refreshed.tex renders the
updated single manuscript source if supplied with the matching historical version.
This script never edits the original or publishes files.
"""
import argparse
from pathlib import Path
from math import isclose,isfinite
import csv

root=Path(__file__).resolve().parents[1]
controls=['1+0','3+0','3+2','5+0','10+0','10+5']
metrics=['U','U_mate','U_other','U_mate_minus_other','conditional','net_half','white','black']
contrasts=['slope','900','1100','2100','2100-1100']
def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def check(path):
    working={(r['metric'],r['contrast']):(float(r['estimate']),float(r['se_independent']))
             for r in rows(root/'results/working_intervals.csv')}
    data=rows(path)
    d={(r['metric'],r['control'],r['contrast']):(float(r['estimate']),float(r['se'])) for r in data}
    if len(d)!=len(data) or len(d)!=320:raise ValueError('Incomplete or duplicated September results')
    def same(x,y):
        if not isclose(x,y,abs_tol=1e-9,rel_tol=1e-9):
            raise ValueError(f'Point estimate mismatch {x} vs {y}')
    def p(m,c,k):return d[m,c,k][0]
    for m in metrics:
        for k in contrasts:
            for c in controls+['all','outside bullet']:
                x,z=d[m,c,k]
                if not isfinite(x) or not isfinite(z) or z<=0:raise ValueError((m,c,k,'invalid input'))
                if k=='2100-1100':same(x,p(m,c,'2100')-p(m,c,'1100'))
                if m=='U_mate_minus_other':same(x,p('U_mate',c,k)-p('U_other',c,k))
                if m=='net_half':same(x,(p('white',c,k)-p('black',c,k))/2)
            same(p(m,'all',k),sum(p(m,c,k) for c in controls)/6)
            same(p(m,'outside bullet',k),sum(p(m,c,k) for c in controls[1:])/5)
            if k!='2100-1100':same(p(m,'all',k),working[m,k][0])
    for r in rows(root/'results/ending_slopes.csv'):
        if r['month']=='2025-09' and r['ending'] in ['board','mate','other']:
            m={'board':'U','mate':'U_mate','other':'U_other'}[r['ending']]
            for k in ['slope','1100','2100']:same(p(m,r['control'],k),float(r[k if k=='slope' else 'u'+k]))
    for r in rows(root/'results/landmark_gradients.csv'):
        if r['month']=='2025-09' and r['rule']=='played' and r['control'] in controls:
            for m in metrics[4:]:same(p(m,r['control'],'slope'),float(r[m]))
    for m in metrics:
        x,z=d[m,'all','slope']
        print(m, 'slope, SE, lower, upper',*[round(v,7) for v in (x,z,x-1.96*z,x+1.96*z)])
    x,z=d['conditional','all','slope']
    print('Historical comparison, 97.5%', x-2.241402728*z,x+2.241402728*z)
    if abs(x-2.241402728*z+.425)>.001 or abs(x+2.241402728*z+.236)>.001:
        raise ValueError('Historical dyadic interval mismatch. Investigate before use.')
    return working,{(m,k):d[m,'all',k] for m,k in working}
def update(s,old,new):
    def ci(a,m,k,places):
        x,z=a[m,k]
        return f'[{x-1.96*z:.{places}f}, {x+1.96*z:.{places}f}]'
    tasks=[('U','1100',3),('U','2100',3),('U_mate','1100',3),('conditional','900',2),('conditional','2100',2)]
    tasks.extend((m,'slope',4) for m in metrics if m!='conditional')
    for m,k,places in tasks:
        token=ci(old,m,k,places)
        if s.count(token)!=1:raise ValueError('Expected one interval for '+m+' '+k)
        s=s.replace(token,ci(new,m,k,places))
    marker='We report approximate pointwise'
    if marker not in s:raise ValueError('Unexpected source version')
    start=s.index(marker)
    end=s.index('\n\n',start)
    s=s[:start]+r'''For September we sum centered game contributions to each contrast over all games of each player. We sum the squares of these player totals and subtract the sum of squared totals for each unordered pair of players \citep{r7}. This counts games involving both of the same players once, even when they exchange colors. We combine controls before estimating uncertainty, so a player may contribute in several controls. Intervals use the estimate plus or minus 1.96 standard errors, holding support, favorite assignments and precision weights fixed. They are pointwise and do not account for the choice of analyses or dependence between games without shared players.'''+s[end:]
    return s.replace('approximate and assume independent games with fixed weights','player-adjusted with fixed weights')
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('players',type=Path)
    parser.add_argument('--source',type=Path)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    old,new=check(args.players)
    if args.source:
        s=update(args.source.read_text(encoding='utf8'),old,new)
        with args.output.open('x',encoding='utf8') as f:f.write(s)
