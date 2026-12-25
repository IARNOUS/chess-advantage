"""Transfer rated-upset timing on two mirrored gap bins, using observed date margins."""
import csv,sys
from pathlib import Path
import numpy as np
from timing import basis,odds,CONTROLS,MONTHS,BANDS,MODELS,extract,save
def read(f):
    with Path(f+'.csv').open() as stream:return list(csv.DictReader(stream))
def U(n,y):
    date=np.arange(1,len(n)+1)[:,None]
    black=(date*(n-y)).sum(0)/(n-y).sum(0)
    white=(date*y).sum(0)/y.sum(0)
    diff=black-white
    return .5*(diff[-1]-diff[0])
def main(root):
    params=read('timing_fits')
    transfers=[]
    for m in MONTHS[1:]:
        with np.load(root/'data'/(m+'.npz')) as data:
            for i,c in enumerate(CONTROLS):
                a=data['b'+str(i)]
                for b in BANDS:
                    n,y,x=extract(a,b)
                    row=dict(month=m,control=c,band=b,observed=U(n,y))
                    for f in params:
                        if f['control']!=c or int(f['band'])!=b:continue
                        name=f['model']
                        s,q=map(float,(f['s'],f['q']))
                        alpha=np.array([float(f['alpha_'+str(day)]) for day in range(1,81,10)]).repeat(10)[:,None]
                        beta=np.array([float(f['beta_'+str(day)] if name=='free' else f['beta_1']) for day in range(1,81,10)]).repeat(10)[:,None]
                        pars=basis(np.arange(1,81),30,np.array([s]),np.array([q]))
                        link,J=odds(beta,x,pars)
                        p=(1/(1+np.exp(-alpha-link[0])))
                        row[name]=U(n,n*p)
                    transfers.append(row)
    rows=[]
    for c in CONTROLS:
        for m in MONTHS[1:]:
            subset=[r for r in transfers if r['month']==m and r['control']==c]
            assert len(subset)==7
            row=dict(month=m,control=c)
            for k in ('observed',)+MODELS:
                row[k]=np.polyfit([r['band']/100 for r in subset],[r[k] for r in subset],1)[0]
            rows.append(row)
    save('timing_upsets',transfers)
    save('timing_slopes',rows)
    for k in ('observed',)+MODELS:
        err=np.array([abs(r[k]-r['observed']) for r in rows])
        print(k,'positive slopes',sum(r[k]>0 for r in rows),'mean slope',round(np.mean([r[k] for r in rows]),5),'slope MAE',round(np.mean(err),5),'band MAE',round(np.mean([abs(r[k]-r['observed']) for r in transfers]),5))
    print('vs constant lower slope MAE',sum(abs(r['both']-r['observed'])<abs(r['constant']-r['observed']) for r in rows))
    for c in CONTROLS:
        print(c,'slope',*[round(np.mean([r[k] for r in rows if r['control']==c]),4) for k in ('observed','constant','both','free')])
if __name__=='__main__': main(Path(sys.argv[1]))
