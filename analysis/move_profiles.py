"""Empirical and November-model winner shares in the four other months.
Use equally weighted colors. Move counts and gap compositions come from each target."""
import csv
from pathlib import Path
import numpy as np
from timing import basis,odds,extract,MONTHS,CONTROLS,save,BANDS
root=Path(__file__).resolve().parents[1]
with open('timing_fits.csv') as stream:
    fit={(r['control'],int(r['band']),r['model']):r for r in csv.DictReader(stream)}
rows=[]
for i,c in enumerate(CONTROLS):
    for b in BANDS:
        acc=np.zeros((4,8,2))
        for m in MONTHS[1:]:
            with np.load(root/'data'/(m+'.npz')) as data:
                n,y,x=extract(data['b'+str(i)],b)
            v=[n,y]
            for mod in ('constant','both'):
                f=fit[c,b,mod]
                z=basis(np.arange(1,81),30,np.array([float(f['s'])]),np.array([float(f['q'])]))
                link=odds(float(f['beta_1']),x,z)[0][0]
                intercept=np.repeat([float(f['alpha_'+str(d)]) for d in range(1,81,10)],10)[:,None]
                v.append(n/(1+np.exp(-link-intercept)))
            acc+=np.stack(v,axis=0)[:,:,[0,-1]].reshape(4,8,10,2).sum(axis=2)
        for j in range(8):
            n=acc[0,j]
            p=acc[1:,j]/n
            shares=50*(1-p[:,0]+p[:,1])
            rows.append(dict(control=c,midpoint=b+100,start=1+10*j,n_black=int(n[0]),n_white=int(n[1]),
                             observed=shares[0],constant=shares[1],both=shares[2]))
save('move_profiles',rows)
