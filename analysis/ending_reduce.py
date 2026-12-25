from pathlib import Path
import sys, pandas as pd, numpy as np
m=sys.argv[1]
dfs=[]
ids=['control','band','gap','type','white','plies']
for f in sorted(Path('input',m).glob('*.gz')):
 d=pd.read_csv(f)
 d=d[d.rating.between(800,2199)&d.gap.between(-400,399)].copy()
 d['band']=d.rating//200*200
 d['white']=(d.result=='1-0').astype(int)
 d['type']=d.cause.map({'checkmate':1,'normal_decisive_nonmate':2,'board_draw':3,'clock':4})
 assert d.type.notna().all()
 d.loc[d.type>=3,'white']=0
 dfs.append(d.groupby(ids)['count'].sum().reset_index())
 if len(dfs)==5:dfs=[pd.concat(dfs).groupby(ids)['count'].sum().reset_index()]
d=pd.concat(dfs).groupby(ids)['count'].sum().reset_index()
names=['60+0','180+0','180+2','300+0','600+0','600+5']
arrays={}
for i,t in enumerate(names):
 a=d[d.control==t].iloc[:,1:].to_numpy(dtype=np.int64)
 assert (a.astype(np.int32)==a).all()
 arrays['c'+str(i)]=a.astype(np.int32)
print(m,len(d),int(d['count'].sum()))
np.savez_compressed('endings/'+m+'.npz',**arrays)
