from historical import *
extras=[];transfer=[]
for s in summary:
 mo=s['month'];t=s['control']
 def sel(a):return [r for r in a if r['month']==mo and r['control']==t]
 G=sel(groups);B=sel(cells)
 common=[g for g in G if 800<=g['band']<2200]
 assert len(common)==7
 # Balance the two favorite colors in mirrored raw gap bins
 slopes=[]
 for g in common:
  base={r['bin']:r for r in B if r['band']==g['band']}
  diffs=[.5*(base[i]['diff']-base[-i-25]['diff']) for i in range(100,200,25) if i in base and -i-25 in base]
  g['mirror']=np.mean(diffs) if diffs else np.nan
  g['single']=.5*(base[75]['diff']-base[-100]['diff']) if 75 in base and -100 in base else np.nan
  g['single100']=.5*(base[100]['diff']-base[-125]['diff']) if 100 in base and -125 in base else np.nan
 def slope(k):
  a=[r for r in common if np.isfinite(r[k])]
  return np.polyfit([r['band']/100 for r in a],[r[k] for r in a],1)[0] if len(a)>=4 else np.nan
 row=dict(month=mo,control=t,low=common[1]['upset'],high=common[-1]['upset'],common_ratio=np.median([g['ratio'] for g in common]),common_lower=sum(g['ratio']<1 for g in common))
 for k in ['upset','mirror','single','single100']:
  row[k]=slope(k);row[k+'N']=sum(np.isfinite(r[k]) for r in common)
 extras.append(row)
 if mo=='2026-11':continue
 for g in common:
  band=g['band'];train=next(r for r in groups if r['month']=='2026-11' and r['band']==band and r['control']==t)
  for r in B:
   if r['band']!=band:continue
   row=dict(month=mo,control=t,band=band,bin=r['bin'],n=r['n'])
   for name,ct,h,T in [('joint',train['win'],train['shift_joint'],train['tau_joint']),('free',train['length'],train['shift'],train['tau'])]:
    m,v=rel(ct*(r['gap']+train['edge'])/1000)
    row[name+'M']=abs(h+T*m-r['mean']);row[name+'S']=abs(T*v**.5-r['sd'])
   transfer.append(row)
save('checks',extras);save('transfer',transfer)
common=[r for r in groups if 800<=r['band']<2200];save('matched',common)
def describe(vals):
 v=np.array(vals);return np.round([np.nanmin(v),np.nanmedian(v),np.nanmax(v)],5)
for field in ['upset','mirror','single','single100']:
 print(field,describe([r[field] for r in extras]),sum(r[field]>0 for r in extras),sum(r[field+'N'] for r in extras))
print('common',len(common),sum(r['ratio']<1 for r in common),'zeros',sum(r['length']==0 for r in groups),'all',describe([r['ratio'] for r in groups]))
print('near shape',describe([r['eskew'] for r in summary]),describe([r['ekurt'] for r in summary]),'fit',describe([r['pred'] for r in groups]),describe([r['skew'] for r in groups]))
print('full skew lower',sum(r['skew']<r['pred'] for r in groups), 'cell',sum(r['skew']<r['skew_pred'] for r in cells))
print('otherN',sum(r['clock'] for r in summary),sum(r['draw'] for r in summary))
for t in tc:
 e=[r for r in extras if r['control']==t];g=[r for r in groups if r['control']==t];s=[r for r in summary if r['control']==t]
 print(t,sum(r['board'] for r in s),len(g),sum(r['ratio']<1 for r in g),np.round([np.median([r[k] for r in a]) for a,k in [(s,'eskew'),(s,'ekurt'),(s,'eL3'),(s,'eL4'),(g,'ratio'),(e,'low'),(e,'high'),(e,'upset')]],4))
print('transfer games',sum(r['n'] for r in transfer))
for k in ['M','S']:
 a=[]
 for r in extras:
  z=[x for x in transfer if x['month']==r['month'] and x['control']==r['control']]
  if z:a.append(avg(z,'free'+k)<avg(z,'joint'+k))
 print(k,sum(a),avg(transfer,'joint'+k),avg(transfer,'free'+k))
for mo in raw:
 s=[r for r in summary if r['month']==mo]
 print(mo,*[sum(r[k] for r in s) for k in ['archived','board','eN','fitN']])
