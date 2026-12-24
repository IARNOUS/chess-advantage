"""Compare conditional and at-risk board responses using the same eight gap bins."""
import csv, numpy as np
from pathlib import Path
root=Path(__file__).resolve().parents[1]
controls=['60+0','180+0','180+2','300+0','600+0','600+5']
def save(name,rows):
    with open(name+'.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def slope(x,y):
    return float(100*np.polyfit(np.array(x)/100,y,1)[0])
bands=list(range(800,2200,200))
gaps=list(range(-100,100,25))
stats=['conditional','white','black','net_half','board']
summ=[];profiles=[]
for path in sorted((root/'data/landmarks').glob('*.csv')):
    month=path.stem
    with path.open() as f:
        rows={(r['rule'],int(r['start']),r['control'],int(r['band']),int(r['gap'])):r for r in csv.DictReader(f)}
    assert len(rows)==1344
    with np.load(root/'data'/(month+'.npz')) as ref:
        for i,c in enumerate(controls):
            a=ref['b'+str(i)]
            for rule in ['played','ready']:
                meta=dict(month=month,rule=rule,control=['1+0','3+0','3+2','5+0','10+0','10+5'][i])
                curves=[]
                for start in (11,41):
                    profile=[]
                    for b in bands:
                        values=[]
                        for gap in gaps:
                            row=rows[rule,start,c,b,gap]
                            n,w,k,d,t,l,q=[int(row[key]) for key in ('risk','white','black','draw','clock','later','boundary')]
                            assert n==w+k+d+t+l+q and w+k>=25
                            if rule=='played':
                                assert q==0
                                assert int(rows['ready',start,c,b,gap]['risk'])-int(rows['ready',start,c,b,gap]['boundary'])==n
                                v=a[(a[:,0]==b)&(a[:,1]==gap)&(a[:,3]>2*(start-1))&(a[:,3]<=2*(start+9))]
                                assert (v[:,4].sum(),v[:,2]@v[:,4])==(w+k,w)
                            values.append([w/(w+k),w/n,k/n,(w-k)/(2*n),(w+k)/n])
                        slopes={stat:slope(np.array(gaps)+12.5,y) for stat,y in zip(stats,np.array(values).T)}
                        profile.append(slopes)
                        profiles.append(dict(**meta,start=start,midpoint=b+100,**slopes))
                    curves.append(profile)
                grad={k:slope(np.array(bands)+100,[(h[k]-e[k])/100 for e,h in zip(*curves)]) for k in stats}
                assert abs(grad['net_half']-(grad['white']-grad['black'])/2)<1e-10
                count=lambda s:sum(int(r['risk']) for (u,v,t,b,g),r in rows.items() if (u,v,t)==(rule,s,c))
                summ.append(dict(**meta,n11=count(11),n41=count(41),**grad))
save('landmark_profiles',profiles);save('landmark_gradients',summ)
for rule in ['played','ready']:
    ss=[r for r in summ if r['rule']==rule]
    for m in sorted(set(r['month'] for r in ss)):
        r=[x for x in ss if x['month']==m]
        print(rule,m,*[sum(x[k] for x in r) for k in ['n11','n41']],*[round(np.mean([x[k] for x in r]),6) for k in stats])
    for k in stats:
        a=np.array([r[k] for r in ss])
        print(rule,k,'negative',sum(a<0),'mean, min, max',a.mean(),a.min(),a.max())
