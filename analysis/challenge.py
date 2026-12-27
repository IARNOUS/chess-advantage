"""Exploratory challenges to the five historical months only. No game identifiers."""
import csv
import hashlib
import sys
from itertools import combinations
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
MONTHS = ['2025-09', '2026-01', '2026-09', '2026-10', '2026-11']
CONTROLS = ['1+0','3+0','3+2','5+0','10+0','10+5']
BANDS = list(range(800,2200,200))
X = np.arange(9,22,2)
NAMES = ['board','mate','other']


def read(file):
    with (ROOT / file).open(newline='') as f:
        return list(csv.DictReader(f))


def slope(y, keep=None):
    # Intercept and slope on the retained rating midpoints.
    if keep is None:
        keep = range(7)
    x = X[list(keep)]
    return np.linalg.lstsq(np.column_stack([np.ones(len(x)), x]),
                           np.asarray(y)[list(keep)], rcond=None)[0][1]


def clock(p, n, e, w, horizon=50, ties_first=False):
    # Independent forward product, with an alternate tie order for sensitivity.
    risk = np.bincount(p, weights=n)[::-1].cumsum()[::-1]
    events = np.bincount(p, weights=n*(e!=4), minlength=len(risk))
    flags = np.bincount(p, weights=n*(e==4), minlength=len(risk))
    if len(risk)<=2*horizon or risk[2*horizon]<25:
        return None
    t = slice(0,2*horizon+1)
    denom = risk[t]-flags[t] if ties_first else risk[t]
    if min(denom)<=0:
        return None
    weight = np.r_[1., np.cumprod(1-events[t][:-1]/denom[:-1])]/denom
    ans = np.zeros(2)
    for side in (0,1):
        use = (p<=2*horizon)&(e==1)&(w==side)
        if sum(n[use])<25:
            return None
        a = n[use]
        b = a*weight[p[use]]
        x = (p[use]+1)//2
        ans += (1-2*side)*np.array([a@x/a.sum(), b@x/b.sum()])
    return ans


def group(rows, method, tag):
    adj = rows[:,0]
    take = abs(adj)>50
    if method=='threshold25':
        take = abs(adj)>25
    if method=='threshold75':
        take = abs(adj)>75
    if method=='raw50':
        adj = rows[:,1]
        take = abs(adj)>50
    if method=='mirror':
        take = np.isin(rows[:,2], [-125,100])
    if method=='shared':
        take &= rows[:,3]>0
    take &= rows[:,3+2*tag]>0
    if take.sum() < (2 if method=='mirror' else 3):
        return np.nan
    out = 0.
    for sign in [-1,1]:
        sub = rows[take & (adj*sign>0)]
        if not len(sub):
            return np.nan
        weights = sub[:,3+2*tag]
        if method=='equal':
            weights = np.ones(len(sub))
        if method=='shared':
            weights = sub[:,3]
        out += .5*sign*np.average(sub[:,4+2*tag],weights=weights)
    return out


def check_scores(p,n,e,w):
    # Perturb histogram mass in signed directions and compare the change in
    # both means with the score used by the clock uncertainty calculation.
    from mate_clock import stats
    rng = np.random.default_rng(2231)
    for _ in range(3):
        direction = rng.normal(size=len(n))*n
        h = 1e-5
        right = clock(p,n+h*direction,e,w)
        left = clock(p,n-h*direction,e,w)
        derivative = (right-left)/(2*h)
        influence = [direction@stats(p,n,e,w,50,weighted)[2] for weighted in (False,True)]
        np.testing.assert_allclose(derivative,influence,rtol=1e-6,atol=1e-7)


def calculate():
    # Reconstruct from ending histograms, using only the fitted edge and
    # observed gap mean from the primary tables to define the favorite.
    edges = {(r['month'],r['control'],int(r['band'])):float(r['edge'])
             for r in read('results/bands.csv')}
    gaps = {(r['month'],r['control'],int(r['band']),int(r['bin'])):float(r['gap'])
            for r in read('results/bins.csv')}
    names = ['published','equal','shared','threshold25','threshold75','raw50','mirror']
    profiles = {m:np.full((5,6,7,3),np.nan) for m in names}
    totals = np.zeros(3,dtype=np.int64)
    times = {}
    num_bins = 0
    for im, month in enumerate(MONTHS):
        with np.load(ROOT/'data/endings'/f'{month}.npz') as data:
            for ic, control in enumerate(CONTROLS):
                array = data[f'c{ic}'].astype(np.int64)
                for ib,band in enumerate(BANDS):
                    key = month,control,band
                    part = array[array[:,0]==band]
                    rows, clocks = [], []
                    for low in np.unique(part[:,1]):
                        if (*key,low) not in gaps:
                            continue
                        g = gaps[(*key,low)]
                        z = g+edges[key]
                        e,w,p,n = part[part[:,1]==low,2:].T
                        x = (p+1)//2
                        row = [z,g,low]
                        num_bins += int(abs(z)>50)
                        for j,mask in enumerate([e<=2,e==1,e==2]):
                            if abs(z)>50:
                                totals[j] += n[mask].sum()
                            means, var = [], 0.
                            for side in (0,1):
                                h = np.bincount(x[mask&(w==side)],weights=n[mask&(w==side)])
                                size = h.sum()
                                if size<25:
                                    break
                                moves = np.arange(len(h))
                                mu = moves@h/size
                                means.append(mu)
                                var += (h@(moves**2)-size*mu**2)/(size*(size-1))
                            row.extend([1/var,means[0]-means[1]] if len(means)==2 else [0,0])
                        rows.append(row)
                        if abs(z)>50 and band==1000:
                            if im==0:
                                check_scores(p,n,e,w)
                            clocks.append((np.sign(z),row[5],p,n,e,w))
                    for method in names:
                        profiles[method][im,ic,ib] = [group(np.array(rows),method,j) for j in range(3)]
                    if band==1000:
                        for horizon,alternate in [(40,False),(50,False),(50,True),(60,False),(70,False)]:
                            cells = []
                            for sign,precision,*a in clocks:
                                pair = clock(*a,horizon,alternate)
                                if pair is not None:
                                    cells.append((sign,precision,*pair))
                            cells = np.array(cells)
                            if len(cells)<3 or len(set(cells[:,0]))!=2:
                                continue
                            vec = np.zeros(2)
                            for side in [-1,1]:
                                s = cells[cells[:,0]==side]
                                vec += .5*side*np.average(s[:,2:],axis=0,weights=s[:,1])
                            times[month,control,horizon,alternate] = (*vec,len(cells))
    np.testing.assert_array_equal(totals,[67494991,25871596,41623395])
    if num_bins!=1915:
        raise ValueError('Unexpected number of eligible bins')
    print('Bins and board, mate, other counts',num_bins,*totals)
    return profiles,times


def report(profiles,times):
    base = profiles['published']
    for r in read('results/ending_profiles.csv'):
        i,j,k = MONTHS.index(r['month']),CONTROLS.index(r['control']),BANDS.index(int(r['midpoint'])-100)
        for meth,prefix in [('published',''),('shared','common_')]:
            np.testing.assert_allclose(profiles[meth][i,j,k],[float(r[prefix+m]) for m in NAMES],atol=1e-10,rtol=0)
    for r in read('results/mate_clock.csv'):
        pt = times[r['month'],r['control'],int(r['horizon']),False]
        np.testing.assert_allclose(pt,[float(r['restricted']),float(r['weighted']),int(r['used'])],atol=1e-10,rtol=0)
    for name,y in profiles.items():
        beta = np.array([slope(q) for q in y.reshape(30,7,3)])
        for j,tag in enumerate(NAMES[:2]):
            b = beta[:,j]
            mask = np.isfinite(b)
            print(name,tag,'positive/complete',sum(b>0),sum(mask),'mean/min',
                  round(np.nanmean(b),6),round(np.nanmin(b),6),'negative U1100',sum(y[:,:,1,j].ravel()<0))
    for size in (6,5):
        vals = np.array([[slope(q,keep) for q in base.reshape(30,7,3)]
                         for keep in combinations(range(7),size)])
        for j,tag in enumerate(NAMES[:2]):
            v = vals[:,:,j]
            ix,s = np.unravel_index(v.argmin(),v.shape)
            print('Retain',size,tag,'positive/total',sum((v>0).ravel()),v.size,
                  'min',round(v.min(),7),MONTHS[s//6],CONTROLS[s%6], 'omit',
                  sorted(map(int,set(X*100)-set(X[list(list(combinations(range(7),size))[ix])]*100))))
    for h,alt in [(40,False),(50,False),(50,True),(60,False),(70,False)]:
        q = [v for k,v in times.items() if k[2:]==(h,alt)]
        print('Clock',h,'flags first' if alt else 'events first','negative/available',
              sum(v[1]<0 for v in q),len(q),'max',round(max(v[1] for v in q),6))
    return base



def verify_files():
    # Fingerprints detect changes to the published values, including SEs
    # which cannot be inferred from the non-linked histograms.
    for entry in (ROOT/'analysis/challenge.sha256').read_text().splitlines():
        sha, name = entry.split()
        if hashlib.sha256((ROOT/name).read_bytes()).hexdigest()!=sha:
            raise ValueError('Archive fingerprint mismatch '+name)


def september(base, times):
    # Rebuild at-risk populations from ending histograms alone.
    metrics = ['U','U_mate','U_other','U_mate_minus_other','conditional','white','black','net_half']
    vals = np.empty((6,7,8))
    vals[:,:,:3] = base[0]
    vals[:,:,3] = vals[:,:,1]-vals[:,:,2]
    counts = 0
    with np.load(ROOT/'data/endings/2025-09.npz') as archive:
        for ic in range(6):
            arr = archive[f'c{ic}'].astype(np.int64)
            for ib,band in enumerate(BANDS):
                part = arr[arr[:,0]==band]
                change = []
                for gap in range(-100,100,25):
                    e,w,p,n = part[part[:,1]==gap,2:].T
                    responses = []
                    for start in (11,41):
                        risk = n[p>2*(start-1)].sum()
                        ok = (e<=2)&(p>2*(start-1))&(p<=2*(start+9))
                        a = n[ok & (w==1)].sum()
                        b = n[ok & (w==0)].sum()
                        counts += a+b
                        responses.append(np.array([a/(a+b),a/risk,b/risk,(a-b)/(2*risk)]))
                    change.append(100*(responses[1]-responses[0]))
                design = np.column_stack([np.ones(8),np.arange(-.875,1,.25)])
                vals[ic,ib,4:] = np.linalg.lstsq(design,change,rcond=None)[0][1]
    if counts!=10794183:
        raise ValueError('Wrong September window support')
    keys = {'slope':np.array([slope(v) for v in vals]),'900':vals[:,0],
            '1100':vals[:,1],'2100':vals[:,6],'2100-1100':vals[:,6]-vals[:,1]}
    players = read('inference/players.csv')
    for r in players:
        a = keys[r['contrast']][:,metrics.index(r['metric'])]
        c = r['control']
        value = a.mean() if c=='all' else a[1:].mean() if c=='outside bullet' else a[CONTROLS.index(c)]
        np.testing.assert_allclose(value,float(r['estimate']),rtol=0,atol=1e-10)
    if len(players)!=320:
        raise ValueError('Wrong player table size')
    print('Reconstructed 320 September player-table estimates and',counts,'window board wins')
    for r in read('inference/clock_dyad.csv'):
        c = r['control']
        controls = CONTROLS if c=='all' else CONTROLS[1:] if c=='outside bullet' else [c]
        raw,weighted = np.mean([times[MONTHS[0],i,50,False][:2] for i in controls],axis=0)
        value = {'restricted':raw,'weighted':weighted,'change':weighted-raw}[r['metric']]
        np.testing.assert_allclose(value,float(r['estimate']),rtol=0,atol=1e-10)
    print('Reconstructed 24 clock-table estimates including pooled contrasts')
    # A plausibility check, not an estimator of the unobserved covariance.
    history = read('inference/history.csv')
    for r in history:
        a,b,d = [float(r['se_'+t]) for t in ('reference','prior10','difference')]
        rho = (a*a+b*b-d*d)/(2*a*b)
        if not -1<=rho<=1:
            raise ValueError('Paired variance outside covariance bounds. Inspect sandwich estimate.')
        if r['control']=='all':
            print(r['metric'],r['contrast'],'implied correlation',round(rho,3),
                  'change interval',np.round(float(r['difference'])+np.array([-1.96,1.96])*d,5))
    # Direct double sum over ordered game pairs with at least one shared participant.
    sys.path.insert(0,str(ROOT/"inference"))
    from players import variance
    rng = np.random.default_rng(1129)
    for _ in range(100):
        edges = rng.integers(0,15,size=(100,2))
        edges = edges[edges[:,0]!=edges[:,1]]
        col = np.r_[edges,edges[:10,::-1]]
        score = rng.normal(size=len(col))
        score -= score.mean()
        code = (col.min(1).astype(np.uint64)<<32)+col.max(1).astype(np.uint64)
        order = np.argsort(code)
        shared = (col[:,None,:,None]==col[None,:,None,:]).any(axis=(2,3))
        np.testing.assert_allclose(variance(code[order],score[order]),score@shared@score,atol=1e-10,rtol=0)
    print('100 synthetic dyadic checks passed including reversed colors')


def predictions(f, gap, x):
    # Evaluate the upper/lower flux ratio directly with the image series
    # at all times, independent of the production link and late sine expansion.
    s,q = float(f['s']),float(f['q'])
    alpha = np.repeat([float(f[f'alpha_{j}']) for j in range(1,81,10)],10)[:,None]
    beta = np.repeat([float(f[f'beta_{j}']) for j in range(1,81,10)],10)[:,None] if f['model']=='free' else float(f['beta_1'])
    t = x/30
    v = beta*gap/2
    up,down = 0.,0.
    for d in (1-s,1+s):
        z = d+4*np.arange(-9,10)
        flux = (z*np.exp(-z**2/(2*t))).sum(axis=1,keepdims=True)
        up += flux*np.exp((q*d*d/2+d*v)/(1+q*t))
        down += flux*np.exp((q*d*d/2-d*v)/(1+q*t))
    return 1/(1+np.exp(-alpha)*down/up)


def models():
    fits = {(r['control'],int(r['band']),r['model']):r for r in read('results/timing_fits.csv')}
    losses = {(r['month'],r['control'],int(r['band'])):r for r in read('results/timing_test.csv')}
    reference = {(r['month'],r['control']):r for r in read('results/timing_slopes.csv')}
    names = ['constant','drift','start','both','free']
    x = np.arange(1,81)[:,None]
    scores, slopes, weights = [], [], []
    for month in MONTHS[:-1]:
        with np.load(ROOT/'data'/f'{month}.npz') as data:
            for j,c in enumerate(CONTROLS):
                a = data['b'+str(j)].astype(np.int64)
                byband = []
                for band in BANDS:
                    b,g,w,p,n,gs = a.T
                    m = (p+1)//2
                    take = (b==band)&(g>=-100)&(g<100)&(m>=1)&(m<=80)
                    idx = (m[take]-1,(g[take]+100)//25)
                    total,white,gaps = np.zeros((3,80,8))
                    for out,src in [(total,n),(white,n*w),(gaps,gs)]:
                        np.add.at(out,idx,src[take])
                    gap = gaps/np.maximum(1,total)/100
                    errors, pairs = [], []
                    ys = [white]
                    ref = losses[month,c,band]
                    if total.sum()!=int(ref['games']):
                        raise ValueError('Transfer count mismatch')
                    for name in names:
                        pr = predictions(fits[c,band,name],gap,x)
                        loss = -(white*np.log(pr)+(total-white)*np.log1p(-pr)).sum()
                        np.testing.assert_allclose(loss,float(ref[name]),atol=1e-7,rtol=1e-12)
                        errors.append(loss)
                        ys.append(total*pr)
                    weights.append(total.sum())
                    scores.append(errors)
                    for y in ys:
                        black = total-y
                        diff = (black*x).sum(0)/black.sum(0)-(y*x).sum(0)/y.sum(0)
                        pairs.append((diff[4:]-diff[3::-1])/2)
                    byband.append(pairs)
                trend = slope(np.array(byband).reshape(7,-1)).reshape(6,4)
                slopes.append(trend)
                np.testing.assert_allclose(trend[:,-1],[float(reference[month,c][k]) for k in ['observed']+names],rtol=0,atol=1e-10)
    scores = np.array(scores).reshape(24,7,5)
    weights = np.array(weights).reshape(24,7)
    means = scores.sum((0,1))/weights.sum()
    print('Transfer counts and per-game losses',int(weights.sum()),np.round(means,9))
    for i in (0,4):
        delta = scores[:,:,i]-scores[:,:,3]
        print('Combined beats',names[i],'month-controls',sum(delta.sum(1)>0),
              'individual groups',int((delta>0).sum()),'of 168',
              'equal-group gain per million',round(1e6*np.mean(delta/weights),3))
    slopes = np.array(slopes)
    for i in range(4):
        obs,constant,drift,start,both,free = slopes[:,:,i].T
        print('Mirrored bin lower edge',25*i,'observed/combined/free',
              np.round([obs.mean(),both.mean(),free.mean()],6),
              'MAE combined/free',np.round([np.mean(abs(both-obs)),np.mean(abs(free-obs))],6))
    for step in (4,6):
        ys = slopes[:,:,-1].reshape(4,6,6)
        ratios = []
        for k in range(step):
            sub = np.delete(ys,k,axis=int(step==6))
            ratios.append(sub[:,:,4].mean()/sub[:,:,0].mean())
        print('Omit one', 'month' if step==4 else 'control', 'ratio range',np.round([min(ratios),max(ratios)],5))


if __name__=='__main__':
    verify_files()
    profiles,times = calculate()
    base = report(profiles,times)
    for i,j in np.argwhere(profiles['mirror'][:,:,1,1]>=0):
        print('Nonnegative mirrored mate U1100',MONTHS[i],CONTROLS[j],profiles['mirror'][i,j,1,1])
    for key,pt in times.items():
        if not key[3] and pt[1]>=0:
            print('Nonnegative weighted mate U1100',*key[:3],pt[1],pt[2],'bins')
    september(base,times)
    models()
