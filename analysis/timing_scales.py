"""Refit at three time units and perform an in-sample duration stress test.

From results run python ../analysis/timing_scales.py ..
Shares the command-line root parser and duration integration with timing_profile.py.
"""
from timing_profile import (root, np, product, S, Q, BANDS, CONTROLS, MOVES, basis,
                            extract, fit, save, quadrature, core)

def match_mean(args,n,x,target):
    """At frozen (s,q,beta), reproduce the empirical mean of M given M<=80.

    Locate the scale quickly with eight pooled gap means. Polish using all
    occupied cell-mean gaps, and check the final full-mixture mean directly.
    """
    pooled=(*args[:3],(n*x).sum(0)/n.sum(0),n.sum(0))
    def err(k):
        return core(*pooled,quadrature(8,k))@MOVES-target
    lo,hi=30.,30.
    while err(lo)>0:
        lo/=2
        assert lo>1
    while err(hi)<0:
        hi*=2
        assert hi<1e4
    for _ in range(14):
        k=(lo+hi)*.5
        if err(k)<0:
            lo=k
        else:
            hi=k
    deriv=(err(hi)-err(lo))/(hi-lo)
    assert deriv>0
    for _ in range(8):
        pred=core(*args,quadrature(16,k))
        delta=pred@MOVES-target
        if abs(delta)<1e-8:
            return k,pred
        k-=delta/deriv
    raise ArithmeticError('Mean calibration failed')

def main():
    s,q=np.array(list(product(S,Q))).T
    cells=[];summary=[];by_move=[]
    scales=[20,30,45]
    pars={k:basis(MOVES,k,s,q) for k in scales}
    rules={k:quadrature(16,k) for k in scales}
    with np.load(root/'data'/'2026-11.npz') as f:
        for i,c in enumerate(CONTROLS):
            a=f['b'+str(i)]
            for b in BANDS:
                n,y,x=extract(a,b)
                observed=n.sum(1)/n.sum()
                mask=n>0
                for k in scales:
                    loss,_,_,beta=fit((n,y,x),pars[k])
                    for model,j in [('constant',0),('both',loss.argmin())]:
                        args=s[j],q[j],beta[j,0],x[mask],n[mask]
                        pred=core(*args,rules[k])
                        options=[('fixed',k,pred)]
                        if k==30:
                            options.append(('mean_matched',*match_mean(args,n,x,observed@MOVES)))
                        for method,unit,p in options:
                            row=dict(control=c,band=b,games=int(n.sum()),model=model,fit_scale=k,
                                     duration_scale=unit,method=method,s=s[j],q=q[j],beta=beta[j,0],
                                     fit_nll=loss[j],observed_p10=observed[:10].sum(),core_p10=p[:10].sum(),
                                     observed_mean=observed@MOVES,core_mean=p@MOVES)
                            cells.append(row)
                            by_move.append((row,observed,p))
    curves=[]
    for k in scales:
        for method in ['fixed','mean_matched'] if k==30 else ['fixed']:
            for model in ['constant','both']:
                subset=[t for t in by_move if t[0]['method']==method and t[0]['fit_scale']==k
                        and t[0]['model']==model]
                rows=[t[0] for t in subset]
                assert len(rows)==42
                total=sum(r['games'] for r in rows)
                base=dict(model=model,fit_scale=k,method=method,games=total)
                actual,pred=[sum(r['games']*t[j] for t in subset for r in [t[0]])/total for j in (1,2)]
                result=dict(**base,
                            observed_p10=actual[:10].sum(),core_p10=pred[:10].sum(),
                            observed_mean=actual@MOVES,core_mean=pred@MOVES,
                            p10_above=sum(r['core_p10']>r['observed_p10'] for r in rows),
                            max_abs_mean_error=max(abs(r['observed_mean']-r['core_mean']) for r in rows),
                            min_scale=min(r['duration_scale'] for r in rows),
                            max_scale=max(r['duration_scale'] for r in rows))
                summary.append(result)
                print(model,k,method,*[round(result[key],6) for key in list(result)[4:]])
                for m,o,p,co,cp in zip(MOVES,actual,pred,actual.cumsum(),pred.cumsum()):
                    curves.append(dict(**base,move=m,observed=o,core=p,observed_cdf=co,core_cdf=cp))
    save('timing_scale_summary',summary)
    save('timing_scale_cells',cells)
    save('timing_scale_duration',curves)

if __name__=='__main__':
    main()
