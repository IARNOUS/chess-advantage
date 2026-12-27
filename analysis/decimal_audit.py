"""Independent high-precision audit of the duration estimates in Supplement A.3.

Validation only. Neither the estimator nor the plots import this module.
Supply published moments and win fits; no duration estimate initializes the
independent search. Uses 40-digit arithmetic, direct exponentials, a cubic
in the time scale, and golden-section minimization of the loss itself.
"""
import csv
from collections import defaultdict
from decimal import Decimal as D, localcontext
from statistics import median


def factors(z):
    if not z:
        return D(1), D(2)/3
    e = (2*z).exp()
    t = (e-1)/(e+1)
    return t/z, (t-z*(1-t*t))/(z*z*z)


def profile(rows, edge, equal):
    data = []
    for row in rows:
        v, k = D(row['var']), D(row['kurt'])
        n = D(1) if equal else D(row['n'])
        data.append(((D(row['gap'])+edge)/1000, D(row['mean']), v, n/v, n/((k+2)*v*v)))
    mass = sum(w for x,m,v,w,h in data)
    mean = sum(w*m for x,m,v,w,h in data)/mass

    def assess(c):
        # Accumulate the two quadratic residual terms as a polynomial in scale.
        first = second = cross = fourth = mixed = D(0)
        points = []
        for x, m, v, w, h in data:
            a, b = factors(c*x)
            first += w*a
            second += w*a*a
            cross += w*m*a
            fourth += h*b*b
            mixed += h*b*v
            points.append((a,b,m,v,w,h))
        for free_delay in (True, False):
            linear = second-2*mixed
            target = cross
            if free_delay:
                linear -= first*first/mass
                target -= first*mean
            # Solve the cubic on its increasing positive branch.
            scale = (mixed/fourth).sqrt()
            for _ in range(40):
                q = 2*fourth*scale*scale
                step = ((q+linear)*scale-target)/(3*q+linear)
                scale -= step
                if abs(step) < D('1e-30'):
                    break
            else:
                raise ArithmeticError('Decimal scale did not converge')
            delay = mean-first*scale/mass if free_delay else D(0)
            if delay >= 0:
                break
        if scale <= 0:
            raise ArithmeticError('nonpositive scale')
        loss = sum(w*(m-delay-scale*a)**2+h*(v-scale*scale*b)**2
                   for a,b,m,v,w,h in points)
        return loss, delay, scale
    return assess


def solve(assess):
    ratio = (D(5).sqrt()-1)/2
    low, high = D(0), D(10)
    a, b = high*(1-ratio), high*ratio
    fa, fb = assess(a), assess(b)
    for _ in range(64):
        if fa[0] <= fb[0]:
            high, b, fb = b, a, fa
            a = high-ratio*(high-low)
            fa = assess(a)
        else:
            low, a, fa = a, b, fb
            b = low+ratio*(high-low)
            fb = assess(b)
    c = (low+high)/2
    fit, zero = assess(c), assess(D(0))
    return (D(0), *zero) if zero[0] <= fit[0]+D('1e-7') else (c, *fit)


def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


def key(r):
    return r['month'], r['control'], int(r['band'])


def compute(folder):
    bins = defaultdict(list)
    for row in read(folder/'bins.csv'):
        bins[key(row)].append(row)
    groups = read(folder/'bands.csv')
    equal = {key(r):r['equal'] for r in read(folder/'support_check.csv')}
    if len(groups) != 289 or set(bins) != set(equal) or set(bins) != set(map(key,groups)):
        raise ValueError('incomplete historical groups')
    out = {}
    for row in groups:
        k = key(row)
        for balanced in (False,True):
            assess = profile(bins[k], D(row['edge']), balanced)
            c, loss, shift, tau = solve(assess)
            old = D(equal[k] if balanced else row['length'])
            archived = assess(old)
            out[k,balanced] = (c, loss, shift, tau, old, *archived)
    return out


def projections(folder, fits, archived):
    """Recover every downstream field that uses the free duration fit."""
    bands = {key(r):r for r in read(folder/'bands.csv')}
    coeff = {k:v[4:8] if archived else v[:4] for k,v in fits.items()}
    result = {}
    ratios = defaultdict(list)
    common = defaultdict(list)
    for k, row in bands.items():
        c, loss, shift, tau = coeff[k,False]
        ratio = c/D(row['win'])
        ratios[k[:2]].append(ratio)
        if 800 <= k[2] < 2200:
            common[k[:2]].append(ratio)
        result[k] = dict(length=c, ratio=ratio, shift=shift, tau=tau, loss_free=loss)
    cells = {(key(q),q['bin']):q for q in read(folder/'bins.csv')}
    vals = {}
    for name in ('bands','matched','support_check','samples','checks',
                 'transfer','baseline_check'):
        vals[name+'.csv'] = []
        for r in read(folder/(name+'.csv')):
            g = (r['month'],r['control'])
            if name == 'samples':
                fields = dict(ratio=median(ratios[g]))
            elif name == 'checks':
                fields = dict(common_ratio=median(common[g]))
            elif name == 'support_check':
                fields = dict(standard=coeff[key(r),False][0],equal=coeff[key(r),True][0])
            elif name in ('bands','matched'):
                fields = result[key(r)]
            else:
                # Use each target bin's observed moments with the November fit.
                cell = cells[key(r),r['bin']]
                train = ('2026-11',r['control'],int(r['band']))
                c, _, shift, tau = coeff[train,False]
                z = c*(D(cell['gap'])+D(bands[train]['edge']))/1000
                a,b = factors(z)
                fields = dict(freeM=abs(shift+tau*a-D(cell['mean'])),
                              freeS=abs(tau*b.sqrt()-D(cell['var']).sqrt()))
            vals[name+'.csv'].append(fields)
    return vals


def audit(folder, work):
    """Check both solutions and return validation-only independent predictions."""
    with localcontext() as ctx:
        ctx.prec = 40
        fits = compute(folder)
        current = {key(r):r for r in read(work/'support_check.csv')}
        bands = {key(r):r for r in read(folder/'bands.csv')}
        if set(current) != set(bands):
            raise ValueError('different duration groups')
        worst_loss = worst_error = D(0)
        with (work/'duration_audit.csv').open('w', newline='') as stream:
            out = csv.writer(stream)
            out.writerow('month control band weighting archive_c decimal_c refit_c archive_loss decimal_loss loss_excess'.split())
            for (k,balanced), (c, loss, _, _, old, old_loss, _, _) in fits.items():
                x = D(current[k]['equal' if balanced else 'standard'])
                win = D(bands[k]['win'])
                excess = old_loss-loss
                if not (0 <= old < 10 and 0 <= x < 10 and 0 <= c < 10):
                    raise ValueError(f'Invalid drift in {k}')
                if not (abs(excess) <= D('1e-8') and abs(x-c) <= D('1e-9')):
                    raise ValueError(f'Duration loss or independent estimate disagrees in {k}')
                if not ((old == 0) == (c == 0) == (x == 0) and
                        (old < win) == (c < win) == (x < win)):
                    raise ValueError(f'Duration classification changed in {k}')
                worst_loss = max(worst_loss, abs(excess))
                worst_error = max(worst_error, abs(x-c))
                out.writerow([*k, 'equal' if balanced else 'standard',
                              old,c,x,old_loss,loss,excess])
        print(f'Checked {len(fits)} fits. Max absolute coefficient error vs Decimal: {worst_error:.3g}.')
        print(f'Max absolute difference in archived vs Decimal loss: {worst_loss:.3g}.')
        return projections(folder, fits, True), projections(folder, fits, False)


def verify_summaries(folder):
    """Recalculate the Supplement A fit counts, medians and transfer results."""
    groups = read(folder/'bands.csv')
    sept = [r for r in groups if r['month'] == '2025-09']
    support = read(folder/'support_check.csv')
    below = [r for r in groups if D(r['length']) < D(r['win'])]
    counts = (len(groups), len(below), sum(D(r['length']) == 0 for r in groups),
              sum(r['band'] == '1400' and D(r['length']) >= D(r['win']) for r in groups),
              sum(D(r['equal']) < D(r['win']) for r in support),
              len(sept), sum(D(r['length']) == 0 for r in sept))
    if counts != (289, 275, 40, 12, 266, 56, 10):
        raise ValueError(f'{folder}: Supplement A fit counts changed {counts}')
    medians = tuple(round(median(D(r['length'])/D(r['win']) for r in sample), 3)
                    for sample in (groups, sept))
    if medians != (D('0.566'), D('0.541')):
        raise ValueError(f'{folder}: duration ratio medians changed {medians}')

    targets = read(folder/'baseline_check.csv')
    strata = defaultdict(list)
    for row in targets:
        strata[row['month'], row['control']].append(row)
    total = sum(int(r['n']) for r in targets)
    if len(strata) != 24 or total != 160081067:
        raise ValueError(f'{folder}: wrong transfer support')

    def weighted(rows, col):
        return sum(D(r[col])*int(r['n']) for r in rows)

    for suffix, errors, wins in [('M', ('0.334','0.324','0.341'), (14,20)),
                                 ('S', ('0.221','0.177','0.159'), (0,2))]:
        observed = tuple(round(weighted(targets, model+suffix)/total, 3)
                         for model in ('joint','free','flat'))
        better = tuple(sum(weighted(s, model+suffix) < weighted(s, 'flat'+suffix)
                           for s in strata.values()) for model in ('joint','free'))
        if observed != tuple(map(D, errors)) or better != wins:
            raise ValueError(f'{folder}: transfer summary changed {observed}, {better}')
