"""Profile the published duration loss using its derivative in squared drift.

Only the one-dimensional search and evaluation of moments change. No table
of coefficients or past fit is read here. See analysis/NUMERICS.md.
"""
import numpy as np

# Taylor coefficients in y=z^2, derived from tanh(z)/z.
# If a=tanh(z)/z and b=(a-sech(z)^2)/y, then b=-2 da/dy.
_A = (1., -1/3, 2/15, -17/315, 62/2835, -1382/155925, 21844/6081075,
      -929569/638512875, 6404582/10854718875, -443861162/1856156927625,
      18888466084/194896477400625)
_B = tuple(-2*i*a for i,a in enumerate(_A) if i)
_DB = tuple(i*b for i,b in enumerate(_B) if i)


def moments(y):
    """Mean factor, variance factor and derivative of variance factor."""
    near = y < 0.015625    # |z| < 1/8
    safe = np.where(near, 1., y)
    z = np.sqrt(safe)
    t = np.tanh(z)
    sech2 = 1 - t*t
    a = t/z
    b = (a-sech2)/safe
    db = (a*sech2 - 1.5*b)/safe
    if near.any():
        for values, coeff in ((a, _A), (b, _B), (db, _DB)):
            values[near] = np.polynomial.polynomial.polyval(y[near], coeff)
    return a, b, db


def duration(group, delta, cwin, balanced=False):
    x, n, m, v, k = np.array([[r[t] for r in group]
                              for t in ('gap','n','mean','var','kurt')], dtype=float)
    if balanced:
        n = np.ones_like(n)
    wm = n/v
    wv = n/((k+2)*v*v)
    m0 = np.average(m, weights=wm)
    x2 = ((x+delta)/1000)**2

    def profile(u):
        a, b, db = moments(u*x2)
        a0 = np.average(a, weights=wm)
        C = wv @ (b*b)
        D = wv @ (b*v)

        def scale(centered, target):
            A = wm @ (centered**2)
            B = wm @ (centered*target)
            tau = np.sqrt(D/C)
            for _ in range(10):
                step = (2*C*tau**3+(A-2*D)*tau-B)/(6*C*tau**2+A-2*D)
                tau -= step
                if abs(step) <= 1.e-14*tau:
                    break
            if not tau > 0 or abs(step) > 1.e-11*tau:
                raise ArithmeticError("duration scale did not converge")
            return tau

        tau = scale(a-a0, m-m0)
        shift = m0 - tau*a0
        if shift < 0:
            shift = 0.
            tau = scale(a, m)
        rm = m - shift - tau*a
        rv = v - tau*tau*b
        # Envelope theorem. The constrained shift is constant at its boundary.
        gradient = tau*(wm @ (rm*b*x2)) - 2*tau*tau*(wv @ (rv*db*x2))
        return wm @ (rm*rm) + wv @ (rv*rv), shift, tau, gradient

    base = profile(0.)
    fixed = profile(cwin*cwin)
    lo, hi = 0., 100.
    if base[3] >= 0:
        c, best = 0., base
    else:
        if not profile(hi)[3] > 0:
            raise ArithmeticError("could not bracket the duration minimum")
        for _ in range(56):
            mid = (lo+hi)/2
            if profile(mid)[3] > 0:
                hi = mid
            else:
                lo = mid
        c = np.sqrt((lo+hi)/2)
        best = profile(c*c)
        if base[0] <= best[0]+1.e-7:  # original zero-drift rule
            c, best = 0., base
    if not (fixed[0]+1.e-4 >= best[0] and c < 9.99):
        raise ArithmeticError("invalid duration fit")
    return c, best[1], best[2], best[0], fixed[0], fixed[1], fixed[2]
