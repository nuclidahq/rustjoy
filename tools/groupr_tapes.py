"""ENDF tapes with the forms of Files 4, 6, 12 to 15 that no evaluation of the
NJOY2016 test suite has, for the f4_*, f6_* and ph_* cases of
make_variants_groupr.py. The numbers are made, not evaluated."""
from endftext import cont, info, lst, material, tab1, tab2, tape

ZA, AWR, MAT, TOP = 26056., 55.454, 1234, 2.e7
Q = {51: -8.e5, 52: -2.e6, 91: -3.e6, 16: -1.1e7, 22: -7.e6, 28: -1.e7, 600: 1.e5, 650: -4.e6, 700: -8.e6, 750: -1.e7,
     800: 3.e5, 102: 7.6e6, 103: 1.e5}


def thr(mt, awr=AWR):
    return max(1.e-5, -Q.get(mt, 0.) * (awr + 1) / awr)


def mf3(mt, za=ZA, awr=AWR, low=1.e-5):
    e = [x for x in (1.e-5, 1., 1.e3, 1.e5, 1.e6, 3.e6, 6.e6, 1.e7, 1.5e7, TOP) if x > max(low, thr(mt, awr))]
    t = max(low, thr(mt, awr))
    y = lambda x: 5. if mt in (1, 2) else 0. if thr(mt, awr) > 1.e-5 and x == t else .2 + mt % 7 * .03 + x * 1.e-8
    return (3, mt, [cont(za, awr), tab1(0., Q.get(mt, 0.), 0, 0, [(x, y(x)) for x in [t] + e])])


def make(mts, secs, nsub=10, za=ZA, awr=AWR, low=1.e-5, ver=6):
    """A tape with one material: File 3 for mts, and the sections secs."""
    f2 = (2, 151, [cont(za, awr, 0, 0, 1, 0), cont(za, 1., 0, 0, 1, 0), cont(1.e-5, 1.e5, 0, 0, 0, 0), cont(0., .5)])
    s = sorted([f2] + [mf3(m, za, awr, low) for m in mts] + [(a, b, [cont(za, awr, *c[0])] + list(c[1:])) for a, b, c in secs],
               key=lambda x: x[:2])
    dic = [(1, 451)] + [(x[0], x[1], sum(len(r) for r in x[2])) for x in s]
    return tape([material(MAT, [(1, 451, info(za, awr, ver, nsub=nsub, dic=dic))] + s)])


# File 6 -------------------------------------------------------------------
def prod(zap, awp, law, mt, y=((0., 1.), (1., 1.)), lip=0, dup=1):
    """The TAB1 record of a subsection; y: (fraction of the range, yield)."""
    a, b = thr(mt), TOP
    p = [(a + (b - a) * f, v) for f, v in y]
    if dup > 1:
        p = [(a + (b - a) * i / dup, y[0][1]) for i in range(dup + 1)]
    return tab1(zap, awp, lip, law, p)


def angle(lang, na, f, r):
    """The NA words after f0."""
    if lang == 1:
        return [f * r / (i + 1) * (-.6) ** (i // 2) for i in range(na)]
    if lang in (2, 3):
        return [r, 1. + 3 * r][:na]
    m = na // 2
    v = []
    for i in range(m):
        mu = -1. + 2. * i / (m - 1)
        v += [mu, .5 * (1. + min(r, .9) * mu)]
    return v


def law1(mt, lang=1, lep=2, na=2, nd=0, nep=6, ne=4, inter=2, disc=(3.e6, 1.5e6, 4.e5), low=0., all_disc=False, grow=0,
         emax=.6, first=None, vert=None):
    """Continuum energy-angle distributions with nd discrete lines first."""
    a = thr(mt)
    es = [a + (TOP - a) * i / (ne - 1.) for i in range(ne)]
    if first:
        es[0] = first
    r = [tab2(0., 0., lang, lep, ne, inter)]
    for k, e in enumerate(es):
        n = nep + grow * k
        top = max(emax * e * (k + 1) / ne, 1.e3)
        w = 0. if nd == 0 else 1. if all_disc else .3
        v = []
        for i in range(nd):
            f = w / nd
            v += [disc[i] if disc[i] < 0 else disc[i] * (1 + k * .1), f] + angle(lang, na, f, .1 * (i + 1))
        if not all_disc:
            x = [low + (top - low) * (i / (n - 1.)) ** 1.5 for i in range(n)]
            if vert is not None:  # a vertical step at point vert
                x[vert + 1] = x[vert]
            y = [1. + i * (n - 1 - i) for i in range(n)]
            if lep == 1:
                y[-1] = 0.
                s = sum(y[i] * (x[i + 1] - x[i]) for i in range(n - 1))
            else:
                s = sum((y[i] + y[i + 1]) / 2 * (x[i + 1] - x[i]) for i in range(n - 1))
            for i in range(n):
                f = y[i] / s * (1. - w)
                v += [x[i], f] + angle(lang, na, f, .08 * (i + k))
        r.append(lst(0., e, nd, na, v, nd + (0 if all_disc else n)))
    return r


def law2(mt, lang=0, nl=4, ne=4, zero=False, inter=2):
    """Two-body angular distributions: Legendre (LANG=0) or tables (12, 14)."""
    a = thr(mt)
    r = [tab2(0., 0., 0, 0, ne, inter)]
    for k in range(ne):
        e = a + (TOP - a) * k / (ne - 1.)
        if lang == 0:
            v = [0. if zero else .4 * (k + 1) / ne / (i + 1) for i in range(nl)]
        else:
            m = [-1. + 2. * i / (nl - 1) for i in range(nl)]
            v = [w for x in m for w in (x, .5 * (1. + .1 * k * x))]
        r.append(lst(0., e, lang, 0, v, nl))
    return r


def law5(ltp, lidp=0, spi=.5, nl=3, ne=4):
    """Charged-particle elastic scattering."""
    r = [tab2(spi, 0., lidp, 0, ne)]
    for k in range(ne):
        e = 1.e5 * (200. ** (k / (ne - 1.)))
        if ltp == 1:
            n = (nl if lidp else 2 * nl) + 1 + 2 * (nl + 1)
            v = [.05 * (1 + (i * 3 + k) % 5) * (-1) ** (i // 3) for i in range(n)]
        elif ltp == 2:
            v = [.1 / (i + 1 + k) for i in range(nl)]
        else:
            m = [(0. if lidp else -.96) + (.96 if lidp else 1.92) * i / (nl - 1) for i in range(nl)]
            v = [w for x in m for w in (x, .5 + .1 * k * x)]
        r.append(lst(0., e, ltp, 0, v, nl))
    return r


def law7(mt, ne=3, nmu=5, nep=5, dup=1):
    """Laboratory angle-energy distributions."""
    a = thr(mt)
    r = [tab2(0., 0., 0, 0, ne)]
    for k in range(ne):
        e = a + (TOP - a) * k / (ne - 1.)
        top = max(.5 * e, 1.e3)
        r.append(tab2(0., e, 0, 0, nmu))
        for j in range(nmu):
            mu = -1. + 2. * j / (nmu - 1)
            n = nep * dup
            p = [(top * i / (n - 1.), (.5 + .2 * mu) * 6 * i * (n - 1 - i) / (n - 1.) ** 2 / top) for i in range(n)]
            r.append(tab1(0., mu, 0, 0, p))
    return r


def f6(mt, subs, lct=2):
    """subs: lists of records, the TAB1 record first."""
    return (6, mt, [(0, lct, len(subs), 0)] + [r for s in subs for r in s])


def one(mt, law, recs, zap=1., awp=1., lct=2, **kw):
    return f6(mt, [[prod(zap, awp, law, mt, **kw)] + recs], lct)


# File 4 and the photon files -----------------------------------------------
def f4(mt, ltt=1, lct=2, lvt=0, inter=2, nl=6, ne=5, li=0):
    a = thr(mt)
    es = [a + (TOP - a) * (i / (ne - 1.)) ** 2 for i in range(ne)]
    leg = lambda k, e: lst(0., e, 0, 0, [.5 * k / ne / (i + 1) for i in range(nl)])
    tb = lambda k, e: tab1(0., e, 0, 0, [(-1., .5 - .08 * k), (0., .5), (.9, .5 + .02 * k), (1., .5 + .1 * k)])
    r = [(lvt, ltt)] + ([lst(0., AWR, li, lct, [1. if i == j else 0. for i in range(8) for j in range(8)], 7)] if lvt
                        else [cont(0., AWR, li, lct)])
    if li:
        return (4, mt, r)
    if ltt == 3:
        m = ne // 2 + 1
        r += [tab2(0., 0., 0, 0, m, inter)] + [leg(k, e) for k, e in enumerate(es[:m])]
        r += [tab2(0., 0., 0, 0, ne - m + 1)] + [tb(k, e) for k, e in enumerate(es[m - 1:])]
    else:
        r += [tab2(0., 0., 0, 0, ne, inter)] + [(leg if ltt == 1 else tb)(k, e) for k, e in enumerate(es)]
    return (4, mt, r)


def f12(mt, egs, mf=12, lps=None, cont_=False):
    """Discrete photons (energy, LP) and, after them, a continuum."""
    a = thr(mt)
    n = len(egs) + (1 if cont_ else 0)
    y = lambda k: [(a, .5 / (k + 1)), ((a + TOP) / 2, .8 / (k + 1)), (TOP, 1. / (k + 1))]
    r = [(0 if mf == 13 else 1, 0, n, 0)]
    if n > 1:
        r.append(tab1(0., 0., 0, 0, [(e, sum(y(k)[i][1] for k in range(n))) for i, (e, _) in enumerate(y(0))]))
    r += [tab1(eg, 0., (lps or [0] * n)[k], 2, y(k)) for k, eg in enumerate(egs)]
    return (mf, mt, r + ([tab1(0., 0., 0, 1, y(len(egs)))] if cont_ else []))


def f14(mt, egs, ltt=1, ni=0, li=0, ne=3, nl=4, inter=2):
    a = thr(mt)
    if li:
        return (14, mt, [(1, 0, len(egs), 0)])
    r = [(0, ltt, len(egs), ni)] + [cont(e, 0.) for e in egs[:ni]]
    for j, eg in enumerate(egs[ni:]):
        r.append(tab2(eg, 0., 0, 0, ne, inter))
        for k in range(ne):
            e = a + (TOP - a) * k / (ne - 1.)
            r.append(lst(0., e, 0, 0, [.1 * (k + j) / (i + 1) for i in range(nl)]) if ltt == 1 else
                     tab1(0., e, 0, 0, [(-1., .5 - .05 * k), (0., .5), (1., .5 + .05 * k)]))
    return (14, mt, r)


def f15(mt, nc=1, ne=3, lf=1, dup=1):
    a = thr(mt)
    r = [(0, 0, nc, 0)]
    for _ in range(nc):
        r += [tab1(0., 0., 0, lf, [(a, 1. / nc), (TOP, 1. / nc)]), tab2(0., 0., 0, 0, ne)]
        n = 4 * dup
        r += [tab1(0., a + (TOP - a) * k / (ne - 1.), 0, 0,
                   [(6.e6 * i / n, 6. * i * (n - i) / n ** 2 / 6.e6) for i in range(n + 1)]) for k in range(ne)]
    return (15, mt, r)
