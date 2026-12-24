"""ENDF tapes with covariance data that no evaluation has, for the syn_*
cases of make_variants_errorr.py. The numbers are made, not evaluated."""
from endftext import cont, info, lst, material, tab1, tab2

ZA, AWR, MAT = 94239., 236.9986, 1234
E = [1.e-5, .0253, 1., 50., 1.e3, 1.e5, 1.e6, 5.e6, 2.e7]
Q = {4: -5.e4, 51: -5.e4, 52: -1.e5, 53: -3.e5, 91: -1.e6, 16: -5.e6, 103: 1.e5}


def mf3(mts, top=2.e7):
    """Smooth cross sections; MT1 and MT4 are the sums."""
    def xs(mt, e):
        q = Q.get(mt, 1.)
        if q < 0 and e <= -q * (AWR + 1) / AWR:
            return 0.
        return {2: 8. + 1.e6 / (e + 1.e5), 18: 1. + 20. / (1. + e) ** .5, 102: .1 + 40. / (1. + e) ** .5}.get(
            mt, .05 + mt % 10 * .03 + e * 1.e-8)
    parts = [m for m in mts if m not in (1, 4)]
    out = []
    for mt in mts:
        thr = -Q.get(mt, 1.) * (AWR + 1) / AWR
        grid = [e for e in E if e < top] + [top]
        if thr > 0:
            grid = [thr] + [e for e in grid + [top] if e > thr]
        for m in parts:
            t = -Q.get(m, 1.) * (AWR + 1) / AWR
            if mt == 1 and t > 0:
                grid.append(t)
        grid = sorted(set(grid))
        if mt == 1:
            y = [sum(xs(m, e) for m in parts) for e in grid]
        elif mt == 4:
            y = [sum(xs(m, e) for m in parts if 51 <= m <= 91) for e in grid]
        else:
            y = [xs(mt, e) for e in grid]
        out.append((3, mt, [cont(ZA, AWR), tab1(0., Q.get(mt, 0.), 0, 0, list(zip(grid, y)))]))
    return out


# File 33 records -----------------------------------------------------------
def ni(lb, lt=0, e=(1.e-5, 1., 1.e3, 1.e5, 1.e6, 2.e7), k=0):
    """An NI-type sub-subsection for each LB."""
    n = len(e)
    f = [round(.01 * (1 + (i * 7 + k) % 5), 6) for i in range(400)]
    if lb == 5:
        m = n * (n - 1) // 2 if lt == 1 else (n - 1) ** 2
        return lst(0., 0., lt, lb, list(e) + [v * v for v in f[:m]], n)
    if lb in (6, 7, 9):
        c = (1.e-5, 10., 1.e4, 2.e7)
        return lst(0., 0., 0, lb, list(e) + list(c) + [v * v for v in f[:(n - 1) * (len(c) - 1)]], n)
    a = [w for i, x in enumerate(e) for w in (x, f[i] if i < n - 1 else 0.)]
    second = (1.e-5, 100., 5.e5, 2.e7)[:lt] if lt < 4 else (1.e-5, 100., 5.e5, 2.e7)
    b = [w for i, x in enumerate(second) for w in (x, 2 * f[i + 3] if i < len(second) - 1 else 0.)]
    return lst(0., 0., lt, lb, a + b, n + len(second))


def nc0(e1, e2, terms):
    """LTY=0: a derived cross section."""
    return cont(0., 0., 0, 0) + lst(e1, e2, 0, 0, [w for t in terms for w in t], len(terms))


def ncs(lty, e1, e2, mats, mts):
    """LTY=1, 2, 3: a ratio to a standard."""
    return cont(0., 0., 0, lty) + lst(e1, e2, mats, mts, [0., 0., e1, 1., e2, 1.], 2)


def sub(mt1, nis=(), ncs=(), mat1=0, lfs=0.):
    return cont(0., lfs, mat1, mt1, len(ncs), len(nis)) + [x for r in list(ncs) + list(nis) for x in r]


def sec(mt, subs, mtl=0, mf=33, za=ZA):
    return (mf, mt, [cont(za, AWR, 0, mtl, 0, len(subs))] + list(subs))


# Files 2 and 32 ------------------------------------------------------------
def head(ranges, lfw=1, n2=0):
    return [cont(ZA, AWR, 0, 0, 1, 0), cont(ZA, 1., 0, lfw, len(ranges), n2)] + [r for x in ranges for r in x]


NONE = [cont(1.e-5, 2.e7, 0, 0, 0, 0), cont(.5, .9, 0, 0, 0, 0)]


def res(l, lrf, n=3, neg=False, fis=1.):
    """Resonances: (ER, AJ, GT, GN, GG, GF) or (ER, AJ, GN, GG, GFA, GFB)."""
    out = []
    for i in range(n):
        er = -2. if neg and i == 0 else (3. + 20. * i * (1 + i) + 7. * l)
        aj = l + (i % 2) * 1. if l else float(i % 2)
        gn, gg, gf = .002 * (1 + i), .04, fis * .05 * (1 + i)
        out.append([er, aj, gn, gg, gf, gf / 2] if lrf == 3 else [er, aj, gn + gg + gf, gn, gg, gf])
    return out


def rr(lrf, ls=(0,), naps=0, el=1.e-5, eh=200., ap=.9, **kw):
    """A resolved range of File 2 (LRF=1, 2, 3)."""
    r = [cont(el, eh, 1, lrf, 0, naps), cont(.5, ap, 0, 0, len(ls), 0)]
    return r + [lst(AWR, ap if lrf == 3 else 0., l, 0, [w for x in res(l, lrf, **kw) for w in x],
                    len(res(l, lrf, **kw))) for l in ls]


def c0(lrf, ls=(0,), naps=0, el=1.e-5, eh=200., ap=.9, isr=0, aj=False, bad=None, lcomp=0, nro=0, **kw):
    """File 32, LCOMP=0. bad changes one word (index, value) of the covariances."""
    r = [cont(el, eh, 1, lrf, nro, naps), cont(.5, ap, 0, lcomp, len(ls), isr)]
    if isr:
        r += [cont(0., .02)]
    for l in ls:
        v = []
        rs = res(l, lrf, **kw)
        for x in rs:
            gn, gg, gf = x[3:6]
            c = [1.e-4 * abs(x[0]), (.05 * gn) ** 2, .1 * .05 * .1 * gn * gg, (.1 * gg) ** 2,
                 0., .2 * .1 * .1 * gg * gf, (.1 * gf) ** 2] + [0., 0., 0., .01 if aj else 0., 0.]
            if bad and x is rs[-1]:
                c[bad[0]] = bad[1]
            v += x + c
        r.append(lst(AWR, 0., l, 0, v, len(rs)))
    return r


def c1(lrf, ls=(0,), mpar=3, isr=0, mls=1, nsrs=1, nlrs=0, off=0., ap=.9, naps=0, el=1.e-5, eh=200., lrf2=None, **kw):
    """File 32, LCOMP=1: short-range covariances of all resonances."""
    r = [cont(el, eh, 1, lrf2 or lrf, 0, naps), cont(.5, ap, 0, 1, len(ls), isr)]
    if isr:
        r += [lst(0., 0., 0, 0, [.02] * mls, 1)] if lrf == 3 else [cont(0., .02)]
    r += [cont(AWR, 0., 0, 0, nsrs, nlrs)]
    for s in range(nsrs):
        rs = [x for l in ls for x in res(l, lrf, **kw)]
        par = [[x[0]] + (x[2:] if lrf == 3 else x[3:]) for x in rs]
        flat = [abs(w) * (.001 if i == 0 else .05) for p in par for i, w in enumerate((p + [0., 0.])[:mpar])]
        cov = [flat[i] * flat[j] * (1. if i == j else .1 * (-1) ** (i + j)) for i in range(len(flat))
               for j in range(i, len(flat))]
        r.append(lst(0., 0., mpar, 0, [w for x in rs for w in [x[0] + off] + x[1:]] + cov, len(rs)))
    for s in range(nlrs):
        r.append(lst(0., 0., 0, 1, [1.e-5, .01, 200., 0.], 2))
    return r


def c2(lrf, ls=(0,), mpar=3, isr=0, ndigit=2, intg=True, ap=.9, naps=0, el=1.e-5, eh=200., nd=None, **kw):
    """File 32, LCOMP=2: uncertainties and packed correlations."""
    r = [cont(el, eh, 1, lrf, 0, naps), cont(.5, ap, 0, 2, len(ls), isr)]
    if isr:
        r += [lst(0., 0., 0, 0, [.02], 1)] if lrf == 3 else [cont(0., .02)]
    rs = [x for l in ls for x in res(l, lrf, **kw)]
    v = []
    for x in rs:
        d = [abs(w) * (.001 if i == 0 else 0. if i == 1 else .05) for i, w in enumerate(x)]
        if lrf < 3:
            d[2] = 0.
        v += x + d
    r.append(lst(AWR, 0., 0, 0, v, len(rs)))
    n = mpar * len(rs)
    width, per = {2: (3, 18), 3: (4, 13), 4: (5, 11), 5: (6, 9), 6: (7, 8)}[ndigit]
    lines = []
    for i in range(2, n + 1):
        for j in range(1, i, per):
            c = [(-1) ** (i + m) * (10 ** (ndigit - 1) + (i * m) % 7) if j + m < i and (i + m) % 5 else 0
                 for m in range(per)]
            lines.append("%5d%5d " % (i, j) + "".join("%*d" % (width, w) for w in c))
    if not intg:
        lines = []
    r.append(cont(0., 0., ndigit if nd is None else nd, n, len(lines), 0))
    return r + ([lines] if lines else [])


JS = {0: (0., 1.), 1: (0., 1., 2.), 2: (1., 2., 3.)}


def average(l, i, gx, gf):
    return [10. / (1 + i), JS[l][i], 1.e-3 * (1 + i), .04, gf * .1 * (1 + i), gx * .01]


def ur(lrf=2, ls=(0, 1), naps=0, gx=1, gf=1, dof=(1, 1, 1), el=200., eh=2.e4, ap=.9):
    """An unresolved range of File 2; dof: AMUN, AMUF, AMUX; lrf=10: LRF=1, LFW=0."""
    r = [cont(el, eh, 2, 1 if lrf == 10 else lrf, 0, naps)]
    if lrf == 10:  # LRF=1 with LFW=0
        r += [cont(.5, ap, 0, 0, len(ls), 0)]
        return r + [lst(AWR, 0., l, 0, [w for i, aj in enumerate(JS[l]) for w in (10. / (1 + i), aj, float(dof[0]), .001, .04, 0.)],
                        len(JS[l])) for l in ls]
    if lrf == 2:
        r += [cont(.5, ap, 0, 0, len(ls), 0)]
    else:
        r += [lst(.5, ap, 0, 0, [el, eh], len(ls))]
        r[-1] = cont(.5, ap, 0, 0, 2, len(ls)) + r[-1][1:]
    for l in ls:
        r.append(cont(AWR, 0., l, 0, len(JS[l]), 0))
        for i, aj in enumerate(JS[l]):
            d, _, gn, gg, f, x = average(l, i, gx, gf)
            if lrf == 2:
                v = [0., 0., float(dof[2]), float(dof[0]), 0., float(dof[1])]
                r.append(lst(aj, 0., 2, 0, v + [el, d, x, gn, gg, f, eh, d * .9, x, gn, gg, f], 2))
            else:
                r.append(lst(0., 0., l, dof[1], [d, aj, float(dof[0]), gn, gg, 0., f, f], 0))
    return r


def cu(lrf=2, ls=(0, 1), mpar=5, naps=0, gx=1, gf=1, el=200., eh=2.e4, ap=.9, neg=False, lcomp=0):
    """File 32, an unresolved range: relative covariances."""
    r = [cont(el, eh, 2, lrf, 0, naps), cont(.5, ap, 0, lcomp, len(ls), 0)]
    n = 0
    for l in ls:
        v = [w for i in range(len(JS[l])) for w in average(l, i, gx, gf)]
        n += len(JS[l])
        r.append(lst(AWR, 0., l, 0, v, len(JS[l])))
    n *= mpar
    c = [.01 * (1 + i % 3) if i == j else (.001 if (i + j) % 3 == 0 else 0.) for i in range(n) for j in range(i, n)]
    if neg:
        c[0] = -c[0]
    return r + [lst(0., 0., mpar, 0, c, n)]


# Files 4, 5, 6, 10, 34, 35 and 40 --------------------------------------------
def mf4(ltt=1, lct=2, ne=12, top=2.e7, inter=2, et=1.e6, mt=2):
    """Elastic angular distributions: Legendre (LTT=1), both (LTT=3), LI=1 (LTT=0)."""
    def grid(a, b, n):
        return [a * (b / a) ** (i / (n - 1.)) for i in range(n)]
    r = [cont(ZA, AWR, 0, ltt), cont(0., AWR, 1 if ltt == 0 else 0, lct)]
    if ltt in (1, 3):
        g = grid(1.e-5, et if ltt == 3 else top, ne)
        r += [tab2(0., 0., 0, 0, len(g), inter)]
        r += [lst(0., e, 0, 0, [.5 * i / len(g) / (1 + l) for l in range(1 + i % 12)]) for i, e in enumerate(g)]
    if ltt in (2, 3):
        g = grid(et if ltt == 3 else 1.e-5, top, 4)
        r += [tab2(0., 0., 0, 0, len(g))]
        r += [tab1(0., e, 0, 0, [(-1., .5 - .1 * i), (0., .5), (1., .5 + .1 * i)]) for i, e in enumerate(g)]
    return (4, mt, r)


def mf34(subs, nl=1, nl1=1, ltt=1, mt=2, mt1=2, nmt1=1):
    """subs: [(L, L1, LCT, [LIST records])]"""
    r = [cont(ZA, AWR, 0, ltt, 0, nmt1), cont(0., 0., 0, mt1, nl, nl1)]
    for ll, l1, lct, nis in subs:
        r += [cont(0., 0., ll, l1, lct, len(nis))] + list(nis)
    return (34, mt, r)


CHI = [(1.e-5, 1.e-9), (1.e4, 3.e-8), (1.e5, 1.e-7), (5.e5, 2.8e-7), (1.e6, 3.e-7), (2.e6, 2.3e-7), (5.e6, 5.e-8),
       (1.e7, 1.e-9), (2.e7, 0.)]


def mf5(lf=1, es=(1.e-5, 1.e6, 2.e7), nk=1, dup=1):
    """The fission spectrum. dup: points between two points of CHI."""
    chi = [(a[0] + (b[0] - a[0]) * i / dup, a[1] + (b[1] - a[1]) * i / dup) for a, b in zip(CHI, CHI[1:])
           for i in range(dup)] + CHI[-1:]
    r = [cont(ZA, AWR, 0, 0, nk, 0)]
    for _ in range(nk):
        r += [tab1(0., 0., 0, lf, [(1.e-5, 1. / nk), (2.e7, 1. / nk)])]
        r += [tab2(0., 0., 0, 0, len(es))] + [tab1(0., e, 0, 0, chi) for e in es] if lf == 1 else \
            [tab1(0., 0., 0, 0, [(1.e-5, 1.e6), (2.e7, 1.2e6)])]
    return (5, 18, r)


def nubar(mt=456):
    return (1, mt, [cont(ZA, AWR, 0, 2), tab1(0., 0., 0, 0, [(1.e-5, 2.8), (2.e7, 5.5)])])


def mf6(izap=1., law=1, dup=1, es=(1.e-5, 1.e6, 2.e7)):
    chi = [w for p in mf5(dup=dup)[2][3:4] for x in p for w in [x]]
    n = len(CHI[1:]) * dup + 1
    r = [cont(ZA, AWR, 0, 1, 1, 0), tab1(izap, 1., 0, law, [(1.e-5, 1.), (2.e7, 1.)]), tab2(0., 0., 1, 2, len(es))]
    return (6, 18, r + [cont(0., e, 0, 0, 2 * n, n) + chi[2:] for e in es])


def mf35(rngs=((1.e-5, 1.e6), (1.e6, 2.e7)), ls=1, lb=7, zero=True, n=6):
    """Spectrum covariances; zero: the sums over the rows are zero."""
    g = [1.e-5, 1.e4, 5.e5, 2.e6, 5.e6, 2.e7][:n]
    r = [cont(ZA, AWR, 0, 0, len(rngs), 0)]
    for a, b in rngs:
        m = len(g) - 1
        f = [[(1.e-4 * (m - 1) if i == j else -1.e-4) if zero else 1.e-4 * (1 + i + j) for j in range(m)]
             for i in range(m)]
        r.append(lst(a, b, ls, lb, g + [f[i][j] for i in range(m) for j in range(i if ls == 1 else 0, m)], len(g)))
    return (35, 18, r)


def states(mt, izap, lfs=(0, 1)):
    """Files 10 and 40: production of the states lfs."""
    ten, forty = [cont(ZA, AWR, 0, 0, len(lfs), 0)], [cont(ZA, AWR, 0, 0, len(lfs), 0)]
    for k in lfs:
        ten.append(tab1(0., -1.e5 * k, izap, k, [(e, .1 * (1 + k) * (1 + i)) for i, e in enumerate(E) if e > 2.e5 * k]))
        forty += [cont(0., -1.e5 * k, izap, k, 0, 1)] + [sub(mt, [ni(1, k=k)])]
    return [(10, mt, ten), (40, mt, forty)]


def material_(ver, mts, cov, f2=None, f32=None, lfw=1, mat=MAT, extra=(), n2=0):
    """A material: Files 1, 2, 3, 32 and 33 (or other files in extra)."""
    f32s = [(32, 151, head(f32, lfw, n2))] if f32 else []
    secs = [(2, 151, head(f2 or [NONE], lfw))] + mf3(mts, 1.5e7 if ver == 4 else 2.e7) + f32s + list(cov)
    secs = sorted(secs + list(extra), key=lambda s: s[0])
    dic = [(1, 451)] + [(s[0], s[1], sum(len(r) for r in s[2])) for s in secs]
    return material(mat, [(1, 451, info(ZA, AWR, ver, lrp=1 if f2 else 0, lfi=1, text=20, dic=dic))] + secs)
