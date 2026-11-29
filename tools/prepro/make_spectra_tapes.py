"""Make small SPECTRA test tapes from one ENDF file with an MF=5 MT=18
section: LF=12 (Madland-Nix), LF=9 and LF=7 edge cases, a bad LF, and
LF=12 in MF=15. The corpora have no LF=12 data.

usage: python3 tools/prepro/make_spectra_tapes.py SRC_ENDF OUT_DIR
"""
import os
import sys

src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
L = open(src).read().split('\n')
i0 = next(i for i,l in enumerate(L) if l[70:75]==' 5 18')
def f(x):
    # 11-column ENDF float
    s = '%.6e' % x
    m, e = s.split('e'); e = int(e)
    return ('%9s%+d' % (m, e)).rjust(11) if abs(e) < 10 else ('%8s%+d' % (m[:-1], e)).rjust(11)
def tab(c1, c2, l1, l2, xs, tail):
    n = len(xs)
    out = [f(c1)+f(c2)+'%11d%11d%11d%11d' % (l1, l2, 1, n) + tail,
           '%11d%11d' % (n, 2) + ' '*44 + tail]
    vals = [v for p in xs for v in p]
    for k in range(0, len(vals), 6):
        out.append(''.join(f(v) for v in vals[k:k+6]).ljust(66) + tail)
    return out
def make(name, lf, u, c1, c2, pts, mf=' 5'):
    tail = L[i0][66:70] + mf + ' 18'
    sec = [L[i0][:66] + tail]
    sec += tab(u, 0.0, 0, lf, [(1e-5, 1.0), (2e7, 1.0)], tail)
    sec += tab(c1, c2, 0, 0, pts, tail)
    # the new section in place of the old MF=5 section
    M = L[:i0] + sec + [L[i0][66:70].rjust(70)+mf+'  0'] + [l for l in L[i0:] if l[70:72] not in (' 5',)]
    open(out+'/'+name, 'w').write('\n'.join(M))
th = [(1e-5,1.3652e6),(5e5,1.3748e6),(1e6,1.3843e6),(2e6,1.403e6),(5e6,1.4571e6),(1e7,1.5409e6),(2e7,1.6912e6)]
make('lf12a', 12, -3e7, 1.029979e6, 5.467297e5, th)
make('lf12b', 12, -3e7, 2.0e5, 8.0e5, [(1e-5,4.0e5),(1e7,9.0e5),(2e7,1.1e6)])
make('lf12c', 12, -3e7, 1.0e6, 6.0e5, [(2e5,1.2e6),(1e6,1.3e6),(5e6,1.4e6)])
make('lf12z', 12, -3e7, 1.0e6, 6.0e5, [(1e-5,0.0),(1e6,1.3e6),(5e6,-1.0),(2e7,1.5e6)])
make('lf9u', 9, 2.5e7, 0.0, 0.0, th)
make('lf7s', 7, -3e7, 0.0, 0.0, [(3e5,1.2e6),(2e6,1.3e6),(9e6,1.4e6),(1.2e7,1.5e6)])
make('lf3', 3, -3e7, 0.0, 0.0, th)
make('lfneg', 7, -3e7, 0.0, 0.0, [(1e-5,-1.0),(2e7,0.0)])
make('lf15', 12, -3e7, 1.0e6, 6.0e5, th, mf='15')
