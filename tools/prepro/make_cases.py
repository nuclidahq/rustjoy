#!/usr/bin/env python3
"""Make test cases for prustpro: one directory per case with the ENDF input
and the program's .INP file.

usage: make_cases.py PROGRAM ENDF_DIR OUT_DIR

ENDF_DIR holds ENDF files (for example NJOY2016 tests/resources). Each
program has a list of input decks (variants of the PREPRO test inputs);
every deck is combined with every ENDF file it can use. A case directory
is OUT_DIR/PROGRAM/<deck>-<file>.
"""
import os
import shutil
import sys

def endf_files(d):
    out = []
    for f in sorted(os.listdir(d)):
        p = os.path.join(d, f)
        if not os.path.isfile(p) or f.endswith('.ace'):
            continue
        with open(p, 'rb') as h:
            head = h.read(400)
        # an ENDF tape: second line ends with MF=1 MT=451
        lines = head.split(b'\n')
        if len(lines) > 2 and lines[1][70:75].strip() == b'1451':
            out.append(f)
    return out

def mat_range(s):
    return s

LINEAR = {
    # the PREPRO test input: its first line does not fit the format
    # (2I11,11A1,2I11), so LINEAR takes the ERR= branch and the defaults
    'std': """          0 1.0000E-30          1          1          1          1
ENDFB.IN
ENDFB.OUT
          1       9999
                        (BLANK CARD TERMINATES MAT REQUEST RANGES)
 0.0000E-00 1.0000E-03
                        (BLANK CARD TERMINATES FILE 3 ERROR LAW)
""",
    'law': """          0          1 1.0000E-30          0          0
ENDFB.IN
ENDFB.OUT
     0 0  0  999999999
                        (BLANK CARD TERMINATES MAT REQUEST RANGES)
 0.0000E-00 1.0000E-03
                        (BLANK CARD TERMINATES FILE 3 ERROR LAW)
 0.0000E-00 1.0000E-05
 1.0000E+00 1.0000E-05
 2.0000E+00 1.0000E-04
 2.0000E+07 1.0000E-04
                        (BLANK CARD TERMINATES FILE 3 ERROR LAW)
""",
    'law3': """          0          0 1.0000E-30          1          1
ENDFB.IN
ENDFB.OUT
     0 0  0  999999999
                        (BLANK CARD TERMINATES MAT REQUEST RANGES)
 1.0000E-05 1.0000E-02
 1.0000E+02 5.0000E-03
 1.0000E+05
 2.0000E+07 2.0000E-03

""",
    'za': """          1          0 1.0000E-30          0          0
ENDFB.IN
ENDFB.OUT
      1 0  0999999 0  0
                        (BLANK CARD TERMINATES MAT REQUEST RANGES)
 0.0000E-00 1.0000E-04
                        (BLANK CARD TERMINATES FILE 3 ERROR LAW)
""",
    'sel': """          0          1 1.0000E-30          1          0
ENDFB.IN
ENDFB.OUT
     1 3  1  9999 3  4
     1 3102  9999 3999
     1 9  0  999910  0
     123 0  9999270
                        (BLANK CARD TERMINATES MAT REQUEST RANGES)
 0.0000E-00 3.0000E-03
                        (BLANK CARD TERMINATES FILE 3 ERROR LAW)
""",
    'none': None,  # no LINEAR.INP: all defaults
    'eof': """          0          0 1.0000E-30          0          1
ENDFB.IN
ENDFB.OUT
     0 0  0  999999999
 0.0000E-00 1.0000E-03
 1.0000E+01 2.0000E-03""",
}

DICTIN = {
    'std': 'ENDFB.IN\nENDFB.OUT\n',
    'none': None,
    'blank': '\n\n',
}

def legend_deck(err, npt, tabs, legs, fix, var, table=''):
    return '%11s%11d%11d%11d%11d%11d\nENDFB.IN\nENDFB.OUT\n%s\n' % (err, npt, tabs, legs, fix, var, table)

LEGEND = {
    'std': legend_deck(' 1.0000E-02', 20000, 2, 1, 2, 0, '     0 0  0  999999999'),
    'def': None,
    'coef': legend_deck(' 1.0000E-03', 0, 1, 2, 1, 1),
    'copy': legend_deck(' 1.0000E-03', 5, 0, 0, 0, 0),
    'fix1': legend_deck(' 1.0000E-04', 3000, 2, 1, 1, 1,
                        '     1 4  2  9999 4  2 0.0        2.0+7      1.0-4      0.02\n     1 4  0  9999 4999 1.0+5      0.0        0.002      0.05'),
    'fix2': legend_deck(' 5.0000E-03', 100, 1, 1, 2, 0, '  2000 4  2  3000 4  2'),
}

def fixup_deck(ops, rest=''):
    return '%s\nENDFB.IN\nENDFB.OUT\n%s' % (ops, rest)

CREATE = (' 0.0        0.0                 0          0   0  2\n'
          ' 0.0        0.0                 0          0\n'
          ' 0.0        0.0                 0          0   0  5\n'
          ' 0.0        1.0+6               0          0\n'
          ' 1.0        2.0                 3          4   0  5\n'
          ' 0.0        0.0                 0          0\n'
          '\n')
INSERT = (' 1.23456+5   0  0\n'
          ' 3.21000-2   0  1\n'
          ' 1.50000+7   0102\n'
          '\n')
RULES = ('    1    2  3  4  5 16 17 22 37 51 91 102 117\n'
         '    4   50 91\n'
         '  103  600 649\n'
         'D    102 102\n'
         'R 207   18 102\n'
         'P 208  102  2\n'
         '   18   19 21 38 38\n'
         '\n')

FIXUP = {
    'std': fixup_deck('10002111110001'),
    'def': None,
    'all': fixup_deck('11112111111111', RULES),
    'full': fixup_deck('11102111111111', CREATE + INSERT),
    'grid': fixup_deck('10002111111110', INSERT),
    'rules': fixup_deck('10011111110001', RULES),
    'create': fixup_deck('10002000001101', CREATE),
    'none': fixup_deck('00002000000000'),
}

SIXPAK = {
    'std': 'ENDFB.IN\n     1    1  9999  999\n',
    'def': None,
    'blank': '\n',
    'zero': 'ENDFB.IN\n     0    0     0    0\n',
    'mt5': 'ENDFB.IN\n     0    5     0    5\n',
    'multi': 'ENDFB.IN\n     0    1  9999    5\n     0   16  9999   91\n     0  600  9999  999\n',
    'mat': 'ENDFB.IN\n     1    1   300  999\n',
    'bad': 'ENDFB.XX\n',
}

SPECTRA = {
    'std': """          0          0 0.0                 0
ENDFB.IN
ENDFB.OUT
     0 0  0  999999999
                        (BLANK CARD TERMINATES MAT REQUEST RANGES)
 0.0000E000 1.0000E-03
                        (BLANK CARD TERMINATES FILE 3 ERROR LAW)
""",
    'def': None,
    'law': """          0          1 1.0000E-10          1
ENDFB.IN
ENDFB.OUT
     0 0  0  999999999
                        (BLANK CARD TERMINATES MAT REQUEST RANGES)
 0.0000E-00 1.0000E-05
 1.0000E+00 1.0000E-05
 2.0000E+00 1.0000E-04
 2.0000E+07 1.0000E-02
                        (BLANK CARD TERMINATES FILE 3 ERROR LAW)
""",
    'loose': """          0          0 1.0000E-03          0
ENDFB.IN
ENDFB.OUT
     0 5  0  999915999
                        (BLANK CARD TERMINATES MAT REQUEST RANGES)
 0.0000E-00 2.0000E-02
""",
    'za': """          1          0                     0
ENDFB.IN
ENDFB.OUT
     1 0  0999999 0  0
                        (BLANK CARD TERMINATES MAT REQUEST RANGES)
 0.0000E-00 1.0000E-04
""",
    'mf15': """          0          0                     0
ENDFB.IN
ENDFB.OUT
     0 1451   0 1451
     0 15 0   0 15999
""",
    'bad': """   x
ENDFB.IN
""",
    'eof': """          0          0                     0
""",
}

def groupie_deck(l1, ops, rng='     1 1  1  999999999\n', extra='', sig=''):
    return l1 + '\n' + sig + 'ENDFB.IN\nENDFB.OUT\n' + ops + '\nGroupie test\n' + rng + '\n' + extra

SIG0 = """ 1.0000E+05 5.0000E+04 2.0000E+04 1.0000E+04 5.0000E+03 2.0000E+03
 1.0000E+03 5.0000E+02 2.0000E+02 1.0000E+02 5.0000E+01 2.0000E+01
 1.0000E+01 5.0000E+00 2.0000E+00 1.0000E+00 5.0000E-01 2.0000E-01
 1.0000E-01 5.0000E-02 2.0000E-02
"""

def g1(modget, mgroup, methodb, mspect, err='', mysig=0):
    """GROUPIE.INP line 1: FORMAT(4I11,11A1,I11,I4)."""
    return '%11d%11d%11d%11d%11s%11d' % (modget, mgroup, methodb, mspect, err, mysig)


def gops(o1, o2, o3, o4, o5, tmin=''):
    """GROUPIE.INP option line: FORMAT(5I11,11A1)."""
    return '%11d%11d%11d%11d%11d%11s' % (o1, o2, o3, o4, o5, tmin)


GROUPIE = {
    # the PREPRO test input
    'std': groupie_deck(g1(0, -11, 2, 0, ' 1.0000E-03'), gops(0, 0, 0, 0, 1)),
    'all': groupie_deck(g1(0, -11, 2, 0, ' 1.0000E-03'), gops(1, 1, 1, 1, 1)),
    'ri': groupie_deck(g1(0, -11, 2, 0, ' 1.0000E-02'), gops(2, 1, 1, 2, 2)),
    'tart': groupie_deck(g1(0, 0, 0, -1), gops(1, 0, 0, 1, 1)),
    'maxw': groupie_deck(g1(0, -3, 2, -2), gops(1, 1, 1, 1, 1, ' 1.0000E-01')),
    'sig0': groupie_deck(g1(0, -6, 0, 0, '', -1), gops(1, 0, 0, -1, 1), sig=SIG0),
    'input': groupie_deck(g1(0, 5, 0, 3), gops(1, 0, 0, 1, 2),
                          extra=' 1.0000E-05 1.0000E+00 1.0000E+02 1.0000E+04 1.0000E+06 2.0000E+07\n 1.0000E-05 1.0000E+00 1.0000E+06 2.0000E+00 2.0000E+07 1.0000E+00\n'),
    'za': groupie_deck(g1(1, -16, 2, 0), gops(0, 1, 1, 0, 0), rng='     1 0  0999999 0  0\n'),
    'nomf2': groupie_deck(g1(0, -13, 0, 0), gops(1, 0, 0, 1, 0), rng='     1 3  1  999999999\n'),
    'ukaea': groupie_deck(g1(0, -19, 0, 0), gops(0, 0, 0, 1, 1)),
    'gam': groupie_deck(g1(0, -8, 2, -1), gops(0, 0, 1, 2, 0)),
    'def': None,
    'bad': 'xx\n',
    'ngbad': groupie_deck(g1(0, 25000, 0, 0), gops(0, 0, 0, 1, 1)),
}

DECKS = {'groupie': ('GROUPIE.INP', GROUPIE), 'spectra': ('SPECTRA.INP', SPECTRA), 'sixpak': ('SIXPAK.INP', SIXPAK), 'fixup': ('FIXUP.INP', FIXUP), 'legend': ('LEGEND.INP', LEGEND), 'linear': ('LINEAR.INP', LINEAR), 'dictin': ('DICTIN.INP', DICTIN),
         'activate': ('ACTIVATE.INP', DICTIN)}

def link(case, name, src):
    dst = os.path.join(case, name)
    if not os.path.lexists(dst):
        os.symlink(os.path.abspath(src), dst)

def write(case, name, text):
    with open(os.path.join(case, name), 'w') as h:
        h.write(text)

def merger_cases(endf_dir, out):
    """MERGER: several tapes, request lists by MAT or ZA."""
    files = endf_files(endf_dir)
    groups = [files[i:i + 3] for i in range(0, len(files), 3)]
    reqs = {
        'all': ('    0', ''),
        'mat': ('    0', '   100 0  0  2000 0  0          7\n  2600 3  1  9999 3999\n  9200 1  0  9499 3 20         33\n'),
        'za': ('    1', '  1000 0  0 30000 0  0\n 90000 3  1 99000 3102\n'),
        'mf3': ('    0', '     0 3  0     0 3999\n'),
    }
    n = 0
    for gi, g in enumerate(groups):
        for rname, (how, rq) in reqs.items():
            case = os.path.join(out, 'merger', '%s-%02d' % (rname, gi))
            os.makedirs(case, exist_ok=True)
            names = []
            for k, f in enumerate(g):
                nm = 'TAPE%d.ENDF' % k
                link(case, nm, os.path.join(endf_dir, f))
                names.append(nm)
            # the same tape twice (duplicates), and a label line
            label = 'prustpro merger test %-46s' % rname
            text = 'MERGED.OUT\n%s%s\n%s\n%s\nEND\n%s\n' % (
                label[:66], '6000' + how[-2:], '\n'.join(names), names[0], rq)
            write(case, 'MERGER.INP', text)
            n += 1
    # special cases
    sp = {
        'blankname': 'X.OUT\n%-66s   0 0\n\n\nEND\n\n' % 'label',
        'missing': '\n%-66s   0 0\nNOFILE\nTAPE0.ENDF\nEND\n\n' % 'label',
        'one': '\n%-66s   0 0\nTAPE0.ENDF\nend\n     0 3  0     0 3999\n\n' % '',
        'none': '\n%-66s   0 0\nEND\n' % 'label',
        'onlyone': 'OUT\n%-66s   0 0\nTAPE0.ENDF\nEND\n\n' % 'label',
        'unsorted': 'OUT\n%-66s   0 0\nREV.ENDF\nTAPE0.ENDF\nEND\n\n' % 'label',
        'empty': 'OUT\n%-66s   0 0\nEMPTY\nTAPE0.ENDF\nEND\n\n' % 'label',
        'nomatch': 'OUT\n%-66s   0 0\nTAPE0.ENDF\nTAPE1.ENDF\nEND\n  9990 3  1  9991 3  1\n\n' % 'label',
    }
    for name, text in sp.items():
        case = os.path.join(out, 'merger', 'sp-' + name)
        os.makedirs(case, exist_ok=True)
        link(case, 'TAPE0.ENDF', os.path.join(endf_dir, files[0]))
        link(case, 'TAPE1.ENDF', os.path.join(endf_dir, files[5]))
        link(case, 'ENDFB.IN1', os.path.join(endf_dir, files[1]))
        link(case, 'ENDFB.IN2', os.path.join(endf_dir, files[2]))
        write(case, 'EMPTY', '')
        # sections in reverse MT order
        lines = open(os.path.join(endf_dir, files[3]), 'rb').read().split(b'\n')
        write(case, 'MERGER.INP', text)
        body = [l for l in lines[1:] if len(l) >= 75]
        secs, cur = [], []
        for l in body:
            cur.append(l)
            if l[72:75].strip() in (b'0', b''):
                secs.append(cur)
                cur = []
        with open(os.path.join(case, 'REV.ENDF'), 'wb') as h:
            h.write(lines[0] + b'\n')
            for s in reversed(secs[:-3]):
                h.write(b'\n'.join(s) + b'\n')
            for s in secs[-3:]:
                h.write(b'\n'.join(s) + b'\n')
        n += 1
    print(n, 'cases')

def relabel_cases(src_dir, out):
    """RELABEL: FORTRAN source files (for example the PREPRO sources)."""
    n = 0
    for root, _, fs in os.walk(src_dir):
        for f in sorted(fs):
            if not (f.endswith('.f') or f.endswith('.h')):
                continue
            case = os.path.join(out, 'relabel', os.path.relpath(os.path.join(root, f), src_dir).replace('/', '_'))
            os.makedirs(case, exist_ok=True)
            link(case, 'SRC.F', os.path.join(root, f))
            write(case, 'RELABEL.INP', 'SRC.F\nSRC.OUT\n')
            n += 1
    for name, text in {'noinp': None, 'blank': '\n\n', 'missing': 'NOFILE\nX\n', 'one': 'SRC.F\n'}.items():
        case = os.path.join(out, 'relabel', 'sp-' + name)
        os.makedirs(case, exist_ok=True)
        link(case, 'RELABEL.IN', os.path.join(src_dir, 'merger.f'))
        link(case, 'SRC.F', os.path.join(src_dir, 'dictin.f'))
        if text is not None:
            write(case, 'RELABEL.INP', text)
        n += 1
    print(n, 'cases')

SYNTH = """      PROGRAM TEST
     1 (A,B)
C---- comment that is copied
C***** DOUBLE
      IMPLICIT REAL*8 (A-H,O-Z)
C***** DOUBLE
C***** SINGLE
C     IMPLICIT REAL*4 (A-H,O-Z)
C***** SINGLE
C*****CHARACTER
      CHARACTER*4 A
C*****CHARACTER
C***INTEGER
CXX   INTEGER A
C***INTEGER
C*** STOP
      STOP
C*** STOP
C***** EXIT
C     CALL EXIT
C***** EXIT
C***** CIVIC
C***** NAMES
      OPEN(10,FILE='X')
C***** NAMES
C***** CIVIC
C***** REWIND
C***** SAVE
      SAVE
C***** SAVE
C***** CLOSE
      CLOSE(10)
C***** CLOSE
C***** ACTION
C***** ACTION
C***** ENDFILE
C     ENDFILE 10
C***** ENDFILE
C***** REWIND
C***** UNKNOWN
      X = 1.0          longer line with trailing text in columns 73-80 ABCDEFGH
C*********************
      END
"""

def convert_cases(src_dir, out):
    """CONVERT: keyword lists on synthetic and real sources."""
    keys = ['DOUBLE INTEGER PROGRAM', 'SINGLE CHARACTER STOP NOID', 'DOUBLE SINGLE INTEGER CHARACTER',
            'EXIT CIVIC NAMES SAVE ACTION CLOSE REWIND ENDFILE', '', 'NOID PROGRAM',
            'DOUBLE BADWORD', ' DOUBLE  STOP   EXIT     INTEGER    NAMES  SAVE   ACTION   CLOSE  CIVIC REWIND',
            'PROGRAMX DOUBLE', 'DOUBLE' + ' ' * 60 + 'INTEGER']
    srcs = {'synth': None}
    for f in sorted(os.listdir(src_dir)):
        if f in ('recent.f', 'sixpak.f', 'sigma1.f', 'scratcha.f', 'merger.f'):
            srcs[f] = os.path.join(src_dir, f)
    n = 0
    for k, key in enumerate(keys):
        for s, path in srcs.items():
            case = os.path.join(out, 'convert', 'k%02d-%s' % (k, s))
            os.makedirs(case, exist_ok=True)
            if path is None:
                write(case, 'SRC.F', SYNTH)
            else:
                link(case, 'SRC.F', path)
            write(case, 'CONVERT.INP', key + '\nSRC.F\nSRC.OUT\n')
            n += 1
    for name, text in {'noinp': None, 'nonames': 'DOUBLE\n', 'missing': 'DOUBLE\nNOFILE\n\n', 'blank': 'DOUBLE\n\n\n'}.items():
        case = os.path.join(out, 'convert', 'sp-' + name)
        os.makedirs(case, exist_ok=True)
        write(case, 'CONVERT.IN', SYNTH)
        if text is not None:
            write(case, 'CONVERT.INP', text)
        n += 1
    print(n, 'cases')

def combine(paths, dst):
    """One tape from several: label of the first, every material, TEND."""
    with open(dst, 'wb') as h:
        for k, p in enumerate(paths):
            lines = open(p, 'rb').read().split(b'\n')
            if k == 0:
                h.write(lines[0] + b'\n')
            for l in lines[1:]:
                if l[66:70].strip() == b'-1':
                    break
                if l:
                    h.write(l + b'\n')
        h.write(b' ' * 66 + b'  -1 0  0\n')

def mixer_cases(lin_dir, out):
    """MIXER: mixtures from linearized tapes (made by LINEAR)."""
    L = lambda n: os.path.join(lin_dir, n + '.lin')
    tapes = {
        'hb': [L('n-001_H_002-ENDF8.0.endf'), L('n-005_B_010-ENDF8.0.endf')],
        'fesral': [L('n-026_Fe_056-JEFF3.3.endf'), L('n-038_Sr_088-ENDF8.1.endf'), L('n-013_Al_027-ENDF8.0.endf')],
        'uzr': [L('n-040_Zr_090-ENDF8.0.endf'), L('n-092_U_235-ENDF8.0.endf')],
        'gam': [L('photoat-001_H_000-ENDF8.0.endf'), L('photoat-092_U_000-ENDF8.0.endf')],
    }
    def comp(rows):
        return ''.join('%11d       %4d%11s\n' % r for r in rows)
    decks = {
        'hb-g': ('hb', '      10010  1001 3  1          0\n', [(1002, 1, '0.1'), (5010, 1, '0.9')]),
        'hb-a': ('hb', '      10010  1001 3  2          1\n', [(1002, 2, '2.0'), (5010, 2, '1.0')]),
        'hb-102': ('hb', '      10010  1001 3102          0\n', [(1002, 102, '1.0'), (5010, 102, '1.0'), (1002, 102, '0.5')]),
        'fsa-1': ('fesral', '      99000  9900 3  1          0\n', [(26056, 1, '0.5'), (38088, 1, '.3'), (13027, 1, '2.E-1')]),
        'fsa-102': ('fesral', '          0     0 0  0          1\n', [(26056, 102, '1.0E+00'), (38088, 102, '1.0'), (13027, 102, '1.0')]),
        'fsa-miss': ('fesral', '      99000  9900 3  1          0\n', [(26056, 1, '0.5'), (40090, 1, '0.5')]),
        'fsa-mt': ('fesral', '      99000  9900 3  4          0\n', [(26056, 4, '0.5'), (38088, 999, '0.5')]),
        'fsa-bad': ('fesral', '      99000  9900 3  1          0\n', [(26056, 1, '0.5'), (38088, 1, '-0.5')]),
        'fsa-over': ('fesral', '      99000  9900 3  1          0\n', [(26056, 1, '0.1')] * 11),
        'fsa-ten': ('fesral', '      99000  9900 3  1          0\n', [(26056, 1, '0.1')] * 5 + [(13027, 1, '0.1')] * 5),
        'fsa-none': ('fesral', '      99000  9900 3  1          0\n', []),
        'uzr-1': ('uzr', '      92000  9200 3  1          0\n', [(92235, 1, '0.9'), (40090, 1, '0.1')]),
        'uzr-18': ('uzr', '      92000  9200 3 18          0\n', [(92235, 18, '1.0'), (40090, 18, '1.0')]),
        'gam-501': ('gam', '      92000  9200 23501          0\n', [(1000, 501, '0.1'), (92000, 501, '0.9')]),
        'gam-502': ('gam', '      92000  9200 23502          1\n', [(1000, 502, '1.0'), (92000, 502, '1.0')]),
    }
    n = 0
    for name, (tape, outline, rows) in decks.items():
        case = os.path.join(out, 'mixer', name)
        os.makedirs(case, exist_ok=True)
        combine(tapes[tape], os.path.join(case, 'MIX.IN'))
        text = ('prustpro MIXER test %s\nsecond title line\nMIX.IN\nMIX.OUT\n' % name) + outline + comp(rows) + '\n'
        write(case, 'MIXER.INP', text)
        n += 1
    for name, text in {'noinp': None, 'short': 'title\n', 'eof': 'a\nb\nMIX.IN\nMIX.OUT\n',
                       'missing': 'a\nb\nNOFILE\nX\n          1     1 3  1          0\n       1002          1        1.0\n\n'}.items():
        case = os.path.join(out, 'mixer', 'sp-' + name)
        os.makedirs(case, exist_ok=True)
        combine(tapes['hb'], os.path.join(case, 'MIX.IN'))
        if text is not None:
            write(case, 'MIXER.INP', text)
        n += 1
    print(n, 'cases')

def endf_float(f):
    """An ENDF 11-column number (for example ' 9.223800+4')."""
    t = f.replace(' ', '')
    for k in range(len(t) - 1, 0, -1):
        if t[k] in '+-' and t[k - 1] not in 'eE':
            t = t[:k] + 'E' + t[k:]
            break
    return float(t)

def endf_scan(p):
    """ZA of the first material and the MT numbers of MF=3 and MF=23."""
    za, mts = None, {3: [], 23: []}
    with open(p, 'rb') as h:
        for n, l in enumerate(h):
            mf, mt = l[70:72].strip(), l[72:75].strip()
            if not mf.isdigit() or not mt.isdigit():
                continue
            mf, mt = int(mf), int(mt)
            if za is None and n > 0 and mt > 0:
                za = int(endf_float(l[0:11].decode('latin-1')))
            if mf in mts and mt > 0 and (not mts[mf] or mts[mf][-1] != mt):
                mts[mf].append(mt)
    return za, mts

def vnum(x):
    return '%11s' % x

def vdeck(f, title, l4, l5, thick='', groups='', spec=''):
    return '%s\n%s\nsecond title line %s\n%s\n%s\n%s%s%s' % (f, title, title, l4, l5, thick, groups, spec)

def v4(za, mt, d, zr, mtr, dr, nth, ngr, nsp, out='1110'):
    return '%6d%5d%s%6d%5d%s%6d%5d%5d %s' % (za, mt, vnum(d), zr, mtr, vnum(dr), nth, ngr, nsp, out)

def v5(temp='', fn='', sn='', imflat=0):
    return '%s%s%s%11d' % (vnum(temp), vnum(fn), vnum(sn), imflat)

def vlist(vals):
    out = ''
    for i in range(0, len(vals), 6):
        out += ''.join(vnum(v) for v in vals[i:i + 6]) + '\n'
    return out

VTHICK = ['0.0', '5.0000E-01', '1.0000E+00', '2.0000E+00', '5.0000E+00', '1.0000E+01']
VTHICK31 = ['%.4E' % i for i in range(31)]

def virgin_decks(za, mts):
    """(name, deck text, all files?) for one file."""
    mf = 3 if 1 in mts[3] else 23
    if mf == 3:
        tot = 1
        rea = 102 if 102 in mts[3] else (mts[3][-1] if mts[3] else 1)
    else:
        tot = 501 if 501 in mts[23] else (mts[23][0] if mts[23] else 501)
        rea = 522 if 522 in mts[23] else tot
    F = 'ENDFB.IN'
    th = vlist(VTHICK)
    def d(nm, l4, l5, thick=th, groups='', spec='', every=True):
        return (nm, vdeck(F, nm, l4, l5, thick, groups, spec), every)
    r = [
        d('std', v4(za, tot, '1.0000E+00', za, rea, '1.0000E+00', 6, 0, -1), v5()),
        d('ref', v4(za, tot, '1.0000E+00', za, tot, '1.0000E+00', 31, 1, 2, '1000'), v5(imflat=1), vlist(VTHICK31),
          vlist(['1.0000E+04', '1.0000E+06']), vlist(['1.0000E+04', '1.0000E+00', '1.0000E+06', '1.0000E+00'])),
        d('overe', v4(za, tot, '2.0000E+00', za, rea, '1.0000E-01', 6, -1, -2, '1112'), v5(imflat=2)),
        d('bbp', v4(za, tot, '1.0000E+00', za, rea, '5.0000E-01', 6, -6, -3, '1113'), v5('1.0000E+05', imflat=3)),
        d('bbe', v4(za, tot, '1.0000E+00', za, rea, '5.0000E-01', 6, -10, -4, '1114'), v5('1.0000E+06', imflat=-4)),
        d('sand', v4(za, tot, '7.8700E+00', za, rea, '1.0000E+00', 6, -13, -2, '0105'), v5('', '2.0000E+00', '3.0000E+00', 5)),
        d('t616', v4(za, tot, '1.0000E+00', za, rea, '1.0000E+00', 6, -11, -1, '1016'), v5(imflat=-6)),
        d('ukaea', v4(za, tot, '1.0000E+00', za, rea, '1.0000E+00', 6, -19, -2, '1110'), v5(imflat=7)),
        d('cubic', v4(za, tot, '1.0000E+00', za, rea, '1.0000E+00', 6, -8, -1, '1111'), v5(imflat=-7)),
        d('flux', v4(za, tot, '1.0000E+00', za, 0, '1.0000E+00', 6, -3, -1, '1111'), v5(imflat=-2)),
        d('swap', v4(za, rea, '1.0000E+00', za, tot, '1.0000E+00', 6, -2, -2, '1110'), v5(imflat=-1)),
        d('spec', v4(za, tot, '1.0000E+00', za, rea, '1.0000E+00', 6, 3, 7, '1116'), v5(imflat=-5),
          groups=vlist(['1.0000E+03', '1.0000E+04', '1.0000E+05', '1.0000E+06']),
          spec=vlist(['1.0000E+02', '1.0000E+00', '1.0000E+03', '2.0000E+00', '1.0000E+04', '3.0000E+00',
                      '1.0000E+05', '2.0000E+00', '1.0000E+06', '1.0000E+00', '2.0000E+06', '5.0000E-01',
                      '1.0000E+07', '1.0000E-01'])),
        d('part', v4(za, tot, '1.0000E+00', za, rea, '1.0000E+00', 2, -14, 4, '1010'), v5(),
          thick=vlist(['0.0', '1.0000E+03']),
          spec=vlist(['1.0000E+03', '1.0000E+00', '1.0000E+04', '1.0000E+00', '1.0000E+05', '1.0000E+00', '1.0000E+06', '1.0000E+00'])),
        d('thick', v4(za, tot, '1.0000E+01', za, rea, '1.0000E+01', 3, -7, -2, '1110'), v5(imflat=4),
          thick=vlist(['1.0000E+02', '1.0000E+03', '1.0000E+04'])),
        d('kmo2', v4(za, tot, '1.0000E+00', za, rea, '1.0000E+00', 6, -9, -1, '0002'), v5('', '', '1.0000E+30')),
        d('kmo2s', v4(za, tot, '1.0000E+00', za, rea, '1.0000E+00', 6, -9, -1, '0002'), v5('', '', '1.0000E-30')),
        d('nan', v4(za, tot, '1.0000E+00', za, rea, '1.0000E+00', 1, -1, -1, '1113'), v5(imflat=3), thick=vlist(['0.0'])),
        d('opts', v4(za, tot, '1.0000E+00', za, rea, '1.0000E+00', 6, -4, -1, '9919'), v5('', '-1.0000E+00', '0.0', 9)),
        # error and edge cases: only for a few files
        d('zamiss', v4(za, tot, '1.0000E+00', 99999, rea, '1.0000E+00', 6, 0, -1), v5(), every=False),
        d('mtmiss', v4(za, 999, '1.0000E+00', za, rea, '1.0000E+00', 6, 0, -1), v5(), every=False),
        d('last', v4(za, tot, '1.0000E+00', za, rea, '1.0000E+00', 6, 0, 0), v5(), every=False),
        d('trans', v4(za, tot, '1.0000E+00', za, rea, '1.0000E+00', 6, 0, -5), v5(), every=False),
        d('nth0', v4(za, tot, '1.0000E+00', za, rea, '1.0000E+00', 0, 0, -1), v5(), thick='', every=False),
        d('badth', v4(za, tot, '1.0000E+00', za, rea, '1.0000E+00', 7, 0, -1), v5(),
          thick=vlist(['0.0', '1.0000E+00', '1.0000E+00', '2.0000E+00', '3.0000E+00', '2.5000E+00', '4.0000E+00']), every=False),
        d('badgr', v4(za, tot, '1.0000E+00', za, rea, '1.0000E+00', 6, 3, -1), v5(),
          groups=vlist(['1.0000E+03', '1.0000E+05', '1.0000E+04', '1.0000E+06']), every=False),
        d('badpar', v4(za, tot, '0.0', za, rea, '1.0000E+00', 6, -20, 1), v5(), every=False),
        d('bbt0', v4(za, tot, '1.0000E+00', za, rea, '1.0000E+00', 6, 0, -3), v5(), every=False),
        d('nover', v4(za, tot, '1.0000E+00', za, rea, '1.0000E+00', 6, 1, 2), v5(),
          groups=vlist(['1.0000E+03', '1.0000E+04']), spec=vlist(['1.0000E+05', '1.0000E+00', '1.0000E+06', '1.0000E+00']), every=False),
        ('nofile', vdeck('NOFILE', 'x', v4(za, tot, '1.0', za, rea, '1.0', 6, 0, -1), v5(), th), False),
        ('blank', vdeck('', 'blank', v4(za, tot, '1.0', za, rea, '1.0', 6, 0, -1), v5(), th), False),
        ('eof', 'ENDFB.IN\n', False),
        ('eof2', 'ENDFB.IN\ntitle\ntitle\n', False),
        ('noinp', None, False),
        ('badint', 'ENDFB.IN\nt\nt\n  x\n', False),
    ]
    return r

def virgin_cases(endf_dir, out):
    """VIRGIN: decks made for the ZA and MTs of each file."""
    files = endf_files(endf_dir)
    n = 0
    for i, f in enumerate(files):
        za, mts = endf_scan(os.path.join(endf_dir, f))
        if za is None or (not mts[3] and not mts[23]):
            continue
        for name, text, every in virgin_decks(za, mts):
            if not every and i % 10 != 0:
                continue
            case = os.path.join(out, 'virgin', '%s-%s' % (name, f))
            os.makedirs(case, exist_ok=True)
            link(case, 'ENDFB.IN', os.path.join(endf_dir, f))
            if text is not None:
                write(case, 'VIRGIN.INP', text)
            n += 1
    print(n, 'cases')

MTDAT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'MT.DAT')

def main():
    prog, endf_dir, out = sys.argv[1], sys.argv[2], sys.argv[3]
    if prog == 'mixer':
        return mixer_cases(endf_dir, out)
    if prog == 'virgin':
        return virgin_cases(endf_dir, out)
    if prog == 'convert':
        return convert_cases(endf_dir, out)
    if prog == 'relabel':
        return relabel_cases(endf_dir, out)
    if prog == 'merger':
        return merger_cases(endf_dir, out)
    inp_name, decks = DECKS[prog]
    files = endf_files(endf_dir)
    n = 0
    for deck, text in decks.items():
        for f in files:
            case = os.path.join(out, prog, '%s-%s' % (deck, f))
            os.makedirs(case, exist_ok=True)
            dst = os.path.join(case, 'ENDFB.IN')
            if not os.path.exists(dst):
                os.symlink(os.path.abspath(os.path.join(endf_dir, f)), dst)
            if text is not None:
                with open(os.path.join(case, inp_name), 'w') as h:
                    h.write(text)
            if prog == 'fixup' and deck != 'none':
                link(case, 'MT.DAT', MTDAT)
            n += 1
    print(n, 'cases')

main()
