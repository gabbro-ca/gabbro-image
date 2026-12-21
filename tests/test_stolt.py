#!/usr/bin/env python3
# stolt's tests: docs/specs/time-migration-v1.md sect. 4.
#
# Written by Aaron Girard, Center for Wave Phenomena,
# Colorado School of Mines, December 2026.
#
# Copyright 2026 The gabbro authors
#
# SPDX-License-Identifier: Apache-2.0
# SPDX-FileCopyrightText: 2026 The gabbro authors
# Provenance: original work.
'''
stolt's tests, docs/specs/time-migration-v1.md sect. 4.

S1, a point diffractor at 0.5 s in 2000 m/s (as phaseshift's P1): the
envelope's peak at the apex within one sample and one trace, and above
70 percent of the image's energy within five of it (83 percent here).
S2, against phaseshift: Ricker wavelets at (0.5 s, 1000 m) and (0.85
s, 600 m) modeled by phaseshift adj=y and migrated by both at their
defaults; the images correlate above 0.98 (0.992) and differ by less
than 20 percent of phaseshift's (14 percent).
S3, a dipping plane of slope 0.4 ms/m (as P2): the migrated slope
within 2 percent.
S4, the dot-product test, at the defaults and with padt=7 padx=0:
agreement to 1e-9 (1e-14 here).
S5, the bookkeeping: padx= at its default gives the defaults' image;
two panels each give their own; float in is float out, double in
double out.
S6, every refusal by its line, before the output exists.

    tests/test_stolt.py --build build --core <core checkout>
'''
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from harness import Harness                                     # noqa: E402
from synth import (box_share, correlation, envelope, peak,      # noqa: E402
                   ricker_traces)

SPEC = 'docs/specs/time-migration-v1.md'

n1, d1 = 251, 0.004         # [s] the time axis, 1 s
n2, d2 = 201, 10.0          # [m] the line, 2 km
x      = np.arange(n2) * d2
x0     = 1000.0             # [m] the diffractor's midpoint
axes   = [(n1, d1, 0.0), (n2, d2, 0.0)]


def ricker(times):
    return ricker_traces(times, n1, d1)


def run(h, args, data, ax=axes, tool=None):
    '''a tool run on data: (completed process, output array or None).'''
    p = h.write(f'in{h.n}.rsf', data, axes=ax)
    o = h.out()
    r = h.run(list(args) + [p, o], tool=tool)
    if r.returncode != 0:
        print(r.stderr.decode())
        return r, None
    return r, h.read(o).array


def test_s1(h):
    sec  = ricker(np.sqrt(0.25 + 4 * (x - x0) ** 2 / 2000.0 ** 2))
    r, img = run(h, ['v=2000'], sec)
    h.check('S1 runs', img is not None, r.stderr.decode())
    if img is None:
        return
    img  = np.asarray(img, 'f8')
    j, i = peak(img)
    h.check('S1 apex', abs(j - 100) <= 1 and abs(i - 125) <= 1,
            f'peak at trace {j} sample {i}, apex at (100, 125)')
    share = box_share(img, 100, 125)
    h.check('S1 focus', share > 0.7, f'{share:.3f}')


def test_s2(h):
    img      = np.zeros((n2, n1))
    img[100] = ricker([0.5])[0]
    img[60]  = ricker([0.85])[0]
    _, sec = run(h, ['v=2000', 'adj=y'], img, tool='phaseshift')
    _, ps  = run(h, ['v=2000'], sec, tool='phaseshift')
    _, st  = run(h, ['v=2000'], sec)
    if ps is None or st is None:
        h.check('S2 runs', False)
        return
    ps, st = np.asarray(ps, 'f8'), np.asarray(st, 'f8')
    c   = correlation(ps, st)
    rel = float(np.linalg.norm(st - ps) / np.linalg.norm(ps))
    h.check('S2 shape', c > 0.98, f'correlation {c:.4f}')
    h.check('S2 difference', rel < 0.2, f'{rel:.3f} of phaseshift')


def test_s3(h):
    p    = 0.0004
    sec  = ricker(0.5 + p * (x - x0))
    _, img = run(h, ['v=2000'], sec)
    if img is None:
        h.check('S3 runs', False)
        return
    env  = envelope(np.asarray(img, 'f8'))
    mid  = np.arange(60, 141)
    pk   = np.array([np.argmax(env[j]) for j in mid]) * d1
    q    = np.polyfit(x[mid], pk, 1)[0]
    qw   = (2 / 2000.0) * np.tan(np.arcsin(2000.0 * p / 2))
    h.check('S3 slope', abs(q - qw) <= 0.02 * qw, f'slope {q:.7f}, want {qw:.7f}')


def test_s4(h):
    rng = np.random.default_rng(1)
    m1, m2 = 53, 37
    ax  = [(m1, 0.004, 0.0), (m2, 12.0, 0.0)]
    dd  = rng.standard_normal((m2, m1))
    mm  = rng.standard_normal((m2, m1))
    for extra in ([], ['padt=7', 'padx=0']):
        _, md = run(h, ['v=2000'] + extra, dd, ax)
        _, am = run(h, ['v=2000', 'adj=y'] + extra, mm, ax)
        if md is None or am is None:
            h.check(f'S4 runs {extra}', False)
            continue
        a1 = float(np.sum(np.asarray(md, 'f8') * mm))
        a2 = float(np.sum(dd * np.asarray(am, 'f8')))
        h.check(f'S4 dot product {extra}', abs(a1 - a2) <= 1e-9 * max(abs(a1), abs(a2)),
                f'{a1!r} and {a2!r}')


def test_s5(h):
    rng  = np.random.default_rng(5)
    sec  = rng.standard_normal((n2, n1)).astype('f4')
    sec2 = rng.standard_normal((n2, n1)).astype('f4')
    _, base = run(h, ['v=2000'], sec)
    _, alt  = run(h, ['v=2000', 'padx=201'], sec)
    h.check('S5 padx=201 is the default', alt is not None and base is not None and
            np.array_equal(alt, base))
    h.check('S5 float in, float out', base is not None and base.dtype == np.float32)
    _, dd = run(h, ['v=2000'], sec.astype('f8'))
    h.check('S5 double in, double out', dd is not None and dd.dtype == np.float64)
    _, other = run(h, ['v=2000'], sec2)
    _, two   = run(h, ['v=2000'], np.stack([sec, sec2]), ax=axes + [(2, 1.0, 0.0)])
    h.check('S5 two panels, each its own', two is not None and other is not None and
            np.array_equal(two[0], base) and np.array_equal(two[1], other))


def test_s6(h):
    sec = np.zeros((n2, n1), 'f4')
    cases = [
        ([], axes, f'stolt: no v= names the velocity; stolt takes one constant velocity, '
                   f'and phaseshift a velocity that varies with time ({SPEC})'),
        (['v=0'], axes,
         f'stolt: v=0 is not a velocity; it must be finite and above zero ({SPEC} sect. 1)'),
        (['v=-2000'], axes,
         f'stolt: v=-2000 is not a velocity; it must be finite and above zero ({SPEC} sect. 1)'),
        (['v=2000'], [(n1, d1, 0.1), (n2, d2, 0.0)],
         f'stolt: the time axis starts at o1=0.1, and the image is in time from zero; '
         f'pad beg1=25 first puts it there ({SPEC} sect. 1)'),
        (['v=2000'], [(n1, 0.0, 0.0), (n2, d2, 0.0)],
         f'stolt: axis 1 has no positive sampling interval (d1); put d1= first ({SPEC})'),
        (['v=2000'], [(n1, d1, 0.0), (n2, 0.0, 0.0)],
         f'stolt: axis 2 has no positive trace spacing (d2); put d2= first ({SPEC})'),
        (['v=2000', 'padt=-1'], axes,
         f'stolt: padt=-1 is below zero; it counts zeros added ({SPEC} sect. 4)'),
        (['v=2000', 'padx=-3'], axes,
         f'stolt: padx=-3 is below zero; it counts zeros added ({SPEC} sect. 4)'),
    ]
    for args, ax, want in cases:
        p = h.write(f's6in{h.n}.rsf', sec, axes=ax)
        o = h.out()
        r = h.run(args + [p, o])
        lines = r.stderr.decode().splitlines()
        h.check(f'S6 refuses {args} {ax[0]}',
                r.returncode != 0 and want in lines and not h.exists(o),
                f'rc {r.returncode}, stderr {lines}')
    p = h.write('s6int.rsf', np.zeros((n2, n1), 'i4'), axes=axes)
    o = h.out()
    r = h.run(['v=2000', p, o])
    h.check('S6 refuses an int section', r.returncode != 0 and not h.exists(o) and
            r.stderr.decode().startswith('stolt:'), r.stderr.decode())


def main():
    h = Harness.from_argv('stolt')
    for test in (test_s1, test_s2, test_s3, test_s4, test_s5, test_s6):
        test(h)
    return h.finish()


if __name__ == '__main__':
    sys.exit(main())
