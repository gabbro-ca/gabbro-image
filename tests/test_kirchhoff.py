#!/usr/bin/env python3
# kirchhoff's tests: docs/specs/time-migration-v1.md sect. 3.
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
kirchhoff's tests, docs/specs/time-migration-v1.md sect. 3.

K1, a point diffractor at 0.5 s in 2000 m/s (as phaseshift's P1): the
envelope's peak at the apex within one sample and one trace, and above
70 percent of the image's energy within five of it (82 percent here).
K2, a dipping plane of slope 0.4 ms/m (as P2): the migrated slope
within 2 percent (0.02 percent here).
K3, against phaseshift: a Ricker wavelet at (0.5 s, 1000 m) modeled by
phaseshift adj=y and migrated by both; near the apex the images
correlate above 0.98 (0.999) and kirchhoff's amplitude is within 10
percent of phaseshift's (0.95), which holds the phase of the half
derivative and the weights.
K4, a velocity that varies along the line: diffractors at (0.5 s, 500
m) under 1800 m/s and (0.4 s, 1500 m) under 2600 m/s, the section the
sum of their hyperbolas. With vel= a panel of 1800 m/s to 1000 m and
2600 beyond, each envelope peaks at its apex within one sample and one
trace, with above 40 percent of the energy of the traces about it
within two samples and two traces (49 and 49 percent); each single
velocity, 1800, 2200 or 2600 m/s, leaves one of them below 20 percent.
K5, the dot-product test, with a random panel of velocity, plain and
with aperture=100 angle=50: agreement to 1e-9 (1e-15 here).
K6, the bookkeeping: v=, a vel= trace and a vel= panel of one number
give the same image; angle=90 and aperture=1e6 give the defaults';
two panels each give their own; float in is float out, double in or a
double vel= double out.
K7, every refusal by its line, before the output exists.

    tests/test_kirchhoff.py --build build --core <core checkout>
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


def test_k1(h):
    sec  = ricker(np.sqrt(0.25 + 4 * (x - x0) ** 2 / 2000.0 ** 2))
    r, img = run(h, ['v=2000'], sec)
    h.check('K1 runs', img is not None, r.stderr.decode())
    if img is None:
        return
    img  = np.asarray(img, 'f8')
    j, i = peak(img)
    h.check('K1 apex', abs(j - 100) <= 1 and abs(i - 125) <= 1,
            f'peak at trace {j} sample {i}, apex at (100, 125)')
    share = box_share(img, 100, 125)
    h.check('K1 focus', share > 0.7, f'{share:.3f}')


def test_k2(h):
    p    = 0.0004
    sec  = ricker(0.5 + p * (x - x0))
    _, img = run(h, ['v=2000'], sec)
    if img is None:
        h.check('K2 runs', False)
        return
    env  = envelope(np.asarray(img, 'f8'))
    mid  = np.arange(60, 141)
    pk   = np.array([np.argmax(env[j]) for j in mid]) * d1
    q    = np.polyfit(x[mid], pk, 1)[0]
    qw   = (2 / 2000.0) * np.tan(np.arcsin(2000.0 * p / 2))
    h.check('K2 slope', abs(q - qw) <= 0.02 * qw, f'slope {q:.7f}, want {qw:.7f}')


def test_k3(h):
    img      = np.zeros((n2, n1))
    img[100] = ricker([0.5])[0]
    _, sec = run(h, ['v=2000', 'adj=y'], img, tool='phaseshift')
    _, ps  = run(h, ['v=2000'], sec, tool='phaseshift')
    _, kh  = run(h, ['v=2000'], sec)
    if ps is None or kh is None:
        h.check('K3 runs', False)
        return
    win  = (slice(90, 111), slice(110, 141))
    a, b = np.asarray(ps, 'f8')[win], np.asarray(kh, 'f8')[win]
    c    = correlation(a, b)
    amp  = float(np.sum(a * b) / np.sum(a * a))
    h.check('K3 shape', c > 0.98, f'correlation {c:.4f}')
    h.check('K3 amplitude', abs(amp - 1) <= 0.1, f'kirchhoff / phaseshift {amp:.3f}')


def test_k4(h):
    pts  = ((50, 125, 1800.0), (150, 100, 2600.0))      # (trace, sample, v)
    sec  = sum(ricker(np.sqrt((i0 * d1) ** 2 + 4 * (x - j0 * d2) ** 2 / v ** 2))
               for j0, i0, v in pts)
    vp   = np.where(x[:, None] < 1000.0, 1800.0, 2600.0) * np.ones((1, n1))
    pv   = h.write('k4vel.rsf', vp, axes=axes)

    def measures(img):
        img = np.asarray(img, 'f8')
        env = envelope(img)
        out = []
        for j0, i0, _ in pts:
            w      = env[j0 - 10:j0 + 11, i0 - 10:i0 + 11]
            jj, ii = np.unravel_index(np.argmax(w), w.shape)
            out.append((jj - 10, ii - 10, box_share(img[j0 - 25:j0 + 26], 25, i0, 2)))
        return out

    _, img = run(h, [f'vel={pv}'], sec)
    if img is None:
        h.check('K4 runs', False)
        return
    for (j0, i0, v), (dj, di, share) in zip(pts, measures(img)):
        h.check(f'K4 apex under {v:.0f} m/s', abs(dj) <= 1 and abs(di) <= 1,
                f'off by {dj} traces and {di} samples')
        h.check(f'K4 focus under {v:.0f} m/s', share > 0.4, f'{share:.3f}')
    for v in (1800, 2200, 2600):
        _, one = run(h, [f'v={v}'], sec)
        worst  = min(m[2] for m in measures(one)) if one is not None else 1.0
        h.check(f'K4 v={v} leaves one unfocused', worst < 0.2, f'{worst:.3f}')


def test_k5(h):
    rng = np.random.default_rng(1)
    m1, m2 = 53, 37
    ax  = [(m1, 0.004, 0.0), (m2, 12.0, 0.0)]
    dd  = rng.standard_normal((m2, m1))
    mm  = rng.standard_normal((m2, m1))
    pv  = h.write('k5vel.rsf', 1500 + 1000 * rng.random((m2, m1)), axes=ax)
    for extra in ([], ['aperture=100', 'angle=50']):
        _, md = run(h, [f'vel={pv}'] + extra, dd, ax)
        _, am = run(h, [f'vel={pv}', 'adj=y'] + extra, mm, ax)
        if md is None or am is None:
            h.check(f'K5 runs {extra}', False)
            continue
        a1 = float(np.sum(np.asarray(md, 'f8') * mm))
        a2 = float(np.sum(dd * np.asarray(am, 'f8')))
        h.check(f'K5 dot product {extra}', abs(a1 - a2) <= 1e-9 * max(abs(a1), abs(a2)),
                f'{a1!r} and {a2!r}')


def test_k6(h):
    rng  = np.random.default_rng(6)
    sec  = rng.standard_normal((n2, n1)).astype('f4')
    sec2 = rng.standard_normal((n2, n1)).astype('f4')
    _, base = run(h, ['v=2000'], sec)
    vt  = h.write('k6vt.rsf', np.full(n1, 2000.0, 'f4'), axes=[(n1, d1, 0.0)])
    vp  = h.write('k6vp.rsf', np.full((n2, n1), 2000.0, 'f4'), axes=axes)
    v64 = h.write('k6v64.rsf', np.full(n1, 2000.0, 'f8'), axes=[(n1, d1, 0.0)])
    for name, args in (('a vel= trace', [f'vel={vt}']), ('a vel= panel', [f'vel={vp}']),
                       ('angle=90', ['v=2000', 'angle=90']),
                       ('aperture=1e6', ['v=2000', 'aperture=1000000'])):
        _, alt = run(h, args, sec)
        h.check(f'K6 {name} is the default', alt is not None and base is not None and
                np.array_equal(alt, base))
    h.check('K6 float in, float out', base is not None and base.dtype == np.float32)
    _, dv = run(h, [f'vel={v64}'], sec)
    h.check('K6 a double vel= gives double', dv is not None and dv.dtype == np.float64)
    _, dd = run(h, ['v=2000'], sec.astype('f8'))
    h.check('K6 double in, double out', dd is not None and dd.dtype == np.float64)
    _, other = run(h, ['v=2000'], sec2)
    _, two   = run(h, ['v=2000'], np.stack([sec, sec2]), ax=axes + [(2, 1.0, 0.0)])
    h.check('K6 two panels, each its own', two is not None and other is not None and
            np.array_equal(two[0], base) and np.array_equal(two[1], other))


def test_k7(h):
    sec = np.zeros((n2, n1), 'f4')
    vt  = h.write('k7vt.rsf', np.full(n1, 2000.0, 'f4'), axes=[(n1, d1, 0.0)])
    bad = h.write('k7bad.rsf', np.full((3, n1), 2000.0, 'f4'), axes=[(n1, d1, 0.0), (3, 1.0, 0.0)])
    sht = h.write('k7short.rsf', np.full(n1 - 1, 2000.0, 'f4'), axes=[(n1 - 1, d1, 0.0)])
    zro = h.write('k7zero.rsf', np.r_[np.full(4, 2000.0), 0.0, np.full(n1 - 5, 2000.0)]
                  .astype('f4'), axes=[(n1, d1, 0.0)])
    cases = [
        ([], axes, f'kirchhoff: no v= or vel= names a velocity ({SPEC})'),
        (['v=2000', f'vel={vt}'], axes,
         f'kirchhoff: v= and vel= say the velocity twice; use one ({SPEC})'),
        (['v=0'], axes,
         f'kirchhoff: v=0 is not a velocity; it must be finite and above zero ({SPEC} sect. 1)'),
        (['vel=1500'], axes,
         f'kirchhoff: vel=1500 is a number, and vel= names a velocity file; '
         f'a constant velocity is v=1500 ({SPEC} sect. 1)'),
        ([f'vel={sht}'], axes,
         f'kirchhoff: vel= must be on the input\'s exact time axis (the same n1, d1 '
         f'and o1) ({SPEC})'),
        ([f'vel={bad}'], axes,
         f'kirchhoff: vel= must hold one trace, or a panel on the input\'s exact axes '
         f'1 and 2 (the same n, d and o) ({SPEC})'),
        ([f'vel={zro}'], axes,
         f'kirchhoff: vel= holds 0 at sample 5, not a velocity; each must be finite '
         f'and above zero ({SPEC} sect. 1)'),
        (['v=2000', 'aperture=-1'], axes,
         f'kirchhoff: aperture=-1 must be finite and not below zero, a distance '
         f'along the line ({SPEC} sect. 3)'),
        (['v=2000', 'angle=0'], axes,
         f'kirchhoff: angle=0 must be above 0 and at most 90, the steepest dip in '
         f'degrees ({SPEC} sect. 3)'),
        (['v=2000', 'angle=91'], axes,
         f'kirchhoff: angle=91 must be above 0 and at most 90, the steepest dip in '
         f'degrees ({SPEC} sect. 3)'),
        (['v=2000'], [(n1, d1, 0.1), (n2, d2, 0.0)],
         f'kirchhoff: the time axis starts at o1=0.1, and the image is in time from '
         f'zero; pad beg1=25 first puts it there ({SPEC} sect. 1)'),
        (['v=2000'], [(n1, 0.0, 0.0), (n2, d2, 0.0)],
         f'kirchhoff: axis 1 has no positive sampling interval (d1); put d1= first ({SPEC})'),
        (['v=2000'], [(n1, d1, 0.0), (n2, 0.0, 0.0)],
         f'kirchhoff: axis 2 has no positive trace spacing (d2); put d2= first ({SPEC})'),
    ]
    for args, ax, want in cases:
        p = h.write(f'k7in{h.n}.rsf', sec, axes=ax)
        o = h.out()
        r = h.run(args + [p, o])
        lines = r.stderr.decode().splitlines()
        h.check(f'K7 refuses {args} {ax[0]}',
                r.returncode != 0 and want in lines and not h.exists(o),
                f'rc {r.returncode}, stderr {lines}')
    p = h.write('k7one.rsf', np.zeros((n2, 1), 'f4'), axes=[(1, d1, 0.0), (n2, d2, 0.0)])
    o = h.out()
    r = h.run(['v=2000', p, o])
    want = f'kirchhoff: the input needs two time samples or more to migrate ({SPEC})'
    h.check('K7 refuses one time sample', r.returncode != 0 and
            want in r.stderr.decode().splitlines() and not h.exists(o), r.stderr.decode())


def main():
    h = Harness.from_argv('kirchhoff')
    for test in (test_k1, test_k2, test_k3, test_k4, test_k5, test_k6, test_k7):
        test(h)
    return h.finish()


if __name__ == '__main__':
    sys.exit(main())
