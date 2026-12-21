#!/usr/bin/env python3
# phaseshift's tests: docs/specs/time-migration-v1.md sect. 2.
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
phaseshift's tests, docs/specs/time-migration-v1.md sect. 2.

P1, a point diffractor at 0.5 s in 2000 m/s: a 20 Hz Ricker wavelet on
each trace at its zero-offset time, delayed exactly in frequency. The
peak of the image's envelope is at the apex within one sample and one
trace, and above 70 percent of the image's energy is within five
samples and five traces of it, where below 10 percent of the
section's is (81 and 6 percent at this geometry).
P2, a dipping plane of slope 0.4 ms/m in 2000 m/s: the migrated slope
(2/v) tan(arcsin(v p / 2)), 9 percent steeper, within 2 percent over
the middle 81 traces (0.1 percent here).
P3, a point diffractor at 0.8 s below a velocity step (1500 m/s to
0.3 s, 3500 m/s below) on a 2 s record and a 3 km line, its
zero-offset times traced by Snell's law through the flat layers.
Migrated with vel=, the envelope's peak is at the apex within one
sample and one trace and above 45 percent of the energy is within two
samples and two traces of it (48 percent), where the best constant
velocity, 2980 m/s, gets 41 percent and is held below 45. A spike at
the apex modeled with adj=y and vel= peaks on every trace within one
sample of the traced time (0.5 at most), where the best hyperbola of
one velocity misses by more than one somewhere (1.35).
P4, the dot-product test on random double data and a random
velocity: the two products agree to 1e-9 of their size.
P5, the bookkeeping: v= and a vel= file of the same number give the
same image; two panels each give their own migration; padt=, padx=
at their defaults and fmax= above Nyquist give the defaults' image;
float in is float out, double in or a double vel= double out.
P6, every refusal by its line, before the output exists.

    tests/test_phaseshift.py --build build --core <core checkout>
'''
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from harness import Harness                                     # noqa: E402
from synth import (box_share, envelope, layered_times,         # noqa: E402
                   peak, ricker_traces)

SPEC = 'docs/specs/time-migration-v1.md'

n1, d1 = 251, 0.004         # [s] the time axis, 1 s
n2, d2 = 201, 10.0          # [m] the line, 2 km
x      = np.arange(n2) * d2
x0     = 1000.0             # [m] the diffractors' midpoint
axes   = [(n1, d1, 0.0), (n2, d2, 0.0)]


def ricker(times, nsamp=n1):
    '''synth's ricker traces on this file's time axis.'''
    return ricker_traces(times, nsamp, d1)


def migrate(h, args, data, ax=axes, name=None):
    '''the tool run on data: (completed process, image array or None).'''
    p = h.write(name or f'in{h.n}.rsf', data, axes=ax)
    o = h.out()
    r = h.run(list(args) + [p, o])
    if r.returncode != 0:
        print(r.stderr.decode())
        return r, None
    return r, h.read(o).array


def test_p1(h):
    tau0 = 0.5
    sec  = ricker(np.sqrt(tau0 ** 2 + 4 * (x - x0) ** 2 / 2000.0 ** 2))
    r, img = migrate(h, ['v=2000'], sec)
    h.check('P1 runs', r.returncode == 0, r.stderr.decode())
    if img is None:
        return
    img  = np.asarray(img, 'f8')
    j, i = peak(img)
    want = (int(round(x0 / d2)), int(round(tau0 / d1)))
    h.check('P1 apex', abs(j - want[0]) <= 1 and abs(i - want[1]) <= 1,
            f'peak at trace {j} sample {i}, apex at {want}')
    share, shs = box_share(img, *want), box_share(sec, *want)
    h.check('P1 focus', share > 0.7 and shs < 0.1,
            f'image {share:.3f}, section {shs:.3f}')


def test_p2(h):
    v, p = 2000.0, 0.0004
    sec  = ricker(0.5 + p * (x - x0))
    r, img = migrate(h, ['v=2000'], sec)
    h.check('P2 runs', r.returncode == 0, r.stderr.decode())
    if img is None:
        return
    env  = envelope(np.asarray(img, 'f8'))
    mid  = np.arange(60, 141)
    pk   = np.array([np.argmax(env[j]) for j in mid]) * d1
    q    = np.polyfit(x[mid], pk, 1)[0]
    qw   = (2 / v) * np.tan(np.arcsin(v * p / 2))
    h.check('P2 slope', abs(q - qw) <= 0.02 * qw,
            f'slope {q:.7f}, want {qw:.7f}')


def test_p3(h):
    m1, m2, xc = 501, 301, 1500.0
    v1, tau1, v2, tau0 = 1500.0, 0.3, 3500.0, 0.8
    ax   = [(m1, d1, 0.0), (m2, d2, 0.0)]
    xx   = np.arange(m2) * d2
    tt   = layered_times(xx - xc, v1, tau1, v2, tau0)
    sec  = ricker(tt, nsamp=m1)
    tau  = np.arange(m1) * d1
    vel  = np.where(tau < tau1 - d1 / 2, v1, v2)
    pv   = h.write('p3vel.rsf', vel, axes=[(m1, d1, 0.0)])
    want = (int(round(xc / d2)), int(round(tau0 / d1)))
    r, img = migrate(h, [f'vel={pv}'], sec, ax)
    _, one = migrate(h, ['v=2980'], sec, ax)
    h.check('P3 runs', img is not None and one is not None, r.stderr.decode())
    if img is None or one is None:
        return
    img  = np.asarray(img, 'f8')
    j, i = peak(img)
    h.check('P3 apex', abs(j - want[0]) <= 1 and abs(i - want[1]) <= 1,
            f'peak at trace {j} sample {i}, apex at {want}')
    share, sh1 = box_share(img, *want, r=2), box_share(np.asarray(one, 'f8'), *want, r=2)
    h.check('P3 focus', share > 0.45 and sh1 < 0.45,
            f'vel= {share:.3f}, v=2980 {sh1:.3f}')
    spike = np.zeros((m2, m1))
    spike[want] = 1.0
    _, mod = migrate(h, [f'vel={pv}', 'adj=y'], spike, ax)
    if mod is None:
        h.check('P3 models', False)
        return
    pk   = np.argmax(envelope(np.asarray(mod, 'f8')), axis=1) * d1
    miss = np.max(np.abs(pk - tt)) / d1
    hyp  = min(np.max(np.abs(np.sqrt(tau0 ** 2 + 4 * (xx - xc) ** 2 / v ** 2) - tt))
               for v in np.arange(2500.0, 3500.0, 5.0)) / d1
    h.check('P3 modeled times', miss <= 1.0 and hyp > 1.0,
            f'{miss:.2f} samples from the traced times; one velocity {hyp:.2f}')


def test_p4(h):
    rng = np.random.default_rng(1)
    m1, m2 = 53, 37
    ax  = [(m1, 0.004, 0.0), (m2, 12.0, 0.0)]
    dd  = rng.standard_normal((m2, m1))
    mm  = rng.standard_normal((m2, m1))
    vel = 1500 + 1000 * rng.random(m1)
    pv  = h.write('p4vel.rsf', vel, axes=[(m1, 0.004, 0.0)])
    for extra in ([], ['fmax=60', 'padt=7', 'padx=0']):
        _, md = migrate(h, [f'vel={pv}'] + extra, dd, ax)
        _, am = migrate(h, [f'vel={pv}', 'adj=y'] + extra, mm, ax)
        if md is None or am is None:
            h.check(f'P4 runs {extra}', False)
            continue
        a1 = float(np.sum(np.asarray(md, 'f8') * mm))
        a2 = float(np.sum(dd * np.asarray(am, 'f8')))
        h.check(f'P4 dot product {extra}',
                abs(a1 - a2) <= 1e-9 * max(abs(a1), abs(a2)),
                f'{a1!r} and {a2!r}')


def test_p5(h):
    rng  = np.random.default_rng(5)
    sec  = rng.standard_normal((n2, n1)).astype('f4')
    sec2 = rng.standard_normal((n2, n1)).astype('f4')
    _, base = migrate(h, ['v=2000'], sec)
    pv32 = h.write('p5v32.rsf', np.full(n1, 2000.0, 'f4'), axes=[(n1, d1, 0.0)])
    pv64 = h.write('p5v64.rsf', np.full(n1, 2000.0, 'f8'), axes=[(n1, d1, 0.0)])
    _, byvel = migrate(h, [f'vel={pv32}'], sec)
    h.check('P5 v= and vel= alike', byvel is not None and base is not None and
            np.array_equal(byvel, base))
    h.check('P5 float in, float out', base is not None and base.dtype == np.float32,
            str(None if base is None else base.dtype))
    _, dbl = migrate(h, [f'vel={pv64}'], sec)
    h.check('P5 a double vel= gives double', dbl is not None and dbl.dtype == np.float64,
            str(None if dbl is None else dbl.dtype))
    _, dd = migrate(h, ['v=2000'], sec.astype('f8'))
    h.check('P5 double in, double out', dd is not None and dd.dtype == np.float64)
    for extra in (['padt=251'], ['padx=201'], ['fmax=1000']):
        _, alt = migrate(h, ['v=2000'] + extra, sec)
        h.check(f'P5 {extra[0]} is the default', alt is not None and
                np.array_equal(alt, base))
    _, other = migrate(h, ['v=2000'], sec2)
    both = np.stack([sec, sec2])
    _, two = migrate(h, ['v=2000'], both, ax=axes + [(2, 1.0, 0.0)])
    h.check('P5 two panels, each its own', two is not None and other is not None and
            np.array_equal(two[0], base) and np.array_equal(two[1], other))


def test_p6(h):
    sec = np.zeros((n2, n1), 'f4')
    vel = h.write('p6vel.rsf', np.full(n1, 2000.0, 'f4'), axes=[(n1, d1, 0.0)])
    bad = h.write('p6bad.rsf', np.full(n1 - 1, 2000.0, 'f4'), axes=[(n1 - 1, d1, 0.0)])
    zro = h.write('p6zero.rsf', np.r_[2000.0, 2000.0, 0.0, np.full(n1 - 3, 2000.0)]
                  .astype('f4'), axes=[(n1, d1, 0.0)])
    cases = [
        ([], axes, f'phaseshift: no v= or vel= names a velocity ({SPEC})'),
        (['v=2000', f'vel={vel}'], axes,
         f'phaseshift: v= and vel= say the velocity twice; use one ({SPEC})'),
        (['v=0'], axes,
         f'phaseshift: v=0 is not a velocity; it must be finite and above zero ({SPEC} sect. 1)'),
        (['v=-1500'], axes,
         f'phaseshift: v=-1500 is not a velocity; it must be finite and above zero ({SPEC} sect. 1)'),
        (['vel=1500'], axes,
         f'phaseshift: vel=1500 is a number, and vel= names a velocity file; '
         f'a constant velocity is v=1500 ({SPEC} sect. 1)'),
        ([f'vel={bad}'], axes,
         f'phaseshift: vel= must hold one trace on the input\'s exact time axis '
         f'(the same n1, d1 and o1) ({SPEC})'),
        ([f'vel={zro}'], axes,
         f'phaseshift: vel= holds 0 at sample 3, not a velocity; each must be '
         f'finite and above zero ({SPEC} sect. 1)'),
        (['v=2000'], [(n1, d1, 0.1), (n2, d2, 0.0)],
         f'phaseshift: the time axis starts at o1=0.1, and the section is continued '
         f'down from the surface at time zero; pad beg1=25 first puts it there ({SPEC} sect. 1)'),
        (['v=2000'], [(n1, d1, 0.0013), (n2, d2, 0.0)],
         f'phaseshift: the time axis starts at o1=0.0013, and the section is continued '
         f'down from the surface at time zero; give it a time axis from zero first ({SPEC} sect. 1)'),
        (['v=2000'], [(n1, 0.0, 0.0), (n2, d2, 0.0)],
         f'phaseshift: axis 1 has no positive sampling interval (d1); put d1= first ({SPEC})'),
        (['v=2000'], [(n1, d1, 0.0), (n2, 0.0, 0.0)],
         f'phaseshift: axis 2 has no positive trace spacing (d2); put d2= first ({SPEC})'),
        (['v=2000', 'fmax=0'], axes,
         f'phaseshift: fmax=0 must be finite and above zero, a frequency in Hz ({SPEC} sect. 2)'),
        (['v=2000', 'padt=-1'], axes,
         f'phaseshift: padt=-1 is below zero; it counts zeros added ({SPEC} sect. 2)'),
        (['v=2000', 'padx=-2'], axes,
         f'phaseshift: padx=-2 is below zero; it counts zeros added ({SPEC} sect. 2)'),
    ]
    for args, ax, want in cases:
        p = h.write(f'p6in{h.n}.rsf', sec, axes=ax)
        o = h.out()
        r = h.run(args + [p, o])
        lines = r.stderr.decode().splitlines()
        h.check(f'P6 refuses {args} {ax[0]}',
                r.returncode != 0 and want in lines and not h.exists(o),
                f'rc {r.returncode}, stderr {lines}')
    p = h.write('p6int.rsf', np.zeros((n2, n1), 'i4'), axes=axes)
    o = h.out()
    r = h.run(['v=2000', p, o])
    h.check('P6 refuses an int section', r.returncode != 0 and not h.exists(o) and
            r.stderr.decode().startswith('phaseshift:'), r.stderr.decode())


def main():
    h = Harness.from_argv('phaseshift')
    for test in (test_p1, test_p2, test_p3, test_p4, test_p5, test_p6):
        test(h)
    return h.finish()


if __name__ == '__main__':
    sys.exit(main())
