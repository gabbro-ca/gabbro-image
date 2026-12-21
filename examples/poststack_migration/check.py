#!/usr/bin/env python3
# the poststack_migration example's claim, checked on the flow's outputs.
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
the poststack_migration example's claim, checked on the flow's outputs.

Every diffractor collapses to its place in every image: the envelope
along time, searched within SEARCH samples and traces of each
diffractor, peaks within PLACE_TOL samples and traces of it, by phase
shift and by Kirchhoff summation in the layered medium and by phase
shift and by Stolt in the constant one; and near each, FOCUS of the
image's energy within two samples and two traces is above FOCUS_TOL,
where the stack's is below SPREAD_TOL. Stolt's image correlates with
phase shift's above CORR_TOL. Run after gb run, in the flow's
directory; exits 1 when any claim fails.
'''
import sys

import numpy as np

import gabbro

## the flow's parameters, read from its source: no byte code is
## written, so an edit to flow.py can never be shadowed by a stale one
sys.dont_write_bytecode = True
from flow import CFG                                          # noqa: E402

SEARCH     = 10        # samples and traces either side of a diffractor
PLACE_TOL  = 1         # samples and traces the envelope's peak may be off
HALF       = 25        # traces either side kept for the focus
FOCUS_TOL  = 0.35      # the least share of energy near a diffractor in an image
SPREAD_TOL = 0.10      # the most in the stack
CORR_TOL   = 0.98      # Stolt's image against phase shift's


def report(name, ok, detail):
    '''print one claim's verdict.

    Args:
        name   : what is claimed
        ok     : whether it holds
        detail : the numbers behind the verdict

    Returns:
        ok
    '''
    print(f'{"ok  " if ok else "FAIL"} {name}: {detail}')
    return ok


def envelope(a):
    '''the envelope along time (the last numpy axis).'''
    n = a.shape[-1]
    g = np.zeros(n)
    g[0] = 1
    g[1:(n + 1) // 2] = 2
    if n % 2 == 0:
        g[n // 2] = 1
    return np.abs(np.fft.ifft(np.fft.fft(a, axis=-1) * g, axis=-1))


def places():
    '''each diffractor's (trace, sample).'''
    return [(int(round(x / CFG['dx'])), int(round(tau / CFG['dt'])))
            for tau, x in CFG['points']]


def share(a, j, i):
    '''the share of the energy of the traces about j within two samples
    and two traces of (j, i).'''
    lo  = max(j - HALF, 0)
    sub = a[lo:j + HALF + 1] ** 2
    jj  = j - lo
    return float(sub[jj - 2:jj + 3, i - 2:i + 3].sum() / sub.sum())


def read(name):
    return np.asarray(gabbro.open(name).array, 'f8')


def main():
    ok = True
    for stack, images in (('stack.rsf', ['mig-phaseshift.rsf', 'mig-kirchhoff.rsf']),
                          ('stack-constant.rsf', ['mig-constant-phaseshift.rsf',
                                                  'mig-constant-stolt.rsf'])):
        sec = read(stack)
        for j, i in places():
            s = share(sec, j, i)
            ok &= report(f'{stack} spread at trace {j}, sample {i}', s < SPREAD_TOL,
                         f'{s:.3f} near it')
        for name in images:
            img = read(name)
            env = envelope(img)
            for j, i in places():
                w      = env[j - SEARCH:j + SEARCH + 1, i - SEARCH:i + SEARCH + 1]
                dj, di = (int(k) - SEARCH for k in np.unravel_index(np.argmax(w), w.shape))
                s      = share(img, j, i)
                ok &= report(f'{name} at trace {j}, sample {i}',
                             abs(dj) <= PLACE_TOL and abs(di) <= PLACE_TOL and s > FOCUS_TOL,
                             f'peak off by {dj} traces and {di} samples, {s:.3f} near it')
    a, b = read('mig-constant-phaseshift.rsf'), read('mig-constant-stolt.rsf')
    c    = float(np.dot(a.ravel(), b.ravel()) / (np.linalg.norm(a) * np.linalg.norm(b)))
    ok &= report('stolt against phaseshift', c > CORR_TOL, f'correlation {c:.4f}')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
