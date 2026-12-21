# the migration tests' synthetics and measures: docs/specs/time-migration-v1.md.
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
the migration tests' common synthetics and measures: a Ricker
wavelet placed exactly on each trace, the envelope along time, its
peak, the share of energy near a point, and zero-offset times through
two flat layers by Snell's law.
'''
import numpy as np


def ricker_traces(times, nsamp, dt, f0=20.0):
    '''a ricker wavelet of peak f0 on each trace at its time, delayed
    exactly in frequency; a time past the record leaves the trace
    empty.'''
    nt  = 4 * nsamp
    f   = np.fft.rfftfreq(nt, dt)
    w   = (2 / np.sqrt(np.pi)) * f ** 2 / f0 ** 3 * np.exp(-(f / f0) ** 2)
    spc = w[None, :] * np.exp(-2j * np.pi * f[None, :] * np.asarray(times)[:, None])
    return np.fft.irfft(spc, nt, axis=1)[:, :nsamp]


def envelope(a):
    '''the envelope along axis 1 (the last numpy axis).'''
    n = a.shape[-1]
    g = np.zeros(n)
    g[0] = 1
    g[1:(n + 1) // 2] = 2
    if n % 2 == 0:
        g[n // 2] = 1
    return np.abs(np.fft.ifft(np.fft.fft(a, axis=-1) * g, axis=-1))


def peak(img):
    '''(trace, sample) of the envelope's largest value.'''
    env = envelope(img)
    return np.unravel_index(np.argmax(env), env.shape)


def box_share(a, j, i, r=5):
    '''the share of a's energy within r traces and r samples of (j, i).'''
    e = a ** 2
    return e[j - r:j + r + 1, i - r:i + r + 1].sum() / e.sum()


def correlation(a, b):
    '''the normalised correlation of two arrays.'''
    a, b = np.ravel(a), np.ravel(b)
    return float(np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b)))


def layered_times(xo, v1, tau1, v2, tau0):
    '''zero-offset times to a diffractor at vertical time tau0 below a
    step at tau1, at each offset xo: the ray parameter by bisection on
    the horizontal distance through the two flat layers.'''
    z1  = v1 * tau1 / 2
    z2  = v2 * (tau0 - tau1) / 2
    out = np.empty(len(xo))
    for n, xx in enumerate(np.abs(xo)):
        lo, hi = 0.0, (1 - 1e-12) / v2
        for _ in range(200):
            p  = 0.5 * (lo + hi)
            c1 = np.sqrt(1 - (v1 * p) ** 2)
            c2 = np.sqrt(1 - (v2 * p) ** 2)
            if z1 * v1 * p / c1 + z2 * v2 * p / c2 < xx:
                lo = p
            else:
                hi = p
        out[n] = 2 * (z1 / (v1 * c1) + z2 / (v2 * c2))
    return out
