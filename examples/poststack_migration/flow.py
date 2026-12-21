# the poststack_migration example: a stack migrated by phase shift, by Kirchhoff summation and by Stolt's mapping.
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
a 2-D stack migrated in time by the three tools of
docs/specs/time-migration-v1.md (the core's issue #522).

Five point diffractors in a medium whose interval velocity rises
with time. The flow makes the zero-offset section a stack of them
would be: each diffraction's times traced by Snell's law through the
velocity as thin flat layers, a 20 Hz Ricker wavelet with the phase
of a line source and its spreading. It tapers the section's ends,
as a stack is before migration, and migrates it twice: by phase
shift with the interval velocity, and by Kirchhoff summation with the
rms velocity that velan would pick. It does the same in a constant
velocity, where Stolt's mapping is exact too, and migrates that
section by phase shift and by Stolt. check.py holds every image to
the diffractors' places, and Stolt's image to phase shift's.

    gb plan --tree
    gb run
    python3 check.py
'''
from gabbro import tools as T
from gabbro.flow import Task

## every number the example depends on; check.py reads them here
CFG = {
    'nt'     : 351,                   # time samples
    'dt'     : 0.004,                 # [s] sample interval
    'nx'     : 301,                   # midpoints
    'dx'     : 10.0,                  # [m] midpoint spacing
    'f0'     : 20.0,                  # [Hz] the Ricker wavelet's peak
    'points' : [(0.3, 600.0),         # [s, m] the diffractors: vertical
                (0.5, 1500.0),        #        two-way time and midpoint
                (0.7, 2400.0),
                (0.9, 1000.0),
                (1.1, 2000.0)],
    'v0'     : 1800.0,                # [m/s] the interval velocity at zero time
    'vgrad'  : 1000.0,                # [m/s/s] and its rise with vertical time
    'v'      : 2000.0,                # [m/s] the constant velocity
    'len1'   : 50,                    # samples tapered at each end of the record
    'len2'   : 20,                    # traces tapered at each end of the line
    'size'   : (13.0, 7.5),           # [in] the figure
    'dpi'    : 100,
}


def axes():
    '''the section's axes, (n, d, o, label, unit) from axis 1 up.'''
    return [(CFG['nt'], CFG['dt'], 0.0, 'Time', 's'),
            (CFG['nx'], CFG['dx'], 0.0, 'Midpoint', 'm')]


def interval():
    '''[m/s] the interval velocity at each time sample.'''
    import numpy as np

    return CFG['v0'] + CFG['vgrad'] * CFG['dt'] * np.arange(CFG['nt'])


def rms():
    '''[m/s] the rms velocity at each time sample, from the interval
    velocity: the root of the mean of its square above the sample.'''
    import numpy as np

    vi  = interval()
    out = np.empty_like(vi)
    out[0]  = vi[0]
    out[1:] = np.sqrt(np.cumsum(vi[:-1] ** 2) / np.arange(1, CFG['nt']))
    return out


def zero_offset_times(tau0, x0, which):
    '''[s] the zero-offset times of the diffractor at (tau0, x0) at each
    midpoint: through the interval velocity as one flat layer per time
    sample above it, by Snell's law, the ray parameter found by
    bisection on the horizontal distance; or the hyperbola of the
    constant velocity.'''
    import numpy as np

    off = np.abs(CFG['dx'] * np.arange(CFG['nx']) - x0)
    if which == 'constant':
        return np.sqrt(tau0 ** 2 + 4 * off ** 2 / CFG['v'] ** 2)
    v      = interval()[:int(round(tau0 / CFG['dt']))]
    z      = v * CFG['dt'] / 2
    lo, hi = np.zeros_like(off), np.full_like(off, (1 - 1e-12) / v.max())
    for _ in range(100):
        p    = 0.5 * (lo + hi)
        c    = np.sqrt(1 - (v[None, :] * p[:, None]) ** 2)
        x    = (z * v * p[:, None] / c).sum(axis=1)
        lo   = np.where(x < off, p, lo)
        hi   = np.where(x < off, hi, p)
    c = np.sqrt(1 - (v[None, :] * p[:, None]) ** 2)
    return 2 * (z / (v * c)).sum(axis=1)


def make_stack(inputs, output, params):
    '''the zero-offset section of the diffractors: on each trace a 20 Hz
    Ricker wavelet with a line source's phase, 45 degrees signed as the
    frequency, at each diffraction's time, its amplitude falling as
    the root of tau0 / t, delayed exactly in frequency.'''
    import numpy as np
    from gabbro.io import rsf

    nt, dt = CFG['nt'], CFG['dt']
    f      = np.fft.rfftfreq(4 * nt, dt)
    w      = (2 / np.sqrt(np.pi)) * f ** 2 / CFG['f0'] ** 3 * np.exp(-(f / CFG['f0']) ** 2)
    w      = w * np.exp(0.25j * np.pi * (f > 0))
    sec    = np.zeros((CFG['nx'], nt))
    for tau0, x0 in CFG['points']:
        t    = zero_offset_times(tau0, x0, params['which'])
        amp  = np.sqrt(tau0 / t)
        spc  = amp[:, None] * w[None, :] * np.exp(-2j * np.pi * f[None, :] * t[:, None])
        sec += np.fft.irfft(spc, 4 * nt, axis=1)[:, :nt]
    with rsf.create(output, axes(), dtype='float32', pack=True) as g:
        g[:] = sec.astype('f4')


def make_velocity(inputs, output, params):
    '''one trace of velocity on the section's time axis: the interval
    velocity, or the rms.'''
    from gabbro.io import rsf

    v = interval() if params['which'] == 'interval' else rms()
    with rsf.create(output, axes()[:1], dtype='float32', pack=True) as g:
        g[:] = v.astype('f4')


def draw(inputs, output, params):
    '''the two sections and their images, a row each.

    Args:
        inputs : the layered stack, its two images, the constant
                 stack, its two images
        output : the png to write
        params : titles, size, dpi

    Returns:
        None; the png is written at output
    '''
    import gabbro
    import gabbro.plot as gp
    from matplotlib.figure import Figure

    fig = Figure(figsize=params['size'], dpi=params['dpi'])
    axs = fig.subplots(2, 3, sharex=True, sharey=True)
    for ax, path, title in zip(axs.ravel(), inputs, params['titles']):
        gp.grey(gabbro.open(path), ax=ax, title=title)
    fig.tight_layout()
    fig.savefig(output, format='png')


def build(f):
    '''the velocities, the two sections, their tapers and migrations,
    and the figure.

    Args:
        f : the flow

    Returns:
        None
    '''
    c     = CFG
    vint  = f.add(Task(name='vint', tool='py', inputs=[], output='vint.rsf',
                       action=make_velocity, params={'which': 'interval'}))
    vrms  = f.add(Task(name='vrms', tool='py', inputs=[], output='vrms.rsf',
                       action=make_velocity, params={'which': 'rms'}))
    ## each section made, then its ends tapered as a stack's are before
    ## migration
    raw   = {w: f.add(Task(name=f'section-{w}', tool='py', inputs=[], output=f'section-{w}.rsf',
                           action=make_stack, params={'which': w}))
             for w in ('layered', 'constant')}
    stack = f.run('stack.rsf', inputs=[raw['layered'].output], pipeline=[
        T.taper(len1=c['len1'], len2=c['len2'])])
    cst   = f.run('stack-constant.rsf', inputs=[raw['constant'].output], pipeline=[
        T.taper(len1=c['len1'], len2=c['len2'])])
    ## the layered medium: phase shift with the interval velocity, and
    ## Kirchhoff summation with the rms velocity
    ps    = f.run('mig-phaseshift.rsf', inputs=[stack, vint], pipeline=[
        ('phaseshift', dict(vel=vint.output))])
    kh    = f.run('mig-kirchhoff.rsf', inputs=[stack, vrms], pipeline=[
        ('kirchhoff', dict(vel=vrms.output))])
    ## the constant velocity, where Stolt's mapping is exact as well
    psc   = f.run('mig-constant-phaseshift.rsf', inputs=[cst], pipeline=[
        ('phaseshift', dict(v=c['v']))])
    st    = f.run('mig-constant-stolt.rsf', inputs=[cst], pipeline=[
        ('stolt', dict(v=c['v']))])
    png   = f.add(Task(name='draw', tool='py',
                       inputs=[stack.output, ps.output, kh.output,
                               cst.output, psc.output, st.output],
                       output='migration.png', action=draw,
                       params={'titles': ['layered: the stack', 'phaseshift, interval v',
                                          'kirchhoff, rms v', 'constant v: the stack',
                                          'phaseshift', 'stolt'],
                               'size': c['size'], 'dpi': c['dpi']}))
    f.result('migration', [ps, kh, psc, st, png])
