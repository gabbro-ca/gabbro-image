# Post-stack time migration of a 2-D stack

Updated 2026-12-21 10:50 MST

The three migrations of [`docs/specs/time-migration-v1.md`](../../docs/specs/time-migration-v1.md)
on one synthetic stack (the core's issue #522): phase shift with the
interval velocity, Kirchhoff summation with the rms velocity, and
Stolt's mapping where the velocity is constant. The diffractors'
places are known, so `check.py` holds every image to them.

## Run it

From this directory, with `gb`, the core's tools and this repository's
tools on `PATH` (the [index](../README.md) says how):

```sh
gb plan --tree      # what would run, and why
gb run              # make every output, about two seconds
python3 check.py    # hold the outputs to the claims below
gb repro            # rerun apart and compare every output bit for bit
```

Every number is in `CFG` at the top of `flow.py`; `check.py` reads its
answers from there too.

## The stack

- 301 midpoints 10 m apart, 351 samples of 4 ms (1.4 s).
- Five point diffractors, at 0.3 s and 600 m, 0.5 s and 1500 m, 0.7 s
  and 2400 m, 0.9 s and 1000 m, and 1.1 s and 2000 m, in vertical
  two-way time.
- The layered medium: an interval velocity rising from 1800 m/s at
  zero time by 1000 m/s per second of vertical time, as `dix` would
  give it. Each diffraction's zero-offset times are traced by Snell's
  law through that velocity as one flat layer per time sample, so its
  moveout is not a hyperbola.
- The constant medium: 2000 m/s, each diffraction a hyperbola.
- On each trace, a 20 Hz Ricker wavelet with a line source's phase
  (45 degrees, signed as the frequency) at each diffraction's time,
  its amplitude falling as the root of the apex time over the time.

## The flow

1. Python actions write the interval velocity, the rms velocity
   (the root of the mean square of the interval velocity above each
   time, as `velan` would pick it), and the two sections.
2. The core's `taper` softens the last and first 50 samples and the
   outer 20 traces of each section, as a stack is tapered before
   migration, so the diffractions do not stop abruptly at the record's
   edges.
3. The layered section is migrated by `phaseshift` with the interval
   velocity and by `kirchhoff` with the rms velocity; the constant one
   by `phaseshift` and by `stolt`, both with 2000 m/s.
4. A Python action draws the figure.

## What check.py asserts

| claim | tolerance | on this stack |
|---|---|---|
| each diffractor's envelope peak, in each of the four images | within 1 sample and 1 trace | on the place in all but one, off by 1 sample there |
| the energy within 2 samples and 2 traces of each diffractor, among the 51 traces about it | above 35 percent in an image | 56 to 80 percent |
| the same in each stack | below 10 percent | 3 percent at most |
| `stolt`'s image against `phaseshift`'s | correlation above 0.98 | 0.999 |

## The figure

The flow writes [migration.png](migration.png): the layered stack and
its two images above, the constant one and its two images below.

<!-- figure: migration.png -->

Each image collapses the diffractions to points. The tails that cross
at each point are the reach of the record: the stack holds each
diffraction only out to the record's end and the line's ends, so its
migration holds only the dips those reach. They are the same in
every image, as they should be, since each method migrates the same
part of each diffraction.

The figure is not kept in the repository: `gb run` draws it beside
this page.
