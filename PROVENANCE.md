# Provenance log, gabbro-image

Updated 2026-12-21 10:51 MST

Running record of every external source consulted, per module, for
this repository. Updated in the same PR as the code that consulted
it. See `CLEANROOM.md` here and the core's `CLEANROOM.md` sect. 2
for the permitted sources.

Format per entry, the core's:

```
### <module or file path>
- source:      <paper / spec / standard / repo (with license)>
- consulted:   <YYYY-MM-DD>
- by:          <contributor>
- what:        <what fact or method was extracted>
- copied?:     <no; or "yes, verbatim, under <license>, at path X">
```

The log starts 2026-11-09, the day the repository was scaffolded
(the core's ADR 0070).

---

## Phase 11

### tools/stolt/, docs/specs/time-migration-v1.md sect. 4
- source:      Stolt, R. H., 1978, Migration by Fourier transform:
               Geophysics, 43, 23-48, doi:10.1190/1.1440826
- consulted:   2026-12-21
- by:          Aaron Girard
- what:        migration in a constant velocity as a change of the
               frequency variable in the frequency-wavenumber domain,
               w = sqrt(w_tau^2 + (v k / 2)^2), with its Jacobian
               w_tau / w. The interpolation, the padding and the
               adjoint are this tree's own.
- copied?:     no

### tools/kirchhoff/, docs/specs/time-migration-v1.md sect. 3
- source:      Schneider, W. A., 1978, Integral formulation for
               migration in two and three dimensions: Geophysics, 43,
               49-76, doi:10.1190/1.1440828
- consulted:   2026-12-21
- by:          Aaron Girard
- what:        the 2-D Kirchhoff integral for migration: the sum along
               each image point's diffraction curve of the data after
               a half derivative in time, weighted by the obliquity
               and by the spreading of a line source, (1 / sqrt(2 pi))
               cos(theta) / sqrt(c r). Its time form, the rms velocity
               at the image point, the sign of the half derivative
               (held to phaseshift's image of the same data), the
               aperture and dip limits and the adjoint are this
               tree's own.
- copied?:     no

### tools/phaseshift/, docs/specs/time-migration-v1.md sect. 2
- source:      Gazdag, J., 1978, Wave equation migration with the
               phase-shift method: Geophysics, 43, 1342-1351,
               doi:10.1190/1.1440899
- consulted:   2026-12-21
- by:          Aaron Girard
- what:        the exploding-reflector model of a zero-offset
               section; downward continuation in the
               frequency-wavenumber domain by the phase
               exp(i w dt sqrt(1 - (v k / 2w)^2)) per step of vertical
               two-way time, exact for a velocity that varies with
               time only; the evanescent field dropped; the image as
               the continued field at time zero, the sum over
               frequency. The adjoint, the padding and the choice of
               frequencies are this tree's own.
- copied?:     no

## The tools, by their headers

Added 2026-12-21 09:45 MST, after the core's list of the same name (the core's
`PROVENANCE.md`). Each line quotes the tool's own header, its
`Provenance:` claim and any `Algorithm:` line word for word, and names
the references its tool.toml cites by first author and year. The
core's `scripts/check_citations.py --root .` holds header, tool.toml
and this list to each other in ci.

- `tools/phaseshift/`: its header reads `Provenance: original work` and `Algorithm: Gazdag (1978), Geophysics 43:1342-1351, downward continuation by phase shift and imaging at time zero.`; its tool.toml cites Gazdag (1978).
- `tools/kirchhoff/`: its header reads `Provenance: original work` and `Algorithm: Schneider (1978), Geophysics 43:49-76, the 2-D Kirchhoff integral: the half derivative, the obliquity and spreading weights, and the sum along each image point's hyperbola.`; its tool.toml cites Schneider (1978).
- `tools/stolt/`: its header reads `Provenance: original work` and `Algorithm: Stolt (1978), Geophysics 43:23-48, migration as a change of variable in the frequency-wavenumber domain, with its Jacobian.`; its tool.toml cites Stolt (1978).
