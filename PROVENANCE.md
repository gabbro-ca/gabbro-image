# Provenance log, gabbro-image

Updated 2026-12-21 09:45 MST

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
