# gabbro-image

Updated 2026-12-21 12:33 MST

Seismic imaging for gabbro: every migration and imaging tool of the
family (the core's ADR 0082), post-stack time migration first, then
reverse-time migration, as a 1.x sibling of the core,
[gabbro](https://github.com/gabbro-ca/gabbro).
Phase 11 opened on 2026-10-30 beside the 1.0 release work (the core's
ADR 0070); no item here gates the release, and 1.0's promise, a
passive and continuous processing framework, is unchanged.

**Status, 2026-12-21: post-stack time migration is here.** Three tools
migrate a zero-offset section, a stack, to an image in vertical time,
each with its exact adjoint: `phaseshift` by Gazdag's phase shift,
exact at every dip for an interval velocity that varies with time;
`kirchhoff` by Schneider's diffraction summation, for an rms velocity
that may vary along the line too; and `stolt` by Stolt's mapping, for
a constant velocity, at the cost of two transforms
([`docs/tools/`](docs/tools/index.md),
[`docs/specs/time-migration-v1.md`](docs/specs/time-migration-v1.md)).
[`examples/poststack_migration`](examples/poststack_migration/README.md)
runs all three on one synthetic stack under the flow engine and holds
each image to the diffractors' places.
Phase 11's step 0 (the audit re-pinned, the landing map
`docs/design/wave-suite.md` and the phase 11 handoff, all in the
core) is complete.

## The order of work

From the core's ADR 0070 and ADR 0082 (the maintainer's rulings of
2026-12-21): post-stack time migration first, since a stack in time
needs no wave engine, and LSRTM right after RTM 2-D:

0. Post-stack time migration of a 2-D stack: phase shift, Kirchhoff
   and Stolt (`phaseshift`, `kirchhoff` and `stolt`, here). The
   Kirchhoff time migration is also the small Kirchhoff for QC that
   the core's ADR 0031 contemplates.
1. RTM 2-D on the acoustic engine of
   [gabbro-wave](https://github.com/gabbro-ca/gabbro-wave): the
   dot-product test as its first gate and a point diffractor its
   second, with the Marmousi check run by hand once, the day it
   first produces an image.
2. LSRTM on RTM 2-D's operators, right after it.
3. RTM 3-D and the Overthrust gate.
4. ETRI after RTM, since it shares the elastic engine and the
   imaging condition.

Kirchhoff depth migration goes here too (the core's ADR 0082); its
place in the order is not yet set.

Phase 11's exit is met here: RTM on the SEG/EAGE Overthrust model
meets the criterion of the core's `docs/design/overthrust-model-pin.md`,
the GPU kernel reaches 60 percent of a measured roofline on an A100
or H100, and CPU and GPU agree to `rtol=1e-4`. The FWI gradient
follows in gabbro-inversion once the adjoints exist.

## Building

The build needs make, a C99 compiler, git, and a checkout of the core
at the pin `meta/CORE_PIN` names, one line, the tag and the full sha
it resolves to. It compiles the core's libgb and cli layer from that
checkout, with the registry the core's codegen writes for this tree
(gabbro-active's pattern; the core's ADR 0014):

```sh
read -r tag sha < meta/CORE_PIN             # the pin's tag and its sha
git clone https://github.com/gabbro-ca/gabbro.git build-core
git -C build-core checkout "$sha"           # the core at the pin
make core-pin                               # the checkout is at the pin
make                                        # build/gbimage, a link per tool
make test                                   # every tool against its spec
make examples                               # every tool.toml example
make exampleflows                           # every flow under examples/
```

`make CORE=<path>` takes another core checkout; `make test` says so
when it is not at the pin. `make test` and `make examples` also build
the core's own tools in that checkout and link them into `build/`,
since the tests and the examples make their inputs with them. On a
Mac with Anaconda's base first on PATH, put `/usr/bin` first for the
build, as the core's README says. The tests need numpy, the flows
numpy and matplotlib.

The python package (`pip install -e .`, python 3.11 or newer) is a
stub: no tool here is python-backed yet. Its one dependency is the
core at the pinned sha, over git, until the core publishes a wheel.

## How this repo relates to the core

- **The core is pinned**, at the tag named in `meta/CORE_PIN`, both
  as the python dependency in `pyproject.toml` (at the pinned sha)
  and as the checkout this repo's ci runs gates from. The pin is
  bumped deliberately, never floated (ADR 0014).
- **The core is the tooling's single home.** No script in this tree
  is a copy of a core script; ci checks out the core at the pin into
  `build-core/` and runs the core's gates against this tree with
  their `--root` argument.
- **The device story binds here** (core
  `docs/design/gpu-device-story.md`): every device-capable tool has
  a cpu backend as its reference, and the cpu/gpu agreement gate
  runs wherever a card exists.

## Clean room

The core's `CLEANROOM.md` binds this repository identically, and
`CLEANROOM.md` here adds phase 11's rules: the literature first, the
CWP_CTEAM audit as the provenance record, flagged files unread.

## License

Apache-2.0 for code (`LICENSE`), CC-BY-4.0 for documentation
(`LICENSE-docs`), the same split as the core. The copyright holders
are named in `AUTHORS`.
