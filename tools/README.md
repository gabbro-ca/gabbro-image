# Tools

Updated 2026-12-21 10:51 MST

One directory per tool, each with a `tool.toml`, the same registry
pattern as the core: the toml is the single source of truth and the
core's `scripts/codegen.py` generates the rest (`make gen` writes it,
`make check` holds the committed files to it). Each tool has a
generated manual under [`docs/tools/`](../docs/tools/index.md) and a
section of [`docs/specs/time-migration-v1.md`](../docs/specs/time-migration-v1.md).

| tool | what it does | spec | what the tests hold it to |
|---|---|---|---|
| `phaseshift` | post-stack time migration of a zero-offset section by phase shift, exact at every dip for a velocity that varies with time only, and its adjoint | sect. 2 | P1 to P6: a point diffractor and a dipping plane in a constant velocity, a diffractor below a velocity step, the dot-product test, the bookkeeping, the refusals |
| `kirchhoff` | post-stack time migration by diffraction summation with the 2-D weights and half derivative, for an rms velocity that may vary along the line, and its adjoint | sect. 3 | K1 to K7: a point diffractor and a dipping plane, the image against phaseshift's, two diffractors under different velocities along the line, the dot-product test, the bookkeeping, the refusals |
| `stolt` | post-stack time migration by Stolt's frequency-wavenumber mapping, for a constant velocity, and its adjoint | sect. 4 | S1 to S6: a point diffractor, the image against phaseshift's, a dipping plane, the dot-product test, the bookkeeping, the refusals |

Building them needs a core checkout at the pin (`README.md`,
Building). Every `tool.toml` example runs in ci and prints what it
says it prints (`make examples`).
