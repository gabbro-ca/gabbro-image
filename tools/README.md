# Tools

Updated 2026-12-21 09:45 MST

One directory per tool, each with a `tool.toml`, the same registry
pattern as the core: the toml is the single source of truth and the
core's `scripts/codegen.py` generates the rest (`make gen` writes it,
`make check` holds the committed files to it). Each tool has a
generated manual under [`docs/tools/`](../docs/tools/index.md) and a
section of [`docs/specs/time-migration-v1.md`](../docs/specs/time-migration-v1.md).

| tool | what it does | spec | what the tests hold it to |
|---|---|---|---|
| `phaseshift` | post-stack time migration of a zero-offset section by phase shift, exact at every dip for a velocity that varies with time only, and its adjoint | sect. 2 | P1 to P6: a point diffractor and a dipping plane in a constant velocity, a diffractor below a velocity step, the dot-product test, the bookkeeping, the refusals |

Building them needs a core checkout at the pin (`README.md`,
Building). Every `tool.toml` example runs in ci and prints what it
says it prints (`make examples`).
