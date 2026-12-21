# Reproducible examples

Updated 2026-12-21 10:50 MST

Each directory here is a flow that makes its own synthetic data and
carries a `check.py` that holds its outputs to a known answer. The
core's gate runs every one of them (`make exampleflows`) and requires
each to pass its own check and to reproduce bit for bit under
`gb repro`, as it does the core's examples.

| example | what it shows | tools |
|---|---|---|
| [poststack_migration](poststack_migration/README.md) | a 2-D stack of five diffractors migrated in time by phase shift, Kirchhoff summation and Stolt's mapping, each image held to the diffractors' places (the core's issue #522) | taper, phaseshift, kirchhoff, stolt |

## Running one

From a source checkout of this repository, after `make CORE=<core>`
and the core's own `make`:

```sh
export PATH=<core>/build-make:$PWD/build:$PATH   # gb and every tool
export PYTHONPATH=<core>/python                   # the core's package
cd examples/poststack_migration
gb plan --tree
gb run
python3 check.py
gb repro
gb clean --all
```
