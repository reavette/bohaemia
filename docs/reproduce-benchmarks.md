# Reproduce benchmarks

Run these recipes from the repository root after `task install`. The
[ADAN56](adan56.md) and [cardiac](cardiac-benchmark.md) benchmark chapters
describe the reference data, models and interpretation.

## ADAN56

The [fine-grid case](assets/adan56-case.json) uses the first-order solver
and runs through the standard case entry point. The
[FVM reference](assets/adan56-fvm-reference.json) contains the source
pressure and flow traces used for comparison. Boileau et al. used a
third-order finite-volume method in space and time for ADAN56
([§3.4 and Table I](references.md#boileau-et-al-2015)).

```sh
task benchmark:adan56 -- case build/adan56-coarse.json --maximum-cell-width-m 0.02 --accuracy-order 1
task case:run -- examples/adan56.json --output build/adan56-fine-results.json --sample-intervals 1280
task case:run -- build/adan56-coarse.json --output build/adan56-coarse-results.json --sample-intervals 1280
task benchmark:adan56 -- case build/adan56-lower-cfl.json --maximum-cell-width-m 0.02 --cfl 0.4 --duration-s 1 --accuracy-order 1
task case:run -- build/adan56-lower-cfl.json --output build/adan56-lower-cfl-results.json --sample-intervals 160
task benchmark:adan56 -- compare build/adan56-coarse-results.json build/adan56-fine-results.json build/adan56-lower-cfl-results.json build/adan56-verification.json
```

### Third-order comparison

Generate the cases at the stated maximum widths and CFL values. The
[third-order reconstruction](finite-volume.md#face-reconstruction) uses
at least three cells per segment.

```sh
task benchmark:adan56 -- case build/adan56-order-comparison/coarse.json --maximum-cell-width-m 0.02 --cfl 0.8 --accuracy-order 3
task benchmark:adan56 -- case build/adan56-order-comparison/fine.json --maximum-cell-width-m 0.01 --cfl 0.8 --accuracy-order 3
task benchmark:adan56 -- case build/adan56-order-comparison/fine-low.json --maximum-cell-width-m 0.01 --cfl 0.4 --accuracy-order 3
```

Save a copy of `fine.json` as `first.json` and set
`simulation.accuracy_order` to `1` in that copy. This gives the same cell
counts for the order comparison. Run eight beats with 1,600 intervals in
each case, then compare the final beat at all 12 probes.

```sh
task case:run -- build/adan56-order-comparison/coarse.json --output build/adan56-order-comparison/coarse-results.json --sample-intervals 1600
task case:run -- build/adan56-order-comparison/fine.json --output build/adan56-order-comparison/fine-results.json --sample-intervals 1600
task case:run -- build/adan56-order-comparison/fine-low.json --output build/adan56-order-comparison/fine-low-results.json --sample-intervals 1600
task case:run -- build/adan56-order-comparison/first.json --output build/adan56-order-comparison/first-results.json --sample-intervals 1600
task benchmark:adan56 -- compare-orders build/adan56-order-comparison/coarse-results.json build/adan56-order-comparison/fine-results.json build/adan56-order-comparison/fine-low-results.json build/adan56-order-comparison/first-results.json build/adan56-order-comparison/comparison.json
```

To run the 5 mm configuration from the [mesh study](adan56.md#historical-mesh-refinement),
specify its maximum cell width, solver order, CFL and duration explicitly.
For historical reproduction, use the solver revision cited in that study.

```sh
task benchmark:adan56 -- case build/adan56-5mm.json --maximum-cell-width-m 0.005 --accuracy-order 3 --cfl 0.8 --duration-s 8
task case:run -- build/adan56-5mm.json --output build/adan56-5mm-results.json --sample-intervals 1600
```

The `reference` subcommand regenerates the FVM fixture from
`Benchmark6_ADAN56.zip`. It verifies the archive’s SHA-256 digest before
extracting the two waveform columns for each probe.

```sh
task benchmark:adan56 -- reference Benchmark6_ADAN56.zip build/adan56-fvm-reference.json
```

## Coupled cardiac case

```sh
task benchmark:cardiac -- --accuracy-order 1 --output build/cardiac-first-order.json
task test -- tests/test_cardiac_benchmark.py
```

The default benchmark task writes third-order traces to
`build/cardiac-benchmark-results.json`. The optional `--wall-gamma`
argument sets the Kelvin–Voigt coefficient in Pa·s/m for a coupled
viscoelastic run, and `--output` selects the result file.
