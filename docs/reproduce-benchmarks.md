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

The benchmark generator defaults to BoHaemia’s
[third-order integrator](network-cases.md#integration-order). It uses at
least three cells per computational segment for the quadratic
reconstruction. The original verification fixture contains the
first-order runs.

```sh
task benchmark:adan56 -- case build/adan56-third-order.json
task case:run -- build/adan56-third-order.json --output build/adan56-third-order-results.json --sample-intervals 1600
```

For a refinement comparison, use 20 and 10 mm maximum cell widths at
CFL 0.8, repeat the 10 mm case at CFL 0.4, and duplicate the 10 mm case at
CFL 0.8 with `simulation.accuracy_order` set to `1`. Each case runs eight
beats with 1,600 output intervals. The shared cell counts in the last case
control for the finer subdivision of short vessels used by third order.
The comparison reports the final beat at all 12 probes together with
cycle-to-cycle, spatial and timestep differences.

```sh
task benchmark:adan56 -- compare-orders build/adan56-order-comparison/coarse-results.json build/adan56-order-comparison/fine-results.json build/adan56-order-comparison/fine-low-results.json build/adan56-order-comparison/first-results.json build/adan56-order-comparison/comparison.json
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
