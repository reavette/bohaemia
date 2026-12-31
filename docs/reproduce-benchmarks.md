# Reproduce benchmarks

Run these recipes from the repository root after `task install`. The
[ADAN56](adan56.md) and [cardiac](cardiac-benchmark.md) benchmark chapters
describe the reference data, models and interpretation.

## ADAN56

The [ADAN56 recipes](assets/adan56-recipes.json) specify the mesh, CFL,
solver order, duration and number of output intervals for each run.
The solver reads those settings from the resolved case JSON files.
Each Task command generates the cases, runs the solver and writes the
comparison in one output directory.

```sh
task benchmark:adan56:verify
task benchmark:adan56:orders
```

The first command writes to `build/adan56-verification` and reproduces
the first-order verification procedure. The second writes to
`build/adan56-orders` and compares third-order refinement with a
first-order control on the same 10 mm grid. Each directory contains
`recipe.json`, the resolved case files, the recorded traces and
`comparison.json`. These are full benchmark runs and take longer than
the example cases. To reproduce historical numbers, use the solver
revision and settings cited in the [benchmark chapter](adan56.md).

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

### Ventricular inflow on ADAN56

```sh
task benchmark:adan56:cardiac
```

The recipe in `assets/adan56/cardiac-study.json` specifies the 10 mm mesh,
third-order integration and acceptance limits. The same ventricular model
drives the single tube and all 77 ADAN56 segments at 70 beats/min. The
fixed-pressure runs use the same atrial pressure and fluid density for each
pair. When the ADAN56 net aortic volume differs from the target by more than
0.5 mL per beat, the study also adjusts atrial pressure to match output.

Outputs in `build/adan56-cardiac` include the per-beat checkpoints,
half-CFL replays, comparisons and a shared-scale waveform figure. Rerun the
same Task command to resume from completed beats. `OUTPUT=build/another-run`
selects a separate directory. Use `-- --case normal` or
`-- --case reduced_contractility` to run one contractility case.

The ventricular runs use ADAN56 as an arterial load. The literature
comparison still uses the prescribed-inlet [ADAN56 cases](adan56.md), and
the [cardiac study](cardiac-benchmark.md) supplies the published ventricular
and aortic waveform measures.

## Reymond arterial network

```sh
task benchmark:reymond
```

The recipe in `assets/reymond/study.json` defines the mesh widths, coronary
sensitivity cases, harmonics and periodicity tolerance. The study writes its
base case, input manifest and complete beat records under
`build/reymond-study-v2`. Each record contains the restart state, sampled
profiles and result. Comparison figures are written per beat under `reports`.
The study regenerates the last complete report when it resumes. You can
increase `maximum_beats` on resume.
Changes to numerical inputs or solver code require a separate output directory.
The [Reymond benchmark](reymond-benchmark.md) documents the arterial geometry,
model equations and comparison criteria.

Use `task benchmark:reymond:control:periodic` for the elastic control
corresponding to Table 6. It retains the ventricular model and the same
terminal loads and has no wall memory or coronary modulation. Its convective
flux approaches `4 Q² / (3 A)` at periodicity and its wall shear uses the
instantaneous parabolic profile. The results are written to
`build/reymond-parabolic-control`.

### Check Reymond inputs

```sh
task benchmark:reymond:audit
task benchmark:reymond:audit -- --case path/to/coupled-case.json
```

The audit builds a standard coupled case or reads the supplied coupled
case, then writes `build/reymond-input-audit.json`. It checks all 103
vessels and 47 terminal loads against the source transcription. It
reports differences in checked inputs, characteristic resistance and
reference-pressure junction reflection, and inputs that remain
unresolved. Differences in checked case inputs give a nonzero exit
status. The generated case contains the base coronary load. The study
runner applies coronary modulation separately according to the recipe.

### Prescribed-inflow diagnostic

```sh
task benchmark:reymond:inflow -- --checkpoint build/reymond-diagnosis/validation/fresh-periodicity/checkpoint.json
```

This diagnostic accepts a converged zero-modulation beat from the study's
`beats/` directory. It also accepts the archived `checkpoint.json` layout
with `case.json` and `beat.json` alongside it. Both replays start from
the same downstream state and impose flow at the proximal face of segment
95, immediately downstream of the coronary branches. The first replay uses
the saved flow at that face. The published waveform is used only after the
first replay reproduces downstream mean values within 1% and waveform RMS
differences within 2% of each baseline pulse range.

The resolved cases, inlet knots, manifests, beat checkpoints and comparisons
are in `build/reymond-inflow`. Rerunning the command resumes from the last
complete beat. The waveform comparison excludes the imposed inlet.
