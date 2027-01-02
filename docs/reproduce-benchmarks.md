# Reproduce benchmarks

Run these recipes from the repository root after `task install`. The
[ADAN56](adan56.md) and [cardiac](cardiac-benchmark.md) benchmark chapters
describe the reference data, models and interpretation.

## Third-order reference fixtures

```sh
task benchmark:reference-fixtures
task test -- tests/test_third_order_references.py
```

The task writes the resolved short ADAN56 case and `third-order.json` under
`build/reference-fixtures`. Use `-- --output path` to select a different
directory. The fixture includes the analytical uniform-tube flow on two
grids, a 60 ms prescribed-inflow ADAN56 replay at the 12 published probe
locations, and settled normal and reduced-contractility ventricular
restarts with their pressure–volume traces, valve events and volume
balances. The cardiac cases use the documented surrogate arterial load.
The output records the input and numerical source checksums alongside the
Git revision when available.

CI replays the compact cases from `assets/third-order.json`. The cardiac
generator settles both cases across three CFL settings before capturing
the fixture. CI starts each case from the saved phase-zero state and
advances one beat.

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

### Four-grid third-order study

```sh
task benchmark:adan56:refinement
task benchmark:adan56:refinement -- --archive build/adan56-fixed --output build/archived-adan56
```

The full study writes to a fresh output directory. It runs 20, 10, 5 and
2.5 mm grid caps for ten beats at CFL 0.8 with 5 ms samples. The finest
tenth beat is replayed at CFL 0.4 from the same beat-nine state. The
command checks probe coordinates, beat windows, volume balance, final
periodicity and the ratio of timestep to mesh differences. It writes the
resolved cases, beat records and comparison. A fresh sweep can take
several hours.

The archive command recomputes the comparison from saved beat records.
The checked-in `assets/adan56/third-order-reference.json` retains the
original `bf38286` revision and source and run identities, all 12
selected fine-grid traces and the published comparison metrics.

The `compare` and `compare-orders` commands read the
`*-results.manifest.json` files alongside the results. Keep each manifest
with its result. Regenerate results from the matching study if the
manifest is missing.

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

## Kelvin–Voigt wall viscosity

```sh
task benchmark:wall-viscosity
task test -- tests/test_wall_viscosity_benchmark.py
```

The command writes `build/wall-viscosity/report.json`. Use
`-- --output path/to/report.json` to select another output. The report records
the solver revision, numerical source checksums and the coupled-case input
checksum. Its energy, harmonic and coupled sections carry their own run
settings and comparison metrics. Report generation succeeds when the study
finishes. The recorded criteria describe the numerical outcomes.

The fixed-area cases use analytical cosine perturbations about 50 mL/s.
They distinguish the cell-centre kinetic-power diagnostic from a
spline reconstruction of the flow and rate, and evaluate the continuum loss
independently from the analytical flow gradient. The two inward pressure
samples are one quarter of a cell from the ends. The end-cell comparison
integrates the analytical flow rate over each corresponding cell.

The harmonic cases impose a sinusoidal inlet and a matched linear outlet
on a straight and a tapered vessel. Viscosity varies as a squared sine
along the vessel and vanishes at the ends. The independent reference
integrates the linear pressure and flow phasor equations in space and
enforces the same terminal impedance. Phase errors use the complex
simulated-to-reference ratio. The last two cycles check periodicity.

The coupled study uses the ventricular inlet example with nonzero wall
viscosity. Time refinement starts from one saved phase at 0.120 s. Each
spatial run starts from the same physical initial data, and the finest
half-CFL replay shares its 0.120 s state with the finest baseline. All
comparisons use common sample times through 0.145 s. The report includes
volume residuals, valve events and observed order for each waveform.

The matched-restart comparison repeats the spatial study on 32, 64 and
128 cells with zero and positive wall viscosity. Within each group,
coarser states are conservative averages of the same 128-cell restart.
The finest half-CFL replay uses that restart as well.
[Verification results](verification-cases.md#wall-viscosity)

### Matched aortic-root pressure study

```sh
task benchmark:wall-viscosity -- --spatial-root
```

This mode writes `build/wall-viscosity/spatial-root.json`. It warms one
256-cell case to 0.120 s for each viscosity setting, then restricts the
state onto the 32, 64 and 128-cell meshes. The cases share the same
output times through 0.145 s. Pressure probes sit at the root, 2 mm and
8 mm downstream, and the existing aortic midpoint. The finest half-CFL
replay sets the scale for temporal differences.

The report separates each signed pressure difference into recovery and
evolution contributions. For recovery, the solver observes the
restricted fine-grid snapshot at each output time. For evolution, it
compares that snapshot with the independently evolved coarse state.
Each contribution has an RMS metric. The signed sample values add to
the total difference. Computing RMS from the signed total preserves cancellation between the terms.

If the viscous root order misses the threshold with valid controls, a
prescribed-flow replay removes ventricular feedback while retaining the
same arterial geometry and Windkessel. A fine-grid self-replay sets
whether the coarser replay results are interpretable. The report records
the check and the replay outcome.
[Verification results](verification-cases.md#wall-viscosity)

### Viscous restart transients and local rates

```sh
task benchmark:wall-viscosity -- --root-transient
task test -- tests/test_wall_root_transient.py
```

This mode writes `build/wall-viscosity/root-transient.json`. The 64-, 128-
and 256-cell cases warm from the initial condition at Γ = 20 Pa·s/m and
save their vessel and lumped states at 0.115 and 0.120 s. Subsequent
runs reuse matching files in
`build/wall-viscosity/root-transient-checkpoints/`. The comparison
through 0.155 s uses the independently warmed meshes at 0.120 s and
restarts restricted from the 256-cell mesh at both warm phases.

Each run samples at 0.25 ms intervals, with the original 17 comparison
phases added as exact time stops. The report retains RMS differences
over 0.120–0.145 s with and without the endpoints on both clocks. It
also includes signed differences through 0.155 s at the root, midpoint,
outlet and at fixed offsets of 2 and 8 mm from either end. A 64-cell
run ending at 0.145 s uses the same stops as the continuation through
that time. The report checks for valve events, volume balance and the
effect of halving the CFL on the 256-cell runs. It also finds signed
pressure peaks within 2 ms of the outlet-to-probe travel times
predicted at the reference wave speed of 6 m/s.

At 0.120, 0.1325 and 0.145 s, the rate comparison evaluates the
instantaneous transport and viscous terms on restrictions of the same
256-cell phase. It subtracts the volume-averaged fine-grid rates from
the coarse rates before taking norms. The inlet and outlet regions
each cover one eighth of the vessel.

### Manufactured viscous Windkessel outlet

```sh
task benchmark:wall-viscosity -- --windkessel-outlet
task test -- tests/test_wall_windkessel.py
```

This mode writes `build/wall-viscosity/windkessel-outlet.json`. It
integrates polynomial area and flow profiles over 64, 128 and 256
cells, then evaluates the instantaneous outlet state and the separate
transport and viscous rates. One profile has zero flow gradient at
both ends. The other has a nonzero outlet gradient and a capacitor
pressure chosen to satisfy the Windkessel law with the exact total
pressure. The references use the α = 0 wall law, which gives an
analytic pressure flux. These are comparisons at a single phase.

Giving the outlet solve the analytic state isolates its pressure law
from reconstruction. A further control supplies the exact viscous
pressure as an offset to that solve. The report keeps the
contributions of the reconstructed trace and the boundary pressure
law to the last-cell transport differences.

The evolved-state control reuses or generates the 256-cell checkpoint
at 0.120 s from the restart study. It compares the outlet flux and
last-cell rates after restricting that state to 64 and 128 cells.
Two short advances on the finest mesh estimate the changing outlet
area and the viscous pressure implied by smooth continuity.
[Verification results](verification-cases.md#manufactured-viscous-windkessel-outlet)

The [independent harmonic Windkessel reference](viscous-windkessel-reference.md)
checks the time-dependent total-pressure boundary and power balance.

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
