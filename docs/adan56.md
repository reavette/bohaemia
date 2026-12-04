# ADAN56 benchmark

ADAN56 tests wave transmission through an arterial network with taper,
distributed friction, lossless junctions and three-element Windkessel
outlets. The benchmark compares BoHaemia’s periodic pressure and flow
waveforms with the finite-volume solution of
[Boileau et al. (2015, §4.6)](references.md#boileau-et-al-2015).

## Published setup

The narrative in §4.6 describes 61 segments. The accompanying `mesh.txt`
enumerates 77 computational segments and 31 terminal Windkessels. The
case uses that mesh directly and takes the vessel names and probe ordering
from the supplement. The source is version 1 of the CC0 dataset.
[Boileau et al., benchmark 6](references.md#boileau-et-al-2015)

The case uses the [square-root wall law](network-cases.md#eq-case-square-root),
reference pressure of 10 kPa, blood density of 1,040 kg/m³, dynamic
viscosity of 4 mPa·s and a parabolic velocity profile. Young’s modulus
is 225 kPa. Equation (17) of the paper gives wall thickness from the local
reference radius. The importer evaluates it at both ends and computes
the corresponding reference wave speeds. The solver interpolates those
speeds and reference areas linearly between the ends. The inlet waveform
interpolates the published knots linearly and repeats every second. The
vessels start at 10 kPa with zero flow. The Windkessel capacitors also
start at 10 kPa and discharge towards a distal pressure of zero.

## Waveform comparison

The published finite-volume traces use the 12 sites shown in Figs. 11–14.
The benchmark retains every fifth sample from 9.000 to 9.995 s and
expresses the values in SI. The two BoHaemia runs each advance eight beats
at CFL 0.8. Their maximum cell widths are 20 and 10 mm. Each vessel has
an odd number of cells, so each midpoint probe coincides with a cell
centre. The comparison aligns both datasets by phase, using the eighth
BoHaemia beat and the tenth published beat.

| Midpoint | Pressure RMS error (Pa) | Flow RMS error (mL/s) |
| --- | ---: | ---: |
| Aortic arch I | 38.4 | 3.59 |
| Thoracic aorta III | 43.8 | 4.13 |
| Abdominal aorta V | 72.8 | 2.23 |
| Right radial artery | 67.3 | 0.070 |
| Right femoral artery II | 122.4 | 0.642 |
| Right anterior tibial artery | 168.4 | 0.108 |

The errors are for the 10 mm grid. Pressure and flow RMS errors decreased
at all 12 sites when the grid was refined. The largest changes between
the coarse and fine final beats were 140 Pa and 3.05 mL/s. On the 20 mm
grid, halving the CFL number from 0.8 to 0.4 changed the first-beat
waveforms by at most 20.1 Pa and 0.417 mL/s RMS. That calculation uses
the same cold initial state for both timesteps.

The fine-grid regression limits are 200 Pa and 5 mL/s RMS against the
published traces. Between the last two fine-grid beats, the pressure and
flow RMS differences stay within 15 Pa and 0.05 mL/s at all probes. The
fine-grid arterial volume balance leaves a residual of about
1.2 × 10<sup>−15</sup> m³ across all eight beats. The
[verification fixture](assets/adan56-verification.json) records the errors,
peak timing, conservation and all 12 fine-grid traces for Rust parity.

## Reproducing the runs

The [fine-grid case](assets/adan56-case.json) runs through the standard case
entry point. The [FVM reference](assets/adan56-fvm-reference.json) contains
the source pressure and flow traces used for comparison.

```sh
task benchmark:adan56 -- case build/adan56-coarse.json --maximum-cell-width-m 0.02
task case:run -- examples/adan56.json --output build/adan56-fine-results.json --sample-intervals 1280
task case:run -- build/adan56-coarse.json --output build/adan56-coarse-results.json --sample-intervals 1280
task benchmark:adan56 -- case build/adan56-lower-cfl.json --maximum-cell-width-m 0.02 --cfl 0.4 --duration-s 1
task case:run -- build/adan56-lower-cfl.json --output build/adan56-lower-cfl-results.json --sample-intervals 160
task benchmark:adan56 -- compare build/adan56-coarse-results.json build/adan56-fine-results.json build/adan56-lower-cfl-results.json build/adan56-verification.json
```

The `reference` subcommand regenerates the FVM fixture from
`Benchmark6_ADAN56.zip`. It verifies the archive’s SHA-256 digest before
extracting the two waveform columns for each probe.

```sh
task benchmark:adan56 -- reference Benchmark6_ADAN56.zip build/adan56-fvm-reference.json
```
