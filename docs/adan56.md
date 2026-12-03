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

## Third-order comparison

For the third-order comparison, all vessels used at least three cells.
The first-order control used the same cell counts and input as the
third-order 10 mm case. Both ran eight beats at CFL 0.8 and recorded the
waveforms every 5 ms. Third order reduced pressure and flow RMS error
at all 12 probes. The largest RMS error fell from 193.1 to 21.1 Pa in
pressure and from 4.48 to 0.75 mL/s in flow. The 20 mm third-order run
gave corresponding maxima of 25.1 Pa and 0.92 mL/s.

Refining the third-order grid from 20 to 10 mm changed the final-beat
waveforms by up to 17.9 Pa and 0.75 mL/s RMS. On the 10 mm grid, lowering
CFL from 0.8 to 0.4 changed the final beat by at most 0.0033 Pa and
0.000091 mL/s RMS. The last two beats differed by at most 10.6 Pa and
0.040 mL/s RMS in the third-order runs, within the periodicity limits
used above.

## Historical mesh refinement

The third-order baseline uses the solver at
[commit 73be5a7](https://github.com/reavette/bohaemia/commit/73be5a726b6dc239ed481291a66dd692b5781aa7),
before the tapered equilibrium and reconstructed-face CFL changes.
The entries below are maxima across the 12 sites, calculated separately
for pressure and flow. Each run used CFL 0.8 and an output interval of
5 ms. The eighth simulated beat is aligned by phase with the tenth
published beat.

| Maximum cell width (mm) | Cells | Pressure RMS error (Pa) | Flow RMS error (mL/s) |
| ---: | ---: | ---: | ---: |
| 20 | 557 | 25.08 | 0.923 |
| 10 | 987 | 21.09 | 0.753 |
| 5 | 1,857 | 21.89 | 0.774 |

The largest difference between successive computed meshes fell from
17.90 Pa and 0.748 mL/s for the 20–10 mm pair to 5.91 Pa and
0.282 mL/s for the 10–5 mm pair. The 10 mm run gave the smallest
worst-site errors against the published reference. On the 5 mm mesh,
the last two beats differed by up to 10.53 Pa and 0.0392 mL/s RMS,
within the specified periodicity limits. That remaining beat-to-beat
variation is relevant to the pressure comparison.

<figure>
  <a href="assets/adan56-aortic-arch-mesh-study.webp">
    <img src="assets/adan56-aortic-arch-mesh-study.webp" alt="Aortic arch pressure and flow overlaid with the published traces, with separate error panels for the three meshes." />
  </a>
  <figcaption>The error panels show simulation minus published finite-volume values. Select the figure to view it at full resolution.</figcaption>
</figure>

The [recorded study](https://github.com/reavette/bohaemia/issues/95#issuecomment-7389749871)
gives the run time and comparison metrics.

## Reproducing the runs

See the [ADAN56 recipe](reproduce-benchmarks.md#adan56) for case generation, reference inputs and comparison commands.
