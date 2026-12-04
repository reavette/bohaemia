# Coupled cardiac waveform benchmark

The benchmark compares a healthy reference case and a reduced-contractility
case at the same cardiac output. It establishes a periodic waveform reference
for the coupled Python solver before the Rust port. The physiological comparison
uses the pressure–volume loops and proximal aortic waveforms of
Pagoulatou et al. ([2021, Tables 1–2 and Figs. 1 and 3](references.md#pagoulatou-et-al-2021)).

## Common load and case parameters

Both cases use a heart rate of 70 beats/min, a passive pressure scale of
2.3 mmHg and a passive stiffness of 0.013 mL⁻¹. The two systolic relations
use the published elastances and volume intercepts. End-diastolic pressure
and volume describe the achieved ventricular preload. The benchmark
prescribes a constant *atrial* pressure in each case and adjusts it to
deliver approximately 65 mL of net aortic flow per beat.

| Parameter | Normal | Reduced contractility |
| --- | ---: | ---: |
| End-systolic elastance (mmHg/mL) | 3.0 | 1.0 |
| Systolic volume intercept (mL) | −2 | −60 |
| Published end-diastolic pressure (mmHg) | 8.2 | 11.0 |
| Published end-diastolic volume (mL) | 97 | 120 |
| Prescribed BoHaemia atrial pressure (Pa) | 1,173 | 1,541 |

The published circulation uses a 103-artery tree. BoHaemia uses one uniform
strain-stiffening tube with zero wall viscosity and a single three-element
Windkessel. The tube length of 0.1488 m and reference area of 11.93 cm²
give the published reference arterial compliance of 0.62 mL/mmHg and
characteristic impedance of 0.04 mmHg·s/mL at a reference wave speed of
6 m/s and density of 1,060 kg/m³. The Windkessel contributes 0.26 mL/mmHg
and uses proximal and distal resistances of 0.04 and 1.18 mmHg·s/mL,
respectively. The model uses 10 kPa as the tube reference pressure and
0 Pa as the outlet distal pressure relative to the same datum.

The [ventricle and valves](ventricular-inflow.md#coupled-root-verification)
use BoHaemia’s normalised periodic double-Hill activation, dynamic valves
and prescribed atrial pressure. This comparison addresses cardiac output,
loop geometry, ejection and proximal wave timing. Peripheral pressure
amplification and site-specific reflections require a distributed arterial
tree. The local reference impedance sets the tube geometry. The impedance
estimated from the simulated inlet waveform for pressure separation depends
on the response of the entire coupled model.

## Waveform comparison

The stroke volume derived from the loop is the difference between the
maximum and minimum ventricular volumes. Net aortic volume is the integral
of signed aortic flow over the beat. Their difference in this model reflects
the valve flows during closure and the overlap of mitral and aortic flow.
End-diastolic pressure is sampled at maximum ventricular volume. Ejection
duration runs from the upward to the downward crossing of +1 mL/s at the
aortic root. All peak delays are measured from that upward crossing.

| Measure | Published normal | BoHaemia normal | Published reduced | BoHaemia reduced |
| --- | ---: | ---: | ---: | ---: |
| End-diastolic volume (mL) | 97 | 108.2 | 120 | 129.2 |
| End-systolic volume (mL) | 32 | 34.6 | 55 | 54.2 |
| End-diastolic pressure (mmHg) | 8.2 | 9.4 | 11.0 | 12.3 |
| Peak ventricular pressure (mmHg) | 113.6 | 114.4 | 119.7 | 115.8 |
| Loop-derived stroke volume (mL) | 65 | 73.6 | 65 | 75.0 |
| Net aortic volume (mL) | ≈65 | 64.92 | ≈65 | 64.99 |
| Ejection duration (ms) | ≈300 | 325 | ≈270 | 296 |
| Peak aortic flow (mL/s) | 453 | 659 | 359 | 511 |
| Time to peak aortic flow (ms) | 60 | 52 | 70 | 61 |
| Time to peak ventricular pressure (ms) | 140 | 240 | 230 | 258 |
| Time to peak forward aortic pressure (ms) | 120 | 163 | 230 | 250 |

Published end-systolic volumes are derived from Table 1. The duration
estimates come from visual readings of the onset and return to zero in
Fig. 3C, with a resolution of about 20 ms. The published comparison uses
summary values and figure morphology because the article provides plots
of the waveforms. Numerical waveform tolerances apply to the BoHaemia
refinement and restart comparisons below.

In both studies, reduced contractility shifts the pressure–volume loop
towards larger volumes and delays the aortic flow and forward pressure
peaks. The BoHaemia loops extend to larger filling volumes and the aortic
flow peaks are higher. These discrepancies are larger than the observed
timestep errors at fixed spatial resolution.

Pressure-wave separation follows the paper’s definition
<var>P</var><sub>+</sub> = (<var>P</var> + <var>Z</var><sub>c</sub><var>Q</var>)/2,
where <var>Z</var><sub>c</sub> is the mean magnitude of root input impedance
over harmonics 3–9. The peak is measured within the ejection interval on
the synchronised sample grid. The [forward wave intensity](wave-intensity.md#eq-wi-separate-pu)
uses pressure and velocity *increments* and local elastic wave speed.
It measures directional energy flux per unit area per time squared when
computed with rates. Its peaks describe different features of the beat.

## Periodicity, refinement and Rust reference

The eight-cell tube stays fixed as the CFL number decreases from 0.6 to
0.3 and 0.15. The first run advances ten cycles from the cold state, then
each refinement settles for five further cycles. For each measured cycle,
the ventricular volume and outlet capacitor pressure close within 0.01 mL
and 1 Pa. The valve openings close within 0.001 and the valve flows within
0.1 mL/s. These are differences between the states at the start and end of
the same beat, at the same activation phase.

At CFL 0.3, the phase-aligned root-flow and pressure–volume traces are
compared with the CFL 0.15 run. The acceptance limits are 2 mL/s RMS in
flow, 0.15 mL RMS in ventricular volume and 0.2 mmHg RMS in ventricular
pressure. The corresponding limits for loop-derived stroke volume, net
aortic volume and ejection duration are 0.1 mL, 0.2 mL and 1 ms. The
largest observed RMS differences at CFL 0.3 are 1.37 mL/s, 0.081 mL and
0.109 mmHg, respectively. The fixture records both coarser settings for
each case. The comparison holds the spatial resolution fixed.

The [input file](assets/cardiac-benchmark.json) gives parameters, units
and numerical limits. The [trace fixture](assets/cardiac-benchmark-traces.json)
gives the cold and periodic restart states, including cell area and flow,
ventricular volume, valve opening and flow, and capacitor pressure. Restart
fields and waveform columns use SI. Valve opening and closure events are
the two crossings of an opening fraction of 0.5, timed separately from
the aortic flow threshold. The synchronised columns span 160 equal phase
intervals of about 5.36 ms. At accepted step times, aortic pressure and velocity come from
the boundary state associated with the aortic flow used over that step.
The solver states and these boundary values are interpolated to the common
phase grid. The intensity at each sample uses the preceding interval,
with the last interval also used at phase zero.

```sh
task benchmark:cardiac -- --accuracy-order 1
task test -- tests/test_cardiac_benchmark.py
```

The default benchmark task writes third-order traces to
`build/cardiac-benchmark-results.json`. The optional `--wall-gamma`
argument sets the Kelvin–Voigt coefficient in Pa·s/m for a coupled
viscoelastic run, and `--output` selects the result file.
