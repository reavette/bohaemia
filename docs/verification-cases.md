# Analytical and manufactured checks

## Pulse transit and reflection

The Python finite-volume solver starts from rest with α = 0.5 and Γ = 0.
The inlet prescribes only the forward characteristic and retains the
outgoing characteristic from the first cell. This admits the 600 Pa incident
pulse and lets the reflected wave leave through the inlet. The
[reference fixture](assets/pulse-reference.json) records the model inputs,
probe location, linear expectations and verification tolerances.

The time series at <var>x</var>/<var>L</var> = 0.60 uses linear interpolation
of area and flow between adjacent cell centres. The outlet series uses the
reconstructed boundary state. The pressure separation uses the
[reference impedance](elastic-pulse.md#eq-tube-impedance). Each extremum is measured within
15 ms of its expected peak. Subtracting the 10 ms inlet peak time estimates
the travel time without depending on a threshold for first arrival.

With 320 cells and a target Courant number of 0.5, the one-way transit to the
outlet is about 49.14 ms, against the linear value of 50 ms. The incident peak
at the probe is 571.8 Pa, compared with the 600 Pa input. Half, matched and
double outlet impedance give reflected probe peaks of −173.6, +3.2 and
+180.6 Pa, respectively. The corresponding linear predictions are −200, 0
and +200 Pa. Across all runs, the largest discrepancy between the change in
vessel volume and the integrated boundary fluxes is 2.29 × 10<sup>−19</sup> m³.

### Spatial and temporal refinement

The following runs use double outlet impedance. The spatial sweep holds the
target Courant number at 0.5. The temporal sweep holds the grid at 80 cells.

| Cells | Target Courant number | Largest step (ms) | Incident peak at probe (Pa) | Reflected peak at probe (Pa) |
| ---: | ---: | ---: | ---: | ---: |
| 40 | 0.500 | 0.6250 | 420.18 | +107.07 |
| 80 | 0.500 | 0.3125 | 492.65 | +135.88 |
| 160 | 0.500 | 0.1562 | 542.49 | +161.78 |
| 320 | 0.500 | 0.0781 | 571.78 | +180.59 |
| 80 | 0.250 | 0.1562 | 454.10 | +119.39 |
| 80 | 0.125 | 0.0781 | 437.65 | +113.06 |

The first-order Rusanov flux reduces to upwinding for each characteristic
linearised about rest. The leading numerical diffusion scales with cell
width and with one minus the Courant number
([LeVeque, 2002, section 8.6](references.md#leveque-2002)). Refining the grid at
fixed Courant number reduces peak attenuation. At 80 cells, reducing the
time step increases the diffusion of the fully discrete scheme. The two
runs with a maximum step of 0.0781 ms show the effect of spatial resolution
at the same maximum time step.

## Tapered equilibrium and smooth transport

The third-order equilibrium check starts with zero flow in a tapered vessel
at 10 or 14 kPa and couples it to a Windkessel. Both the square-root and
exponential wall laws preserve the cell areas and the imposed pressure
at the probes to floating-point accuracy. A separate smooth travelling-wave
test and a manufactured area profile check third-order spatial convergence
in uniform and tapered vessels.

## Wall viscosity

The verification tube is 0.3 m long with a reference radius of 0.01 m,
reference wave speed of 6 m/s and density of 1060 kg/m³. At Γ = 2 × 10<sup>4</sup>
Pa·s/m, the predicted amplitude ratio at 0.09 s is 0.192 and the phase shift
relative to the elastic control is −0.246 rad. The errors decrease from
32 to 64 to 128 cells. The finest-grid tolerances are 0.02 for the amplitude
ratio and 0.02 rad for the phase shift, at both α = 0.5 and α = 1.5.

This test uses the [linear harmonic prediction](viscoelastic-wall.md#eq-wall-harmonic-transfer).
Manufactured checks also compare the third-order diffusion rates in uniform
and tapered vessels with the cell integrals of a smooth reference solution.
### Fixed-area dissipation and vessel ends

For frozen area and zero viscous pressure at the ends, the continuum
kinetic-power contribution is −∫ Γ (∂Q/∂x)² / √A dx. The numerical
study uses a 0.2 m vessel with inlet area 100 mm², Γ = 1000 Pa·s/m and
50 mL/s baseline flow. The tapered outlet area is 65% of the inlet area.

Before the repair, the nine-cell taper gave +2.95 × 10⁻¹² W of
reconstructed power for the −10⁻⁹ m³/s cosine perturbation. Its
baseline-flow contribution was +5.67 × 10⁻¹² W. The
[weighted spline operator](numerical-sources.md#kelvinvoigt-diffusion)
now gives −2.722573 × 10⁻¹² W for the same case, against
−2.722572 × 10⁻¹² W from the analytical gradient. The baseline-flow
contribution is below the roundoff criterion for both signs of the
tested perturbations. This includes the smallest perturbation of
10⁻¹¹ m³/s and the 3- and 4-cell controls.

Constant flow gives zero viscous rate. Both endpoint pressure values are
zero, and the inward pressure errors and end-cell rate errors decrease
on refinement for the uniform and tapered vessels.

### Harmonic propagation and ventricular coupling

The independent linear harmonic calculation uses the same impedance
boundary and a viscosity that vanishes at the ends. Across the 16, 32
and 64 cell runs, the maximum relative amplitude error and maximum
phase error both decrease for each geometry. On 64 cells, the maximum
relative amplitude errors are 1.09 × 10⁻⁵ for the uniform tube and
1.16 × 10⁻⁵ for the taper. The maximum phase errors are about
1.5 × 10⁻⁵ rad. The last two periods agree in complex amplitude to
within 3.7 × 10⁻⁵ relative.

For the coupled case at Γ = 20 Pa·s/m, the 0.120–0.145 s window contains
no valve events. Halving the CFL on the 64-cell grid changes the traces
by at most 0.11% of the 32-to-64-cell difference in the corresponding
quantity. The largest reported volume residual is below 5 × 10⁻¹⁹ m³.

| Quantity | Observed temporal order, finest pair | Observed spatial order, finest pair |
| --- | ---: | ---: |
| Aortic root pressure | 2.84 | 2.43 |
| Aortic root flow | 2.82 | 2.43 |
| Ventricular volume | 2.84 | 2.28 |

The report uses an error-reduction factor of six as its convergence
threshold. The finest temporal pair meets it for all three quantities.
The finest spatial pair falls short for all three quantities in the
cold-start study.

The matched 32/64/128-cell restart separates convergence during the
comparison window from differences in the earlier beat. The elastic
control gives observed orders of 2.86, 2.88 and 2.90 for root pressure,
root flow and ventricular volume. With wall viscosity the corresponding
orders are 1.68, 2.73 and 4.19. The finest half-CFL difference stays
below 1% of the finest mesh-pair difference for each quantity in both
groups. The viscous root-pressure shortfall is tracked in [#139](https://github.com/reavette/bohaemia/issues/139).
[Reproduce the study](reproduce-benchmarks.md#kelvinvoigt-wall-viscosity)

### Aortic-root pressure through 256 cells

Repeating the matched-restart comparison on 32, 64, 128 and 256 cells
kept the finest half-CFL differences below one tenth of the final mesh
differences. The coupled windows were switch-free and their volume
residuals stayed below 2 × 10⁻¹⁹ m³.

| Pressure probe | Elastic observed order | Viscous observed order |
| --- | ---: | ---: |
| Aortic root | 2.87 | −0.32 |
| 2 mm from the root | 2.84 | 2.07 |
| 8 mm from the root | 2.70 | 3.19 |
| Aortic midpoint | 2.90 | 1.03 |

The viscous root pressure differences were 0.0172 Pa RMS on the 64-to-128
pair and 0.0215 Pa RMS on the 128-to-256 pair. Halving CFL on 256 cells
changed root pressure by 0.0000121 Pa RMS. At the root, recovering
pressure from the restricted fine snapshots contributed 0.740 Pa RMS,
and evolving the coarser state contributed 0.741 Pa RMS. Their signed
values largely cancelled. At 8 mm, the evolution difference was
0.00828 Pa RMS and the recovery difference was 0.000184 Pa RMS.

The prescribed-flow control passed its fine-grid replay check. Its root
pressure was 0.000103 Pa RMS from the fine coupled solution, below the
0.00215 Pa limit. The prescribed-flow root difference still grew on the
last pair, with observed order −0.16. This places the remaining
discrepancy in the viscous arterial and boundary calculation shared by
both inlet conditions. The individual term responsible remains unisolated.
[Reproduce the root study](reproduce-benchmarks.md#matched-aortic-root-pressure-study) ·
[Issue #139](https://github.com/reavette/bohaemia/issues/139)

### Viscous restart transients and local rates

At Γ = 20 Pa·s/m, restarting from restricted 256-cell averages
produced a pressure difference that travelled from the outlet toward
the aortic root. On the 128-to-256 comparison, the largest absolute
differences within 2 ms of the expected arrival times occurred at the
following phases. The reference wave speed is 6 m/s.

| Restart (ms) | Outlet peak (ms) | Midpoint peak (ms) | Aortic-root peak (ms) |
| ---: | ---: | ---: | ---: |
| 120 | 120.00 | 132.75 | 145.25 |
| 115 | 115.00 | 127.75 | 140.50 |

At the 120 ms restart, the outlet pressure difference was −0.712 Pa
and the arriving root peak was +0.0395 Pa. Independent warm-up
reduced the outlet difference at 120 ms to −0.00137 Pa and kept the
root difference within 0.00089 Pa over the same arrival search
window. The 64-cell simulation stopped at 145 ms had the same
snapshot and recorded trace prefix as the run continued to 155 ms.

With the matched 120 ms restart, the first and last of the original
17 samples account for 99.86% of the squared root difference on the
finest mesh pair. The denser clock still resolves part of the arriving
pulse after omitting the two endpoints. Observed orders use the
64-to-128 and 128-to-256 RMS differences over 120–145 ms.

| Warm-up and samples | Aortic-root pressure order | Midpoint pressure order |
| --- | ---: | ---: |
| Matched, original 17 samples | −0.32 | 1.03 |
| Matched, original interior samples | 3.14 | 1.02 |
| Matched, 0.25 ms interior samples | 1.53 | 1.25 |
| Independent, 0.25 ms interior samples | 2.43 | 2.49 |

Independent warm-up recovers most of the lost midpoint order. Root
and midpoint orders still fall short of the 2.585 verification
threshold on these meshes. All windows passed the half-CFL and
valve-event checks. Volume residuals stayed below 1.6 × 10⁻¹⁹ m³.

The frozen 256-cell phases show large end-cell rate differences after
restriction. At 120 ms, the 128-cell peak transport and viscous flow
rate differences near the outlet were 7.67 × 10⁻⁴ and 7.42 × 10⁻⁴ m³/s².
Both increased from the 64-cell comparison, while the corresponding
interior peaks fell below 6 × 10⁻⁷ m³/s². At 132.5 and 145 ms the
largest flow rate differences were near the inlet. The differences
involve both transport and viscosity. The study leaves the cause of
the residual convergence shortfall unresolved.
[Reproduce the transient study](reproduce-benchmarks.md#viscous-restart-transients-and-local-rates) ·
[Issue #143](https://github.com/reavette/bohaemia/issues/143)

### Manufactured viscous Windkessel outlet

The smooth polynomial profiles give exact cell averages, outlet
states and instantaneous rates. With zero outlet flow gradient, the
resolved pressure errors on 64, 128 and 256 cells were
0.00425, 0.000531 and 0.0000664 Pa. The error decreased by a factor of
eight per refinement, and supplying the exact trace recovered the
reference to roundoff. Last-cell transport rate errors decreased by
a factor of four. The viscous rate was exact to roundoff for this
profile.

The second profile has an exact outlet viscous pressure of −1.117 Pa.
Its reference satisfies the Windkessel law with total pressure.
The existing elastic-pressure solve gave an elastic pressure error
of −0.556 Pa even with the exact outgoing state. Supplying the exact
viscous pressure as an offset to that solve recovered the reference
area and flow to roundoff. The boundary-law contribution to the
last-cell transport rate error doubled with each refinement, as the
same flux difference acts over half the cell length. The viscous
rate error also doubled at the last cell with the zero-gradient
diffusion closure.

On the evolved 0.120 s phase, replacing just the coarse outlet
transport flux with the 256-cell flux reduced the magnitude of the
128-cell last-cell area rate discrepancy by 91% and the transport
flow rate discrepancy by 95%. This frozen comparison also retains
the separately measured viscous rate discrepancy.

At that evolved outlet, advances of 1 and 0.5 µs each gave an area
rate of approximately 0.003225 m²/s. For a common smooth trace,
continuity gives P<sub>v</sub> = Γ (∂A/∂t) / √A.
The measured area rate implies +1.79 Pa of viscous pressure, while
the diffusion closure imposes zero. A smooth trace with Γ > 0 and
zero viscous pressure requires constant boundary area. These
controls identify the compatibility issue to address when deriving
the coupled viscous boundary. They provide an instantaneous reference
for testing a future closure.
[Reproduce the outlet study](reproduce-benchmarks.md#manufactured-viscous-windkessel-outlet) ·
[Issue #145](https://github.com/reavette/bohaemia/issues/145) ·
[Boundary derivation #6](https://github.com/reavette/bohaemia/issues/6)

## Wave intensity

The cases use ρ = 1,060 kg/m³, <var>c</var> = 6 m/s and
<var>D</var> = 0.020 m. The increments refer to one common sampling interval
of 5 ms. Both cases use Δ<var>P</var> = 636 Pa. The local elastic relation
then gives Δ<var>D</var> ≈ 0.000166667 m.

A forward compression has Δ<var>U</var> = +0.10 m/s. It gives forward
pressure-based intensity +63.6 W/m² and forward diameter-based intensity
approximately +1.66667 × 10⁻⁵ m²/s. Both backward components are zero.

A backward compression has Δ<var>U</var> = −0.10 m/s. It gives backward
pressure-based intensity −63.6 W/m² and backward diameter-based intensity
approximately −1.66667 × 10⁻⁵ m²/s. Both forward components are zero.

## Fixed-volume chamber

The Python model evaluates pressure and the local pressure–volume slope
at any specified time and volume. `DoubleHillActivation` repeats the beat
with period <var>T</var>. For continuity across the beat boundary, the
implementation subtracts the end-of-beat value of the falling Hill factor
from that factor before multiplication and normalisation. The corrected
product starts and ends at zero and reaches one at its normalised peak.

The baseline uses the high-contractility chamber parameters of
Pagoulatou et al. and the human activation shape factors of Stergiopulos
et al. The heart rate is 70 beats per minute and the fixed reference volume
is 97 mL. The example converts the published values to SI.
([Pagoulatou et al., 2021, Table 1](references.md#pagoulatou-et-al-2021) ·
[Stergiopulos et al., 1996, Table 1](references.md#stergiopulos-et-al-1996)).

```python
from bohaemia.heart import DoubleHillActivation, LeftVentricle

period = 60 / 70
pa_per_mmhg = 133.322
m3_per_ml = 1e-6

activation = DoubleHillActivation(
    period=period,
    rise_time=0.303 * period,
    decay_time=0.508 * period,
    rise_exponent=1.32,
    decay_exponent=21.9,
)
ventricle = LeftVentricle(
    activation=activation,
    end_systolic_elastance=3.0 * pa_per_mmhg / m3_per_ml,
    dead_volume=-2.0 * m3_per_ml,
    passive_pressure_scale=2.3 * pa_per_mmhg,
    passive_stiffness=0.013 / m3_per_ml,
)
reference_volume = 97 * m3_per_ml
diastolic_pressure = ventricle.pressure(0.0, reference_volume)
peak_pressure = ventricle.pressure(activation.peak_time, reference_volume)
```

At fixed volume the chamber starts at approximately 8.12 mmHg, reaches
297 mmHg at peak activation near 0.367 s and returns to the initial
pressure. Holding volume fixed tests the constitutive law under
isovolumic conditions. Increasing the activation decay time delays
relaxation and preserves the passive pressure–volume curve.

## Lumped heart and load

The first-order verification uses the fixed-volume check’s chamber parameters, with
an initial volume of 97 mL and initial capacitor pressure of 10,000 Pa.
Both valves start sealed at zero flow. The filling pressure is 1,600 Pa
and the distal pressure is 0 Pa, all relative to a common datum. The load
has proximal resistance 5.3 × 10<sup>6</sup> Pa·s/m³, distal resistance
1.57 × 10<sup>8</sup> Pa·s/m³ and compliance 6.6 × 10<sup>−9</sup> m³/Pa.
The ideal valve resistances are both 3 × 10<sup>6</sup> Pa·s/m³. The dynamic
valves use sealed areas of zero, maximum mitral and aortic areas of
5.0 and 3.5 cm², effective lengths of 0.01 m, density 1,060 kg/m³ and
opening and closure coefficients of 0.12 Pa⁻¹·s⁻¹.

The ideal valves give constant volume whenever both valves are closed.
At a 2 ms timestep, the net mitral and aortic volumes agree within
0.01 mL in both models by beat 20. The dynamic valve transfers about
80.67 mL per beat at that point and the ideal valve about 73.56 mL.

Opening and closure times for the dynamic valves are measured at the
upward and downward crossings of ζ = 0.5. On the 0.25 ms reference
grid, the first-beat aortic crossings are approximately 70.54 and
404.75 ms and the mitral crossings are 511.22 and 777.18 ms. The timing
errors decrease at 4, 2 and 1 ms timesteps, with all crossings within
2 ms of the reference at the finest of those three steps.

## Coupled root

In the single-tube reflection case, the reference tube is 0.3 m long
with an elastic wave speed of 6 m/s. Doubling the matched terminal
impedance produces a positive returning pressure wave. With the same
chamber and filling parameters, its effect at the inlet is detected
about 92 ms after ejection onset, within 25 ms of the 100 ms linear
round-trip time. The additional returning pressure reduces the ejection
flow while the aortic valve is open.

A separate run with a Windkessel terminal replays the coupled aortic
flow through a prescribed inlet using the original step-start times.
Both runs start with the same arterial and capacitor states. The three
arterial probes agree to within 10<sup>−5</sup> Pa and 10<sup>−9</sup>
m/s, and the time grids agree to within 10<sup>−12</sup> s. These
tolerances apply to replay on the original times with the flow held
constant over each step.

## Valve timing and volume conservation

A manufactured mitral pressure crossing checks opening at 0 or 20 ms and
closure at 40 ms across several output cadences. Prescribed-flow and
ventricular cases check the arterial, chamber, Windkessel and whole-network
volume budgets in each order using accepted fluxes. Separate inlet, outlet
and junction tests cover the component boundary relations.

```sh
task test -- tests/test_pulse_reference.py tests/test_third_order.py tests/test_wall_viscosity.py tests/test_left_ventricle.py tests/test_lumped_heart.py tests/test_ventricular_inlet.py tests/test_high_order_coupling.py tests/test_case_results.py tests/test_junctions.py tests/test_windkessel.py
```
