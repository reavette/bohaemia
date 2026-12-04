# Ventricular inflow

The left ventricle provides a pressure-driven inlet to the arterial
network. Ventricular pressure depends on chamber volume and activation.
The pressure difference across the aortic valve couples this chamber
state to the pressure wave returning from the arterial system.

## Chamber pressure and activation

The Pagoulatou model blends an end-systolic pressure–volume relation
with an end-diastolic relation. The dimensionless activation
<var>e</var> rises from zero towards one during contraction and falls
during relaxation
([Pagoulatou et al., 2021, Methods and S1 Appendix](references.md#pagoulatou-et-al-2021)).

<div class="docs-equation">
  <div class="equation-row" id="eq-lv-pressure">
    <math display="block">
      <msub><mi>P</mi><mi mathvariant="normal">LV</mi></msub><mo>=</mo>
      <mi>e</mi><msub><mi>P</mi><mi mathvariant="normal">es</mi></msub>
      <mo>+</mo><mo stretchy="false">(</mo><mn>1</mn><mo>−</mo><mi>e</mi><mo stretchy="false">)</mo><msub><mi>P</mi><mi mathvariant="normal">ed</mi></msub>
    </math>
    <a class="equation-label" href="#eq-lv-pressure" aria-label="Equation 1">(1)</a>
  </div>
  <div class="equation-row" id="eq-lv-relations">
    <math display="block">
      <msub><mi>P</mi><mi mathvariant="normal">es</mi></msub><mo>=</mo>
      <msub><mi>E</mi><mi mathvariant="normal">es</mi></msub><mo stretchy="false">(</mo><mi>V</mi><mo>−</mo><msub><mi>V</mi><mi mathvariant="normal">d</mi></msub><mo stretchy="false">)</mo><mo>,</mo><mspace width="0.75em"/>
      <msub><mi>P</mi><mi mathvariant="normal">ed</mi></msub><mo>=</mo>
      <msub><mi>P</mi><mn>0</mn></msub><mi>exp</mi><mo stretchy="false">(</mo><mi>b</mi><mi>V</mi><mo stretchy="false">)</mo>
    </math>
    <a class="equation-label" href="#eq-lv-relations" aria-label="Equation 2">(2)</a>
  </div>
</div>

Volume <var>V</var> and the extrapolated zero-pressure volume
<var>V</var><sub>d</sub> use m³. End-systolic elastance
<var>E</var><sub>es</sub> has units of Pa/m³ and sets the slope of the
systolic relation. The passive pressure scale <var>P</var><sub>0</sub>
uses Pa. The passive stiffness coefficient <var>b</var> has units of
m⁻³ and gives a local passive slope of <var>bP</var><sub>ed</sub>.

In the published model, activation follows a normalised double-Hill
function. If <var>s</var> is time since activation onset, the rising and
falling factors use <var>g</var><sub>i</sub> =
(<var>s</var>/τ<sub>i</sub>)<sup><var>m</var><sub>i</sub></sup>.
The time scales τ<sub>i</sub> use seconds and the exponents
<var>m</var><sub>i</sub> are dimensionless
([Stergiopulos et al., 1996](references.md#stergiopulos-et-al-1996)).

<div class="docs-equation">
  <div class="equation-row" id="eq-lv-activation">
    <math display="block">
      <mi>e</mi><mo>=</mo><mfrac><mn>1</mn><msub><mi>f</mi><mi mathvariant="normal">max</mi></msub></mfrac>
      <mfrac><msub><mi>g</mi><mn>1</mn></msub><mrow><mn>1</mn><mo>+</mo><msub><mi>g</mi><mn>1</mn></msub></mrow></mfrac>
      <mfrac><mn>1</mn><mrow><mn>1</mn><mo>+</mo><msub><mi>g</mi><mn>2</mn></msub></mrow></mfrac>
    </math>
    <a class="equation-label" href="#eq-lv-activation" aria-label="Equation 3">(3)</a>
  </div>
</div>

The normalising factor <var>f</var><sub>max</sub> is the maximum of the
product of the two Hill factors over the beat. Contractility changes
the end-systolic slope. Relaxation timing changes the decline of activation.
Passive stiffness changes the relaxed pressure at a given volume.
These mechanisms can be varied separately in a model
([Kadry et al., 2020](references.md#kadry-et-al-2020)).

### Fixed-volume chamber verification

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

## Volume balance and valves

Positive mitral flow <var>Q</var><sub>m</sub> enters the chamber.
Positive aortic flow <var>Q</var><sub>a</sub> leaves it. For incompressible
blood, the rate of volume change is the difference between those flows,
in m³/s.

<div class="docs-equation">
  <div class="equation-row" id="eq-lv-volume">
    <math display="block">
      <mfrac><mrow><mo>d</mo><mi>V</mi></mrow><mrow><mo>d</mo><mi>t</mi></mrow></mfrac>
      <mo>=</mo><msub><mi>Q</mi><mi mathvariant="normal">m</mi></msub><mo>−</mo><msub><mi>Q</mi><mi mathvariant="normal">a</mi></msub>
    </math>
    <a class="equation-label" href="#eq-lv-volume" aria-label="Equation 4">(4)</a>
  </div>
</div>

The mitral pressure drop is <var>P</var><sub>LA</sub> −
<var>P</var><sub>LV</sub>. The aortic drop is
<var>P</var><sub>LV</sub> − <var>P</var><sub>a</sub>. All pressures use
the same datum. In a prescribed-filling experiment the left atrial
pressure <var>P</var><sub>LA</sub> is an input, specified as a constant
or a waveform. An ideal one-way valve with resistance <var>R</var>
provides a conservation reference.

<div class="docs-equation">
  <div class="equation-row" id="eq-lv-ideal-valve">
    <math display="block">
      <mi>Q</mi><mo>=</mo><mfrac>
        <mrow><mi>max</mi><mo stretchy="false">(</mo><mi>Δ</mi><mi>P</mi><mo>,</mo><mn>0</mn><mo stretchy="false">)</mo></mrow><mi>R</mi>
      </mfrac>
    </math>
    <a class="equation-label" href="#eq-lv-ideal-valve" aria-label="Equation 5">(5)</a>
  </div>
</div>

The resistance uses Pa·s/m³. Volume stays constant when both valves
are closed. In a periodic cycle, the integrated mitral inflow equals
the integrated aortic outflow.

A dynamic valve adds inertance and varies the effective opening area
with the transvalvular pressure difference. For an open or partially
open valve, the Mynard model relates pressure drop and signed flow as
follows ([Mynard et al., 2012](references.md#mynard-et-al-2012)).

<div class="docs-equation">
  <div class="equation-row" id="eq-lv-dynamic-valve">
    <math display="block">
      <mi>Δ</mi><mi>P</mi><mo>=</mo><mi>B</mi><mi>Q</mi><mo>|</mo><mi>Q</mi><mo>|</mo><mo>+</mo><mi>L</mi>
      <mfrac><mrow><mo>d</mo><mi>Q</mi></mrow><mrow><mo>d</mo><mi>t</mi></mrow></mfrac>
    </math>
    <a class="equation-label" href="#eq-lv-dynamic-valve" aria-label="Equation 6">(6)</a>
  </div>
  <div class="equation-row" id="eq-lv-valve-coefficients">
    <math display="block">
      <mi>B</mi><mo>=</mo><mfrac><mi>ρ</mi><mrow><mn>2</mn><msubsup><mi>A</mi><mi mathvariant="normal">eff</mi><mn>2</mn></msubsup></mrow></mfrac>
      <mo>,</mo><mspace width="0.75em"/>
      <mi>L</mi><mo>=</mo><mfrac><mrow><mi>ρ</mi><msub><mi>l</mi><mi mathvariant="normal">eff</mi></msub></mrow><msub><mi>A</mi><mi mathvariant="normal">eff</mi></msub></mfrac>
    </math>
    <a class="equation-label" href="#eq-lv-valve-coefficients" aria-label="Equation 7">(7)</a>
  </div>
</div>

The effective area <var>A</var><sub>eff</sub> is in m² and the
effective length <var>l</var><sub>eff</sub> is in m. The coefficients
<var>B</var> and <var>L</var> have units of Pa·s²/m⁶ and Pa·s²/m³,
respectively. Effective area varies linearly between its minimum and
maximum as the opening state ζ varies from zero to one. With zero
pressure thresholds, the rate of opening is
<var>K</var><sub>o</sub>(1 − ζ)Δ<var>P</var> for a positive drop.
The rate of change during closure is <var>K</var><sub>c</sub>ζΔ<var>P</var>
for a negative drop. Both rate coefficients use Pa⁻¹·s⁻¹. A fully
sealed valve has zero flow.

### Verification against a lumped arterial load

`LumpedLeftHeart` couples a `LeftVentricle` and two valves to a
[three-element Windkessel](windkessel.md#outlet-equations). The prescribed
atrial pressure supplies mitral filling. Aortic flow enters the Windkessel
and determines its proximal pressure drop and compliance pressure. The
mitral drop is atrial minus ventricular pressure, and the aortic drop is
ventricular minus load inlet pressure.

The default integrator evaluates atrial and ventricular pressures at
each Runge–Kutta stage. An ideal valve follows the instantaneous pressure
drop. For a Mynard valve, opening follows the pressure-driven rate and
flow is solved implicitly at each stage. The same time-integrated aortic
flow supplies the load and leaves the ventricle. Steps land on bracketed
valve transitions.

The first-order integrator holds atrial and ventricular pressure at
their values at the start of each step. The Windkessel gives an affine relation between the
end-of-step load inlet pressure and aortic flow. For the dynamic valve,
the solver evaluates the pressure drop at the previous flow and advances
the opening fraction analytically at that drop. It then uses the updated
area to solve the signed inertial flow equation by backward Euler. The
same step flows advance chamber volume in [Eq. (4)](#eq-lv-volume) and
charge the Windkessel. The coupled update is first-order in time.

The first-order verification below uses the fixed-volume chapter’s chamber parameters, with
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

```sh
task test -- -n 0 -q -s tests/test_lumped_heart.py
```

## Aortic characteristic coupling

The [returning characteristic](inlet-flow.md#eq-inlet-area) supplies
information from the aortic interior. The aortic boundary state must
satisfy that characteristic, the valve relation and the wall law at
the same time. The aortic valve flow equals <var>Au</var> at the inlet.

In the linear elastic limit about rest, the [inlet wave relations](inlet-flow.md#eq-inlet-wave-pressure)
give the aortic pressure for a given flow. Here
<var>P</var><sub>a,0</sub> is the reference aortic pressure,
<var>Z</var><sub>c</sub> is the aortic characteristic impedance and
<var>p</var><sub>−</sub> is the returning pressure perturbation.

<div class="docs-equation">
  <div class="equation-row" id="eq-lv-aortic-load">
    <math display="block">
      <msub><mi>P</mi><mi mathvariant="normal">a</mi></msub><mo>=</mo>
      <msub><mi>P</mi><mrow><mi mathvariant="normal">a</mi><mo>,</mo><mn>0</mn></mrow></msub>
      <mo>+</mo><msub><mi>Z</mi><mi mathvariant="normal">c</mi></msub><msub><mi>Q</mi><mi mathvariant="normal">a</mi></msub><mo>+</mo><mn>2</mn><msub><mi>p</mi><mo>−</mo></msub>
    </math>
    <a class="equation-label" href="#eq-lv-aortic-load" aria-label="Equation 8">(8)</a>
  </div>
</div>

At fixed chamber state and flow, a positive returning pressure increment
raises aortic pressure and reduces the pressure drop across the valve.
In a coupled model the flow and valve state respond to that change.

### Coupled root verification

`VentricularInlet` supplies the inlet condition for the 1D network.
Each step holds the atrial and ventricular pressures at their values at
the start of the step. The boundary solve preserves the outgoing elastic
characteristic and finds the area at which the wall pressure and valve
relation give the same signed flow. For a dynamic valve, a first solve
with the previous opening estimates the transvalvular pressure drop.
The opening advances at this drop, then a second solve uses the updated
opening and the backward-Euler inertial flow relation. The same aortic
flow leaves the ventricle and enters the first arterial cell.

Supply the initial chamber volume and valve states through
`initial_ventricular_states`, keyed by inlet node. The network snapshots
store these states in `ventricular_states` alongside the artery and
Windkessel states. Each snapshot after the initial one holds the valve
flows used over the step ending at that snapshot.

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

```sh
task test -- -n 0 -q -s tests/test_ventricular_inlet.py
```

## Interpreting model perturbations

Holding the atrial pressure waveform and arterial load fixed isolates
responses to changing one chamber parameter. Changing
<var>E</var><sub>es</sub> probes the systolic response. Changing
activation decay probes the timing of pressure relaxation. Changing
<var>b</var> probes the pressure required to fill the passive chamber.

A separate design can adjust the imposed filling conditions between
cases to match stroke volume. Pagoulatou and colleagues illustrate
this by comparing two systolic relations and adjusting preload.
The [coupled waveform benchmark](cardiac-benchmark.md) compares the
emitted pressure waves at matched net cardiac output
([Pagoulatou et al., 2021, Table 1](references.md#pagoulatou-et-al-2021)).

A closed circulation is needed to study how a chamber change
redistributes circulating volume or changes venous and atrial pressure.
Such a model couples systemic outflow back to ventricular filling
through the venous and pulmonary circulation. Simulated changes in
pressure, filling and ejection quantify how a specified heart failure
mechanism affects output and filling pressure under the stated assumptions
([Kadry et al., 2020](references.md#kadry-et-al-2020)).

## Illustrative cardiac cycle

The figure uses an analytical beat of 0.80 s with a prescribed
activation and prescribed valve flows. Activation rises with a cosine
ramp to 1 at 0.27 s, stays at 1 until 0.32 s and falls to zero at
0.58 s. The aortic and mitral flows are sine-squared pulses on
0.11–0.40 s and 0.56–0.80 s, respectively. Each transfers 60 mL.
Volume starts at 120 mL and follows [Eq. (4)](#eq-lv-volume).

The passive parameters are <var>P</var><sub>0</sub> = 2.3 mmHg and
<var>b</var> = 0.011 mL⁻¹
([Kadry et al., 2020, control values](references.md#kadry-et-al-2020)).
The illustrative choices are <var>E</var><sub>es</sub> = 1.6 mmHg/mL,
<var>V</var><sub>d</sub> = −2 mL and reference aortic area
<var>A</var><sub>0</sub> = 6 cm². The wave calculation uses
ρ = 1,060 kg/m³ and <var>c</var><sub>0</sub> = 6 m/s. The curves are
computed in SI and displayed in mL and mmHg.

The forward wave intensity follows from [wave intensity separation](wave-intensity.md#eq-wi-separate-pu)
for a forward wave at a matched aortic reference. The illustrative
aortic velocity is <var>Q</var><sub>a</sub>/<var>A</var><sub>0</sub>.
Acceleration gives a forward compression wave. Deceleration gives a
forward expansion wave. Each produces a positive lobe in the
rate-based intensity.

<div class="docs-equation">
  <div class="equation-row" id="eq-lv-forward-intensity">
    <math display="block">
      <msub><mi>I</mi><mo>+</mo></msub><mo>=</mo><mi>ρ</mi><msub><mi>c</mi><mn>0</mn></msub>
      <msup><mrow><mo>(</mo><mfrac><mn>1</mn><msub><mi>A</mi><mn>0</mn></msub></mfrac>
        <mfrac><mrow><mo>d</mo><msub><mi>Q</mi><mi mathvariant="normal">a</mi></msub></mrow><mrow><mo>d</mo><mi>t</mi></mrow></mfrac><mo>)</mo></mrow><mn>2</mn></msup>
    </math>
    <a class="equation-label" href="#eq-lv-forward-intensity" aria-label="Equation 9">(9)</a>
  </div>
</div>

<figure class="pulse-experiment" data-ventricle-experiment>
  <div class="pulse-panel cardiac-panel">
    <div class="cardiac-plots">
      <section aria-labelledby="cardiac-pv-heading">
        <h3 id="cardiac-pv-heading">Pressure–volume loop</h3>
        <svg class="cardiac-plot" viewBox="0 0 365 238" role="img" aria-labelledby="cardiac-pv-heading" aria-describedby="cardiac-pv-desc">
          <desc id="cardiac-pv-desc">Left ventricular volume starts at 120 millilitres, decreases to 60 millilitres during ejection and returns to 120 during filling. The opening and closure marks show the ends of ejection.</desc>
          <path class="cardiac-grid" d="M63 37 H338 M63 112.5 H338 M124.11 37 V188 M215.78 37 V188 M307.44 37 V188" />
          <path class="pulse-axis" d="M63 37 V188 H338" />
          <text x="63" y="21">LV pressure (mmHg)</text>
          <text x="55" y="42" text-anchor="end">160</text>
          <text x="55" y="117.5" text-anchor="end">80</text>
          <text x="55" y="193" text-anchor="end">0</text>
          <path class="cardiac-pv-line" data-ventricle-pv-path d="M307.44 179.87 L307.44 179.28 L307.44 177.50 L307.44 174.56 L307.44 170.51 L307.44 165.39 L307.44 159.28 L307.44 152.25 L307.44 144.41 L307.44 135.85 L307.44 126.70 L307.44 117.08 L307.40 107.13 L307.05 97.04 L306.14 87.07 L304.40 77.46 L301.61 68.49 L297.63 60.42 L292.33 53.51 L285.66 47.97 L277.65 43.95 L268.38 41.55 L257.97 40.81 L246.63 41.69 L234.58 44.07 L222.09 47.79 L209.46 52.64 L196.98 58.37 L184.93 64.32 L173.59 69.93 L163.18 75.07 L153.90 79.66 L145.89 83.62 L139.23 87.26 L133.93 90.90 L129.94 94.50 L127.16 98.08 L125.42 101.70 L124.50 105.45 L124.16 109.42 L124.11 113.69 L124.11 118.31 L124.11 123.24 L124.11 128.39 L124.11 133.70 L124.11 139.09 L124.11 144.48 L124.11 149.79 L124.11 154.94 L124.11 159.87 L124.11 164.49 L124.11 168.74 L124.11 172.56 L124.11 175.89 L124.11 178.68 L124.11 180.89 L124.11 182.50 L124.20 183.47 L124.80 183.79 L126.40 183.77 L129.40 183.72 L134.12 183.65 L140.77 183.54 L149.40 183.40 L159.95 183.22 L172.23 183.01 L185.91 182.75 L200.59 182.47 L215.78 182.16 L230.97 181.83 L245.64 181.50 L259.33 181.17 L271.60 180.86 L282.16 180.58 L290.79 180.35 L297.43 180.16 L302.16 180.03 L305.16 179.94 L306.76 179.89 L307.36 179.88 L307.44 179.87 Z" />
          <circle class="cardiac-opening-mark" cx="307.44" cy="117.08" r="5" />
          <circle class="cardiac-closure-mark" cx="124.11" cy="113.69" r="5" />
          <circle class="cardiac-current" data-ventricle-pv-marker cx="234.58" cy="44.07" r="5" />
          <text x="124.11" y="209" text-anchor="middle">60</text>
          <text x="215.78" y="209" text-anchor="middle">90</text>
          <text x="307.44" y="209" text-anchor="middle">120</text>
          <text x="201" y="230" text-anchor="middle">LV volume (mL)</text>
        </svg>
      </section>
      <section aria-labelledby="cardiac-traces-heading">
        <h3 id="cardiac-traces-heading">Aortic traces</h3>
        <svg class="cardiac-plot" viewBox="0 0 365 238" role="img" aria-labelledby="cardiac-traces-heading" aria-describedby="cardiac-traces-desc">
          <desc id="cardiac-traces-desc">Aortic flow rises and falls between the opening and closure markers. Forward intensity has one lobe during acceleration and one during deceleration. The time axes coincide.</desc>
          <rect class="cardiac-ejection-band" x="92.875" y="38" width="105.125" height="156" />
          <path class="cardiac-grid" d="M53 44.89 H343 M53 72.44 H343 M53 136 H343 M53 165 H343" />
          <path class="pulse-axis" d="M53 38 V100 H343 M53 136 V194 H343" />
          <path class="cardiac-opening-line" d="M92.875 38 V194" />
          <path class="cardiac-closure-line" d="M198 38 V194" />
          <text x="53" y="22">Aortic flow (mL/s)</text>
          <text x="45" y="50" text-anchor="end">400</text>
          <text x="45" y="77" text-anchor="end">200</text>
          <text x="45" y="105" text-anchor="end">0</text>
          <path class="cardiac-flow-line" data-ventricle-flow-path d="M53.00 100.00 L56.63 100.00 L60.25 100.00 L63.88 100.00 L67.50 100.00 L71.13 100.00 L74.75 100.00 L78.38 100.00 L82.00 100.00 L85.63 100.00 L89.25 100.00 L92.88 100.00 L96.50 99.33 L100.13 97.37 L103.75 94.19 L107.38 89.95 L111.00 84.85 L114.63 79.12 L118.25 73.04 L121.88 66.88 L125.50 60.94 L129.13 55.50 L132.75 50.80 L136.38 47.07 L140.00 44.48 L143.63 43.16 L147.25 43.16 L150.88 44.48 L154.50 47.07 L158.13 50.80 L161.75 55.50 L165.38 60.94 L169.00 66.88 L172.63 73.04 L176.25 79.12 L179.88 84.85 L183.50 89.95 L187.13 94.19 L190.75 97.37 L194.38 99.33 L198.00 100.00 L201.63 100.00 L205.25 100.00 L208.88 100.00 L212.50 100.00 L216.13 100.00 L219.75 100.00 L223.38 100.00 L227.00 100.00 L230.63 100.00 L234.25 100.00 L237.88 100.00 L241.50 100.00 L245.13 100.00 L248.75 100.00 L252.38 100.00 L256.00 100.00 L259.63 100.00 L263.25 100.00 L266.88 100.00 L270.50 100.00 L274.13 100.00 L277.75 100.00 L281.38 100.00 L285.00 100.00 L288.63 100.00 L292.25 100.00 L295.88 100.00 L299.50 100.00 L303.13 100.00 L306.75 100.00 L310.38 100.00 L314.00 100.00 L317.63 100.00 L321.25 100.00 L324.88 100.00 L328.50 100.00 L332.13 100.00 L335.75 100.00 L339.38 100.00 L343.00 100.00" />
          <text x="53" y="124">Forward intensity (MW/(m²·s²))</text>
          <text x="45" y="141" text-anchor="end">0.4</text>
          <text x="45" y="170" text-anchor="end">0.2</text>
          <text x="45" y="199" text-anchor="end">0</text>
          <path class="pulse-forward" data-ventricle-intensity-path d="M53.00 194.00 L56.63 194.00 L60.25 194.00 L63.88 194.00 L67.50 194.00 L71.13 194.00 L74.75 194.00 L78.38 194.00 L82.00 194.00 L85.63 194.00 L89.25 194.00 L92.88 194.00 L96.50 191.62 L100.13 184.92 L103.75 175.15 L107.38 164.10 L111.00 153.82 L114.63 146.21 L118.25 142.68 L121.88 143.87 L125.50 149.58 L129.13 158.74 L132.75 169.66 L136.38 180.32 L140.00 188.75 L143.63 193.40 L147.25 193.40 L150.88 188.75 L154.50 180.32 L158.13 169.66 L161.75 158.74 L165.38 149.58 L169.00 143.87 L172.63 142.68 L176.25 146.21 L179.88 153.82 L183.50 164.10 L187.13 175.15 L190.75 184.92 L194.38 191.62 L198.00 194.00 L201.63 194.00 L205.25 194.00 L208.88 194.00 L212.50 194.00 L216.13 194.00 L219.75 194.00 L223.38 194.00 L227.00 194.00 L230.63 194.00 L234.25 194.00 L237.88 194.00 L241.50 194.00 L245.13 194.00 L248.75 194.00 L252.38 194.00 L256.00 194.00 L259.63 194.00 L263.25 194.00 L266.88 194.00 L270.50 194.00 L274.13 194.00 L277.75 194.00 L281.38 194.00 L285.00 194.00 L288.63 194.00 L292.25 194.00 L295.88 194.00 L299.50 194.00 L303.13 194.00 L306.75 194.00 L310.38 194.00 L314.00 194.00 L317.63 194.00 L321.25 194.00 L324.88 194.00 L328.50 194.00 L332.13 194.00 L335.75 194.00 L339.38 194.00 L343.00 194.00" />
          <circle class="cardiac-opening-mark" cx="92.875" cy="100" r="4" />
          <circle class="cardiac-closure-mark" cx="198" cy="100" r="4" />
          <path class="cardiac-cursor" data-ventricle-cursor d="M140 38 V194" />
          <circle class="cardiac-current" data-ventricle-flow-marker cx="140" cy="44.48" r="4" />
          <circle class="cardiac-current" data-ventricle-intensity-marker cx="140" cy="188.75" r="4" />
          <text x="53" y="214" text-anchor="middle">0</text>
          <text x="125.5" y="214" text-anchor="middle">0.20</text>
          <text x="198" y="214" text-anchor="middle">0.40</text>
          <text x="270.5" y="214" text-anchor="middle">0.60</text>
          <text x="343" y="214" text-anchor="middle">0.80</text>
          <text x="198" y="233" text-anchor="middle">Time (s)</text>
        </svg>
      </section>
    </div>
    <div class="pulse-legend cardiac-legend">
      <span class="cardiac-opening-key">Aortic opening · 0.11 s</span>
      <span class="cardiac-closure-key">Aortic closure · 0.40 s</span>
    </div>
    <div class="pulse-controls cardiac-controls" data-ventricle-controls hidden>
      <label class="pulse-time">
        <span>Cycle time (s) <span class="pulse-value" data-ventricle-time-value>0.24</span></span>
        <input type="range" min="0" max="0.80" step="0.01" value="0.24" data-ventricle-time aria-label="Cardiac cycle time in seconds" />
      </label>
      <button type="button" data-ventricle-opening>Aortic opening</button>
      <button type="button" data-ventricle-closure>Aortic closure</button>
    </div>
    <p class="cardiac-phase" data-ventricle-phase>Ejection</p>
    <dl class="characteristic-values cardiac-values">
      <div><dt>LV volume (mL)</dt><dd class="pulse-value" data-ventricle-volume-value>96.2</dd></div>
      <div><dt>LV pressure (mmHg)</dt><dd class="pulse-value" data-ventricle-pressure-value>152.5</dd></div>
      <div><dt>Aortic flow (mL/s)</dt><dd class="pulse-value" data-ventricle-flow-value>403.0</dd></div>
      <div><dt>Forward intensity (MW/(m²·s²))</dt><dd class="pulse-value" data-ventricle-intensity-value>0.036</dd></div>
    </dl>
  </div>
  <figcaption>Illustrative traces from the prescribed activation and flow schedule. The highlighted point on the pressure–volume loop shares its time with both aortic trace markers.</figcaption>
</figure>
