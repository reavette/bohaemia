# Reymond arterial benchmark

The systemic arterial model of [Reymond et al. (2009)](references.md#reymond-et-al-2009)
couples a time-varying ventricular elastance to 103 arterial segments with
47 terminal beds. Its network retains the cerebral and coronary circulations.
The reconstruction follows Figure 2 and Table 2, with a heart rate of 75 beats
per minute and an isovolumic elastance curve digitised from Figure 1B.

## Constitutive law and transport

The elastic area follows the pressure dependence of the Langewouters
compliance. Transmural pressure is luminal pressure less external pressure.
The reference area is set at a transmural pressure of 100 mmHg. The assigned
external pressure in the intracranial vessels is 15 mmHg. Junctions preserve
volume flow and continuity of luminal static pressure.

The Holenstein creep kernel can be represented as a continuous integral over
relaxation rates. The spectral bounds are the reciprocals of the two published
time constants.

<div class="docs-equation">
  <div class="equation-row" id="eq-reymond-creep">
    <math display="block">
      <mi>K</mi><mo>(</mo><mi>t</mi><mo>)</mo><mo>=</mo>
      <mfrac>
        <mrow><mi>exp</mi><mo>(</mo><mo>−</mo><mi>t</mi><mo>/</mo><msub><mi>τ</mi><mn>2</mn></msub><mo>)</mo>
        <mo>−</mo><mi>exp</mi><mo>(</mo><mo>−</mo><mi>t</mi><mo>/</mo><msub><mi>τ</mi><mn>1</mn></msub><mo>)</mo></mrow>
        <mi>t</mi>
      </mfrac>
      <mo>=</mo><msubsup><mo>∫</mo><mrow><mn>1</mn><mo>/</mo><msub><mi>τ</mi><mn>2</mn></msub></mrow>
      <mrow><mn>1</mn><mo>/</mo><msub><mi>τ</mi><mn>1</mn></msub></mrow></msubsup>
      <mi>exp</mi><mo>(</mo><mo>−</mo><mi>λ</mi><mi>t</mi><mo>)</mo><mspace width="0.15em"/><mi mathvariant="normal">d</mi><mi>λ</mi><mo>.</mo>
    </math>
    <a class="equation-label" href="#eq-reymond-creep" aria-label="Equation 1">(1)</a>
  </div>
</div>

Bohaemia evaluates the convolution by Gauss quadrature in <var>ln λ</var> and
advances the exponential memory modes at the implicit Runge–Kutta stages.
The creep contribution is measured from the equilibrium reference area.

The previous beat supplies the Witzig–Womersley velocity profiles at the
faces and cell quadrature points. The profiles use the local radius at the mean
pressure of that beat. At each stage the solver adds the previous beat's
difference between the pulsatile and plug-profile momentum flux. The resulting
flux recovers the pulsatile momentum flux when the beats agree. Wall shear
uses the current parabolic drag and the previous beat's difference between
Womersley and parabolic drag. The sum recovers the Womersley force when
successive beats agree. During the approach to periodicity, the parabolic
component opposes the current local flow.

## Terminal loads and coronary sensitivity

The terminal Windkessel preserves each total resistance in Table 2. At some
outlets the direct impedance calculation gives a proximal resistance outside
the range described in the paper. The reconstruction bounds the proximal
fraction to 0.05–0.40 and assigns the remainder to the distal resistance.

The paper gives the functional form of coronary modulation and a one-sixth
right ventricular scale. The study applies sensitivity amplitudes of 0%, 25%
and 50% to the left coronary coefficient changes, using the normalised ejecting
elastance curve in Figure 1B. Reduced compliance changes the pressure at a
given capacitor volume. The time integrator advances that volume through the
proximal and distal flow balance.

## Fidelity to the published inputs

Use the full coupled 103-vessel case to assess reproduction of Reymond's
model. It retains the Table 2 total resistance and compliance at each
terminal. The prescribed-inflow replay isolates the downstream arterial
response. Changes to terminal resistance and coronary amplitude measure
sensitivity to those inputs.

Equation (14) sets the proximal resistance to the characteristic
impedance. The paper reports a resulting proximal fraction between 0.05
and 0.40. Using the printed geometry and distensibility at the reference
state gives 19 fractions outside that range, including six that would
give a nonpositive distal resistance. The importer bounds the fraction
in the reconstructed runs. Equation (16) also describes adjustments
to daughter areas. With the printed dimensions, the audit finds three of
48 one-parent junctions outside the reported absolute reflection limit of
0.1. The original terminal splits and effective junction areas would
help resolve both discrepancies. [Reymond et al.](references.md#reymond-et-al-2009)

The input audit checks the resolved case against the Table 2 transcription
and the reconstructed topology. It lists the outstanding original data,
including coronary amplitudes, the elastance time series and valve closure
convention, and exact model probe locations. The audit can match the
published values it checks even while the full configuration remains a
documented reconstruction. [Run the input audit](reproduce-benchmarks.md#check-reymond-inputs)

## Comparison

The study reports the maximum phase-by-phase change in pressure and flow
between successive beats. Each station's change is scaled by the largest
absolute value in the two beats so that a zero crossing in flow remains
well-defined. Periodicity requires both reported residuals to fall below 1%.
The study reports maximum-width sensitivity at each coronary amplitude.
Each vessel retains at least three cells. The mesh report gives the actual
cell counts, the vessels with unchanged resolution and whether both beats
reached periodicity.

The numerical comparison retains the original time axes and the plotted units.
The waveforms in Figures 4 and 5 and the statistics from Tables 4 and 5 remain
separate comparison targets. Where a measurement site has no precise axial
coordinate, the reconstruction samples the midpoint of the corresponding
arterial segment. The runner reports whether each output beat reached
periodicity and labels transient overlays accordingly.

See [Reproduce benchmarks](reproduce-benchmarks.md#reymond-arterial-network)
for the study command and output locations.
