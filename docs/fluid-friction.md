# Distributed fluid friction

Viscous shear at the lumen wall opposes the cross-section-averaged axial
flow. For a circular lumen of radius <var>R</var>, the closure prescribes a
no-slip axial velocity profile <var>u</var><sub>x</sub> as a function of
radial distance <var>r</var> and mean velocity <var>u</var>.

<div class="docs-equation">
  <div class="equation-row" id="eq-friction-profile">
    <math display="block">
      <msub><mi>u</mi><mi>x</mi></msub><mo stretchy="false">(</mo><mi>r</mi><mo stretchy="false">)</mo><mo>=</mo>
      <mfrac><mrow><mi>ζ</mi><mo>+</mo><mn>2</mn></mrow><mi>ζ</mi></mfrac><mi>u</mi>
      <mo>[</mo><mn>1</mn><mo>−</mo><msup><mrow><mo>(</mo><mfrac><mi>r</mi><mi>R</mi></mfrac><mo>)</mo></mrow><mi>ζ</mi></msup><mo>]</mo>
    </math>
    <a class="equation-label" href="#eq-friction-profile" aria-label="Equation 1">(1)</a>
  </div>
</div>

The exponent ζ is positive and dimensionless. The parabolic Poiseuille
profile has ζ = 2. The default ζ = 9 represents a flatter core with a steeper
gradient near the wall ([Abdullateef et al., 2021](references.md#abdullateef-et-al-2021)).
The profile is used to evaluate wall shear. The inviscid momentum flux
retains the approximation <var>Q</var><sup>2</sup>/<var>A</var>, where
<var>Q</var> is the volumetric flow and <var>A</var> is the lumen area.

## Momentum source

Multiplying the wall shear stress by the lumen perimeter gives the axial
friction force <var>f</var> per unit vessel length. Division by density ρ
gives the source <var>S</var><sub>Q</sub> for the [conservative flow
equation](vessel-taper.md#eq-taper-balance).

<div class="docs-equation">
  <div class="equation-row" id="eq-friction-force">
    <math display="block">
      <mi>f</mi><mo>=</mo><mn>2</mn><mi>π</mi><mi>R</mi><mi>μ</mi>
      <msub><mrow><mo>(</mo><mfrac><mrow><mo>∂</mo><msub><mi>u</mi><mi>x</mi></msub></mrow><mrow><mo>∂</mo><mi>r</mi></mrow></mfrac><mo>)</mo></mrow><mrow><mi>r</mi><mo>=</mo><mi>R</mi></mrow></msub>
      <mo>=</mo><mo>−</mo><mn>2</mn><mi>π</mi><mi>μ</mi><mo stretchy="false">(</mo><mi>ζ</mi><mo>+</mo><mn>2</mn><mo stretchy="false">)</mo><mi>u</mi>
    </math>
    <a class="equation-label" href="#eq-friction-force" aria-label="Equation 2">(2)</a>
  </div>
  <div class="equation-row" id="eq-friction-source">
    <math display="block">
      <msub><mi>S</mi><mi>Q</mi></msub><mo>=</mo><mfrac><mi>f</mi><mi>ρ</mi></mfrac>
      <mo>=</mo><mo>−</mo><mi>k</mi><mi>Q</mi><mo>,</mo><mspace width="1em"/>
      <mi>k</mi><mo>=</mo><mfrac><mrow><mn>2</mn><mi>π</mi><mi>μ</mi><mo stretchy="false">(</mo><mi>ζ</mi><mo>+</mo><mn>2</mn><mo stretchy="false">)</mo></mrow><mrow><mi>ρ</mi><mi>A</mi></mrow></mfrac>
    </math>
    <a class="equation-label" href="#eq-friction-source" aria-label="Equation 3">(3)</a>
  </div>
</div>

Dynamic fluid viscosity μ is in Pa·s and density ρ is in kg/m³. Area is
in m² and the decay rate <var>k</var> is in s⁻¹. The force per unit length
is in N/m and the conservative momentum source is in m³/s². At positive
viscosity the source has the opposite sign to <var>Q</var> for either
direction of flow. It vanishes at rest.

## Discrete update

The finite-volume update first advances the fluxes and, for a tapered
vessel, the geometric and material source terms. During the subsequent
friction update, area is held at its updated value and the scalar source
equation is integrated analytically for the same time step. The asterisk
denotes the state after the finite-volume update.

<div class="docs-equation">
  <div class="equation-row" id="eq-friction-update">
    <math display="block">
      <msup><mi>A</mi><mrow><mi>n</mi><mo>+</mo><mn>1</mn></mrow></msup><mo>=</mo><msup><mi>A</mi><mo>∗</mo></msup><mo>,</mo><mspace width="1em"/>
      <msup><mi>Q</mi><mrow><mi>n</mi><mo>+</mo><mn>1</mn></mrow></msup><mo>=</mo>
      <msup><mi>Q</mi><mo>∗</mo></msup><mi>exp</mi><mo stretchy="false">(</mo><mo>−</mo><msup><mi>k</mi><mo>∗</mo></msup><mi mathvariant="normal">Δ</mi><mi>t</mi><mo stretchy="false">)</mo>
    </math>
    <a class="equation-label" href="#eq-friction-update" aria-label="Equation 4">(4)</a>
  </div>
</div>

At constant area with the source acting in isolation, the mean velocity
decays exponentially at rate <var>k</var>. The complete split update is
first-order in time. The third-order integrator evaluates drag by Gauss
quadrature at each Runge–Kutta stage.
`FluidFriction(dynamic_viscosity, profile_exponent=9)`
can be supplied as `friction` to `ElasticVesselSolver` or to each
`NetworkVessel`. Setting viscosity to zero recovers the inviscid update.
