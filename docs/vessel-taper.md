# Vessel taper and wall variation

A spatially varying wall law assigns a reference area and stiffness to each
axial position. At the same pressure, a tapered vessel therefore has different
areas along its length. A numerical flux based directly on the area jump
would introduce flow in this resting equilibrium. Hydrostatic reconstruction
addresses this balance by projecting the adjacent states to a common wall law at
each face ([Delestre et al., 2016](references.md#delestre-et-al-2016)).

## Momentum source

Let <var>P</var> be the local [elastic pressure](viscoelastic-wall.md) as a
function of area <var>A</var> and position <var>x</var>. For an inviscid vessel
with constant density ρ and volumetric flow <var>Q</var>, the pressure force in
the momentum balance involves the total spatial derivative of <var>P</var>.

<div class="docs-equation">
  <div class="equation-row" id="eq-taper-momentum">
    <math display="block">
      <mfrac><mrow><mo>∂</mo><mi>Q</mi></mrow><mrow><mo>∂</mo><mi>t</mi></mrow></mfrac><mo>+</mo>
      <mfrac><mo>∂</mo><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac>
      <mo>(</mo><mfrac><msup><mi>Q</mi><mn>2</mn></msup><mi>A</mi></mfrac><mo>)</mo><mo>=</mo>
      <mo>−</mo><mfrac><mi>A</mi><mi>ρ</mi></mfrac><mfrac><mrow><mo>∂</mo><mi>P</mi></mrow><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac>
    </math>
    <a class="equation-label" href="#eq-taper-momentum" aria-label="Equation 1">(1)</a>
  </div>
</div>

The pressure part of the momentum flux is the primitive Π of the squared
local wave speed <var>c</var><sup>2</sup>. The lower limit is the local
reference area <var>A</var><sub>0</sub>. Matching the area derivatives of the
primitive and the pressure force gives the conservative flux and the source
<var>S</var>. The subscripts on partial derivatives indicate the quantity
held fixed.

<div class="docs-equation">
  <div class="equation-row" id="eq-taper-primitive">
    <math display="block">
      <mi>Π</mi><mo stretchy="false">(</mo><mi>A</mi><mo>,</mo><mi>x</mi><mo stretchy="false">)</mo><mo>=</mo>
      <msubsup><mo>∫</mo><mrow><msub><mi>A</mi><mn>0</mn></msub><mo stretchy="false">(</mo><mi>x</mi><mo stretchy="false">)</mo></mrow><mi>A</mi></msubsup>
      <msup><mi>c</mi><mn>2</mn></msup><mo stretchy="false">(</mo><mi>a</mi><mo>,</mo><mi>x</mi><mo stretchy="false">)</mo><mo>d</mo><mi>a</mi>
    </math>
    <a class="equation-label" href="#eq-taper-primitive" aria-label="Equation 2">(2)</a>
  </div>
  <div class="equation-row" id="eq-taper-balance">
    <math display="block">
      <mfrac><mrow><mo>∂</mo><mi>Q</mi></mrow><mrow><mo>∂</mo><mi>t</mi></mrow></mfrac><mo>+</mo>
      <mfrac><mo>∂</mo><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac>
      <mo>(</mo><mfrac><msup><mi>Q</mi><mn>2</mn></msup><mi>A</mi></mfrac><mo>+</mo><mi>Π</mi><mo>)</mo><mo>=</mo><mi>S</mi>
    </math>
    <a class="equation-label" href="#eq-taper-balance" aria-label="Equation 3">(3)</a>
  </div>
  <div class="equation-row" id="eq-taper-source">
    <math display="block">
      <mi>S</mi><mo>=</mo>
      <msub><mrow><mo>(</mo><mfrac><mrow><mo>∂</mo><mi>Π</mi></mrow><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac><mo>)</mo></mrow><mi>A</mi></msub><mo>−</mo>
      <mfrac><mi>A</mi><mi>ρ</mi></mfrac><msub><mrow><mo>(</mo><mfrac><mrow><mo>∂</mo><mi>P</mi></mrow><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac><mo>)</mo></mrow><mi>A</mi></msub><mo>=</mo>
      <msub><mrow><mo>(</mo><mfrac><mrow><mo>∂</mo><mi>Π</mi></mrow><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac><mo>)</mo></mrow><mi>P</mi></msub>
    </math>
    <a class="equation-label" href="#eq-taper-source" aria-label="Equation 4">(4)</a>
  </div>
</div>

The last equality in [Eq. (4)](#eq-taper-source) follows by differentiating
Π along a constant-pressure state, using ∂Π/∂<var>A</var> = <var>c</var><sup>2</sup>
and ∂<var>P</var>/∂<var>A</var> = ρ<var>c</var><sup>2</sup>/<var>A</var>.
For the exponential wave-speed law, varying <var>A</var><sub>0</sub> at
fixed pressure scales Π proportionally to <var>A</var><sub>0</sub>.
Varying the reference wave speed <var>c</var><sub>0</sub> scales both Π and
the pressure offset at fixed area with <var>c</var><sub>0</sub><sup>2</sup>.
Using [Eq. (4)](#eq-taper-source), these give the geometric term and the
stiffness term when the reference pressure and strain-stiffening parameter
are spatially constant.

<div class="docs-equation">
  <div class="equation-row" id="eq-taper-geometry-stiffness">
    <math display="block">
      <mi>S</mi><mo>=</mo><mfrac><mi>Π</mi><msub><mi>A</mi><mn>0</mn></msub></mfrac>
      <mfrac><mrow><mo>d</mo><msub><mi>A</mi><mn>0</mn></msub></mrow><mrow><mo>d</mo><mi>x</mi></mrow></mfrac><mo>+</mo>
      <mfrac><mn>2</mn><msub><mi>c</mi><mn>0</mn></msub></mfrac>
      <mo>(</mo><mi>Π</mi><mo>−</mo><mfrac><mi>A</mi><mi>ρ</mi></mfrac><mo stretchy="false">(</mo><mi>P</mi><mo>−</mo><msub><mi>P</mi><mn>0</mn></msub><mo stretchy="false">)</mo><mo>)</mo>
      <mfrac><mrow><mo>d</mo><msub><mi>c</mi><mn>0</mn></msub></mrow><mrow><mo>d</mo><mi>x</mi></mrow></mfrac>
    </math>
    <a class="equation-label" href="#eq-taper-geometry-stiffness" aria-label="Equation 5">(5)</a>
  </div>
</div>

## First-order discrete balance

The solver samples the wall law at cell centres and faces. Each cell's area
determines its pressure through the centre law. At each face, inversion of the
face law reconstructs an area at that pressure, with the cell's flow unchanged.
The Rusanov flux uses the two reconstructed states and the face wall law.
At a vessel end, the adjacent reconstructed state supplies the characteristic
data for the boundary condition using the local face law.

The discrete momentum source integrates [Eq. (4)](#eq-taper-source) over
cell <var>i</var> with its pressure <var>P</var><sub><var>i</var></sub> held
fixed. Here Π<sub><var>f</var></sub> denotes the primitive evaluated using
the wall law at face <var>f</var> and the area reconstructed at the indicated
pressure. This expression also accounts for wall profiles with spatially
varying reference pressure or strain stiffening.

<div class="docs-equation">
  <div class="equation-row" id="eq-taper-discrete-source">
    <math display="block">
      <msub><mi>S</mi><mi>i</mi></msub><mo>=</mo>
      <mfrac>
        <mrow><msub><mi>Π</mi><mrow><mi>i</mi><mo>+</mo><mn>½</mn></mrow></msub><mo stretchy="false">(</mo><msub><mi>P</mi><mi>i</mi></msub><mo stretchy="false">)</mo><mo>−</mo>
        <msub><mi>Π</mi><mrow><mi>i</mi><mo>−</mo><mn>½</mn></mrow></msub><mo stretchy="false">(</mo><msub><mi>P</mi><mi>i</mi></msub><mo stretchy="false">)</mo></mrow>
        <mrow><mi mathvariant="normal">Δ</mi><mi>x</mi></mrow>
      </mfrac>
    </math>
    <a class="equation-label" href="#eq-taper-discrete-source" aria-label="Equation 6">(6)</a>
  </div>
</div>

At rest, equal pressures produce equal reconstructed areas on either side of
each face. The mass flux is zero and the momentum flux is the face pressure
primitive. The difference of those fluxes cancels [Eq. (6)](#eq-taper-discrete-source)
to floating-point accuracy. With a uniform wall law the reconstruction leaves
each state unchanged and the source vanishes.

`TaperedElasticFiniteVolume(grid, wall_at)` supplies this operator to
`ElasticVesselSolver` or `NetworkVessel`. The callable `wall_at(x)` returns
the elastic wall law at axial position `x` in metres from the inlet. Fluid
density is constant across the vessel.

The resting network regression bounds the area drift by 2 × 10<sup>−17</sup>
m² and the flow magnitude by 2 × 10<sup>−16</sup> m³/s. A separate test
uses a smooth taper with constant nonzero flow and constant total pressure
as its steady reference. Refining from 12 to 24 to 48 cells reduces the
normalised area and flow error by factors of 1.91 and 1.95, consistent
with first-order convergence.

## Third-order discrete balance

The third-order network solver reconstructs the departure from a vessel-wide
constant-pressure state. It determines that pressure by matching the mean
area in the first cell using two-point Gauss quadrature. The solver subtracts
the corresponding equilibrium area from each cell average, reconstructs the
remaining area with a quadratic, and restores the local equilibrium area
at the faces, quadrature points and recording probes.

At rest, the reconstructed pressure is constant and the geometric source
cancels the difference between the face pressure fluxes. The balance also
holds when the resting pressure differs from the wall's reference pressure.
The same Gauss rule defines the initial cell averages for a prescribed
constant pressure.
