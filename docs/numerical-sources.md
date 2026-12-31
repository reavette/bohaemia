# Taper, friction and wall viscosity

## Taper and resting balance

An equilibrium of zero flow and constant pressure can have a spatially
varying area. The first-order update projects each adjacent cell pressure
onto the common face wall law. Its [discrete source](vessel-taper.md#eq-taper-discrete-source)
balances the difference in pressure flux across the cell.

In third order a single pressure <var>P</var><sub>∗</sub> defines
the reference profile <var>A</var><sub>∗</sub>(<var>x</var>) by inversion
of the local wall law. The solver chooses that pressure so that the
first cell's mean area agrees with the two-point Gauss average of the
reference profile. The same Gauss rule defines the reference means
in every cell. Let <var>x</var><sub>−</sub> and <var>x</var><sub>+</sub>
be the two Gauss points of cell <var>i</var> and
ℛ<sub><var>i</var></sub> the [quadratic reconstruction](finite-volume.md#eq-fv-reconstruction)
from adjacent cell means.

<div class="docs-equation">
  <div class="equation-row" id="eq-source-reference-area">
    <math display="block">
      <mtable columnalign="left">
        <mtr><mtd>
          <msub><mover><mi>A</mi><mo>¯</mo></mover><mrow><mo>∗</mo><mo>,</mo><mi>i</mi></mrow></msub><mo>=</mo>
          <mfrac><mrow><msub><mi>A</mi><mo>∗</mo></msub><mo stretchy="false">(</mo><msub><mi>x</mi><mo>−</mo></msub><mo stretchy="false">)</mo>
          <mo>+</mo><msub><mi>A</mi><mo>∗</mo></msub><mo stretchy="false">(</mo><msub><mi>x</mi><mo>+</mo></msub><mo stretchy="false">)</mo></mrow><mn>2</mn></mfrac>
        </mtd></mtr>
        <mtr><mtd>
          <msubsup><mi>A</mi><mi>i</mi><mi>r</mi></msubsup><mo stretchy="false">(</mo><mi>x</mi><mo stretchy="false">)</mo><mo>=</mo>
          <msub><mi>A</mi><mo>∗</mo></msub><mo stretchy="false">(</mo><mi>x</mi><mo stretchy="false">)</mo><mo>+</mo>
          <msub><mi>ℛ</mi><mi>i</mi></msub><mo>[</mo><mover><mi>A</mi><mo>¯</mo></mover><mo>−</mo><msub><mover><mi>A</mi><mo>¯</mo></mover><mo>∗</mo></msub><mo>]</mo><mo stretchy="false">(</mo><mi>x</mi><mo stretchy="false">)</mo>
        </mtd></mtr>
      </mtable>
    </math>
    <a class="equation-label" href="#eq-source-reference-area" aria-label="Equation 1">(1)</a>
  </div>
</div>

The superscript r denotes reconstructed area in m². The solver evaluates
it at each face and Gauss point. If the reference pressure is inadmissible
somewhere along a vessel, the solver reconstructs its original area means. At rest
the perturbation in [Eq. (1)](#eq-source-reference-area) vanishes, and
both reconstructed states at an interior face give <var>P</var><sub>∗</sub>
and zero flow. At each Gauss point the geometric source differentiates
a quadratic fit of the pressure primitive Π through the two faces and
the cell centre, holding pressure fixed at the value at that Gauss point.
At rest both Gauss points use the same fit. Quadrature of its derivative
recovers the face difference exactly, to floating-point precision.

<div class="docs-equation">
  <div class="equation-row" id="eq-source-equilibrium-balance">
    <math display="block">
      <mfrac><mrow><mi>d</mi><msub><mover><mi>Q</mi><mo>¯</mo></mover><mi>i</mi></msub></mrow><mrow><mi>d</mi><mi>t</mi></mrow></mfrac>
      <mo>=</mo><mfrac><mrow><msub><mi>Π</mi><mi>L</mi></msub><mo>−</mo><msub><mi>Π</mi><mi>R</mi></msub></mrow><mrow><mo>Δ</mo><mi>x</mi></mrow></mfrac>
      <mo>+</mo><mfrac><mrow><msub><mi>Π</mi><mi>R</mi></msub><mo>−</mo><msub><mi>Π</mi><mi>L</mi></msub></mrow><mrow><mo>Δ</mo><mi>x</mi></mrow></mfrac><mo>=</mo><mn>0</mn>
    </math>
    <a class="equation-label" href="#eq-source-equilibrium-balance" aria-label="Equation 2">(2)</a>
  </div>
</div>

Here Π<sub>L</sub> and Π<sub>R</sub> are evaluated on the equilibrium
profile. The two fractions in [Eq. (2)](#eq-source-equilibrium-balance)
are the transport and geometric terms, respectively, in m³/s².

<figure class="pulse-experiment docs-schematic">
  <svg viewBox="0 0 520 180" role="img" aria-labelledby="source-cell-title source-cell-desc">
    <title id="source-cell-title">Face and quadrature locations in a tapered cell</title>
    <desc id="source-cell-desc">Vertical bars mark the faces of a narrowing vessel. Two interior dots mark the Gauss points. The pressure primitive gives the face terms and the quadrature points give source contributions.</desc>
    <path d="M110 51L410 69V113L110 131Z" fill="var(--pulse-lumen)" opacity=".7" />
    <path d="M110 45V137 M410 63V119" stroke="var(--pulse-ink)" stroke-width="2" />
    <path d="M110 91H410" class="schematic-guide" stroke-dasharray="4 4" />
    <circle cx="173.4" cy="91" r="5" fill="var(--bohaemia-mint)" />
    <circle cx="346.6" cy="91" r="5" fill="var(--bohaemia-mint)" />
    <g text-anchor="middle">
      <text x="110" y="34">Left face</text><text x="410" y="47">Right face</text>
      <text x="110" y="159">Π<tspan baseline-shift="sub">L</tspan></text>
      <text x="410" y="159">Π<tspan baseline-shift="sub">R</tspan></text>
      <text x="260" y="159">Gauss points</text>
    </g>
    <path d="M173.4 102V137H235 M346.6 102V137H285" class="schematic-guide" />
  </svg>
  <figcaption>Fluxes use the two faces, and the geometric and friction sources use the interior Gauss points. At rest the geometric source cancels the pressure-flux difference.</figcaption>
</figure>

## Distributed friction

The [friction source](fluid-friction.md#eq-friction-source) is −<var>k</var><var>Q</var>,
with the local decay rate <var>k</var> in s⁻¹. First order freezes area
after the flux update and solves the scalar damping equation exactly.
Let <var>Q</var><sup>∗</sup> and <var>k</var><sup>∗</sup> denote the flow
and decay rate from that intermediate state, and <var>Q</var><sup>†</sup>
the flow after damping. Third order evaluates the source at the two Gauss
states in each explicit stage to obtain the cell mean <var>S̄</var><sub>Q</sub>.

<div class="docs-equation">
  <div class="equation-row" id="eq-source-friction-discrete">
    <math display="block">
      <mtable columnalign="left">
        <mtr><mtd>
          <msup><mi>Q</mi><mo>†</mo></msup><mo>=</mo><msup><mi>Q</mi><mo>∗</mo></msup>
          <mi>exp</mi><mo stretchy="false">(</mo><mo>−</mo><msup><mi>k</mi><mo>∗</mo></msup><mo>Δ</mo><mi>t</mi><mo stretchy="false">)</mo>
        </mtd></mtr>
        <mtr><mtd>
          <msub><mover><mi>S</mi><mo>¯</mo></mover><mi>Q</mi></msub><mo>=</mo>
          <mo>−</mo><mfrac><mrow><msub><mi>k</mi><mo>−</mo></msub><msub><mi>Q</mi><mo>−</mo></msub>
          <mo>+</mo><msub><mi>k</mi><mo>+</mo></msub><msub><mi>Q</mi><mo>+</mo></msub></mrow><mn>2</mn></mfrac>
        </mtd></mtr>
      </mtable>
    </math>
    <a class="equation-label" href="#eq-source-friction-discrete" aria-label="Equation 3">(3)</a>
  </div>
</div>

The subscripts − and + in this quadrature denote the left and right Gauss
points. The smallest Gauss-point area gives the largest local friction rate
for the vessel and can [restrict the step](time-integration.md#step-selection-and-output).

## Kelvin–Voigt diffusion

Continuity gives a [viscous pressure and flow-diffusion term](viscoelastic-wall.md#eq-wall-momentum-diffusion).
Both schemes impose zero viscous pressure at each vessel end. For positive
wall viscosity this imposes a homogeneous Neumann condition on flow.
The hyperbolic boundary coupling uses the elastic pressure and
characteristics ([Wang et al., 2015, §3.6](references.md#wang-et-al-2015)).

First order uses a centred gradient with a harmonic face coefficient and
a backward Euler update after transport and friction. The third-order
solver represents flow in a continuous spline during the viscous stage.
It fits one coefficient per cell to reproduce the stored flow averages.
The spline degree is four on grids with at least five cells and the
highest supported degree on smaller grids.

At fixed stage area, let <var>B</var><sub><var>i</var></sub> be a spline
basis function and <var>q</var> the vector of flow coefficients. Testing
the momentum diffusion equation with the same basis and integrating by
parts gives the following weighted mass and stiffness matrices. The
viscous end pressure supplies the zero boundary term.

<div class="docs-equation">
  <div class="equation-row" id="eq-source-diffusion-cell">
    <math display="block">
      <msub><mi>M</mi><mrow><mi>i</mi><mi>j</mi></mrow></msub><mo>=</mo>
      <mo>∫</mo><mfrac><mi>ρ</mi><mi>A</mi></mfrac>
      <msub><mi>B</mi><mi>i</mi></msub><msub><mi>B</mi><mi>j</mi></msub><mo>ⅆ</mo><mi>x</mi><mo>,</mo>
      <msub><mi>K</mi><mrow><mi>i</mi><mi>j</mi></mrow></msub><mo>=</mo>
      <mo>∫</mo><mfrac><mi>Γ</mi><msqrt><mi>A</mi></msqrt></mfrac>
      <msubsup><mi>B</mi><mi>i</mi><mo>′</mo></msubsup>
      <msubsup><mi>B</mi><mi>j</mi><mo>′</mo></msubsup><mo>ⅆ</mo><mi>x</mi><mo>.</mo>
    </math>
    <a class="equation-label" href="#eq-source-diffusion-cell" aria-label="Equation 4">(4)</a>
  </div>
</div>

Both matrices use the same positive quadrature weights and reconstructed
area. The cell-average map and the stage system are banded. For
<var>λ</var> equal to the timestep times the implicit diagonal coefficient,
the solver computes the coefficient rate <var>r</var> from
<var>q</var><sup>∗</sup> and maps the rate back to cell averages.

<div class="docs-equation">
  <div class="equation-row" id="eq-source-diffusion-stage">
    <math display="block">
      <mo>(</mo><mi>M</mi><mo>+</mo><mi>λ</mi><mi>K</mi><mo>)</mo><mi>r</mi>
      <mo>=</mo><mo>−</mo><mi>K</mi><msup><mi>q</mi><mo>∗</mo></msup><mo>.</mo>
    </math>
    <a class="equation-label" href="#eq-source-diffusion-stage" aria-label="Equation 5">(5)</a>
  </div>
</div>

The basis sums to one, so the stiffness annihilates constant flow and the
frozen-area viscous step preserves ∫ <var>Q</var>/<var>A</var> d<var>x</var>.
For the semidiscrete viscous equation, the derivative of the reconstructed
kinetic energy is −<var>q</var><sup>T</sup><var>Kq</var>, the negative
quadrature sum of Γ(∂<var>Q</var>/∂<var>x</var>)²/√<var>A</var>. Probe
pressure uses the derivative of this same spline. See
[wall viscosity verification](verification-cases.md#wall-viscosity) for
the energy and convergence checks.
