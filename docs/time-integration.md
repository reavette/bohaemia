# Time integration and stability

The [case option](network-cases.md#integration-order) `accuracy_order`
selects first or third order. First order advances the finite-volume
fluxes by forward Euler and applies the friction and wall viscosity
updates in sequence. Third order uses SSPRK3 for explicit transport and
the [ARK3(2)4L[2]SA additive scheme](https://sundials.readthedocs.io/en/v7.4.0/arkode/Butcher_link.html)
when Kelvin–Voigt diffusion or inertial valve flow is present.

## Runge–Kutta stages

Let <var>y</var><sub>n</sub> be the state at time <var>t</var><sub>n</sub>,
including the vessel cell means and any attached boundary states. Each
stage reconstructs the vessel states and resolves the boundary models.
For SSPRK3, let <var>Y</var><sub>j</sub> be the stage state and
<var>K</var><sub>j</sub> the explicit rate at that state and stage time.
The times are <var>t</var><sub>n</sub>, <var>t</var><sub>n</sub> + Δ<var>t</var>
and <var>t</var><sub>n</sub> + Δ<var>t</var>/2 in computation order.

<div class="docs-equation">
  <div class="equation-row" id="eq-time-ssp-stages">
    <math display="block">
      <mtable columnalign="left">
        <mtr><mtd><msub><mi>Y</mi><mn>1</mn></msub><mo>=</mo><msub><mi>y</mi><mi>n</mi></msub></mtd></mtr>
        <mtr><mtd><msub><mi>Y</mi><mn>2</mn></msub><mo>=</mo><msub><mi>y</mi><mi>n</mi></msub><mo>+</mo><mo>Δ</mo><mi>t</mi><msub><mi>K</mi><mn>1</mn></msub></mtd></mtr>
        <mtr><mtd><msub><mi>Y</mi><mn>3</mn></msub><mo>=</mo><msub><mi>y</mi><mi>n</mi></msub><mo>+</mo>
          <mfrac><mrow><mo>Δ</mo><mi>t</mi></mrow><mn>4</mn></mfrac><mo stretchy="false">(</mo><msub><mi>K</mi><mn>1</mn></msub><mo>+</mo><msub><mi>K</mi><mn>2</mn></msub><mo stretchy="false">)</mo></mtd></mtr>
        <mtr><mtd><msub><mi>y</mi><mrow><mi>n</mi><mo>+</mo><mn>1</mn></mrow></msub><mo>=</mo>
          <msub><mi>y</mi><mi>n</mi></msub><mo>+</mo><mfrac><mrow><mo>Δ</mo><mi>t</mi></mrow><mn>6</mn></mfrac>
          <mo stretchy="false">(</mo><msub><mi>K</mi><mn>1</mn></msub><mo>+</mo><msub><mi>K</mi><mn>2</mn></msub><mo>+</mo><mn>4</mn><msub><mi>K</mi><mn>3</mn></msub><mo stretchy="false">)</mo></mtd></mtr>
      </mtable>
    </math>
    <a class="equation-label" href="#eq-time-ssp-stages" aria-label="Equation 1">(1)</a>
  </div>
</div>

Stage 3 uses <var>K</var><sub>2</sub> to form its midpoint state, so
the endpoint rate is evaluated before the midpoint rate. At a signal knot
the endpoint stage uses the limit from within the step.

<figure class="pulse-experiment docs-schematic">
  <svg viewBox="0 0 520 210" role="img" aria-labelledby="rk-stage-title rk-stage-desc">
    <title id="rk-stage-title">SSPRK3 computation order and stage evaluation times</title>
    <desc id="rk-stage-desc">The computation proceeds from stage 1 at the start, to stage 2 at the endpoint, to stage 3 at the midpoint, and then to the accepted state. A separate time axis orders the markers by their physical time.</desc>
    <text x="28" y="30">Computation order</text>
    <path d="M101 61H150l-6-4m6 4l-6 4 M230 61H279l-6-4m6 4l-6 4 M359 61H399l-6-4m6 4l-6 4"
          fill="none" stroke="var(--pulse-axis)" stroke-width="2" />
    <g text-anchor="middle">
      <text x="63" y="67">Stage 1</text><text x="192" y="67">Stage 2</text>
      <text x="321" y="67">Stage 3</text><text x="453" y="67">Accepted</text>
    </g>
    <text x="28" y="111">Evaluation time</text>
    <path d="M62 161H458 M62 154V168 M260 154V168 M458 154V168"
          fill="none" stroke="var(--pulse-axis)" stroke-width="2" />
    <g text-anchor="middle">
      <text x="62" y="146">Stage 1</text><text x="260" y="146">Stage 3</text><text x="458" y="146">Stage 2</text>
      <text x="62" y="192">tₙ</text><text x="260" y="192">tₙ + Δt/2</text><text x="458" y="192">tₙ + Δt</text>
    </g>
  </svg>
  <figcaption>The lower axis places each rate at its evaluation time. The accepted endpoint state combines all three rates.</figcaption>
</figure>

## Additive Runge–Kutta update

The additive scheme splits the rates into explicit <var>E</var> and
implicit <var>I</var> contributions. The explicit part includes elastic
transport, geometric and friction sources, Windkessel pressure, chamber
volume and the valve opening rate. The implicit part includes wall
diffusion and inertial valve flow. Let <var>E</var><sub>j</sub> and
<var>I</var><sub>j</sub> be these rates evaluated at stage <var>j</var>.
The stage coefficients <var>a</var><sup>E</sup> and <var>a</var><sup>I</sup>
form the predictor <var>Y</var><sub>j</sub><sup>∗</sup> from the rates
already available. The diagonal coefficient then determines the implicit
stage solve. The output weights <var>b</var><sub>j</sub> are common to
both partitions.

<div class="docs-equation">
  <div class="equation-row" id="eq-time-additive-stages">
    <math display="block">
      <mtable columnalign="left">
        <mtr><mtd>
          <msubsup><mi>Y</mi><mi>j</mi><mo>∗</mo></msubsup><mo>=</mo><msub><mi>y</mi><mi>n</mi></msub><mo>+</mo>
          <mo>Δ</mo><mi>t</mi><munder><mo>∑</mo><mrow><mi>k</mi><mo>&lt;</mo><mi>j</mi></mrow></munder>
          <mo stretchy="false">(</mo><msubsup><mi>a</mi><mrow><mi>j</mi><mi>k</mi></mrow><mi>E</mi></msubsup><msub><mi>E</mi><mi>k</mi></msub>
          <mo>+</mo><msubsup><mi>a</mi><mrow><mi>j</mi><mi>k</mi></mrow><mi>I</mi></msubsup><msub><mi>I</mi><mi>k</mi></msub><mo stretchy="false">)</mo>
        </mtd></mtr>
        <mtr><mtd>
          <msub><mi>Y</mi><mi>j</mi></msub><mo>=</mo><msubsup><mi>Y</mi><mi>j</mi><mo>∗</mo></msubsup><mo>+</mo>
          <mo>Δ</mo><mi>t</mi><msubsup><mi>a</mi><mrow><mi>j</mi><mi>j</mi></mrow><mi>I</mi></msubsup><msub><mi>I</mi><mi>j</mi></msub>
        </mtd></mtr>
        <mtr><mtd>
          <msub><mi>y</mi><mrow><mi>n</mi><mo>+</mo><mn>1</mn></mrow></msub><mo>=</mo>
          <msub><mi>y</mi><mi>n</mi></msub><mo>+</mo><mo>Δ</mo><mi>t</mi><munder><mo>∑</mo><mi>j</mi></munder><msub><mi>b</mi><mi>j</mi></msub>
          <mo stretchy="false">(</mo><msub><mi>E</mi><mi>j</mi></msub><mo>+</mo><msub><mi>I</mi><mi>j</mi></msub><mo stretchy="false">)</mo>
        </mtd></mtr>
      </mtable>
    </math>
    <a class="equation-label" href="#eq-time-additive-stages" aria-label="Equation 2">(2)</a>
  </div>
</div>

The implicit rate in the second line of [Eq. (2)](#eq-time-additive-stages)
depends on <var>Y</var><sub>j</sub>. For wall diffusion this gives the
[banded flow solve](numerical-sources.md#eq-source-diffusion-stage).

## Step selection and output

The proposed step uses the fastest cell characteristic speed in each
vessel and the smallest resulting limit across the network. For third
order, let <var>s</var><sub>max</sub> be the largest absolute
characteristic speed in m/s among that vessel's reconstructed face states.
Let <var>k</var><sub>max</sub> be the largest friction decay rate in s⁻¹
at its Gauss points, zero when friction is disabled. The target Courant
number <var>ν</var> is dimensionless. The explicit bound is checked at
each stage, with a shorter trial taken if the bound is exceeded.

<div class="docs-equation">
  <div class="equation-row" id="eq-time-step-limits">
    <math display="block">
      <mtable columnalign="left">
        <mtr><mtd>
          <mo>Δ</mo><msub><mi>t</mi><mtext>explicit</mtext></msub><mo>=</mo>
          <mfrac><mi>ν</mi><mrow><mi>max</mi><mo>(</mo>
          <mfrac><msub><mi>s</mi><mtext>max</mtext></msub><mrow><mo>Δ</mo><mi>x</mi></mrow></mfrac><mo>,</mo>
          <msub><mi>k</mi><mtext>max</mtext></msub><mo>)</mo></mrow></mfrac>
        </mtd></mtr>
        <mtr><mtd>
          <mo>Δ</mo><msub><mi>t</mi><mtext>WK</mtext></msub><mo>=</mo><mi>ν</mi><mi>C</mi>
          <mfrac><mrow><msub><mi>R</mi><mn>1</mn></msub><msub><mi>R</mi><mn>2</mn></msub></mrow>
          <mrow><msub><mi>R</mi><mn>1</mn></msub><mo>+</mo><msub><mi>R</mi><mn>2</mn></msub></mrow></mfrac>
        </mtd></mtr>
      </mtable>
    </math>
    <a class="equation-label" href="#eq-time-step-limits" aria-label="Equation 3">(3)</a>
  </div>
</div>

In third-order networks the Windkessel cap uses the smallest Δ<var>t</var><sub>WK</sub>
across the loads, with proximal and distal resistances
<var>R</var><sub>1</sub> and <var>R</var><sub>2</sub> in Pa·s/m³ and
compliance <var>C</var> in m³/Pa. Both bounds are in seconds.

Known signal knots and activation periods split the integration interval.
The integrator locates bracketed valve switches before accepting the
step. The third-order recorder also requests stops at the output times,
so changing the output cadence can change the steps taken. See
[Results and diagnostics](network-results.md) for the recording rules.

Third-order convergence describes smooth solutions. Compare spatial
refinement at sufficiently small steps and temporal refinement on a
fixed mesh. Report the sample clock and any signal or valve events
when comparing trajectories.
