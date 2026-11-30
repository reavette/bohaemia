# A pulse in an elastic artery

Follow a pressure pulse through a straight, 30 cm tube. The pulse front reaches
the outlet after 50 ms. A tracer, a marker that moves with the blood, shows how
far the fluid itself moves. A fixed probe measures pressure and velocity at
one location.

## Pulse experiment

<figure class="pulse-experiment" data-pulse-experiment>
  <div class="pulse-panel">
    <div class="pulse-legend" aria-hidden="true">
      <span class="pulse-forward-key">Forward →</span>
      <span class="pulse-backward-key">← Reflected</span>
      <span class="pulse-particle-key">Blood particles</span>
      <span class="pulse-tracer-key">Fluid tracer</span>
    </div>
    <svg class="pulse-vessel" viewBox="0 0 640 224" role="img" aria-label="Pressure waves above an elastic tube from 0 to 30 centimeters. Inside the tube, moving dots show blood displacement and arrows show its local velocity. The bright tracer starts at 12 centimeters and the fixed probe is at 18 centimeters.">
      <defs>
        <linearGradient id="pulse-lumen-fill" x1="0" x2="0" y1="0" y2="100%">
          <stop class="pulse-lumen-edge" offset="0" />
          <stop class="pulse-lumen-core" offset="0.5" />
          <stop class="pulse-lumen-edge" offset="1" />
        </linearGradient>
        <clipPath id="pulse-lumen-clip"><use href="#pulse-lumen" /></clipPath>
      </defs>
      <path class="pulse-guide pulse-dashed" d="M34 60 H606 M377.2 26 V190" />
      <text x="377.2" y="19" text-anchor="middle">Probe · 18 cm</text>
      <path data-forward class="pulse-forward" d="M262.8 60 C305 60 328 31 377.2 31 S449 60 491.6 60" />
      <path data-backward class="pulse-backward" d="" />
      <path id="pulse-lumen" data-wall class="pulse-wall" fill="url(#pulse-lumen-fill)" d="M34 103 H263 C307 103 330 95 377 95 S448 103 492 103 H606 V157 H492 C448 157 426 165 377 165 S307 157 263 157 H34 Z" />
      <g clip-path="url(#pulse-lumen-clip)">
        <path class="pulse-guide pulse-dashed" d="M377.2 92 V168" />
        <g class="pulse-particles" data-particles>
          <circle cx="70" cy="116" r="2.3" /><circle cx="118" cy="143" r="2" />
          <circle cx="170" cy="119" r="2.6" /><circle cx="230" cy="145" r="2.2" />
          <circle cx="277" cy="114" r="2" /><circle cx="330" cy="146" r="2.3" />
          <circle cx="391" cy="115" r="2.6" /><circle cx="447" cy="148" r="2" />
          <circle cx="491" cy="116" r="2.2" /><circle cx="550" cy="143" r="2.6" />
          <circle cx="585" cy="118" r="2.2" />
        </g>
        <path data-flow class="pulse-flow" d="M315 130 h32 m-6 -4 6 4 -6 4 M372 130 h38 m-6 -4 6 4 -6 4 M429 130 h22 m-6 -4 6 4 -6 4" />
        <circle data-tracer class="pulse-tracer" cx="288" cy="138" r="5" />
      </g>
      <path class="pulse-axis" d="M34 190 H606 M34 187 v6 M320 187 v6 M606 187 v6" />
      <text x="34" y="215">0 cm</text>
      <text x="320" y="215" text-anchor="middle">15 cm</text>
      <text x="606" y="215" text-anchor="end">30 cm</text>
    </svg>
    <p class="pulse-fallback" data-fallback>At 40 ms, the forward pulse peaks at the 18 cm probe. The tracer has moved about 0.94 mm from its start at 12 cm.</p>
    <div class="pulse-controls" data-controls hidden>
      <button type="button" data-play>Play</button>
      <label class="pulse-time">
        <span>Time <span class="pulse-value" data-time>40 ms</span></span>
        <input data-scrub type="range" min="0" max="120" value="40" aria-label="Time" />
      </label>
      <label>
        <span>Outlet impedance</span>
        <select data-load>
          <option value="0.5">Lower (0.5 × tube)</option>
          <option value="1" selected>Matched (1 × tube)</option>
          <option value="2">Higher (2 × tube)</option>
        </select>
      </label>
    </div>
    <dl class="pulse-readouts" data-readouts hidden>
      <div><dt>Pressure reflection</dt><dd data-reflection>0</dd></div>
      <div><dt>Tracer displacement</dt><dd data-displacement>0.94 mm</dd></div>
    </dl>
  </div>
  <div class="pulse-charts" data-charts hidden></div>
  <figcaption>Solid and dashed curves show forward and reflected pressure. Dots move with the blood, and arrows show local flow direction. The figure enlarges fluid displacement 14× and exaggerates wall motion. The tracer readout uses the physical scale.</figcaption>
</figure>

Outlet impedance, the pressure change per unit change in flow, determines the
reflected wave. Select a lower load to see a reflected pressure drop. Select a
higher load to see a reflected pressure rise. With a matched load, the pulse
leaves without a reflection.

## Conservation of mass and momentum

The tube wall moves and does not let blood pass through it. Blood is
incompressible and has constant density <var>ρ</var> in kg/m³. Position
<var>x</var> is in meters and time <var>t</var> is in seconds. At each position,
<var>A</var> is area in m², <var>u</var> is mean velocity in m/s, and
<var>P</var> is pressure in Pa. Flow <var>Q</var> equals <var>Au</var> in m³/s.

Consider a short slice of the tube. Its volume changes at the rate that
flow enters minus the rate that flow leaves. Divide this balance by the slice
length and take the limit as the length tends to zero.

<div class="docs-equation">
  <math display="block">
    <mfrac><mrow><mo>∂</mo><mi>A</mi></mrow><mrow><mo>∂</mo><mi>t</mi></mrow></mfrac>
    <mo>+</mo>
    <mfrac>
      <mrow><mo>∂</mo><mo>(</mo><mi>A</mi><mi>u</mi><mo>)</mo></mrow>
      <mrow><mo>∂</mo><mi>x</mi></mrow>
    </mfrac>
    <mo>=</mo><mn>0</mn>
  </math>
</div>

The same slice gains momentum through inflow and loses it through outflow.
Assume a flat velocity profile, neglect friction and gravity, and take the
axial pressure force per unit length as
<math><mo>−</mo><mi>A</mi><mfrac><mrow><mo>∂</mo><mi>P</mi></mrow><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac></math>.
The slice balance divided by density gives

<div class="docs-equation">
  <math display="block">
    <mfrac>
      <mrow><mo>∂</mo><mo>(</mo><mi>A</mi><mi>u</mi><mo>)</mo></mrow>
      <mrow><mo>∂</mo><mi>t</mi></mrow>
    </mfrac>
    <mo>+</mo>
    <mfrac>
      <mrow><mo>∂</mo><mo>(</mo><mi>A</mi><msup><mi>u</mi><mn>2</mn></msup><mo>)</mo></mrow>
      <mrow><mo>∂</mo><mi>x</mi></mrow>
    </mfrac>
    <mo>=</mo><mo>−</mo><mfrac><mi>A</mi><mi>ρ</mi></mfrac>
    <mfrac><mrow><mo>∂</mo><mi>P</mi></mrow><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac>
  </math>
</div>

Expand the derivatives and use mass conservation to cancel the terms that
multiply <var>u</var>. Divide by <var>A</var> to get the velocity equation.

<div class="docs-equation">
  <math display="block">
    <mfrac><mrow><mo>∂</mo><mi>u</mi></mrow><mrow><mo>∂</mo><mi>t</mi></mrow></mfrac>
    <mo>+</mo><mi>u</mi>
    <mfrac><mrow><mo>∂</mo><mi>u</mi></mrow><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac>
    <mo>+</mo><mfrac><mn>1</mn><mi>ρ</mi></mfrac>
    <mfrac><mrow><mo>∂</mo><mi>P</mi></mrow><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac>
    <mo>=</mo><mn>0</mn>
  </math>
</div>

## Elastic pressure–area law

The wall law gives the pressure for each cross-sectional area. Let
<var>A</var><sub>0</sub> and <var>P</var><sub>0</sub> be the reference area and
pressure. The external pressure is constant. Set the wall viscosity parameter
Γ to zero and the dimensionless strain-stiffening parameter α to 0.5. These
are the elastic settings for this reference case. [Reavette et al., equation 5 and Appendix 1](https://doi.org/10.1177/0954411920926094).

Reavette et al. set the local wave speed to
<var>c</var> = <var>c</var><sub>0</sub> exp[α(<var>P</var> − <var>P</var><sub>0</sub>)/(2ρ<var>c</var><sub>0</sub>²)].
The relation <var>c</var>² = (<var>A</var>/ρ) d<var>P</var>/d<var>A</var> gives
d<var>A</var>/<var>A</var> = d<var>P</var>/(ρ<var>c</var>²). Integrate from
the reference state and solve for pressure.

<div class="docs-equation">
  <math display="block">
    <mi>κ</mi><mo>=</mo><mn>1</mn><mo>−</mo><mi>α</mi><mi>ln</mi><mo>(</mo>
    <mfrac><mi>A</mi><msub><mi>A</mi><mn>0</mn></msub></mfrac><mo>)</mo>
  </math>
  <math display="block">
    <mi>P</mi><mo>(</mo><mi>A</mi><mo>)</mo><mo>=</mo><msub><mi>P</mi><mn>0</mn></msub>
    <mo>−</mo><mfrac><mrow><mi>ρ</mi><msubsup><mi>c</mi><mn>0</mn><mn>2</mn></msubsup></mrow><mi>α</mi></mfrac>
    <mi>ln</mi><mi>κ</mi>
  </math>
</div>

The law requires <var>A</var> &gt; 0 and κ &gt; 0. Its stiffness parameter
<var>β</var> equals 2ρ<var>c</var><sub>0</sub>²/√<var>A</var><sub>0</sub> in
Pa/m. Differentiation gives d<var>P</var>/d<var>A</var> =
ρ<var>c</var><sub>0</sub>²/(<var>A</var>κ).

## How the wave travels

Characteristics are paths along which wave information travels. Write the
mass and velocity equations in terms of <var>A</var> and <var>u</var>. In the
matrix that multiplies their spatial derivatives, both diagonal entries are
<var>u</var>. The other entries are <var>A</var> and
(d<var>P</var>/d<var>A</var>)/ρ. The characteristic speeds λ solve
(<var>u</var> − λ)² − (<var>A</var>/ρ) d<var>P</var>/d<var>A</var> = 0.

<div class="docs-equation">
  <math display="block">
    <msub><mi>λ</mi><mo>±</mo></msub><mo>=</mo><mi>u</mi><mo>±</mo><mi>c</mi><mo>(</mo><mi>A</mi><mo>)</mo>
  </math>
  <math display="block">
    <mi>c</mi><mo>(</mo><mi>A</mi><mo>)</mo><mo>=</mo>
    <mfrac><msub><mi>c</mi><mn>0</mn></msub><msqrt><mi>κ</mi></msqrt></mfrac>
  </math>
</div>

For small disturbances about the reference state at rest, write
<var>p</var> = <var>P</var> − <var>P</var><sub>0</sub>. To first order,
<var>p</var> = (ρ<var>c</var><sub>0</sub>²/<var>A</var><sub>0</sub>)(<var>A</var> − <var>A</var><sub>0</sub>).
Drop products of disturbances in the conservation equations to get the
linear equations.

<div class="docs-equation">
  <math display="block">
    <mfrac><mrow><mo>∂</mo><mi>p</mi></mrow><mrow><mo>∂</mo><mi>t</mi></mrow></mfrac>
    <mo>+</mo><mi>ρ</mi><msubsup><mi>c</mi><mn>0</mn><mn>2</mn></msubsup>
    <mfrac><mrow><mo>∂</mo><mi>u</mi></mrow><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac>
    <mo>=</mo><mn>0</mn>
  </math>
  <math display="block">
    <mfrac><mrow><mo>∂</mo><mi>u</mi></mrow><mrow><mo>∂</mo><mi>t</mi></mrow></mfrac>
    <mo>+</mo><mfrac><mn>1</mn><mi>ρ</mi></mfrac>
    <mfrac><mrow><mo>∂</mo><mi>p</mi></mrow><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac>
    <mo>=</mo><mn>0</mn>
  </math>
</div>

Adding and subtracting these equations in pressure units gives waves that
travel at +<var>c</var><sub>0</sub> and −<var>c</var><sub>0</sub>.

If <var>p</var><sub>+</sub> and <var>p</var><sub>−</sub> are the forward and
reflected pressure changes, then

<div class="docs-equation">
  <math display="block">
    <mi>p</mi><mo>=</mo><msub><mi>p</mi><mo>+</mo></msub><mo>+</mo><msub><mi>p</mi><mo>−</mo></msub>
  </math>
  <math display="block">
    <mi>u</mi><mo>=</mo>
    <mfrac>
      <mrow><msub><mi>p</mi><mo>+</mo></msub><mo>−</mo><msub><mi>p</mi><mo>−</mo></msub></mrow>
      <mrow><mi>ρ</mi><msub><mi>c</mi><mn>0</mn></msub></mrow>
    </mfrac>
  </math>
</div>

## What happens at the outlet

The tube impedance <var>Z</var><sub>c</sub> =
ρ<var>c</var><sub>0</sub>/<var>A</var><sub>0</sub> has units Pa·s/m³.
At the outlet, the load <var>Z</var><sub>L</sub> sets the pressure change to
<var>Z</var><sub>L</sub> times the flow change. To first order, the flow change
is <var>A</var><sub>0</sub><var>u</var>. Substitute the wave expressions and
solve for the pressure reflection coefficient <var>R</var>.

<div class="docs-equation">
  <math display="block">
    <mi>R</mi><mo>=</mo><mfrac><msub><mi>p</mi><mo>−</mo></msub><msub><mi>p</mi><mo>+</mo></msub></mfrac><mo>=</mo>
    <mfrac>
      <mrow><msub><mi>Z</mi><mi>L</mi></msub><mo>−</mo><msub><mi>Z</mi><mi>c</mi></msub></mrow>
      <mrow><msub><mi>Z</mi><mi>L</mi></msub><mo>+</mo><msub><mi>Z</mi><mi>c</mi></msub></mrow>
    </mfrac>
  </math>
</div>

- Lower load, <var>Z</var><sub>L</sub> = 0.5<var>Z</var><sub>c</sub>, gives <var>R</var> = −1/3.
- Matched load, <var>Z</var><sub>L</sub> = <var>Z</var><sub>c</sub>, gives <var>R</var> = 0.
- Higher load, <var>Z</var><sub>L</sub> = 2<var>Z</var><sub>c</sub>, gives <var>R</var> = +1/3.

The inlet launches one forward pulse and lets any returning wave leave.
The model includes one reflection from a constant outlet load.

## Reference case

- The tube length is 0.30 m. The reference radius is 10 mm, pressure is 10 kPa, and blood density is 1,060 kg/m³.
- The reference wave speed is 6 m/s. The pulse starts at the inlet at 0 ms and has a 20 ms sine-squared profile with a peak of 600 Pa.
- The pressure front reaches the outlet at 0.30 m / 6 m/s = 50 ms. Its peak arrives 10 ms later.
- At the 18 cm probe, the forward front arrives at 30 ms. At a mismatched outlet, the reflected front returns to the probe at 70 ms.
- The tracer starts at 12 cm. Its first-order displacement is the time integral of velocity at that starting point.

The experiment uses the linear equations for wave motion and tracer
displacement. It shows pressure and velocity changes from the resting state.
