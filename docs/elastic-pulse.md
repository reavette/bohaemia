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
      <span class="pulse-tracer-key">Fluid tracer</span>
    </div>
    <svg class="pulse-vessel" viewBox="0 0 360 136" role="img" aria-label="Elastic tube from 0 to 30 centimeters. The fluid tracer starts at 12 centimeters and the fixed probe is at 18 centimeters.">
      <path data-wall class="pulse-wall" d="M22 46 H148.4 Q176 46 196 39 Q212.8 34 230 39 Q250 46 275.2 46 H338 V92 H275.2 Q250 92 230 99 Q212.8 104 196 99 Q176 92 148.4 92 H22 Z" />
      <line class="pulse-axis pulse-dashed" x1="212.8" y1="32" x2="212.8" y2="105" />
      <text x="212.8" y="24" text-anchor="middle">Probe · 18 cm</text>
      <line class="pulse-axis pulse-dashed" x1="22" y1="69" x2="338" y2="69" />
      <path data-forward class="pulse-forward" d="M148.4 69 Q166 69 180 61 Q212.8 46 246 61 Q261 69 275.2 69" />
      <path data-backward class="pulse-backward" d="" />
      <circle data-tracer class="pulse-tracer" cx="149.4" cy="69" r="4.5" />
      <line class="pulse-axis" x1="22" y1="106" x2="338" y2="106" />
      <path class="pulse-axis" d="M22 104 v5 M180 104 v5 M338 104 v5" />
      <text x="22" y="126">0 cm</text>
      <text x="180" y="126" text-anchor="middle">15 cm</text>
      <text x="338" y="126" text-anchor="end">30 cm</text>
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
  <figcaption>The solid curve shows forward pressure. The dashed curve shows reflected pressure. The figure enlarges wall motion so you can see it.</figcaption>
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

Consider a slice of length Δ<var>x</var>. Its volume changes at the rate that
flow enters minus the rate that flow leaves. Divide this balance by the slice
length and take the limit as the length tends to zero.

<p class="pulse-equation">∂<sub>t</sub>A + ∂<sub>x</sub>(Au) = 0.</p>

The same slice gains momentum through inflow and loses it through outflow.
Assume a flat velocity profile, neglect friction and gravity, and take the
axial pressure force per unit length as −<var>A</var>∂<sub>x</sub><var>P</var>.
The slice balance divided by density gives

<p class="pulse-equation">∂<sub>t</sub>(Au) + ∂<sub>x</sub>(Au²) = −(A/ρ)∂<sub>x</sub>P.</p>

Expand the derivatives and use mass conservation to cancel the terms that
multiply <var>u</var>. Divide by <var>A</var> to get the velocity equation.

<p class="pulse-equation">∂<sub>t</sub>u + u∂<sub>x</sub>u + (1/ρ)∂<sub>x</sub>P = 0.</p>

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

<p class="pulse-equation">κ = 1 − α ln(A/A<sub>0</sub>),<br />
P(A) = P<sub>0</sub> − (ρc<sub>0</sub>²/α) ln κ.</p>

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

<p class="pulse-equation">λ<sub>±</sub> = u ± c(A), &nbsp; c(A) = c<sub>0</sub>/√κ.</p>

For small disturbances about the reference state at rest, write
<var>p</var> = <var>P</var> − <var>P</var><sub>0</sub>. To first order,
<var>p</var> = (ρ<var>c</var><sub>0</sub>²/<var>A</var><sub>0</sub>)(<var>A</var> − <var>A</var><sub>0</sub>).
Drop products of disturbances in the conservation equations. This gives
∂<sub>t</sub><var>p</var> + ρ<var>c</var><sub>0</sub>²∂<sub>x</sub><var>u</var> = 0
and ∂<sub>t</sub><var>u</var> + ∂<sub>x</sub><var>p</var>/ρ = 0.
Adding and subtracting these equations in pressure units gives waves that
travel at +<var>c</var><sub>0</sub> and −<var>c</var><sub>0</sub>.

If <var>p</var><sub>+</sub> and <var>p</var><sub>−</sub> are the forward and
reflected pressure changes, then

<p class="pulse-equation">p = p<sub>+</sub> + p<sub>−</sub>, &nbsp;
u = (p<sub>+</sub> − p<sub>−</sub>)/(ρc<sub>0</sub>).</p>

## What happens at the outlet

The tube impedance <var>Z</var><sub>c</sub> =
ρ<var>c</var><sub>0</sub>/<var>A</var><sub>0</sub> has units Pa·s/m³.
At the outlet, the load <var>Z</var><sub>L</sub> sets the pressure change to
<var>Z</var><sub>L</sub> times the flow change. To first order, the flow change
is <var>A</var><sub>0</sub><var>u</var>. Substitute the wave expressions and
solve for the pressure reflection coefficient <var>R</var>.

<p class="pulse-equation">R = p<sub>−</sub>/p<sub>+</sub> =
(Z<sub>L</sub> − Z<sub>c</sub>)/(Z<sub>L</sub> + Z<sub>c</sub>).</p>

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
