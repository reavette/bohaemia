# Method of characteristics

The method of characteristics reduces the governing equations to relations
along paths in space and time. For inviscid flow in a uniform elastic vessel,
each of the two characteristic families carries a Riemann invariant, a
quantity that remains constant along its path. At a boundary, one invariant
can arrive from the vessel interior while the boundary condition determines
the other.

## Space–time experiment

<figure class="pulse-experiment" data-pulse-experiment data-initial-load="2">
  <div class="characteristics-layout" data-characteristics>
    <div class="characteristics-vessel">
--8<-- "docs-includes/pulse-vessel.html"
      <section class="pulse-panel characteristic-outlet" aria-labelledby="outlet-title">
        <div class="characteristic-outlet-header">
          <h3 id="outlet-title">Outlet state</h3>
          <button type="button" data-inspect-outlet hidden>Inspect pulse peak</button>
        </div>
        <p data-outlet-stage>The incident pulse has yet to reach the outlet.</p>
        <dl class="characteristic-values">
          <div class="characteristic-from-vessel"><dt>From the vessel</dt><dd><var>w</var><sub>+</sub> = <span data-outlet-plus>0.00</span></dd></div>
          <div class="characteristic-from-load"><dt>From the load</dt><dd><var>w</var><sub>−</sub> = <span data-outlet-minus>0.00</span></dd></div>
          <div><dt>Scaled area change</dt><dd><var>a</var> = <span data-outlet-area>0.00</span></dd></div>
          <div><dt>Scaled velocity</dt><dd><var>v</var> = <span data-outlet-velocity>0.00</span></dd></div>
        </dl>
      </section>
    </div>
    <section class="pulse-panel characteristics-panel" aria-labelledby="characteristics-title">
      <h3 id="characteristics-title">Space–time diagram</h3>
      <div class="pulse-legend" aria-hidden="true">
        <span class="pulse-forward-key">C+ towards outlet</span>
        <span class="pulse-backward-key">C− towards inlet</span>
      </div>
      <svg class="characteristics-diagram" viewBox="0 0 354 260" role="img" aria-label="Scaled position increases from inlet to outlet. Scaled time increases upward. The solid forward characteristic reaches the outlet at time 1. The dashed return characteristic reaches the inlet at time 2. A shaded band marks the incident pulse. A second band appears for a reflecting load.">
        <path class="characteristic-grid" d="M44 22 H310 M44 54 H310 M44 134 H310 M177 22 V214" />
        <path class="pulse-axis" d="M44 22 V214 H310 M310 22 V214" />
        <path class="characteristic-forward-band" d="M44 214 L310 134 V102 L44 182 Z" />
        <path class="characteristic-return-band" d="M310 134 L44 54 V22 L310 102 Z" />
        <path class="pulse-forward" d="M44 214 L310 134" />
        <path class="pulse-backward characteristic-return" d="M310 134 L44 54" />
        <path class="characteristic-outlet-edge" d="M310 134 V102" />
        <path class="characteristic-time" data-characteristic-cursor d="M44 150 H310" />
        <path class="pulse-forward characteristic-slice" data-incident-slice d="M150.4 150 H256.8" />
        <path class="pulse-backward characteristic-slice" data-reflected-slice />
        <circle class="characteristic-arrival" cx="310" cy="134" r="4" />
        <text x="35" y="26" text-anchor="end">2.4</text>
        <text x="35" y="58" text-anchor="end">2</text>
        <text x="35" y="138" text-anchor="end">1</text>
        <text x="35" y="218" text-anchor="end">0</text>
        <text x="44" y="233">Inlet · 0</text>
        <text x="310" y="233" text-anchor="end">Outlet · 1</text>
        <text x="177" y="252" text-anchor="middle">Scaled position x/L</text>
        <text transform="translate(13 118) rotate(-90)" text-anchor="middle">Scaled time τ</text>
      </svg>
      <p class="characteristic-caption" data-return-description>The dashed line shows the return path. A matched load produces no reflected pulse.</p>
    </section>
  </div>
  <figcaption>The horizontal cursor marks the same time in the vessel and the space–time diagram. The shaded regions show where each finite-duration pressure pulse can be present. Both families are straight in this linearised reference case.</figcaption>
</figure>

The incident wavefront reaches the outlet at τ = 1. The reflected wavefront
reaches the inlet at τ = 2 when the terminal impedance differs from the tube
impedance. The packet lasts 0.40 transit times, so the reflected tail clears
the inlet at τ = 2.40. Each characteristic carries wave information. The
tracer follows a fluid parcel at the local fluid velocity.

## Characteristic families and invariants

We use the [mass equation](elastic-pulse.md#eq-mass-conservation) and
[velocity equation](elastic-pulse.md#eq-velocity-balance) for a uniform vessel
with an elastic wall. Write <var>u</var><sub>0</sub> for
the reference velocity and <var>A</var><sub>0</sub> for the reference area.
The wave speed <var>c</var> depends on area through the
[pressure–area law](elastic-pulse.md#eq-pressure-area-law). The two families,
denoted C+ and C−, follow the characteristic speeds derived in the
[elastic pulse chapter](elastic-pulse.md#eq-characteristic-speeds).

<div class="docs-equation">
  <div class="equation-row" id="eq-characteristic-paths">
    <math display="block">
      <mfrac><mrow><mo>d</mo><mi>x</mi></mrow><mrow><mo>d</mo><mi>t</mi></mrow></mfrac>
      <mo>=</mo><mi>u</mi><mo>±</mo><mi>c</mi>
    </math>
    <a class="equation-label" href="#eq-characteristic-paths" aria-label="Equation 1">(1)</a>
  </div>
</div>

Along each family, the chain rule combines the time derivative with the axial
derivative multiplied by the corresponding characteristic speed. Combine the
velocity equation with ±<var>c</var>/<var>A</var> times the mass equation.
The result is the total derivative of the corresponding invariant.

<div class="docs-equation">
  <div class="equation-row" id="eq-riemann-invariants">
    <math display="block">
      <msub><mi>W</mi><mo>±</mo></msub><mo>=</mo><mi>u</mi><mo>−</mo><msub><mi>u</mi><mn>0</mn></msub>
      <mo>±</mo><mi>Φ</mi><mo stretchy="false">(</mo><mi>A</mi><mo stretchy="false">)</mo>
      <mo>,</mo><mspace width="0.8em"/>
      <mfrac><mrow><mo>d</mo><msub><mi>W</mi><mo>±</mo></msub></mrow><mrow><mo>d</mo><mi>t</mi></mrow></mfrac>
      <mo>=</mo><mn>0</mn>
    </math>
    <a class="equation-label" href="#eq-riemann-invariants" aria-label="Equation 2">(2)</a>
  </div>
  <div class="equation-row" id="eq-characteristic-integral">
    <math display="block">
      <mi>Φ</mi><mo stretchy="false">(</mo><mi>A</mi><mo stretchy="false">)</mo><mo>=</mo>
      <msubsup><mo>∫</mo><msub><mi>A</mi><mn>0</mn></msub><mi>A</mi></msubsup>
      <mfrac><mrow><mi>c</mi><mo stretchy="false">(</mo><mi>s</mi><mo stretchy="false">)</mo></mrow><mi>s</mi></mfrac>
      <mo>d</mo><mi>s</mi>
    </math>
    <a class="equation-label" href="#eq-characteristic-integral" aria-label="Equation 3">(3)</a>
  </div>
</div>

Each <var>W</var><sub>±</sub> remains constant along its corresponding path
while the flow remains smooth. For the Reavette law, write κ =
1 − α ln(<var>A</var>/<var>A</var><sub>0</sub>). The following form of
[Eq. (3)](#eq-characteristic-integral) applies for <var>A</var> &gt; 0 and κ &gt; 0.
It also applies at α = 0. [Reavette et al., Appendix 1](https://doi.org/10.1177/0954411920926094)

<div class="docs-equation">
  <div class="equation-row" id="eq-reavette-characteristic-integral">
    <math display="block">
      <mi>Φ</mi><mo stretchy="false">(</mo><mi>A</mi><mo stretchy="false">)</mo><mo>=</mo>
      <mfrac>
        <mrow><mn>2</mn><msub><mi>c</mi><mn>0</mn></msub><mi>ln</mi><mo stretchy="false">(</mo><mi>A</mi><mo>/</mo><msub><mi>A</mi><mn>0</mn></msub><mo stretchy="false">)</mo></mrow>
        <mrow><mn>1</mn><mo>+</mo><msqrt><mi>κ</mi></msqrt></mrow>
      </mfrac>
    </math>
    <a class="equation-label" href="#eq-reavette-characteristic-integral" aria-label="Equation 4">(4)</a>
  </div>
</div>

## Recovering area and velocity

The sum of the invariants gives velocity. Their difference gives the value of
the characteristic integral. Let <var>z</var> denote that difference divided
by 2<var>c</var><sub>0</sub>. Inverting the integral on the branch
1 − α<var>z</var>/2 &gt; 0 gives the area.

<div class="docs-equation">
  <div class="equation-row" id="eq-recovered-velocity">
    <math display="block">
      <mi>u</mi><mo>=</mo><msub><mi>u</mi><mn>0</mn></msub><mo>+</mo>
      <mfrac><mrow><msub><mi>W</mi><mo>+</mo></msub><mo>+</mo><msub><mi>W</mi><mo>−</mo></msub></mrow><mn>2</mn></mfrac>
    </math>
    <a class="equation-label" href="#eq-recovered-velocity" aria-label="Equation 5">(5)</a>
  </div>
  <div class="equation-row" id="eq-recovered-area">
    <math display="block">
      <mi>A</mi><mo>=</mo><msub><mi>A</mi><mn>0</mn></msub><mi>exp</mi>
      <mrow><mo>(</mo><mi>z</mi><mo>−</mo><mfrac><mrow><mi>α</mi><msup><mi>z</mi><mn>2</mn></msup></mrow><mn>4</mn></mfrac><mo>)</mo></mrow>
    </math>
    <a class="equation-label" href="#eq-recovered-area" aria-label="Equation 6">(6)</a>
  </div>
</div>

## Boundary information and reflection

In subcritical flow, the magnitude of the fluid velocity is less than the
wave speed. C+ travels downstream and C− travels upstream. At the outlet, C+
brings <var>W</var><sub>+</sub> from the interior. The terminal load determines
<var>W</var><sub>−</sub>, which travels back into the vessel. At the inlet,
C− carries information from the interior and the prescribed inflow determines
<var>W</var><sub>+</sub>.

The experiment linearises about rest. It scales each invariant by twice the
peak incident fluid velocity. In that scaling, <var>w</var><sub>+</sub>
equals the scaled incident pressure and <var>w</var><sub>−</sub> equals the
negative of the scaled reflected pressure. Thus the
[pressure reflection coefficient](elastic-pulse.md#eq-pressure-reflection)
<var>R</var> determines the returning invariant as follows.

<div class="docs-equation">
  <div class="equation-row" id="eq-reflected-invariant">
    <math display="block">
      <msub><mi>w</mi><mo>−</mo></msub><mo>=</mo><mo>−</mo><mi>R</mi><msub><mi>w</mi><mo>+</mo></msub>
    </math>
    <a class="equation-label" href="#eq-reflected-invariant" aria-label="Equation 7">(7)</a>
  </div>
</div>

The outlet readout scales the area change <var>a</var> and fluid velocity
<var>v</var> by their peak incident values. The linearised wall law gives
the same scaled perturbation for area and pressure. Adding and subtracting
the invariants gives the two displayed quantities.

<div class="docs-equation">
  <div class="equation-row" id="eq-scaled-outlet-state">
    <math display="block">
      <mi>a</mi><mo>=</mo><msub><mi>w</mi><mo>+</mo></msub><mo>−</mo><msub><mi>w</mi><mo>−</mo></msub>
      <mo>,</mo><mspace width="1em"/><mi>v</mi><mo>=</mo><msub><mi>w</mi><mo>+</mo></msub><mo>+</mo><msub><mi>w</mi><mo>−</mo></msub>
    </math>
    <a class="equation-label" href="#eq-scaled-outlet-state" aria-label="Equation 8">(8)</a>
  </div>
</div>

At the outlet peak (τ = 1.20), the higher load gives
<var>w</var><sub>+</sub> = 1 and <var>w</var><sub>−</sub> = −1/3. The
reconstructed area change is 4/3 and velocity is 2/3. A matched load gives
<var>w</var><sub>−</sub> = 0, so both reconstructed values equal 1.
