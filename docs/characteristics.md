# Method of characteristics

The method of characteristics reduces the governing equations to relations
along paths in space and time. For inviscid flow in a uniform elastic vessel,
each of the two characteristic families carries a Riemann invariant, a
quantity that remains constant along its path. At a boundary, one invariant
can arrive from the vessel interior while the boundary condition determines
the other.

## Characteristic families and invariants

We use the [mass equation](elastic-pulse.md#eq-mass-conservation) and
[velocity equation](elastic-pulse.md#eq-velocity-balance) for a uniform vessel
with an elastic wall. The reference velocity and area are
<var>u</var><sub>0</sub> and <var>A</var><sub>0</sub>, respectively.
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
derivative multiplied by the corresponding characteristic speed. The sum of
the velocity equation and ±<var>c</var>/<var>A</var> times the mass equation
gives the total derivative of the corresponding invariant.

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
while the flow remains smooth. For the exponential wave-speed wall model
at Γ = 0, κ equals
1 − α ln(<var>A</var>/<var>A</var><sub>0</sub>). The following form of
[Eq. (3)](#eq-characteristic-integral) applies for <var>A</var> &gt; 0 and κ &gt; 0.
It also applies at α = 0 ([Reavette et al., 2020, Appendix 1](references.md#reavette-2020)).

<div class="docs-equation">
  <div class="equation-row" id="eq-wall-characteristic-integral">
    <math display="block">
      <mi>Φ</mi><mo stretchy="false">(</mo><mi>A</mi><mo stretchy="false">)</mo><mo>=</mo>
      <mfrac>
        <mrow><mn>2</mn><msub><mi>c</mi><mn>0</mn></msub><mi>ln</mi><mo stretchy="false">(</mo><mi>A</mi><mo>/</mo><msub><mi>A</mi><mn>0</mn></msub><mo stretchy="false">)</mo></mrow>
        <mrow><mn>1</mn><mo>+</mo><msqrt><mi>κ</mi></msqrt></mrow>
      </mfrac>
    </math>
    <a class="equation-label" href="#eq-wall-characteristic-integral" aria-label="Equation 4">(4)</a>
  </div>
</div>

## Recovering area and velocity

The sum of the invariants gives velocity. Their difference gives the value of
the characteristic integral. The variable <var>z</var> is the invariant
difference divided by 2<var>c</var><sub>0</sub>. Inverting the integral on the branch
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
C− carries information from the interior and the
[prescribed inflow](inlet-flow.md) determines <var>W</var><sub>+</sub>.

<figure class="pulse-experiment docs-schematic">
  <svg viewBox="0 0 580 176" role="img" aria-labelledby="boundary-schematic-title" aria-describedby="boundary-schematic-desc">
    <title id="boundary-schematic-title">Characteristic information at a subcritical inlet and outlet</title>
    <desc id="boundary-schematic-desc">C+ travels from inlet to outlet. The inlet condition helps determine its inlet value, and the vessel interior supplies its outlet value. C− travels from outlet to inlet. The load helps determine its outlet value, and the vessel interior supplies its inlet value.</desc>
    <defs>
      <marker id="boundary-forward-arrow" viewBox="0 0 10 10" markerWidth="9" markerHeight="9" markerUnits="userSpaceOnUse" refX="9" refY="5" orient="auto">
        <path class="characteristic-forward-tone" d="M0 0 L10 5 L0 10 Z" />
      </marker>
      <marker id="boundary-backward-arrow" viewBox="0 0 10 10" markerWidth="9" markerHeight="9" markerUnits="userSpaceOnUse" refX="9" refY="5" orient="auto">
        <path class="characteristic-backward-tone" d="M0 0 L10 5 L0 10 Z" />
      </marker>
    </defs>
    <path class="schematic-guide" d="M48 37 V151 M532 37 V151" />
    <path class="pulse-forward" d="M48 84 H532" marker-end="url(#boundary-forward-arrow)" />
    <path class="pulse-backward" d="M532 138 H48" marker-end="url(#boundary-backward-arrow)" />
    <text x="48" y="27" text-anchor="middle">Inlet</text>
    <text x="532" y="27" text-anchor="middle">Outlet</text>
    <text x="58" y="70">Inflow condition</text>
    <text class="characteristic-forward-tone" x="290" y="70" text-anchor="middle">C+</text>
    <text x="522" y="70" text-anchor="end">From interior</text>
    <text x="58" y="124">From interior</text>
    <text class="characteristic-backward-tone" x="290" y="124" text-anchor="middle">C−</text>
    <text x="522" y="124" text-anchor="end">Outlet load</text>
  </svg>
  <figcaption>At each end, the outgoing invariant comes from the vessel interior. The boundary condition and that invariant together determine the incoming invariant.</figcaption>
</figure>

At a [bifurcation](bifurcations.md), the endpoint invariants from three vessel
interiors are coupled by conservation of flow and continuity of total pressure.

In the linearised model about rest, each invariant is normalised by twice
the peak incident fluid velocity. In that scaling, <var>w</var><sub>+</sub>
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

The scaled area change <var>a</var> and fluid velocity <var>v</var> use
their respective incident-wave peaks as reference values. The linearised wall
law gives the same scaled perturbation for area and pressure. The invariant
difference and sum give <var>a</var> and <var>v</var>, respectively.

<div class="docs-equation">
  <div class="equation-row" id="eq-scaled-outlet-state">
    <math display="block">
      <mi>a</mi><mo>=</mo><msub><mi>w</mi><mo>+</mo></msub><mo>−</mo><msub><mi>w</mi><mo>−</mo></msub>
      <mo>,</mo><mspace width="1em"/><mi>v</mi><mo>=</mo><msub><mi>w</mi><mo>+</mo></msub><mo>+</mo><msub><mi>w</mi><mo>−</mo></msub>
    </math>
    <a class="equation-label" href="#eq-scaled-outlet-state" aria-label="Equation 8">(8)</a>
  </div>
</div>

## Characteristic reconstruction experiment { #space-time-experiment }

The reconstruction evaluates the pressure perturbation and axial velocity
at τ = 1.20 from the analytical vessel state at τ = 1.15. The experiment
uses the linearised reference case, for which the characteristic speeds are
±1 in scaled coordinates. Each characteristic intersects the earlier time
level at its foot, 0.05 tube lengths upstream or downstream of the
evaluation point.

The invariant evaluated at each foot is conserved along its characteristic.
Their difference gives the scaled pressure perturbation and their sum gives
the scaled velocity by [Eq. (8)](#eq-scaled-outlet-state). At fixed position
and time, increasing the outlet impedance above the matched value leaves the
incident invariant unchanged and makes the returning invariant negative
where the reflected pulse is present. This contribution increases the
reconstructed pressure and reduces the velocity.

The full-tube diagram locates the reconstruction within the pulse transit.
The incident front reaches the outlet at τ = 1. For a mismatched outlet,
the reflected front reaches the inlet at τ = 2 and the tail clears it at
τ = 2.40. The [elastic pulse experiment](elastic-pulse.md#pulse-experiment)
presents the corresponding wave propagation and fluid motion.

<figure class="pulse-experiment" data-characteristic-experiment>
  <section class="pulse-panel characteristic-worked characteristic-overview" aria-labelledby="overview-heading">
    <h3 id="overview-heading">Full-tube space–time diagram</h3>
    <svg class="characteristics-diagram" viewBox="0 0 420 214" role="img" aria-labelledby="overview-heading" aria-describedby="overview-description">
      <desc id="overview-description">The incident wave travels from inlet to outlet in one transit time. The return path travels from outlet to inlet in the next transit time. Shaded regions show the pulse duration. An outlined region marks the coordinates of the local reconstruction.</desc>
      <path class="characteristic-grid" d="M57 26 H389 M57 50 H389 M57 110 H389 M223 26 V170" />
      <path class="pulse-axis" d="M57 26 V170 H389 V26" />
      <path class="characteristic-band characteristic-forward-tone" d="M57 170 L389 110 V86 L57 146 Z" />
      <path class="characteristic-band characteristic-backward-tone" data-overview-reflected d="M389 110 L57 50 V26 L389 86 Z" />
      <path class="pulse-forward" d="M57 170 L389 110" />
      <path class="pulse-backward" data-overview-return d="M389 110 L57 50" />
      <text class="characteristic-forward-tone" x="130" y="129">C+ incident</text>
      <text class="characteristic-backward-tone" x="104" y="86">C− return</text>
      <circle class="characteristic-forward-tone" cx="389" cy="110" r="4" />
      <rect class="characteristic-locator" x="256.2" y="98" width="132.8" height="3" />
      <circle class="characteristic-target" data-overview-target cx="355.8" cy="98" r="4.5" />
      <text x="7" y="16">Time τ</text>
      <text x="48" y="31" text-anchor="end">2.40</text>
      <text x="48" y="55" text-anchor="end">2</text>
      <text x="48" y="115" text-anchor="end">1</text>
      <text x="48" y="175" text-anchor="end">0</text>
      <text x="57" y="190">Inlet · 0</text>
      <text x="389" y="190" text-anchor="end">Outlet · 1</text>
      <text x="223" y="209" text-anchor="middle">Scaled position</text>
    </svg>
    <p class="characteristic-clock"><span class="characteristic-locator-key">Reconstruction interval</span> · Shaded regions indicate pulse extent</p>
    <p class="characteristic-clock" data-overview-status>Higher outlet impedance produces a positive reflected pressure perturbation.</p>
  </section>
  <section class="pulse-panel characteristic-worked" aria-labelledby="reconstruction-heading">
    <h3 id="reconstruction-heading">Local reconstruction</h3>
    <svg class="characteristics-diagram" viewBox="0 0 420 160" role="img" aria-labelledby="trace-title" aria-describedby="trace-description">
      <title id="trace-title">Trace two characteristics from a later point</title>
      <desc id="trace-description">Position increases to the right and time increases upwards. Both traces end on the known state line at scaled time 1.15.</desc>
      <defs>
        <marker id="trace-forward-arrow" viewBox="0 0 10 10" markerWidth="9" markerHeight="9" markerUnits="userSpaceOnUse" refX="5" refY="5" orient="auto">
          <path class="characteristic-forward-tone" d="M0 0 L10 5 L0 10 Z" />
        </marker>
        <marker id="trace-backward-arrow" viewBox="0 0 10 10" markerWidth="9" markerHeight="9" markerUnits="userSpaceOnUse" refX="5" refY="5" orient="auto">
          <path class="characteristic-backward-tone" d="M0 0 L10 5 L0 10 Z" />
        </marker>
      </defs>
      <path class="characteristic-grid" d="M57 29 H389 M57 29 V112 M140 29 V112 M223 29 V112 M306 29 V112 M389 29 V112" />
      <path class="characteristic-known" d="M57 112 H389" />
      <text x="7" y="16">Time τ</text>
      <text x="48" y="34" text-anchor="end">1.20</text>
      <text x="48" y="117" text-anchor="end">1.15</text>
      <text x="57" y="134" text-anchor="middle">0.60</text>
      <text x="223" y="134" text-anchor="middle">0.80</text>
      <text x="389" y="134" text-anchor="middle">1.00</text>
      <text x="57" y="154">Scaled position</text>
      <text x="389" y="154" text-anchor="end">Outlet</text>
      <g data-trace-paths>
        <path class="pulse-forward" data-trace-plus d="M306 29 L285.25 70.5 L264.5 112" marker-mid="url(#trace-forward-arrow)" />
        <path class="pulse-backward" data-trace-minus d="M306 29 L326.75 70.5 L347.5 112" marker-mid="url(#trace-backward-arrow)" />
        <circle class="characteristic-forward-tone" data-foot-plus cx="264.5" cy="112" r="4.5" />
        <circle class="characteristic-backward-tone" data-foot-minus cx="347.5" cy="112" r="4.5" />
        <text class="characteristic-forward-tone" data-label-plus x="275.25" y="75.5" text-anchor="end">C+</text>
        <text class="characteristic-backward-tone" data-label-minus x="336.75" y="75.5">C−</text>
      </g>
      <g data-trace-target transform="translate(306 29)">
        <circle class="characteristic-target" r="6" />
        <text class="characteristic-target-label" y="-13" text-anchor="middle">Target</text>
      </g>
    </svg>
    <p class="characteristic-clock">Lower line · Known state at τ = 1.15</p>
    <div data-trace-fallback>
      <p>For an evaluation point at 0.90, the characteristic feet lie at 0.85 and 0.95.</p>
      <p>At the higher outlet impedance, the invariants are <var>w</var><sub>+</sub> = 0.50 and <var>w</var><sub>−</sub> ≈ −0.17.
      The resulting scaled pressure perturbation and axial velocity are 0.67 and 0.33, respectively.</p>
    </div>
    <div data-trace-interactive hidden>
      <p class="characteristic-prompt" aria-live="polite" data-trace-prompt>Local state reconstruction from data at τ = 1.15.</p>
      <div class="pulse-controls characteristic-controls">
        <label class="pulse-time">
          <span>Target position <span class="pulse-value" data-trace-position>0.90</span></span>
          <input type="range" min="0.65" max="0.95" step="0.01" value="0.90" data-trace-slider aria-label="Scaled target position" />
        </label>
        <button type="button" data-trace-action>Characteristic paths</button>
        <label data-trace-load-control hidden>
          <span>Outlet impedance</span>
          <select data-trace-load>
            <option value="0.5">Lower (0.5 × tube)</option>
            <option value="1">Matched (1 × tube)</option>
            <option value="2" selected>Higher (2 × tube)</option>
          </select>
        </label>
      </div>
      <section class="characteristic-step" aria-labelledby="trace-known" data-trace-sources hidden>
        <h3 id="trace-known">Known state at τ = 1.15</h3>
        <dl class="characteristic-values">
          <div class="characteristic-from-vessel">
            <dt>C+ foot at <span class="pulse-value" data-source-plus>0.85</span></dt>
            <dd><var>w</var><sub>+</sub> ≈ <span class="pulse-value" data-value-plus>0.50</span></dd>
          </div>
          <div class="characteristic-from-load">
            <dt>C− foot at <span class="pulse-value" data-source-minus>0.95</span></dt>
            <dd><var>w</var><sub>−</sub> ≈ <span class="pulse-value" data-value-minus>−0.17</span></dd>
          </div>
        </dl>
      </section>
      <section class="characteristic-step" aria-labelledby="trace-result" data-trace-results hidden>
        <h3 id="trace-result">State at the target</h3>
        <dl class="characteristic-values">
          <div>
            <dt>Scaled pressure change</dt>
            <dd><var>w</var><sub>+</sub> − <var>w</var><sub>−</sub> ≈ <span class="pulse-value" data-target-pressure>0.67</span></dd>
            <dd class="characteristic-bar" aria-hidden="true"><span data-pressure-bar></span></dd>
          </div>
          <div>
            <dt>Scaled fluid velocity</dt>
            <dd><var>w</var><sub>+</sub> + <var>w</var><sub>−</sub> ≈ <span class="pulse-value" data-target-velocity>0.33</span></dd>
            <dd class="characteristic-bar" aria-hidden="true"><span data-velocity-bar></span></dd>
          </div>
        </dl>
        <p data-trace-comparison>The reflected contribution raises pressure and lowers fluid velocity relative to the matched outlet.</p>
      </section>
    </div>
  </section>
  <figcaption>The upper panel spans the complete pulse transit. The dot within the outlined interval marks the evaluation point in the lower panel. Arrowheads in the lower panel indicate the direction of the backward trace.</figcaption>
</figure>
