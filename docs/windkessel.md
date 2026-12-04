# Three-element Windkessel outlet

The three-element Windkessel represents the circulation downstream of a
terminal vessel by two resistances and one compliance. The proximal
resistance produces an instantaneous pressure drop. The compliance
stores volume and sustains distal flow after vessel outflow ceases
([Willemet and Alastruey, 2015](references.md#willemet-alastruey-2015)).

## Outlet equations

The proximal resistance <var>R</var><sub>1</sub> lies in series with the
parallel combination of compliance <var>C</var> and distal resistance
<var>R</var><sub>2</sub>. Both resistances are positive and have units of
Pa·s/m³. The compliance is positive and has units of m³/Pa.

Positive <var>Q</var> leaves the vessel and enters the load. The vessel
outlet pressure <var>P</var><sub>o</sub>, compliance pressure
<var>P</var><sub>c</sub> and prescribed distal pressure
<var>P</var><sub>d</sub> use the same pressure reference. The distal
flow <var>Q</var><sub>d</sub> is positive from the compliance node
towards the distal pressure source.

<figure class="pulse-experiment docs-schematic">
  <svg class="windkessel-circuit" viewBox="0 0 420 116" role="img" aria-labelledby="rcr-circuit-title">
    <title id="rcr-circuit-title">Proximal resistance in series with the parallel compliance and distal resistance</title>
    <path class="windkessel-wire" d="M52 36 H96 L101 30 L108 42 L115 30 L122 42 L129 30 L135 36 H208 M208 36 V67 M208 74 V97 M208 36 H320 V47 L314 52 L326 58 L314 64 L326 70 L314 76 L320 81 V97 H208" />
    <path class="windkessel-wire" d="M193 67 H223 M193 74 H223" />
    <circle class="windkessel-outlet-dot" cx="52" cy="36" r="4" />
    <circle class="windkessel-storage-dot" cx="208" cy="36" r="4" />
    <circle class="windkessel-distal-dot" cx="320" cy="97" r="4" />
    <text x="52" y="21" text-anchor="middle">P<tspan baseline-shift="sub" font-size="11">o</tspan></text>
    <text x="115" y="21" text-anchor="middle">R₁</text>
    <text x="208" y="21" text-anchor="middle">P<tspan baseline-shift="sub" font-size="11">c</tspan></text>
    <text x="180" y="76" text-anchor="end">C</text>
    <text x="338" y="68">R₂</text>
    <text x="339" y="103">P<tspan baseline-shift="sub" font-size="11">d</tspan></text>
  </svg>
  <figcaption>The vessel outflow crosses the proximal resistance. At the compliance node, flow divides between storage and the distal resistance.</figcaption>
</figure>

<div class="docs-equation">
  <div class="equation-row" id="eq-rcr-drop">
    <math display="block">
      <msub><mi>P</mi><mi mathvariant="normal">o</mi></msub><mo>−</mo><msub><mi>P</mi><mi mathvariant="normal">c</mi></msub><mo>=</mo><msub><mi>R</mi><mn>1</mn></msub><mi>Q</mi>
    </math>
    <a class="equation-label" href="#eq-rcr-drop" aria-label="Equation 1">(1)</a>
  </div>
  <div class="equation-row" id="eq-rcr-distal-flow">
    <math display="block">
      <msub><mi>Q</mi><mi mathvariant="normal">d</mi></msub><mo>=</mo><mfrac><mrow><msub><mi>P</mi><mi mathvariant="normal">c</mi></msub><mo>−</mo><msub><mi>P</mi><mi mathvariant="normal">d</mi></msub></mrow><msub><mi>R</mi><mn>2</mn></msub></mfrac>
    </math>
    <a class="equation-label" href="#eq-rcr-distal-flow" aria-label="Equation 2">(2)</a>
  </div>
  <div class="equation-row" id="eq-rcr-storage">
    <math display="block">
      <mi>C</mi><mfrac><mrow><mo>d</mo><msub><mi>P</mi><mi mathvariant="normal">c</mi></msub></mrow><mrow><mo>d</mo><mi>t</mi></mrow></mfrac><mo>=</mo><mi>Q</mi><mo>−</mo><msub><mi>Q</mi><mi mathvariant="normal">d</mi></msub>
    </math>
    <a class="equation-label" href="#eq-rcr-storage" aria-label="Equation 3">(3)</a>
  </div>
</div>

The net inflow in [Eq. (3)](#eq-rcr-storage) changes the volume stored in
the compliance. At steady flow, <var>Q</var><sub>d</sub> equals <var>Q</var>,
and the pressure drop from the vessel outlet to the distal source is
the sum of the two resistive drops.

<div class="docs-equation">
  <div class="equation-row" id="eq-rcr-steady">
    <math display="block">
      <msub><mi>P</mi><mi mathvariant="normal">o</mi></msub><mo>−</mo><msub><mi>P</mi><mi mathvariant="normal">d</mi></msub><mo>=</mo>
      <mo stretchy="false">(</mo><msub><mi>R</mi><mn>1</mn></msub><mo>+</mo><msub><mi>R</mi><mn>2</mn></msub><mo stretchy="false">)</mo><mi>Q</mi>
    </math>
    <a class="equation-label" href="#eq-rcr-steady" aria-label="Equation 4">(4)</a>
  </div>
</div>

When vessel outflow becomes zero at time <var>t</var><sub>s</sub>,
the outlet and compliance pressures coincide. Their excess above
<var>P</var><sub>d</sub> decays exponentially with time constant
<var>R</var><sub>2</sub><var>C</var>.

<div class="docs-equation">
  <div class="equation-row" id="eq-rcr-decay">
    <math display="block">
      <msub><mi>P</mi><mi mathvariant="normal">c</mi></msub><mo stretchy="false">(</mo><mi>t</mi><mo stretchy="false">)</mo><mo>−</mo><msub><mi>P</mi><mi mathvariant="normal">d</mi></msub><mo>=</mo>
      <mo>[</mo><msub><mi>P</mi><mi mathvariant="normal">c</mi></msub><mo stretchy="false">(</mo><msub><mi>t</mi><mi mathvariant="normal">s</mi></msub><mo stretchy="false">)</mo><mo>−</mo><msub><mi>P</mi><mi mathvariant="normal">d</mi></msub><mo>]</mo>
      <mi>exp</mi><mo>[</mo><mo>−</mo><mfrac><mrow><mi>t</mi><mo>−</mo><msub><mi>t</mi><mi mathvariant="normal">s</mi></msub></mrow><mrow><msub><mi>R</mi><mn>2</mn></msub><mi>C</mi></mrow></mfrac><mo>]</mo>
    </math>
    <a class="equation-label" href="#eq-rcr-decay" aria-label="Equation 5">(5)</a>
  </div>
</div>

## Characteristic coupling

At a subcritical outlet, the downstream
[characteristic invariant](characteristics.md#eq-riemann-invariants)
arrives from the vessel interior. The outlet model supplies the second
relation between area and velocity through the pressure–area law and
<var>Q</var> = <var>A</var><var>u</var>. The compliance pressure is a
state that depends on the preceding flow history.

The finite-volume network solver holds the outgoing invariant from the
start of the step fixed and solves for a single outlet flow over the step.
With this flow held constant, [Eq. (3)](#eq-rcr-storage) integrates
analytically. The weight <var>w</var> depends on the ratio of the time step
to the compliance time constant.

<div class="docs-equation">
  <div class="equation-row" id="eq-rcr-step-weight">
    <math display="block">
      <mi>w</mi><mo>=</mo><mn>1</mn><mo>−</mo><mi>exp</mi><mo>[</mo><mo>−</mo><mfrac><mrow><mi mathvariant="normal">Δ</mi><mi>t</mi></mrow><mrow><msub><mi>R</mi><mn>2</mn></msub><mi>C</mi></mrow></mfrac><mo>]</mo>
    </math>
    <a class="equation-label" href="#eq-rcr-step-weight" aria-label="Equation 6">(6)</a>
  </div>
  <div class="equation-row" id="eq-rcr-implicit">
    <math display="block">
      <msubsup><mi>P</mi><mi mathvariant="normal">c</mi><mrow><mi>n</mi><mo>+</mo><mn>1</mn></mrow></msubsup><mo>=</mo>
      <mo stretchy="false">(</mo><mn>1</mn><mo>−</mo><mi>w</mi><mo stretchy="false">)</mo><msubsup><mi>P</mi><mi mathvariant="normal">c</mi><mi>n</mi></msubsup><mo>+</mo>
      <mi>w</mi><mo stretchy="false">(</mo><msub><mi>P</mi><mi mathvariant="normal">d</mi></msub><mo>+</mo><msub><mi>R</mi><mn>2</mn></msub><msup><mi>Q</mi><mrow><mi>n</mi><mo>+</mo><mn>1</mn></mrow></msup><mo stretchy="false">)</mo>
    </math>
    <a class="equation-label" href="#eq-rcr-implicit" aria-label="Equation 7">(7)</a>
  </div>
</div>

Substituting [Eq. (7)](#eq-rcr-implicit) into [Eq. (1)](#eq-rcr-drop)
gives an effective outlet resistance of <var>R</var><sub>1</sub> +
<var>w</var><var>R</var><sub>2</sub>. The outlet and compliance pressures both use the
new time level. The finite-volume step uses the solved outlet flow as its
boundary flux, and the compliance receives the same volume over the step.
This is the first-order coupling. The distal volume equals the
integral of [Eq. (2)](#eq-rcr-distal-flow) as the compliance pressure changes
over the step.

The third-order integrator evaluates the proximal pressure drop and
capacitor derivative at each Runge–Kutta stage. It applies the same
stage flow to the artery and the compliance.

## Prescribed-flow experiment

The experiment isolates the load response to an imposed square pulse.
The inlet flow to the load equals <var>Q</var><sub>*</sub> for one pulse
duration <var>t</var><sub>*</sub> and vanishes thereafter. Time is
normalised by <var>t</var><sub>*</sub>. The experiment starts at
<var>P</var><sub>c</sub> = <var>P</var><sub>d</sub> and plots pressure above
<var>P</var><sub>d</sub> in units of <var>R</var><sub>2</sub><var>Q</var><sub>*</sub>.

At τ = 1 the proximal pressure drop disappears, while compliance pressure
remains continuous. The outlet and compliance traces coincide during
drainage. The two controls vary the proximal resistance ratio
<var>R</var><sub>1</sub>/<var>R</var><sub>2</sub> and the scaled decay time
<var>R</var><sub>2</sub><var>C</var>/<var>t</var><sub>*</sub> independently.

<figure class="pulse-experiment" data-windkessel-experiment>
  <div class="pulse-panel windkessel-panel">
    <div class="pulse-legend windkessel-legend">
      <span class="windkessel-outlet-key">Outlet pressure</span>
      <span class="windkessel-storage-key">Compliance pressure</span>
    </div>
    <svg class="windkessel-plot" viewBox="0 0 420 261" role="img" aria-labelledby="rcr-plot-title">
      <title id="rcr-plot-title">Flow pulse, outlet pressure and compliance pressure against scaled time</title>
      <path class="windkessel-grid" d="M55 49 H393 M55 80 H393 M55 116 H393 M55 152 H393 M55 188 H393 M55 224 H393 M224 49 V224 M308.5 49 V224" />
      <path class="windkessel-stop" d="M139.5 42 V224" />
      <path class="windkessel-flow" d="M55 49 H139.5 V80 H393" />
      <text x="55" y="24">Scaled flow</text>
      <text x="149" y="46">Flow cessation</text>
      <text x="44" y="54" text-anchor="end">1</text>
      <text x="44" y="85" text-anchor="end">0</text>
      <text x="55" y="105">Scaled pressure</text>
      <text x="44" y="121" text-anchor="end">1.5</text>
      <text x="44" y="157" text-anchor="end">1.0</text>
      <text x="44" y="193" text-anchor="end">0.5</text>
      <text x="44" y="229" text-anchor="end">0</text>
      <path class="windkessel-outlet-trace" data-rcr-outlet-trace d="M55.00 206.00 L65.56 195.58 L76.12 186.68 L86.69 179.06 L97.25 172.54 L107.81 166.96 L118.38 162.20 L128.94 158.12 L139.50 154.63 L139.50 172.63 L150.06 180.06 L160.62 186.42 L171.19 191.85 L181.75 196.50 L192.31 200.48 L202.88 203.88 L213.44 206.79 L224.00 209.28 L234.56 211.41 L245.12 213.23 L255.69 214.79 L266.25 216.12 L276.81 217.26 L287.38 218.24 L297.94 219.07 L308.50 219.78 L319.06 220.39 L329.62 220.91 L340.19 221.36 L350.75 221.74 L361.31 222.07 L371.88 222.35 L382.44 222.59 L393.00 222.79" />
      <path class="windkessel-storage-trace" data-rcr-storage-trace d="M55.00 224.00 L65.56 213.58 L76.12 204.68 L86.69 197.06 L97.25 190.54 L107.81 184.96 L118.38 180.20 L128.94 176.12 L139.50 172.63 L150.06 180.06 L160.62 186.42 L171.19 191.85 L181.75 196.50 L192.31 200.48 L202.88 203.88 L213.44 206.79 L224.00 209.28 L234.56 211.41 L245.12 213.23 L255.69 214.79 L266.25 216.12 L276.81 217.26 L287.38 218.24 L297.94 219.07 L308.50 219.78 L319.06 220.39 L329.62 220.91 L340.19 221.36 L350.75 221.74 L361.31 222.07 L371.88 222.35 L382.44 222.59 L393.00 222.79" />
      <path class="windkessel-cursor" data-rcr-cursor d="M139.5 49 V224" />
      <circle class="windkessel-outlet-marker" data-rcr-outlet-marker cx="139.5" cy="172.63" r="5" />
      <circle class="windkessel-storage-dot" data-rcr-storage-marker cx="139.5" cy="172.63" r="2.6" />
      <text x="55" y="243" text-anchor="middle">0</text>
      <text x="139.5" y="243" text-anchor="middle">1</text>
      <text x="224" y="243" text-anchor="middle">2</text>
      <text x="308.5" y="243" text-anchor="middle">3</text>
      <text x="393" y="243" text-anchor="middle">4</text>
      <text x="224" y="258" text-anchor="middle">Scaled time τ</text>
    </svg>
    <div class="pulse-controls windkessel-controls" data-rcr-controls hidden>
      <label class="pulse-time">
        <span>Scaled time <span class="pulse-value" data-rcr-time-value>1.00</span></span>
        <input type="range" min="0" max="4" step="0.01" value="1" data-rcr-time aria-label="Scaled time in pulse durations" />
      </label>
      <label class="pulse-time">
        <span>Resistance ratio <span class="pulse-value" data-rcr-resistance-value>0.25</span></span>
        <input type="range" min="0.05" max="0.50" step="0.05" value="0.25" data-rcr-resistance aria-label="Proximal to distal resistance ratio" />
      </label>
      <label class="pulse-time">
        <span>Scaled decay time <span class="pulse-value" data-rcr-decay-value>0.80</span></span>
        <input type="range" min="0.25" max="1.50" step="0.05" value="0.80" data-rcr-decay aria-label="Decay time constant in pulse durations" />
      </label>
    </div>
    <dl class="characteristic-values windkessel-values">
      <div><dt>Outlet pressure</dt><dd class="pulse-value" data-rcr-outlet-value>0.71</dd></div>
      <div><dt>Compliance pressure</dt><dd class="pulse-value" data-rcr-storage-value>0.71</dd></div>
      <div><dt>Drop at τ = 1</dt><dd class="pulse-value" data-rcr-jump-value>0.25</dd></div>
    </dl>
  </div>
  <figcaption>Analytical response of the Windkessel load to a prescribed flow pulse. The outlet trace shows a discontinuity at flow cessation. The compliance trace remains continuous and follows the exponential decay in Eq. (5).</figcaption>
</figure>
