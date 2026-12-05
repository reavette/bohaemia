# Pressure-only reservoir wave intensity

Conventional [wave intensity analysis](wave-intensity.md) uses synchronised
measurements of pressure and axial velocity. The pressure-only method
estimates aortic velocity from a central pressure waveform using the
arterial reservoir model. At the aortic root, excess pressure is used
as a surrogate for inflow
([Hughes et al., 2020](references.md#hughes-et-al-2020)).

Rowland and Weinberg call this the P-reservoir approach. Their P-only
timing method identifies wave peaks directly from pressure increments
([Rowland and Weinberg, 2026, Eq. 9](references.md#rowland-weinberg-2026)).

<figure class="pulse-experiment docs-schematic" id="reservoir-analysis-paths">
  <svg viewBox="0 0 520 286" role="img" aria-labelledby="reservoir-paths-title" aria-describedby="reservoir-paths-desc">
    <title id="reservoir-paths-title">Pressure and diameter inputs to reservoir wave intensity</title>
    <desc id="reservoir-paths-desc">Central pressure enters the pressure reservoir equation. Measured diameter and the elastic wall slope enter the diameter-coordinate reservoir equation. Both routes use a reservoir state to estimate velocity and then pair the estimate with the measured signal to calculate wave intensity.</desc>
    <defs>
      <marker id="reservoir-path-arrow" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="5" markerHeight="5" orient="auto">
        <path d="M0 0L8 4L0 8Z" fill="var(--pulse-axis)" />
      </marker>
    </defs>
    <g fill="var(--pulse-lumen)" stroke="var(--pulse-line)">
      <rect x="20" y="18" width="226" height="38" rx="8" />
      <rect x="274" y="18" width="226" height="38" rx="8" />
      <rect x="20" y="77" width="226" height="38" rx="8" />
      <rect x="274" y="77" width="226" height="38" rx="8" />
      <rect x="135" y="163" width="250" height="38" rx="8" />
      <rect x="96" y="225" width="328" height="42" rx="8" />
    </g>
    <g class="schematic-guide" stroke-width="2" stroke-linejoin="round" marker-end="url(#reservoir-path-arrow)">
      <path d="M133 56V75" />
      <path d="M387 56V75" />
      <path d="M133 115V135H253" />
      <path d="M387 115V135H267" />
      <path d="M260 135V161" />
      <path d="M260 201V223" />
    </g>
    <circle class="schematic-node" cx="260" cy="135" r="3.5" />
    <g text-anchor="middle" dominant-baseline="central">
      <text x="133" y="37">Measured pressure</text>
      <text x="387" y="37">Measured diameter</text>
      <text x="133" y="96">Pressure reservoir</text>
      <text x="387" y="96">Diameter reservoir</text>
      <text x="260" y="182">Estimate velocity</text>
      <text x="260" y="246">Estimate wave intensity</text>
    </g>
  </svg>
  <figcaption>The diameter route uses the elastic wall slope and carries over the same empirical inflow relation.</figcaption>
</figure>

## Reservoir pressure and excess pressure

Let <var>P</var> be central arterial pressure and
<var>P</var><sub>res</sub> the pressure associated with volume stored in the
arterial reservoir. With constant effective compliance <var>C</var>, a
change in reservoir volume equals <var>C</var> times the change in
reservoir pressure. Volume enters at rate <var>Q</var><sub>in</sub> and
drains through peripheral resistance <var>R</var> towards the model's
zero-flow pressure <var>P</var><sub>zf</sub>. Dividing the volume balance
by <var>C</var> gives [Eq. (1)](#eq-p-reservoir-balance).

<div class="docs-equation">
  <div class="equation-row" id="eq-p-reservoir-balance">
    <math display="block">
      <mfrac><mrow><mi>d</mi><msub><mi>P</mi><mi mathvariant="normal">res</mi></msub></mrow><mrow><mi>d</mi><mi>t</mi></mrow></mfrac>
      <mo>=</mo><mfrac><msub><mi>Q</mi><mi mathvariant="normal">in</mi></msub><mi>C</mi></mfrac>
      <mo>−</mo><mfrac><mrow><msub><mi>P</mi><mi mathvariant="normal">res</mi></msub><mo>−</mo><msub><mi>P</mi><mi mathvariant="normal">zf</mi></msub></mrow><mrow><mi>R</mi><mi>C</mi></mrow></mfrac>
    </math>
    <a class="equation-label" href="#eq-p-reservoir-balance" aria-label="Equation 1">(1)</a>
  </div>
</div>

The empirical closure assumes that aortic inflow is approximately
proportional to the excess pressure <var>P</var><sub>xs</sub>, with a
constant admittance ζ. Substituting [Eq. (2)](#eq-p-excess-inflow) into
[Eq. (1)](#eq-p-reservoir-balance) gives the pressure-driven reservoir
equation [Eq. (3)](#eq-p-reservoir-ode)
([Hughes et al., 2020, Eqs. 1–3](references.md#hughes-et-al-2020)).

<div class="docs-equation">
  <div class="equation-row" id="eq-p-excess-inflow">
    <math display="block">
      <msub><mi>P</mi><mi mathvariant="normal">xs</mi></msub><mo>=</mo><mi>P</mi><mo>−</mo><msub><mi>P</mi><mi mathvariant="normal">res</mi></msub><mo>,</mo><mspace width="1em" />
      <msub><mi>Q</mi><mi mathvariant="normal">in</mi></msub><mo>≈</mo><mi>ζ</mi><msub><mi>P</mi><mi mathvariant="normal">xs</mi></msub>
    </math>
    <a class="equation-label" href="#eq-p-excess-inflow" aria-label="Equation 2">(2)</a>
  </div>
  <div class="equation-row" id="eq-p-reservoir-ode">
    <math display="block">
      <mfrac><mrow><mi>d</mi><msub><mi>P</mi><mi mathvariant="normal">res</mi></msub></mrow><mrow><mi>d</mi><mi>t</mi></mrow></mfrac><mo>=</mo>
      <msub><mi>k</mi><mi mathvariant="normal">s</mi></msub><mo stretchy="false">(</mo><mi>P</mi><mo>−</mo><msub><mi>P</mi><mi mathvariant="normal">res</mi></msub><mo stretchy="false">)</mo>
      <mo>−</mo><msub><mi>k</mi><mi mathvariant="normal">d</mi></msub><mo stretchy="false">(</mo><msub><mi>P</mi><mi mathvariant="normal">res</mi></msub><mo>−</mo><msub><mi>P</mi><mi mathvariant="normal">zf</mi></msub><mo stretchy="false">)</mo>
    </math>
    <a class="equation-label" href="#eq-p-reservoir-ode" aria-label="Equation 3">(3)</a>
  </div>
</div>

The fitted rate constants are <var>k</var><sub>s</sub> = ζ/<var>C</var>
and <var>k</var><sub>d</sub> = 1/(<var>R</var><var>C</var>), both in s⁻¹.
In diastole, the fitting procedure approximates aortic inflow as zero
and fits the pressure decay to estimate <var>k</var><sub>d</sub> and
<var>P</var><sub>zf</sub>. For a diastolic interval beginning at
<var>t</var><sub>0</sub>, [Eq. (1)](#eq-p-reservoir-balance) then yields
[Eq. (4)](#eq-p-reservoir-decay).

<div class="docs-equation">
  <div class="equation-row" id="eq-p-reservoir-decay">
    <math display="block">
      <msub><mi>P</mi><mi mathvariant="normal">res</mi></msub><mo stretchy="false">(</mo><mi>t</mi><mo stretchy="false">)</mo><mo>−</mo><msub><mi>P</mi><mi mathvariant="normal">zf</mi></msub><mo>=</mo>
      <mo stretchy="false">[</mo><msub><mi>P</mi><mi mathvariant="normal">res</mi></msub><mo stretchy="false">(</mo><msub><mi>t</mi><mn>0</mn></msub><mo stretchy="false">)</mo><mo>−</mo><msub><mi>P</mi><mi mathvariant="normal">zf</mi></msub><mo stretchy="false">]</mo>
      <msup><mi mathvariant="normal">e</mi><mrow><mo>−</mo><msub><mi>k</mi><mi mathvariant="normal">d</mi></msub><mo stretchy="false">(</mo><mi>t</mi><mo>−</mo><msub><mi>t</mi><mn>0</mn></msub><mo stretchy="false">)</mo></mrow></msup>
    </math>
    <a class="equation-label" href="#eq-p-reservoir-decay" aria-label="Equation 4">(4)</a>
  </div>
</div>

Hughes et al. then choose <var>k</var><sub>s</sub> to minimise the squared
difference between the pressure and modelled reservoir pressure during
diastole. The fitted reservoir equation is driven by the total pressure
over the entire beat. Its solution and [Eq. (2)](#eq-p-excess-inflow) give
the excess-pressure waveform
([Hughes et al., 2020, Methods](references.md#hughes-et-al-2020)).

## From excess pressure to wave intensity

With a constant velocity gain <var>g</var>, the estimated axial velocity
is <var>gP</var><sub>xs</sub>. For example, a fixed representative aortic
area <var>A</var><sub>*</sub> gives <var>g</var> = ζ/<var>A</var><sub>*</sub>
when the inflow scale is known. The rate-based net wave intensity is
the product of the rate of change of **total pressure** and the rate of
change of this velocity estimate.

<div class="docs-equation">
  <div class="equation-row" id="eq-p-reservoir-intensity">
    <math display="block">
      <mover><mi>I</mi><mo>^</mo></mover><mo>=</mo><mfrac><mrow><mi>d</mi><mi>P</mi></mrow><mrow><mi>d</mi><mi>t</mi></mrow></mfrac>
      <mfrac><mrow><mi>d</mi><mover><mi>U</mi><mo>^</mo></mover></mrow><mrow><mi>d</mi><mi>t</mi></mrow></mfrac>
      <mo>=</mo><mi>g</mi><mfrac><mrow><mi>d</mi><mi>P</mi></mrow><mrow><mi>d</mi><mi>t</mi></mrow></mfrac>
      <mfrac><mrow><mi>d</mi><msub><mi>P</mi><mi mathvariant="normal">xs</mi></msub></mrow><mrow><mi>d</mi><mi>t</mi></mrow></mfrac>
    </math>
    <a class="equation-label" href="#eq-p-reservoir-intensity" aria-label="Equation 5">(5)</a>
  </div>
</div>

Absolute intensity in W/(m²·s²) requires a calibrated or otherwise
specified velocity gain. Hughes et al. calibrated the excess pressure
to the measured peak aortic velocity for their primary comparison and
also evaluated a fixed peak velocity assumption. In their feasibility
study the estimated forward peaks agreed more closely with conventional
wave intensity than the small backward peak. The
[diameter-coordinate derivation](diameter-only-wave-intensity.md)
shows how the same balance can be expressed for a diameter trace
([Hughes et al., 2020](references.md#hughes-et-al-2020)).
