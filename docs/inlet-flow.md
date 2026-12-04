# Prescribed inlet flow

A prescribed inflow specifies the volume flux entering an arterial
segment. The inlet pressure follows from that flux and from waves
returning from the arterial network. This section derives the inlet
state for a subcritical elastic vessel.

## Characteristic compatibility

The axial coordinate increases into the vessel. The prescribed flow
<var>Q</var><sub>in</sub> is positive into the vessel, in m³/s.
In subcritical flow the upstream characteristic C− transports information
from the interior to the inlet. Its invariant
<var>W</var><sub>−</sub><sup>int</sup> and the imposed flow provide the two
conditions needed to determine the inlet area <var>A</var> and velocity
<var>u</var>. The downstream characteristic then carries the resulting
invariant into the vessel
([Mynard and Nithiarasu, 2008, section 2.3](references.md#mynard-nithiarasu-2008)).

The [characteristic integral](characteristics.md#eq-characteristic-integral)
Φ relates area to the invariants. Eliminating velocity from the upstream
invariant and <var>Q</var><sub>in</sub> = <var>A</var><var>u</var>
gives a scalar equation for the inlet area.

<div class="docs-equation">
  <div class="equation-row" id="eq-inlet-area">
    <math display="block">
      <msub><mi>Q</mi><mi mathvariant="normal">in</mi></msub><mo>=</mo><mi>A</mi>
      <mo>[</mo><msub><mi>u</mi><mn>0</mn></msub><mo>+</mo><msubsup><mi>W</mi><mo>−</mo><mi mathvariant="normal">int</mi></msubsup><mo>+</mo>
      <mi>Φ</mi><mo stretchy="false">(</mo><mi>A</mi><mo stretchy="false">)</mo><mo>]</mo>
    </math>
    <a class="equation-label" href="#eq-inlet-area" aria-label="Equation 1">(1)</a>
  </div>
</div>

At fixed interior invariant, the derivative of the right-hand side with
respect to area is <var>u</var> + <var>c</var>, because Φ′(<var>A</var>) =
<var>c</var>/<var>A</var>. This derivative is positive on the admissible
subcritical branch. An imposed flow within the range of that branch
therefore determines a unique inlet area. The pressure follows from the
[wall law](elastic-pulse.md#eq-pressure-area-law).

## Linear response to a returning wave

For the linearisation about rest, let <var>q</var><sub>in</sub> be the
imposed flow perturbation and
<var>Z</var><sub>c</sub> the
[characteristic impedance](elastic-pulse.md#eq-tube-impedance). Pressure
perturbations use the same reference pressure as the wall law.
The forward pressure component <var>p</var><sub>+</sub> contributes positive
axial flow for a positive pressure perturbation. The returning component
<var>p</var><sub>−</sub> contributes negative axial flow for a positive
pressure perturbation. At the inlet their difference is constrained by the
prescribed flow.

<div class="docs-equation">
  <div class="equation-row" id="eq-inlet-wave-flow">
    <math display="block">
      <msub><mi>q</mi><mi mathvariant="normal">in</mi></msub><mo>=</mo>
      <mfrac><mrow><msub><mi>p</mi><mo>+</mo></msub><mo>−</mo><msub><mi>p</mi><mo>−</mo></msub></mrow><msub><mi>Z</mi><mi mathvariant="normal">c</mi></msub></mfrac>
    </math>
    <a class="equation-label" href="#eq-inlet-wave-flow" aria-label="Equation 2">(2)</a>
  </div>
  <div class="equation-row" id="eq-inlet-wave-pressure">
    <math display="block">
      <msub><mi>p</mi><mo>+</mo></msub><mo>=</mo><msub><mi>Z</mi><mi mathvariant="normal">c</mi></msub><msub><mi>q</mi><mi mathvariant="normal">in</mi></msub><mo>+</mo><msub><mi>p</mi><mo>−</mo></msub><mo>,</mo>
      <mspace width="0.8em"/><msub><mi>p</mi><mi mathvariant="normal">in</mi></msub><mo>=</mo><msub><mi>p</mi><mo>+</mo></msub><mo>+</mo><msub><mi>p</mi><mo>−</mo></msub>
    </math>
    <a class="equation-label" href="#eq-inlet-wave-pressure" aria-label="Equation 3">(3)</a>
  </div>
</div>

At fixed inflow, a change in the returning pressure produces an equal
change in the forward component. The total inlet pressure then changes
by twice the returning pressure increment. For zero imposed flow, the two
pressure contributions add while their axial flow contributions cancel.

The [elastic pulse experiment](elastic-pulse.md#pulse-experiment) prescribes
the incoming wave component. The returning wave can therefore leave the
vessel without further reflection at the inlet.

The [ventricular boundary](ventricular-inflow.md) couples inflow to the
pressure difference across the aortic valve. Ventricular pressure and valve
state can respond to changes in arterial load. A prescribed waveform fixes volumetric
inflow independently of that load
([Mynard and Nithiarasu, 2008, section 1](references.md#mynard-nithiarasu-2008)).

## Inlet compatibility experiment

The experiment evaluates the linear inlet relations at one instant.
Pressure is scaled by a reference pressure amplitude, and flow is scaled
by that amplitude divided by <var>Z</var><sub>c</sub>. A positive bar
extends to the right of zero. The returning pressure and its axial flow
contribution have opposite signs. The net axial flow remains equal to
the prescribed value as the returning pressure varies.

<figure class="pulse-experiment" data-inlet-experiment>
  <div class="pulse-panel inlet-panel">
    <svg class="inlet-diagram" viewBox="0 0 420 249" role="img" aria-labelledby="inlet-diagram-title" aria-describedby="inlet-diagram-desc">
      <title id="inlet-diagram-title">Characteristic contributions to pressure and axial flow at the inlet</title>
      <desc id="inlet-diagram-desc">Signed bars show the downstream C+ contribution, upstream C− contribution and their sum for both pressure and flow. The accompanying readout reports the total inlet pressure and flow.</desc>
      <path class="inlet-grid" d="M120 36 V105 M378 36 V105 M120 149 V218 M378 149 V218" />
      <path class="inlet-zero" d="M249 36 V105 M249 149 V218" />
      <text class="inlet-diagram-heading" x="17" y="24">Scaled pressure</text>
      <text class="inlet-diagram-heading" x="17" y="137">Scaled axial flow</text>
      <text x="17" y="49">C+ Forward</text>
      <text x="17" y="73">C− Returning</text>
      <text x="17" y="97">Inlet total</text>
      <text x="17" y="162">C+ Forward</text>
      <text x="17" y="186">C− Returning</text>
      <text x="17" y="210">Inlet total</text>
      <rect data-inlet-bar="forward-pressure" class="characteristic-forward-tone" x="249" y="38" width="48.375" height="13" rx="3" />
      <rect data-inlet-bar="return-pressure" class="characteristic-backward-tone" x="249" y="62" width="16.125" height="13" rx="3" />
      <rect data-inlet-bar="net-pressure" class="inlet-net-bar" x="249" y="86" width="64.5" height="13" rx="3" />
      <rect data-inlet-bar="forward-flow" class="characteristic-forward-tone" x="249" y="151" width="48.375" height="13" rx="3" />
      <rect data-inlet-bar="return-flow" class="characteristic-backward-tone" x="232.875" y="175" width="16.125" height="13" rx="3" />
      <rect data-inlet-bar="net-flow" class="inlet-net-bar" x="249" y="199" width="32.25" height="13" rx="3" />
      <text x="120" y="237" text-anchor="middle">−2</text>
      <text x="249" y="237" text-anchor="middle">0</text>
      <text x="378" y="237" text-anchor="middle">+2</text>
    </svg>
    <div class="pulse-controls inlet-controls" data-inlet-controls hidden>
      <label class="pulse-time">
        <span>Prescribed flow <span class="pulse-value" data-inlet-flow-value>0.50</span></span>
        <input type="range" min="0" max="1" step="0.05" value="0.50" data-inlet-flow aria-label="Scaled prescribed inlet flow" />
      </label>
      <label class="pulse-time">
        <span>Returning pressure <span class="pulse-value" data-inlet-return-value>+0.25</span></span>
        <input type="range" min="-0.5" max="0.5" step="0.05" value="0.25" data-inlet-return aria-label="Scaled returning pressure perturbation" />
      </label>
    </div>
    <dl class="characteristic-values inlet-values">
      <div><dt>Inlet pressure perturbation</dt><dd class="pulse-value" data-inlet-pressure>+1.00</dd></div>
      <div><dt>Inlet flow perturbation</dt><dd class="pulse-value" data-inlet-net-flow>0.50</dd></div>
    </dl>
  </div>
  <figcaption>Scaled pressure and axial flow contributions at the inlet. Red and blue denote the forward and returning components, respectively. Mint denotes their sum in each quantity.</figcaption>
</figure>
