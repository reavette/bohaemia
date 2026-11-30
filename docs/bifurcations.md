# Arterial bifurcations

At an arterial bifurcation, a parent vessel divides into two daughter
vessels. A pressure wave incident from the parent can transmit into both
daughters and reflect back into the parent. The junction determines all
three outgoing waves through the same pressure and flow constraints.

## Characteristic coupling

We consider a lossless junction of negligible volume in subcritical flow.
Each vessel uses an axial coordinate that increases downstream. Positive
parent flow enters the junction, whereas positive daughter flow leaves it.
The pressure in each vessel uses the same reference level.

The [method of characteristics](characteristics.md) supplies one invariant
from the interior of each vessel. The parent contributes its downstream
invariant. Each daughter contributes its upstream invariant. Each relation
constrains the endpoint area and axial velocity of that vessel. The
junction supplies three additional constraints for the six endpoint
unknowns ([Mynard and Nithiarasu, 2008, section 3.2](references.md#mynard-nithiarasu-2008)).

The volume flows <var>Q</var><sub>j</sub> = <var>A</var><sub>j</sub><var>u</var><sub>j</sub>
satisfy conservation of mass. The lossless model imposes continuity of total
pressure <var>P</var><sub>tot,j</sub> across the three endpoints. Here the
subscript p denotes the parent, and 1 and 2 denote the daughters.

<div class="docs-equation">
  <div class="equation-row" id="eq-junction-flow">
    <math display="block">
      <msub><mi>Q</mi><mi mathvariant="normal">p</mi></msub><mo>=</mo><msub><mi>Q</mi><mn>1</mn></msub><mo>+</mo><msub><mi>Q</mi><mn>2</mn></msub>
    </math>
    <a class="equation-label" href="#eq-junction-flow" aria-label="Equation 1">(1)</a>
  </div>
  <div class="equation-row" id="eq-junction-pressure">
    <math display="block">
      <msub><mi>P</mi><mrow><mi mathvariant="normal">tot</mi><mo>,</mo><mi mathvariant="normal">p</mi></mrow></msub><mo>=</mo>
      <msub><mi>P</mi><mrow><mi mathvariant="normal">tot</mi><mo>,</mo><mn>1</mn></mrow></msub><mo>=</mo>
      <msub><mi>P</mi><mrow><mi mathvariant="normal">tot</mi><mo>,</mo><mn>2</mn></mrow></msub><mo>,</mo>
      <mspace width="0.8em"/><msub><mi>P</mi><mrow><mi mathvariant="normal">tot</mi><mo>,</mo><mi>j</mi></mrow></msub><mo>=</mo><msub><mi>P</mi><mi>j</mi></msub>
      <mo>+</mo><mfrac><mn>1</mn><mn>2</mn></mfrac><mi>ρ</mi><msubsup><mi>u</mi><mi>j</mi><mn>2</mn></msubsup>
    </math>
    <a class="equation-label" href="#eq-junction-pressure" aria-label="Equation 2">(2)</a>
  </div>
</div>

Both contributions to <var>P</var><sub>tot,j</sub> have units of Pa.
The flow balance uses signed values in m³/s and remains valid if one
branch reverses flow.

## Linear reflection and transmission

The linearised problem uses a common reference pressure at rest. The
kinetic contribution to total pressure is second order, so the pressure
perturbation is continuous to first order. The characteristic admittance
<var>Y</var><sub>j</sub> is the reciprocal of the
[characteristic impedance](elastic-pulse.md#eq-tube-impedance), in m³/(Pa·s).

<div class="docs-equation">
  <div class="equation-row" id="eq-junction-admittance">
    <math display="block">
      <msub><mi>Y</mi><mi>j</mi></msub><mo>=</mo>
      <mfrac><msub><mi>A</mi><mrow><mn>0</mn><mi>j</mi></mrow></msub><mrow><mi>ρ</mi><msub><mi>c</mi><mrow><mn>0</mn><mi>j</mi></mrow></msub></mrow></mfrac>
    </math>
    <a class="equation-label" href="#eq-junction-admittance" aria-label="Equation 3">(3)</a>
  </div>
</div>

For a wave incident from the parent with no incident waves from the
daughters, the parent pressure at the junction is the sum of incident
and reflected pressures. The corresponding flow is proportional to their
difference because the reflected wave travels upstream. Each daughter
carries the same transmitted pressure. Its transmitted flow is that
pressure multiplied by its own admittance.

<div class="docs-equation">
  <div class="equation-row" id="eq-junction-wave-balance">
    <math display="block">
      <msub><mi>p</mi><mi mathvariant="normal">t</mi></msub><mo>=</mo><msub><mi>p</mi><mi mathvariant="normal">i</mi></msub><mo>+</mo><msub><mi>p</mi><mi mathvariant="normal">r</mi></msub><mo>,</mo><mspace width="0.8em"/>
      <msub><mi>Y</mi><mi mathvariant="normal">p</mi></msub><mo>(</mo><msub><mi>p</mi><mi mathvariant="normal">i</mi></msub><mo>−</mo><msub><mi>p</mi><mi mathvariant="normal">r</mi></msub><mo>)</mo><mo>=</mo>
      <msub><mi>Y</mi><mi mathvariant="normal">d</mi></msub><msub><mi>p</mi><mi mathvariant="normal">t</mi></msub>
    </math>
    <a class="equation-label" href="#eq-junction-wave-balance" aria-label="Equation 4">(4)</a>
  </div>
</div>

Here <var>Y</var><sub>d</sub> = <var>Y</var><sub>1</sub> + <var>Y</var><sub>2</sub>.
Solving [Eq. (4)](#eq-junction-wave-balance) gives the pressure reflection
coefficient <var>R</var> and transmission coefficient <var>T</var>
([Mynard and Nithiarasu, 2008, section 3.3](references.md#mynard-nithiarasu-2008)).

<div class="docs-equation">
  <div class="equation-row" id="eq-junction-reflection">
    <math display="block">
      <mi>R</mi><mo>=</mo><mfrac><msub><mi>p</mi><mi mathvariant="normal">r</mi></msub><msub><mi>p</mi><mi mathvariant="normal">i</mi></msub></mfrac><mo>=</mo>
      <mfrac>
        <mrow><msub><mi>Y</mi><mi mathvariant="normal">p</mi></msub><mo>−</mo><msub><mi>Y</mi><mi mathvariant="normal">d</mi></msub></mrow>
        <mrow><msub><mi>Y</mi><mi mathvariant="normal">p</mi></msub><mo>+</mo><msub><mi>Y</mi><mi mathvariant="normal">d</mi></msub></mrow>
      </mfrac><mo>,</mo><mspace width="0.8em"/>
      <mi>T</mi><mo>=</mo><mfrac><msub><mi>p</mi><mi mathvariant="normal">t</mi></msub><msub><mi>p</mi><mi mathvariant="normal">i</mi></msub></mfrac><mo>=</mo><mn>1</mn><mo>+</mo><mi>R</mi>
    </math>
    <a class="equation-label" href="#eq-junction-reflection" aria-label="Equation 5">(5)</a>
  </div>
</div>

When the daughter admittances sum to the parent admittance,
<var>R</var> vanishes. At fixed combined admittance, redistributing admittance
between the daughters changes the flow split while the reflected and
transmitted pressures remain constant.

<div class="docs-equation">
  <div class="equation-row" id="eq-junction-flow-share">
    <math display="block">
      <mfrac><msub><mi>Q</mi><mn>1</mn></msub><mrow><msub><mi>Q</mi><mn>1</mn></msub><mo>+</mo><msub><mi>Q</mi><mn>2</mn></msub></mrow></mfrac>
      <mo>=</mo><mfrac><msub><mi>Y</mi><mn>1</mn></msub><msub><mi>Y</mi><mi mathvariant="normal">d</mi></msub></mfrac>
    </math>
    <a class="equation-label" href="#eq-junction-flow-share" aria-label="Equation 6">(6)</a>
  </div>
</div>

[Eq. (6)](#eq-junction-flow-share) applies during nonzero transmission.

## Junction experiment { #junction-experiment }

The experiment evaluates the linearised junction at the incident pressure
peak. Pressure is normalised by that peak, and flow is normalised by the
corresponding incident flow <var>Y</var><sub>p</sub><var>p</var><sub>i</sub>.
Both daughters share the pressure at the junction. The widths of the
mint arrows show the net parent flow and the flow in each daughter.
The two controls vary <var>Y</var><sub>d</sub>/<var>Y</var><sub>p</sub>
and <var>Y</var><sub>1</sub>/<var>Y</var><sub>d</sub> independently.

<figure class="pulse-experiment" data-junction-experiment>
  <div class="pulse-panel junction-panel">
    <svg class="junction-diagram" viewBox="0 0 460 212" role="img" aria-labelledby="junction-diagram-title" aria-describedby="junction-diagram-description">
      <title id="junction-diagram-title">Wave transmission at a bifurcation</title>
      <desc id="junction-diagram-description">A parent vessel branches into two daughter vessels. The width of each mint arrow represents flow. A solid coral arrow marks the incident pressure wave, and a dashed blue arrow marks the reflected wave when present.</desc>
      <defs>
        <marker id="junction-flow-arrow" viewBox="0 0 10 14" markerWidth="10" markerHeight="14" markerUnits="userSpaceOnUse" refX="0.5" refY="7" orient="auto">
          <path class="junction-flow-tone" d="M0 0 L10 7 L0 14 Z" />
        </marker>
        <marker id="junction-incident-arrow" viewBox="0 0 10 10" markerWidth="8" markerHeight="8" markerUnits="userSpaceOnUse" refX="8" refY="5" orient="auto">
          <path class="characteristic-forward-tone" d="M0 0 L10 5 L0 10 Z" />
        </marker>
        <marker id="junction-reflected-arrow" viewBox="0 0 10 10" markerWidth="8" markerHeight="8" markerUnits="userSpaceOnUse" refX="8" refY="5" orient="auto">
          <path class="characteristic-backward-tone" d="M0 0 L10 5 L0 10 Z" />
        </marker>
      </defs>
      <path class="junction-vessel-edge" d="M34 107 H216 Q236 107 256 94 L414 49 M216 107 Q236 107 256 120 L414 165" />
      <path class="junction-vessel-lumen" d="M34 107 H216 Q236 107 256 94 L414 49 M216 107 Q236 107 256 120 L414 165" />
      <path class="junction-flow-line" data-junction-parent-path d="M38 107 H196" stroke-width="8" marker-end="url(#junction-flow-arrow)" />
      <path class="junction-flow-line" data-junction-first-path d="M241 101 Q248 98 256 94 L407 51" stroke-width="5.6" marker-end="url(#junction-flow-arrow)" />
      <path class="junction-flow-line" data-junction-second-path d="M241 113 Q248 116 256 120 L407 163" stroke-width="2.4" marker-end="url(#junction-flow-arrow)" />
      <circle class="junction-node" cx="216" cy="107" r="6" />
      <path class="pulse-forward" d="M38 67 H184" marker-end="url(#junction-incident-arrow)" />
      <text class="characteristic-forward-tone" x="38" y="56">Incident wave</text>
      <g data-junction-reflected hidden>
        <path class="pulse-backward" d="M184 148 H38" marker-end="url(#junction-reflected-arrow)" />
        <text class="characteristic-backward-tone" x="38" y="169">Reflected wave</text>
      </g>
      <text x="38" y="135">Parent</text>
      <text x="414" y="28" text-anchor="end">Daughter 1</text>
      <text x="414" y="193" text-anchor="end">Daughter 2</text>
    </svg>
    <div class="pulse-controls junction-controls" data-junction-controls hidden>
      <label class="pulse-time">
        <span>Combined admittance ratio <span class="pulse-value" data-total-value>1.00</span></span>
        <input type="range" min="0.5" max="2" step="0.05" value="1" data-junction-total aria-label="Ratio of combined daughter admittance to parent admittance" />
      </label>
      <label class="pulse-time">
        <span>Daughter 1 admittance share <span class="pulse-value" data-share-value>70%</span></span>
        <input type="range" min="20" max="80" step="1" value="70" data-junction-share aria-label="Daughter 1 share of the combined admittance" />
      </label>
    </div>
    <p class="junction-summary" data-junction-summary>Zero pressure reflection. Daughter 1 carries 70% of the transmitted flow.</p>
    <dl class="characteristic-values junction-values">
      <div class="characteristic-from-load">
        <dt>Reflected pressure <var>R</var></dt>
        <dd class="pulse-value" data-junction-reflection>0.00</dd>
      </div>
      <div>
        <dt>Common pressure <var>T</var></dt>
        <dd class="pulse-value" data-junction-pressure>1.00</dd>
      </div>
      <div class="junction-flow-values">
        <dt>Peak flow perturbations</dt>
        <dd><span>Parent</span> <span class="pulse-value" data-junction-parent>1.00</span></dd>
        <dd><span>Daughter 1</span> <span class="pulse-value" data-junction-first>0.70</span></dd>
        <dd><span>Daughter 2</span> <span class="pulse-value" data-junction-second>0.30</span></dd>
      </div>
    </dl>
  </div>
  <figcaption>Linear scattering of a parent pulse at an arterial bifurcation. Coral and blue arrows indicate incident and reflected pressure-wave directions. Mint arrows represent the peak flow perturbations at the junction.</figcaption>
</figure>
