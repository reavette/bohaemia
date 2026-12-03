# Network coupling

The network advances the vessels and the states of its boundary models on
a shared clock. For subcritical flow, one [elastic characteristic](characteristics.md)
carries information from the vessel interior to each of its ends. The
stage reconstruction supplies the interior trace, denoted int. The end
state, denoted end, must preserve the corresponding invariant when
evaluated using the wall law at that end.

<div class="docs-equation">
  <div class="equation-row" id="eq-coupling-invariants">
    <math display="block">
      <mtable columnalign="left">
        <mtr><mtd>
          <msubsup><mi>W</mi><mo>−</mo><mtext>end</mtext></msubsup><mo>=</mo><msubsup><mi>W</mi><mo>−</mo><mtext>int</mtext></msubsup>
          <mspace width="1em"/><mtext>at an inlet</mtext>
        </mtd></mtr>
        <mtr><mtd>
          <msubsup><mi>W</mi><mo>+</mo><mtext>end</mtext></msubsup><mo>=</mo><msubsup><mi>W</mi><mo>+</mo><mtext>int</mtext></msubsup>
          <mspace width="1em"/><mtext>at an outlet</mtext>
        </mtd></mtr>
      </mtable>
    </math>
    <a class="equation-label" href="#eq-coupling-invariants" aria-label="Equation 1">(1)</a>
  </div>
</div>

The invariants have units of velocity. The boundary model supplies the
remaining relation for the end area and axial velocity. A
[prescribed inlet](inlet-flow.md) supplies flow. At a
[Windkessel](windkessel.md), the proximal resistance and capacitor
pressure relate the terminal flow and pressure. At a
[ventricular inlet](ventricular-inflow.md), chamber pressure and the
aortic characteristic determine the root flow through the valve.

## Coupling at a stage

For every end <var>e</var> at a lossless junction, let
<var>Q</var><sub>e</sub> = <var>A</var><sub>e</sub><var>u</var><sub>e</sub>
be the flow in m³/s, signed along the vessel's local orientation.
Use σ<sub>e</sub> = +1 at a vessel outlet, where positive flow enters the
junction, and σ<sub>e</sub> = −1 at a vessel inlet. The junction
balances signed flow and imposes a shared total pressure
<var>P</var><sub>tot</sub> in Pa.

<div class="docs-equation">
  <div class="equation-row" id="eq-coupling-junction">
    <math display="block">
      <mtable columnalign="left">
        <mtr><mtd>
          <munder><mo>∑</mo><mi>e</mi></munder><msub><mi>σ</mi><mi>e</mi></msub><msub><mi>Q</mi><mi>e</mi></msub><mo>=</mo><mn>0</mn>
        </mtd></mtr>
        <mtr><mtd>
          <msub><mi>P</mi><mi>e</mi></msub><mo>+</mo>
          <mfrac><mrow><mi>ρ</mi><msubsup><mi>u</mi><mi>e</mi><mn>2</mn></msubsup></mrow><mn>2</mn></mfrac>
          <mo>=</mo><msub><mi>P</mi><mtext>tot</mtext></msub>
          <mspace width="1em"/><mtext>for each end</mtext>
        </mtd></mtr>
      </mtable>
    </math>
    <a class="equation-label" href="#eq-coupling-junction" aria-label="Equation 2">(2)</a>
  </div>
</div>

Here <var>P</var><sub>e</sub> is the elastic wall pressure and ρ is
fluid density in kg/m³. For the bifurcation shown below,
[Eq. (2)](#eq-coupling-junction) gives
<var>Q</var><sub>p</sub> = <var>Q</var><sub>1</sub> + <var>Q</var><sub>2</sub>.
The solver uses [Eq. (1)](#eq-coupling-invariants) to express each
end state in terms of the incoming information from its vessel and
solves for the common total pressure that satisfies the flow balance.
The resolved end states give the fluxes for the finite-volume update.

<figure class="pulse-experiment docs-schematic">
  <svg viewBox="0 0 520 286" role="img" aria-labelledby="coupling-junction-title coupling-junction-desc">
    <title id="coupling-junction-title">Characteristic information and positive flow orientations at a bifurcation</title>
    <desc id="coupling-junction-desc">The top panel shows the forward characteristic travelling towards the junction along the parent vessel. Two backward characteristics arrive from the daughters. The bottom panel shows positive flow entering the junction along the parent and leaving along both daughters.</desc>
    <text x="28" y="29">Characteristic information</text>
    <path d="M94 89H245L416 57 M245 89L416 121" class="schematic-vessel" />
    <path d="M109 89H219" class="pulse-forward" />
    <path d="M224 89L215 93.5L215 84.5Z" class="characteristic-forward-tone" />
    <path d="M395 61L274 83.9 M395 117L274 94.1" class="pulse-backward" />
    <path d="M268 85L276.01 78.91L277.68 87.75Z M268 93L277.68 90.25L276.01 99.09Z" class="characteristic-backward-tone" />
    <circle cx="245" cy="89" r="4" class="schematic-node" />
    <text x="150" y="72" class="characteristic-forward-tone">W₊</text>
    <text x="430" y="64" class="characteristic-backward-tone">W₋</text>
    <text x="430" y="128" class="characteristic-backward-tone">W₋</text>
    <path d="M28 149H492" class="schematic-guide" opacity=".4" />
    <text x="28" y="179">Positive flow orientations</text>
    <path d="M94 225H245L416 193 M245 225L416 257" class="schematic-vessel" />
    <path d="M109 225H219 M268 221L389 198.1 M268 229L389 251.9"
          fill="none" stroke="var(--pulse-ink)" stroke-width="2.5" />
    <path d="M224 225L215 229.5L215 220.5Z M395 197L386.99 203.09L385.32 194.25Z M395 253L385.32 255.75L386.99 246.91Z" fill="var(--pulse-ink)" />
    <circle cx="245" cy="225" r="4" class="schematic-node" />
    <text x="148" y="209">Q<tspan baseline-shift="sub">p</tspan></text>
    <text x="430" y="200">Q₁</text><text x="430" y="264">Q₂</text>
  </svg>
  <figcaption>All three characteristics carry information towards the junction. Positive daughter flow points away from it. The conservation equation also applies when a branch flow is negative.</figcaption>
</figure>

## Switches and volume budgets

An ideal valve switches when its driving pressure drop crosses zero. A
dynamic valve has a continuous opening state and its reported opening
and closure times mark crossings of half opening. Third-order events
use the located switch time, including a root at a step boundary.

At a ventricular inlet, the same aortic flow advances the chamber volume
and enters the first arterial cell. A first-order Windkessel step uses the
exact capacitor update for its held proximal flow and integrates the
distal discharge over the step. In third order the capacitor pressure
evolves with the Runge–Kutta stages.

The third-order recorder integrates each end's stage flows
<var>Q</var><sub>e</sub><sup>(j)</sup> with the same weights
<var>b</var><sub>j</sub> as the [state update](time-integration.md#eq-time-additive-stages).
Let <var>V</var><sub>e,n</sub> be the signed volume crossing end
<var>e</var> during step <var>n</var>. For a chosen control volume,
<var>V</var><sub>in</sub> and <var>V</var><sub>out</sub> sum these
volumes over the corresponding ends and steps. Δ<var>V</var> is the
computed storage change, with all volumes in m³.

<div class="docs-equation">
  <div class="equation-row" id="eq-coupling-volume-balance">
    <math display="block">
      <mtable columnalign="left">
        <mtr><mtd>
          <msub><mi>V</mi><mrow><mi>e</mi><mo>,</mo><mi>n</mi></mrow></msub><mo>=</mo>
          <mo>Δ</mo><msub><mi>t</mi><mi>n</mi></msub><munder><mo>∑</mo><mi>j</mi></munder>
          <msub><mi>b</mi><mi>j</mi></msub><msubsup><mi>Q</mi><mi>e</mi><mrow><mo>(</mo><mi>j</mi><mo>)</mo></mrow></msubsup>
        </mtd></mtr>
        <mtr><mtd>
          <msub><mi>r</mi><mi>V</mi></msub><mo>=</mo>
          <mo>Δ</mo><mi>V</mi><mo>−</mo><msub><mi>V</mi><mtext>in</mtext></msub><mo>+</mo><msub><mi>V</mi><mtext>out</mtext></msub>
        </mtd></mtr>
      </mtable>
    </math>
    <a class="equation-label" href="#eq-coupling-volume-balance" aria-label="Equation 3">(3)</a>
  </div>
</div>

The residual <var>r</var><sub>V</sub> measures closure of the volume balance.
Internal transfers cancel in the whole-network balance, which includes
storage in vessels, chambers and Windkessel compliances. The
[results reference](network-results.md#volume-balances) defines the
reported fields.
