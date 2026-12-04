# Finite-volume transport

The solver evolves the cell means of lumen area <var>A</var> and volumetric
flow <var>Q</var>. Write the conserved pair as <var>U</var> = (<var>A</var>, <var>Q</var>).
For a cell of width Δ<var>x</var>, the spatial residual is the difference
between the influx and outflux, divided by the cell width, plus the
cell-averaged source <var>S̄</var>. Using one numerical flux at a shared face
makes the contributions of that face cancel in the sum over its two cells.

<div class="docs-equation">
  <div class="equation-row" id="eq-fv-update">
    <math display="block">
      <mfrac><mrow><mi>d</mi><msub><mover><mi>U</mi><mo>¯</mo></mover><mi>i</mi></msub></mrow><mrow><mi>d</mi><mi>t</mi></mrow></mfrac><mo>=</mo>
      <mfrac><mrow><msub><mover><mi>F</mi><mo>^</mo></mover><mrow><mi>i</mi><mo>−</mo><mn>½</mn></mrow></msub><mo>−</mo><msub><mover><mi>F</mi><mo>^</mo></mover><mrow><mi>i</mi><mo>+</mo><mn>½</mn></mrow></msub></mrow><mrow><mo>Δ</mo><mi>x</mi></mrow></mfrac>
      <mo>+</mo><msub><mover><mi>S</mi><mo>¯</mo></mover><mi>i</mi></msub>
    </math>
    <a class="equation-label" href="#eq-fv-update" aria-label="Equation 1">(1)</a>
  </div>
</div>

## Face reconstruction

First order uses a constant state in each cell. In a tapered vessel it
projects the cell pressure to the face wall law. Third order fits a
quadratic to three neighbouring cell means. Let <var>z</var> denote
area in m² or flow in m³/s, and set the dimensionless coordinate ξ
to (<var>x</var> − <var>x</var><sub>i</sub>)/Δ<var>x</var>, where
<var>x</var><sub>i</sub> is the centre of the middle stencil cell.
The cell mean of ξ² is 1/12 in that cell and 13/12 in each neighbour.
The mean of ξ is the offset of the cell centre in units of Δ<var>x</var>.
Matching the three means therefore gives the polynomial below.

<div class="docs-equation">
  <div class="equation-row" id="eq-fv-reconstruction">
    <math display="block">
      <mtable columnalign="left">
        <mtr><mtd>
          <msub><mi>p</mi><mi>i</mi></msub><mo stretchy="false">(</mo><mi>ξ</mi><mo stretchy="false">)</mo><mo>=</mo>
          <msub><mover><mi>z</mi><mo>¯</mo></mover><mi>i</mi></msub><mo>+</mo>
          <msub><mi>a</mi><mn>1</mn></msub><mi>ξ</mi><mo>+</mo>
          <msub><mi>a</mi><mn>2</mn></msub><mo>(</mo><msup><mi>ξ</mi><mn>2</mn></msup><mo>−</mo><mfrac><mn>1</mn><mn>12</mn></mfrac><mo>)</mo>
        </mtd></mtr>
        <mtr><mtd>
          <msub><mi>a</mi><mn>1</mn></msub><mo>=</mo>
          <mfrac><mrow><msub><mover><mi>z</mi><mo>¯</mo></mover><mrow><mi>i</mi><mo>+</mo><mn>1</mn></mrow></msub><mo>−</mo><msub><mover><mi>z</mi><mo>¯</mo></mover><mrow><mi>i</mi><mo>−</mo><mn>1</mn></mrow></msub></mrow><mn>2</mn></mfrac>
        </mtd></mtr>
        <mtr><mtd>
          <msub><mi>a</mi><mn>2</mn></msub><mo>=</mo>
          <mfrac><mrow><msub><mover><mi>z</mi><mo>¯</mo></mover><mrow><mi>i</mi><mo>+</mo><mn>1</mn></mrow></msub><mo>−</mo><mn>2</mn><msub><mover><mi>z</mi><mo>¯</mo></mover><mi>i</mi></msub><mo>+</mo><msub><mover><mi>z</mi><mo>¯</mo></mover><mrow><mi>i</mi><mo>−</mo><mn>1</mn></mrow></msub></mrow><mn>2</mn></mfrac>
        </mtd></mtr>
      </mtable>
    </math>
    <a class="equation-label" href="#eq-fv-reconstruction" aria-label="Equation 2">(2)</a>
  </div>
</div>

For a centred stencil, the solver evaluates [Eq. (2)](#eq-fv-reconstruction)
at ξ = ±1/2 for face fluxes and ξ = ±1/(2√3) for source quadrature. At a
vessel end the nearest three cells supply the stencil, and evaluation
uses the end cell's faces and Gauss points relative to the stencil centre.
For taper, the fit uses the area departure from a
[constant-pressure profile](numerical-sources.md#taper-and-resting-balance).

For example, flow means of 1, 2 and 4 mL/s give <var>a</var><sub>1</sub>
= 1.5 mL/s and <var>a</var><sub>2</sub> = 0.5 mL/s. The middle cell's
right-face value is 17/6 mL/s. If the next cell to the right has a mean
of 5 mL/s, the adjacent stencil uses 2, 4 and 5 mL/s and supplies
19/6 mL/s at the same face. Both values enter the Rusanov flux.

<figure class="pulse-experiment docs-schematic">
  <svg viewBox="0 0 520 260" role="img" aria-labelledby="fv-stencil-title fv-stencil-desc">
    <title id="fv-stencil-title">Constant and quadratic reconstruction of a flow stencil</title>
    <desc id="fv-stencil-desc">Four cells have mean flows of 1, 2, 4 and 5 millilitres per second. The quadratics in the central cells approach the shared face at 17 over 6 and 19 over 6 millilitres per second.</desc>
    <text x="40" y="33">Flow (mL/s)</text>
    <path d="M40 47V193H480 M150 47V193 M370 47V193 M480 47V193" class="schematic-guide" opacity=".4" />
    <path d="M35 61H40 M35 90H40 M35 148H40 M35 177H40" class="schematic-guide" />
    <g text-anchor="end">
      <text x="29" y="67">5</text><text x="29" y="96">4</text>
      <text x="29" y="154">2</text><text x="29" y="183">1</text>
    </g>
    <path d="M260 47V193" class="schematic-guide" stroke-dasharray="3 4" />
    <path d="M40 177H150 M150 148H260 M260 90H370 M370 61H480" fill="none" stroke="var(--pulse-axis)" stroke-width="2.5" stroke-dasharray="7 4" />
    <path d="M150 167.3Q205 152.8 260 123.8 M260 114.2Q315 85.2 370 65.8" fill="none" stroke="var(--bohaemia-mint)" stroke-width="3" />
    <circle cx="260" cy="123.8" r="3" fill="var(--bohaemia-mint)" />
    <circle cx="260" cy="114.2" r="3" fill="var(--bohaemia-mint)" />
    <g text-anchor="middle">
      <text x="95" y="217">Cell i − 1</text><text x="205" y="217">Cell i</text>
      <text x="315" y="217">Cell i + 1</text><text x="425" y="217">Cell i + 2</text>
    </g>
    <path d="M65 240H92" stroke="var(--pulse-axis)" stroke-width="2.5" stroke-dasharray="7 4" />
    <text x="101" y="247">Cell means</text>
    <path d="M284 240H311" stroke="var(--bohaemia-mint)" stroke-width="3" />
    <text x="320" y="247">Quadratics</text>
  </svg>
  <figcaption>Each quadratic preserves its cell mean. The two dots mark the traces supplied to the shared face flux.</figcaption>
</figure>

## Rusanov flux

Let <var>U</var><sub>L</sub> and <var>U</var><sub>R</sub> denote the reconstructed
states on the left and right. The physical flux <var>F</var> has components
<var>Q</var> and <var>Q</var>²/<var>A</var> + Π, with Π the
[elastic pressure primitive](vessel-taper.md#eq-taper-primitive).
At the face, <var>s</var> is the larger value of |<var>Q</var>/<var>A</var>| +
<var>c</var> in the two states, with <var>c</var> the local elastic wave speed
in m/s. The Rusanov flux adds dissipation proportional to the state jump
and this speed ([LeVeque, 2002](references.md#leveque-2002)).

<div class="docs-equation">
  <div class="equation-row" id="eq-fv-rusanov">
    <math display="block">
      <mover><mi>F</mi><mo>^</mo></mover><mo>=</mo>
      <mfrac><mrow><mi>F</mi><mo stretchy="false">(</mo><msub><mi>U</mi><mi>L</mi></msub><mo stretchy="false">)</mo><mo>+</mo><mi>F</mi><mo stretchy="false">(</mo><msub><mi>U</mi><mi>R</mi></msub><mo stretchy="false">)</mo></mrow><mn>2</mn></mfrac>
      <mo>−</mo><mfrac><mi>s</mi><mn>2</mn></mfrac><mo>(</mo><msub><mi>U</mi><mi>R</mi></msub><mo>−</mo><msub><mi>U</mi><mi>L</mi></msub><mo>)</mo>
    </math>
    <a class="equation-label" href="#eq-fv-rusanov" aria-label="Equation 3">(3)</a>
  </div>
</div>

[Time integration](time-integration.md) advances the spatial residual.
[Network coupling](network-coupling.md) supplies the end fluxes.
