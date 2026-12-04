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
quadratic to three neighbouring cell means. The polynomial reproduces the
given mean in each stencil cell and can be evaluated on either side of
each face. At a vessel end the nearest three cells supply a one-sided
stencil. For taper, the fit operates on the area departure from a
[constant-pressure profile](vessel-taper.md#third-order-discrete-balance).

<figure class="pulse-experiment docs-schematic">
  <svg viewBox="0 0 620 166" role="img" aria-labelledby="fv-stencil-title">
    <title id="fv-stencil-title">Three neighbouring cell means support reconstruction at the right face of the middle cell.</title>
    <path d="M55 46H565V109H55Z M225 46V109 M395 46V109" fill="none" stroke="currentColor" />
    <path d="M395 32V126" stroke="currentColor" stroke-dasharray="4 3" />
    <text x="140" y="83" text-anchor="middle" fill="currentColor">Cell i − 1</text>
    <text x="310" y="83" text-anchor="middle" fill="currentColor">Cell i</text>
    <text x="480" y="83" text-anchor="middle" fill="currentColor">Cell i + 1</text>
    <text x="395" y="150" text-anchor="middle" fill="currentColor">Face i + ½</text>
  </svg>
  <figcaption>The middle-cell polynomial uses these three conserved cell means. The adjacent cell supplies its own state at the same face.</figcaption>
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
    <a class="equation-label" href="#eq-fv-rusanov" aria-label="Equation 2">(2)</a>
  </div>
</div>

[Time integration](time-integration.md) advances the spatial residual.
[Network coupling](network-coupling.md) supplies the end fluxes.
