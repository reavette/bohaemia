# Viscoelastic wall law

The exponential wave-speed wall model combines a pressure–area relation with
a Kelvin–Voigt pressure term that depends on the rate of distension. The
dimensionless parameter α controls strain stiffening. The coefficient Γ
scales the rate-dependent pressure term
([Reavette et al., 2020, Eqs. 3–7](references.md#reavette-2020)).

## Elastic pressure and wave speed

The reference state is diastolic, with area <var>A</var><sub>d</sub>,
diameter <var>D</var><sub>d</sub> and pressure <var>P</var><sub>d</sub>.
The reference elastic wave speed is <var>c</var><sub>d</sub>. Lumen pressure
and its reference use the same pressure datum. At constant external
pressure, their difference equals the change in transmural pressure.

The [elastic pressure–area law](elastic-pulse.md#eq-pressure-area-law)
follows by integrating the exponential speed–pressure relation. The factor
κ equals 1 − α ln(<var>A</var>/<var>A</var><sub>d</sub>). The constitutive domain
is <var>A</var> &gt; 0 and κ &gt; 0.

<div class="docs-equation">
  <div class="equation-row" id="eq-wall-elastic-pressure">
    <math display="block">
      <msub><mi>P</mi><mi mathvariant="normal">e</mi></msub><mo>=</mo><msub><mi>P</mi><mi mathvariant="normal">d</mi></msub>
      <mo>−</mo><mfrac><mrow><mi>ρ</mi><msubsup><mi>c</mi><mi mathvariant="normal">d</mi><mn>2</mn></msubsup></mrow><mi>α</mi></mfrac><mi>ln</mi><mi>κ</mi>
    </math>
    <a class="equation-label" href="#eq-wall-elastic-pressure" aria-label="Equation 1">(1)</a>
  </div>
</div>

At α = 0, the continuous limit of [Eq. (1)](#eq-wall-elastic-pressure)
is <var>P</var><sub>d</sub> + ρ<var>c</var><sub>d</sub>²
ln(<var>A</var>/<var>A</var><sub>d</sub>). Differentiation yields
d<var>P</var><sub>e</sub>/d<var>A</var> =
ρ<var>c</var><sub>d</sub>²/(<var>A</var>κ). The elastic wave speed follows
from <var>c</var>² = (<var>A</var>/ρ) d<var>P</var><sub>e</sub>/d<var>A</var>.

<div class="docs-equation">
  <div class="equation-row" id="eq-wall-elastic-speed">
    <math display="block">
      <mi>c</mi><mo>=</mo><mfrac><msub><mi>c</mi><mi mathvariant="normal">d</mi></msub><msqrt><mi>κ</mi></msqrt></mfrac>
    </math>
    <a class="equation-label" href="#eq-wall-elastic-speed" aria-label="Equation 2">(2)</a>
  </div>
</div>

Integrating <var>c</var>/<var>A</var> from diastolic area gives the
[characteristic integral](characteristics.md#eq-wall-characteristic-integral).
Together with velocity it determines the two elastic Riemann invariants.

## Kelvin–Voigt pressure

The Kelvin–Voigt term adds pressure in proportion to the local area rate.
Its coefficient Γ is non-negative and has units of Pa·s/m. The wall
viscosity <var>φ</var> has units of Pa·s, and <var>h</var> denotes wall
thickness.

<div class="docs-equation">
  <div class="equation-row" id="eq-wall-viscous-pressure">
    <math display="block">
      <mi>P</mi><mo>=</mo><msub><mi>P</mi><mi mathvariant="normal">e</mi></msub><mo>+</mo><msub><mi>P</mi><mi mathvariant="normal">v</mi></msub><mo>,</mo><mspace width="0.75em"/>
      <msub><mi>P</mi><mi mathvariant="normal">v</mi></msub><mo>=</mo><mfrac><mi>Γ</mi><msqrt><mi>A</mi></msqrt></mfrac>
      <mfrac><mrow><mo>∂</mo><mi>A</mi></mrow><mrow><mo>∂</mo><mi>t</mi></mrow></mfrac>
    </math>
    <a class="equation-label" href="#eq-wall-viscous-pressure" aria-label="Equation 3">(3)</a>
  </div>
  <div class="equation-row" id="eq-wall-viscous-coefficient">
    <math display="block">
      <mi>Γ</mi><mo>=</mo><mfrac><mrow><mn>2</mn><msqrt><mi>π</mi></msqrt><mi>φ</mi><mi>h</mi></mrow><mrow><mn>3</mn><msub><mi>A</mi><mi mathvariant="normal">d</mi></msub></mrow></mfrac>
    </math>
    <a class="equation-label" href="#eq-wall-viscous-coefficient" aria-label="Equation 4">(4)</a>
  </div>
</div>

For a circular lumen, <var>A</var> = π<var>D</var>²/4, so the viscous
pressure equals Γ√π times the local diameter rate. For Γ &gt; 0 the
viscous contribution is positive during expansion and negative during
contraction. Γ = 0 recovers a rate-independent elastic law for every
admissible α.

In a flowing vessel, [mass conservation](elastic-pulse.md#eq-mass-conservation)
gives ∂<var>A</var>/∂<var>t</var> = −∂<var>Q</var>/∂<var>x</var>.
The axial gradient of viscous pressure contributes a source
to the elastic characteristic equations. For a uniform vessel with
fluid friction omitted, this gives

<div class="docs-equation">
  <div class="equation-row" id="eq-wall-characteristic-source">
    <math display="block">
      <mfrac><mrow><mo>d</mo><msub><mi>W</mi><mo>±</mo></msub></mrow><mrow><mo>d</mo><mi>t</mi></mrow></mfrac>
      <mo>=</mo><mo>−</mo><mfrac><mn>1</mn><mi>ρ</mi></mfrac>
      <mfrac><mrow><mo>∂</mo><msub><mi>P</mi><mi mathvariant="normal">v</mi></msub></mrow><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac>
    </math>
    <a class="equation-label" href="#eq-wall-characteristic-source" aria-label="Equation 5">(5)</a>
  </div>
</div>

along the elastic paths d<var>x</var>/d<var>t</var> = <var>u</var> ± <var>c</var>.

## Matched square-root β law

The square-root law gives <var>P</var><sub>β</sub> =
<var>P</var><sub>d</sub> + β(√<var>A</var> − √<var>A</var><sub>d</sub>).
With β = 2ρ<var>c</var><sub>d</sub>²/√<var>A</var><sub>d</sub>, both
elastic laws share diastolic area, pressure and wave speed. Their scaled
Taylor expansions in the fractional area change ε =
<var>A</var>/<var>A</var><sub>d</sub> − 1 are

<div class="docs-equation">
  <div class="equation-row" id="eq-wall-expansion-empirical">
    <math display="block">
      <mfrac><mrow><msub><mi>P</mi><mi mathvariant="normal">e</mi></msub><mo>−</mo><msub><mi>P</mi><mi mathvariant="normal">d</mi></msub></mrow><mrow><mi>ρ</mi><msubsup><mi>c</mi><mi mathvariant="normal">d</mi><mn>2</mn></msubsup></mrow></mfrac>
      <mo>=</mo><mi>ε</mi><mo>+</mo><mfrac><mrow><mi>α</mi><mo>−</mo><mn>1</mn></mrow><mn>2</mn></mfrac><msup><mi>ε</mi><mn>2</mn></msup><mo>+</mo><mi>O</mi><mo stretchy="false">(</mo><msup><mi>ε</mi><mn>3</mn></msup><mo stretchy="false">)</mo>
    </math>
    <a class="equation-label" href="#eq-wall-expansion-empirical" aria-label="Equation 6">(6)</a>
  </div>
  <div class="equation-row" id="eq-wall-expansion-beta">
    <math display="block">
      <mfrac><mrow><msub><mi>P</mi><mi>β</mi></msub><mo>−</mo><msub><mi>P</mi><mi mathvariant="normal">d</mi></msub></mrow><mrow><mi>ρ</mi><msubsup><mi>c</mi><mi mathvariant="normal">d</mi><mn>2</mn></msubsup></mrow></mfrac>
      <mo>=</mo><mi>ε</mi><mo>−</mo><mfrac><msup><mi>ε</mi><mn>2</mn></msup><mn>4</mn></mfrac><mo>+</mo><mi>O</mi><mo stretchy="false">(</mo><msup><mi>ε</mi><mn>3</mn></msup><mo stretchy="false">)</mo>
    </math>
    <a class="equation-label" href="#eq-wall-expansion-beta" aria-label="Equation 7">(7)</a>
  </div>
</div>

from the logarithm and square-root series. The linear terms coincide for
every α. The quadratic terms coincide at α = 0.5
([Reavette et al., 2020, Appendix 1](references.md#reavette-2020)).

## Diameter-based estimate of α

The empirical estimate uses the full reference lumen diameter
<var>D</var><sub>d</sub> = 2√(<var>A</var><sub>d</sub>/π)
([Reavette et al., 2020, Eq. 10](references.md#reavette-2020)).
The coefficient 0.4 cm is 0.004 m in SI units. At each reference location
the estimate sets a fixed material parameter for subsequent distension.

<div class="docs-equation">
  <div class="equation-row" id="eq-wall-alpha-estimate">
    <math display="block">
      <mi>α</mi><mo>=</mo><mn>0.5</mn><mo>+</mo>
      <mfrac><mrow><mn>0.004</mn><mspace width="0.18em"/><mi mathvariant="normal">m</mi></mrow><msub><mi>D</mi><mi mathvariant="normal">d</mi></msub></mfrac>
    </math>
    <a class="equation-label" href="#eq-wall-alpha-estimate" aria-label="Equation 8">(8)</a>
  </div>
</div>

As worked examples, the published inlet areas of 7.21 cm² for the ascending
aorta and 0.114 cm² for the right radial artery give diameters of 3.030 cm
and 0.381 cm, respectively. Substitution gives α ≈ 0.632 and 1.550. These
estimates use the published inlet geometry
([Reavette et al., 2020, Table 1](references.md#reavette-2020)).

With the same reference pressure, wave speed and density, these two
elastic curves share a tangent at <var>D</var>/<var>D</var><sub>d</sub> = 1.
At <var>D</var>/<var>D</var><sub>d</sub> = 1.18, the pressure rise in units
of ρ<var>c</var><sub>d</sub>² is 0.371 for the aortic estimate and 0.464
for the radial estimate.

`estimate_strain_stiffening` in `bohaemia.vessel` accepts the reference
diameter in metres and returns the dimensionless α. Pass the result as
`alpha` when constructing `ExponentialWaveSpeedWallLaw`. A prescribed
α can be supplied through the same argument.

## Numerical wall viscosity

Substituting continuity into [Eq. (3)](#eq-wall-viscous-pressure) gives
<var>P</var><sub>v</sub> = −Γ(∂<var>Q</var>/∂<var>x</var>)/√<var>A</var>.
The viscous pressure gradient contributes the following term to the flow
equation.

<div class="docs-equation">
  <div class="equation-row" id="eq-wall-momentum-diffusion">
    <math display="block">
      <msub><mrow><mo>(</mo><mfrac><mrow><mo>∂</mo><mi>Q</mi></mrow><mrow><mo>∂</mo><mi>t</mi></mrow></mfrac><mo>)</mo></mrow><mi mathvariant="normal">v</mi></msub><mo>=</mo>
      <mfrac><mi>A</mi><mi>ρ</mi></mfrac><mfrac><mo>∂</mo><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac>
      <mo>(</mo><mfrac><mi>Γ</mi><msqrt><mi>A</mi></msqrt></mfrac><mfrac><mrow><mo>∂</mo><mi>Q</mi></mrow><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac><mo>)</mo>
    </math>
    <a class="equation-label" href="#eq-wall-momentum-diffusion" aria-label="Equation 9">(9)</a>
  </div>
</div>

Each step advances the elastic finite-volume equations and applies any fluid
friction before solving [Eq. (9)](#eq-wall-momentum-diffusion). The viscous
substep freezes the updated area and uses backward Euler for flow. An interior
face uses the centred flow gradient and the harmonic mean of Γ/√<var>A</var>
in its adjacent cells. The resulting tridiagonal system dissipates discrete
kinetic energy. The full update is first-order in time, and the elastic
transport CFL condition sets the timestep. The implicit diffusion substep
is stable for any positive step at fixed area.

At an inlet, junction or terminal, each attached vessel has zero viscous
pressure at its end face. This is a homogeneous Neumann condition on flow
where Γ is positive. The hyperbolic step uses elastic characteristic and
pressure relations, and the viscous step acts within each vessel. Wang et al.
use the same type of homogeneous boundary condition in their parabolic
subproblem ([Wang et al., 2015, section 3.6](references.md#wang-et-al-2015)).

Set `gamma` in Pa·s/m on `ExponentialWaveSpeedWallLaw` to enable the viscous
step in either solver. `pressure(area)` returns the elastic pressure and
`viscous_pressure(area, area_rate=...)` returns the pressure contribution
from a specified area rate. Γ = 0 recovers the elastic trajectory exactly.

### Harmonic verification

The verification starts with a cosine flow mode of wavenumber
<var>k</var> = π/<var>L</var> and uniform reference area. The endpoints have
zero elastic pressure perturbation and zero flow gradient. In the linear
limit, the viscosity gives the mode decay rate
<var>b</var> = Γ√<var>A</var><sub>d</sub><var>k</var>²/(2ρ) and angular
frequency <var>ω</var><sub>Γ</sub> = √[(<var>c</var><sub>d</sub><var>k</var>)² − <var>b</var>²].
The complex modal amplitudes <var>z</var><sub>Γ</sub> and
<var>z</var><sub>0</sub> are recovered from the area and flow projections in
the viscous run and a matched elastic control.

<div class="docs-equation">
  <div class="equation-row" id="eq-wall-harmonic-transfer">
    <math display="block">
      <mo>|</mo><mfrac><msub><mi>z</mi><mi>Γ</mi></msub><msub><mi>z</mi><mn>0</mn></msub></mfrac><mo>|</mo><mo>=</mo><mi>exp</mi><mo stretchy="false">(</mo><mo>−</mo><mi>b</mi><mi>t</mi><mo stretchy="false">)</mo><mo>,</mo><mspace width="1em"/>
      <mi>arg</mi><mo>(</mo><mfrac><msub><mi>z</mi><mi>Γ</mi></msub><msub><mi>z</mi><mn>0</mn></msub></mfrac><mo>)</mo><mo>=</mo>
      <mo stretchy="false">(</mo><msub><mi>ω</mi><mi>Γ</mi></msub><mo>−</mo><msub><mi>ω</mi><mn>0</mn></msub><mo stretchy="false">)</mo><mi>t</mi>
    </math>
    <a class="equation-label" href="#eq-wall-harmonic-transfer" aria-label="Equation 10">(10)</a>
  </div>
</div>

The verification tube is 0.3 m long with a reference radius of 0.01 m,
reference wave speed of 6 m/s and density of 1060 kg/m³. At Γ = 2 × 10<sup>4</sup>
Pa·s/m, the predicted amplitude ratio at 0.09 s is 0.192 and the phase shift
relative to the elastic control is −0.246 rad. The errors decrease from
32 to 64 to 128 cells. The finest-grid tolerances are 0.02 for the amplitude
ratio and 0.02 rad for the phase shift, at both α = 0.5 and α = 1.5.

## Pressure–diameter experiment

The experiment imposes a sinusoidal distension from <var>D</var>/<var>D</var><sub>d</sub>
= 1.00 to 1.18 and back over a cycle of duration <var>T</var>. All curves share
the same <var>A</var><sub>d</sub>, <var>P</var><sub>d</sub> and elastic reference
wave speed <var>c</var><sub>d</sub>. Pressure above diastole is scaled by
ρ<var>c</var><sub>d</sub>². The dimensionless viscosity
<var>g</var> = Γ√π <var>D</var><sub>d</sub>/(ρ<var>c</var><sub>d</sub>²<var>T</var>)
sets the magnitude of the viscous contribution for that diameter cycle.

The elastic pressure at peak distension depends on α. The pressure gap
between expansion and contraction at the same diameter depends on <var>g</var>.
The viscosity control varies Γ at fixed reference state and cycle duration.

<figure class="pulse-experiment" data-wall-experiment>
  <div class="pulse-panel wall-panel">
    <div class="pulse-legend wall-legend">
      <span class="wall-beta-key">Matched β law</span>
      <span class="wall-elastic-key">Elastic curve</span>
      <span class="wall-cycle-key">Viscoelastic cycle</span>
    </div>
    <svg class="wall-diagram" viewBox="0 0 440 272" role="img" aria-labelledby="wall-diagram-title" aria-describedby="wall-diagram-desc">
      <title id="wall-diagram-title">Pressure against diameter over one distension cycle</title>
      <desc id="wall-diagram-desc">The dashed square-root reference and elastic curve meet at diastole with a common tangent. The viscoelastic loop follows the upper branch during expansion and the lower branch during contraction.</desc>
      <path class="wall-grid" d="M62 24 H414 M62 67.11 H414 M62 110.22 H414 M62 153.33 H414 M62 196.44 H414 M238 24 V218 M414 24 V218" />
      <path class="pulse-axis" d="M62 24 V218 H414" />
      <text x="62" y="17">Scaled pressure</text>
      <text x="52" y="29" text-anchor="end">0.8</text>
      <text x="52" y="72" text-anchor="end">0.6</text>
      <text x="52" y="115" text-anchor="end">0.4</text>
      <text x="52" y="158" text-anchor="end">0.2</text>
      <text x="52" y="201" text-anchor="end">0</text>
      <text x="52" y="223" text-anchor="end">−0.1</text>
      <path class="wall-cycle-fill" data-wall-fill d="M62.00 196.44 L65.38 191.89 L75.40 186.00 L91.66 178.94 L113.55 170.88 L140.22 162.00 L170.65 152.50 L203.66 142.58 L238.00 132.46 L272.34 122.41 L305.35 112.73 L335.78 103.81 L362.45 96.12 L384.34 90.18 L400.60 86.54 L410.62 85.70 L414.00 87.95 L410.62 93.31 L400.60 101.47 L384.34 111.85 L362.45 123.70 L335.78 136.25 L305.35 148.77 L272.34 160.67 L238.00 171.47 L203.66 180.84 L170.65 188.54 L140.22 194.43 L113.55 198.46 L91.66 200.61 L75.40 200.93 L65.38 199.50 L62.00 196.44 Z" />
      <path class="wall-cycle-line" data-wall-cycle d="M62.00 196.44 L65.38 191.89 L75.40 186.00 L91.66 178.94 L113.55 170.88 L140.22 162.00 L170.65 152.50 L203.66 142.58 L238.00 132.46 L272.34 122.41 L305.35 112.73 L335.78 103.81 L362.45 96.12 L384.34 90.18 L400.60 86.54 L410.62 85.70 L414.00 87.95 L410.62 93.31 L400.60 101.47 L384.34 111.85 L362.45 123.70 L335.78 136.25 L305.35 148.77 L272.34 160.67 L238.00 171.47 L203.66 180.84 L170.65 188.54 L140.22 194.43 L113.55 198.46 L91.66 200.61 L75.40 200.93 L65.38 199.50 L62.00 196.44" />
      <path class="wall-elastic-line" data-wall-elastic d="M62.00 196.44 L73.00 194.00 L84.00 191.52 L95.00 189.00 L106.00 186.45 L117.00 183.85 L128.00 181.20 L139.00 178.52 L150.00 175.78 L161.00 173.00 L172.00 170.17 L183.00 167.28 L194.00 164.34 L205.00 161.34 L216.00 158.28 L227.00 155.16 L238.00 151.97 L249.00 148.71 L260.00 145.37 L271.00 141.96 L282.00 138.46 L293.00 134.88 L304.00 131.21 L315.00 127.44 L326.00 123.56 L337.00 119.58 L348.00 115.48 L359.00 111.26 L370.00 106.91 L381.00 102.41 L392.00 97.76 L403.00 92.94 L414.00 87.95" />
      <path class="wall-beta-line" d="M62 196.44 L414 118.84" />
      <path class="wall-gap-line" data-wall-gap-line d="M238.00 132.46 L238.00 171.47" />
      <circle class="wall-reference-dot" cx="62" cy="196.44" r="3.5" />
      <text x="62" y="239" text-anchor="middle">1.00</text>
      <text x="238" y="239" text-anchor="middle">1.09</text>
      <text x="414" y="239" text-anchor="middle">1.18</text>
      <text x="238" y="258" text-anchor="middle">Diameter ratio D/D<tspan baseline-shift="sub">d</tspan></text>
    </svg>
    <div class="pulse-controls wall-controls" data-wall-controls hidden>
      <label class="pulse-time">
        <span>Strain-stiffening α <span class="pulse-value" data-wall-alpha-value>1.8</span></span>
        <input type="range" min="0" max="2.5" step="0.1" value="1.8" data-wall-alpha aria-label="Strain-stiffening parameter alpha" />
      </label>
      <label class="pulse-time">
        <span><span>Scaled viscosity <var>g</var></span> <span class="pulse-value" data-wall-viscosity-value>0.16</span></span>
        <input type="range" min="0" max="0.3" step="0.01" value="0.16" data-wall-viscosity aria-label="Scaled wall viscosity" />
      </label>
    </div>
    <dl class="characteristic-values wall-values">
      <div><dt>Elastic pressure at D/D<sub>d</sub> = 1.18</dt><dd class="pulse-value" data-wall-peak>0.50</dd></div>
      <div><dt>Expansion–contraction gap at D/D<sub>d</sub> = 1.09</dt><dd class="pulse-value" data-wall-gap>0.18</dd></div>
    </dl>
  </div>
  <figcaption>Analytical pressure–diameter response under prescribed distension. The upper branch of the viscoelastic loop corresponds to expansion and the lower branch to contraction.</figcaption>
</figure>
