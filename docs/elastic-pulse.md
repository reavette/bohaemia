# A pulse in an elastic artery

We consider the propagation and reflection of a small-amplitude pressure pulse
in a uniform elastic tube. The analytical solution describes an incident wave
and its reflection from a prescribed terminal impedance, the ratio of pressure
change to flow change at the outlet.

## Conservation of mass and momentum

The one-dimensional model assumes incompressible flow of constant density
<var>ρ</var> (kg/m³) in a deformable, impermeable tube. The independent variables
are axial position <var>x</var> (m) and time <var>t</var> (s). The dependent
variables are cross-sectional area <var>A</var> (m²), cross-sectional mean axial
velocity <var>u</var> (m/s), and pressure <var>P</var> (Pa). The volumetric flow
rate <var>Q</var> equals <var>Au</var> (m³/s).

The net volumetric inflow into an axial control volume equals the rate of
change of its volume. The local conservation law follows from the balance per
unit length in the limit of a vanishing control volume.

<div class="docs-equation">
  <div class="equation-row" id="eq-mass-conservation">
    <math display="block">
      <mfrac><mrow><mo>∂</mo><mi>A</mi></mrow><mrow><mo>∂</mo><mi>t</mi></mrow></mfrac>
      <mo>+</mo>
      <mfrac>
        <mrow><mo>∂</mo><mo>(</mo><mi>A</mi><mi>u</mi><mo>)</mo></mrow>
        <mrow><mo>∂</mo><mi>x</mi></mrow>
      </mfrac>
      <mo>=</mo><mn>0</mn>
    </math>
    <a class="equation-label" href="#eq-mass-conservation" aria-label="Equation 1">(1)</a>
  </div>
</div>

The axial momentum balance includes the momentum flux through the control
surfaces and the force due to the axial pressure gradient. We assume a flat
axial velocity profile and neglect friction and gravity. The axial pressure
force per unit length is <var>f</var><sub>P</sub>.

<div class="docs-equation">
  <div class="equation-row" id="eq-pressure-force">
    <math display="block">
      <msub><mi>f</mi><mi>P</mi></msub><mo>=</mo><mo>−</mo><mi>A</mi>
      <mfrac><mrow><mo>∂</mo><mi>P</mi></mrow><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac>
    </math>
    <a class="equation-label" href="#eq-pressure-force" aria-label="Equation 2">(2)</a>
  </div>
</div>

Dividing the axial momentum balance by density gives the conservative
formulation.

<div class="docs-equation">
  <div class="equation-row" id="eq-momentum-conservation">
    <math display="block">
      <mfrac>
        <mrow><mo>∂</mo><mo>(</mo><mi>A</mi><mi>u</mi><mo>)</mo></mrow>
        <mrow><mo>∂</mo><mi>t</mi></mrow>
      </mfrac>
      <mo>+</mo>
      <mfrac>
        <mrow><mo>∂</mo><mo>(</mo><mi>A</mi><msup><mi>u</mi><mn>2</mn></msup><mo>)</mo></mrow>
        <mrow><mo>∂</mo><mi>x</mi></mrow>
      </mfrac>
      <mo>=</mo><mo>−</mo><mfrac><mi>A</mi><mi>ρ</mi></mfrac>
      <mfrac><mrow><mo>∂</mo><mi>P</mi></mrow><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac>
    </math>
    <a class="equation-label" href="#eq-momentum-conservation" aria-label="Equation 3">(3)</a>
  </div>
</div>

Expanding the derivatives in [Eq. (3)](#eq-momentum-conservation) gives terms
proportional to the mass balance in [Eq. (1)](#eq-mass-conservation). Those terms
vanish. Dividing the resulting balance by <var>A</var> gives the velocity
equation.

<div class="docs-equation">
  <div class="equation-row" id="eq-velocity-balance">
    <math display="block">
      <mfrac><mrow><mo>∂</mo><mi>u</mi></mrow><mrow><mo>∂</mo><mi>t</mi></mrow></mfrac>
      <mo>+</mo><mi>u</mi>
      <mfrac><mrow><mo>∂</mo><mi>u</mi></mrow><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac>
      <mo>+</mo><mfrac><mn>1</mn><mi>ρ</mi></mfrac>
      <mfrac><mrow><mo>∂</mo><mi>P</mi></mrow><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac>
      <mo>=</mo><mn>0</mn>
    </math>
    <a class="equation-label" href="#eq-velocity-balance" aria-label="Equation 4">(4)</a>
  </div>
</div>

## Elastic pressure–area law

The pressure–area law relates the cross-sectional area to pressure at constant
external pressure. We denote the reference area and pressure by
<var>A</var><sub>0</sub> and <var>P</var><sub>0</sub>, respectively. We use the
zero-viscosity limit of the exponential wave-speed wall model, with Γ = 0
and dimensionless strain-stiffening parameter α = 0.5
([Reavette et al., 2020, Eq. 5 and Appendix 1](references.md#reavette-2020)).

The [viscoelastic wall law](viscoelastic-wall.md) extends this relation
with a rate-dependent pressure term.

The empirical model expresses local wave speed <var>c</var> as an exponential
function of pressure. At <var>P</var> = <var>P</var><sub>0</sub>, the wave speed
is <var>c</var><sub>0</sub>.

<div class="docs-equation">
  <div class="equation-row" id="eq-speed-pressure-law">
    <math display="block">
      <mi>c</mi><mo>=</mo><msub><mi>c</mi><mn>0</mn></msub><mi>exp</mi>
      <mrow>
        <mo>[</mo>
        <mfrac>
          <mrow><mi>α</mi><mo stretchy="false">(</mo><mi>P</mi><mo>−</mo><msub><mi>P</mi><mn>0</mn></msub><mo stretchy="false">)</mo></mrow>
          <mrow><mn>2</mn><mi>ρ</mi><msubsup><mi>c</mi><mn>0</mn><mn>2</mn></msubsup></mrow>
        </mfrac>
        <mo>]</mo>
      </mrow>
    </math>
    <a class="equation-label" href="#eq-speed-pressure-law" aria-label="Equation 5">(5)</a>
  </div>
</div>

The local wave speed depends on the slope of the pressure–area law. Separating
the area and pressure differentials in [Eq. (6)](#eq-speed-area-relation)
gives [Eq. (7)](#eq-area-pressure-differentials).

<div class="docs-equation">
  <div class="equation-row" id="eq-speed-area-relation">
    <math display="block">
      <msup><mi>c</mi><mn>2</mn></msup><mo>=</mo><mfrac><mi>A</mi><mi>ρ</mi></mfrac>
      <mfrac><mrow><mo>d</mo><mi>P</mi></mrow><mrow><mo>d</mo><mi>A</mi></mrow></mfrac>
    </math>
    <a class="equation-label" href="#eq-speed-area-relation" aria-label="Equation 6">(6)</a>
  </div>
  <div class="equation-row" id="eq-area-pressure-differentials">
    <math display="block">
      <mfrac><mrow><mo>d</mo><mi>A</mi></mrow><mi>A</mi></mfrac><mo>=</mo>
      <mfrac><mrow><mo>d</mo><mi>P</mi></mrow><mrow><mi>ρ</mi><msup><mi>c</mi><mn>2</mn></msup></mrow></mfrac>
    </math>
    <a class="equation-label" href="#eq-area-pressure-differentials" aria-label="Equation 7">(7)</a>
  </div>
</div>

Substituting [Eq. (5)](#eq-speed-pressure-law) into
[Eq. (7)](#eq-area-pressure-differentials) gives a separated relation in area
and pressure. Integrating from the reference state and solving for pressure
gives [Eq. (9)](#eq-pressure-area-law), with κ defined by
[Eq. (8)](#eq-wall-law-factor).

<div class="docs-equation">
  <div class="equation-row" id="eq-wall-law-factor">
    <math display="block">
      <mi>κ</mi><mo>=</mo><mn>1</mn><mo>−</mo><mi>α</mi><mi>ln</mi>
      <mrow><mo>(</mo><mfrac><mi>A</mi><msub><mi>A</mi><mn>0</mn></msub></mfrac><mo>)</mo></mrow>
    </math>
    <a class="equation-label" href="#eq-wall-law-factor" aria-label="Equation 8">(8)</a>
  </div>
  <div class="equation-row" id="eq-pressure-area-law">
    <math display="block">
      <mi>P</mi><mo stretchy="false">(</mo><mi>A</mi><mo stretchy="false">)</mo><mo>=</mo><msub><mi>P</mi><mn>0</mn></msub>
      <mo>−</mo><mfrac><mrow><mi>ρ</mi><msubsup><mi>c</mi><mn>0</mn><mn>2</mn></msubsup></mrow><mi>α</mi></mfrac>
      <mi>ln</mi><mi>κ</mi>
    </math>
    <a class="equation-label" href="#eq-pressure-area-law" aria-label="Equation 9">(9)</a>
  </div>
</div>

The admissible domain is <var>A</var> &gt; 0 and κ &gt; 0. The stiffness
parameter <var>β</var> equals 2ρ<var>c</var><sub>0</sub>²/√<var>A</var><sub>0</sub>
(Pa/m). Differentiation of [Eq. (9)](#eq-pressure-area-law) yields the local
slope of the pressure–area relation.

<div class="docs-equation">
  <div class="equation-row" id="eq-wall-law-slope">
    <math display="block">
      <mfrac><mrow><mo>d</mo><mi>P</mi></mrow><mrow><mo>d</mo><mi>A</mi></mrow></mfrac><mo>=</mo>
      <mfrac><mrow><mi>ρ</mi><msubsup><mi>c</mi><mn>0</mn><mn>2</mn></msubsup></mrow><mrow><mi>A</mi><mi>κ</mi></mrow></mfrac>
    </math>
    <a class="equation-label" href="#eq-wall-law-slope" aria-label="Equation 10">(10)</a>
  </div>
</div>

## Characteristics and linearisation { #how-the-wave-travels }

The eigenvalues of the coefficient matrix for the axial derivatives give the
characteristic speeds. In variables (<var>A</var>, <var>u</var>), both diagonal
entries equal <var>u</var>. The off-diagonal entries are <var>A</var> and the
pressure–area slope divided by density. The eigenvalues λ satisfy the following
characteristic equation.

<div class="docs-equation">
  <div class="equation-row" id="eq-characteristic-equation">
    <math display="block">
      <msup><mrow><mo stretchy="false">(</mo><mi>u</mi><mo>−</mo><mi>λ</mi><mo stretchy="false">)</mo></mrow><mn>2</mn></msup>
      <mo>−</mo><mfrac><mi>A</mi><mi>ρ</mi></mfrac>
      <mfrac><mrow><mo>d</mo><mi>P</mi></mrow><mrow><mo>d</mo><mi>A</mi></mrow></mfrac><mo>=</mo><mn>0</mn>
    </math>
    <a class="equation-label" href="#eq-characteristic-equation" aria-label="Equation 11">(11)</a>
  </div>
</div>

The roots correspond to the two characteristic families. Substituting the
pressure–area derivative in [Eq. (10)](#eq-wall-law-slope) into
[Eq. (6)](#eq-speed-area-relation) gives the local wave speed.

<div class="docs-equation">
  <div class="equation-row" id="eq-characteristic-speeds">
    <math display="block">
      <msub><mi>λ</mi><mo>±</mo></msub><mo>=</mo><mi>u</mi><mo>±</mo><mi>c</mi><mo stretchy="false">(</mo><mi>A</mi><mo stretchy="false">)</mo>
    </math>
    <a class="equation-label" href="#eq-characteristic-speeds" aria-label="Equation 12">(12)</a>
  </div>
  <div class="equation-row" id="eq-local-wave-speed">
    <math display="block">
      <mi>c</mi><mo stretchy="false">(</mo><mi>A</mi><mo stretchy="false">)</mo><mo>=</mo>
      <mfrac><msub><mi>c</mi><mn>0</mn></msub><msqrt><mi>κ</mi></msqrt></mfrac>
    </math>
    <a class="equation-label" href="#eq-local-wave-speed" aria-label="Equation 13">(13)</a>
  </div>
</div>

The [method of characteristics](characteristics.md) uses these two families
to recover the vessel state and impose boundary conditions.

We linearise about the reference state at rest and denote the pressure
perturbation by <var>p</var>. To first order, the pressure perturbation is
proportional to the area perturbation.

<div class="docs-equation">
  <div class="equation-row" id="eq-linear-wall-law">
    <math display="block">
      <mi>p</mi><mo>=</mo>
      <mfrac><mrow><mi>ρ</mi><msubsup><mi>c</mi><mn>0</mn><mn>2</mn></msubsup></mrow><msub><mi>A</mi><mn>0</mn></msub></mfrac>
      <mrow><mo stretchy="false">(</mo><mi>A</mi><mo>−</mo><msub><mi>A</mi><mn>0</mn></msub><mo stretchy="false">)</mo></mrow>
    </math>
    <a class="equation-label" href="#eq-linear-wall-law" aria-label="Equation 14">(14)</a>
  </div>
</div>

Retaining first-order terms in [Eq. (1)](#eq-mass-conservation) and
[Eq. (4)](#eq-velocity-balance), and applying the linear wall law, gives the
linearised system in pressure and velocity.

<div class="docs-equation">
  <div class="equation-row" id="eq-linear-mass-balance">
    <math display="block">
      <mfrac><mrow><mo>∂</mo><mi>p</mi></mrow><mrow><mo>∂</mo><mi>t</mi></mrow></mfrac>
      <mo>+</mo><mi>ρ</mi><msubsup><mi>c</mi><mn>0</mn><mn>2</mn></msubsup>
      <mfrac><mrow><mo>∂</mo><mi>u</mi></mrow><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac>
      <mo>=</mo><mn>0</mn>
    </math>
    <a class="equation-label" href="#eq-linear-mass-balance" aria-label="Equation 15">(15)</a>
  </div>
  <div class="equation-row" id="eq-linear-momentum-balance">
    <math display="block">
      <mfrac><mrow><mo>∂</mo><mi>u</mi></mrow><mrow><mo>∂</mo><mi>t</mi></mrow></mfrac>
      <mo>+</mo><mfrac><mn>1</mn><mi>ρ</mi></mfrac>
      <mfrac><mrow><mo>∂</mo><mi>p</mi></mrow><mrow><mo>∂</mo><mi>x</mi></mrow></mfrac>
      <mo>=</mo><mn>0</mn>
    </math>
    <a class="equation-label" href="#eq-linear-momentum-balance" aria-label="Equation 16">(16)</a>
  </div>
</div>

Multiplying [Eq. (16)](#eq-linear-momentum-balance) by ρ<var>c</var><sub>0</sub>
and forming its sum and difference with [Eq. (15)](#eq-linear-mass-balance)
gives modes that propagate at +<var>c</var><sub>0</sub> and
−<var>c</var><sub>0</sub>. The components <var>p</var><sub>+</sub> and
<var>p</var><sub>−</sub> denote the incident and reflected pressures,
respectively. Their superposition gives the local perturbations.

<div class="docs-equation">
  <div class="equation-row" id="eq-wave-pressure">
    <math display="block">
      <mi>p</mi><mo>=</mo><msub><mi>p</mi><mo>+</mo></msub><mo>+</mo><msub><mi>p</mi><mo>−</mo></msub>
    </math>
    <a class="equation-label" href="#eq-wave-pressure" aria-label="Equation 17">(17)</a>
  </div>
  <div class="equation-row" id="eq-wave-velocity">
    <math display="block">
      <mi>u</mi><mo>=</mo>
      <mfrac>
        <mrow><msub><mi>p</mi><mo>+</mo></msub><mo>−</mo><msub><mi>p</mi><mo>−</mo></msub></mrow>
        <mrow><mi>ρ</mi><msub><mi>c</mi><mn>0</mn></msub></mrow>
      </mfrac>
    </math>
    <a class="equation-label" href="#eq-wave-velocity" aria-label="Equation 18">(18)</a>
  </div>
</div>

## Terminal boundary and pressure reflection { #what-happens-at-the-outlet }

The characteristic impedance <var>Z</var><sub>c</sub> relates pressure and
volumetric flow perturbations for a forward-travelling wave. Its units are
Pa·s/m³.

<div class="docs-equation">
  <div class="equation-row" id="eq-tube-impedance">
    <math display="block">
      <msub><mi>Z</mi><mi>c</mi></msub><mo>=</mo>
      <mfrac><mrow><mi>ρ</mi><msub><mi>c</mi><mn>0</mn></msub></mrow><msub><mi>A</mi><mn>0</mn></msub></mfrac>
    </math>
    <a class="equation-label" href="#eq-tube-impedance" aria-label="Equation 19">(19)</a>
  </div>
</div>

The terminal boundary condition equates the pressure perturbation to the
product of the load impedance <var>Z</var><sub>L</sub> and the volumetric flow
perturbation. To first order, the latter equals <var>A</var><sub>0</sub><var>u</var>.
Substituting the pressure and velocity decompositions from
[Eqs. (17)](#eq-wave-pressure) and [(18)](#eq-wave-velocity) yields the pressure
reflection coefficient <var>R</var>.

<div class="docs-equation">
  <div class="equation-row" id="eq-pressure-reflection">
    <math display="block">
      <mi>R</mi><mo>=</mo><mfrac><msub><mi>p</mi><mo>−</mo></msub><msub><mi>p</mi><mo>+</mo></msub></mfrac><mo>=</mo>
      <mfrac>
        <mrow><msub><mi>Z</mi><mi>L</mi></msub><mo>−</mo><msub><mi>Z</mi><mi>c</mi></msub></mrow>
        <mrow><msub><mi>Z</mi><mi>L</mi></msub><mo>+</mo><msub><mi>Z</mi><mi>c</mi></msub></mrow>
      </mfrac>
    </math>
    <a class="equation-label" href="#eq-pressure-reflection" aria-label="Equation 20">(20)</a>
  </div>
</div>

For load ratios <var>Z</var><sub>L</sub>/<var>Z</var><sub>c</sub> of 0.5, 1,
and 2, the model predicts pressure reflection coefficients of −1/3, 0, and
+1/3, respectively. The inlet prescribes a single incident pulse and transmits
the returning wave without further reflection. The terminal impedance remains
constant throughout each case.

## Reference case

The uniform tube has length 0.30 m, reference radius 10 mm, and reference
pressure 10 kPa. The fluid density is 1,060 kg/m³ and the reference wave speed
is 6 m/s. The incident pressure waveform starts at the inlet at 0 ms. It has
a sine-squared profile of duration 20 ms and peak amplitude 600 Pa.

The analytical transit time <var>L</var>/<var>c</var><sub>0</sub> is 50 ms. The
pressure peak reaches the outlet 10 ms after the incident wavefront. At the
probe located 18 cm from the inlet, the incident wavefront arrives at 30 ms.
For either impedance mismatch, the reflected wavefront reaches the probe at
70 ms.

The tracer starts 12 cm from the inlet. To first order, its displacement equals
the time integral of the axial velocity evaluated at its initial position.
At the incident pressure peak, the ratio of fluid velocity to wave speed is
approximately 0.016. This ratio sets the scale of the tracer displacement.

## Wave travel and fluid displacement

At the matched outlet, the incident pressure pulse leaves the tube without
reflection. The wavefront travels 300 mm in 50 ms. Over the same interval,
the marked fluid parcel advances 0.94 mm, about 0.31% of the tube length.
This displacement follows from the time integral of the local velocity in
[Eq. (18)](#eq-wave-velocity) as the incident pulse passes the parcel.

<figure class="pulse-experiment pulse-film">
  <video controls playsinline preload="metadata" width="1200" height="676"
    poster="../assets/elastic-pulse.webp" aria-label="Pressure wave and fluid motion"
    aria-describedby="pulse-film-caption">
    <source src="assets/elastic-pulse.mp4" type="video/mp4" />
    <a href="assets/elastic-pulse.mp4">Download the pulse film</a>.
  </video>
  <figcaption id="pulse-film-caption">A coral pressure profile passes the marked
    parcel as the tube distends. The view widens to show the wavefront reach the
    outlet. Playback is slowed, and the film enlarges the radial displacement
    40-fold. The axial distances are to scale within each view.</figcaption>
</figure>

## Pulse propagation and reflection experiment { #pulse-experiment }

Axial position is normalised by the tube length <var>L</var> and time by the
one-way transit time <var>L</var>/<var>c</var><sub>0</sub>. The incident wavefront
reaches the outlet at τ = 1. For a mismatched outlet, the reflected front
reaches the inlet at τ = 2. The pulse duration is 0.40 transit times, so the
reflected tail clears the inlet at τ = 2.40.

The experiment uses the three load ratios from the terminal boundary analysis.
A positive reflected pressure perturbation contributes a negative axial
velocity perturbation, as given by [Eq. (18)](#eq-wave-velocity).

The fixed probe at <var>x</var>/<var>L</var> = 0.60 samples the local pressure
perturbation and cross-sectional mean axial velocity. Both quantities are
normalised by their incident-wave peaks. The white tracer starts at
<var>x</var>/<var>L</var> = 0.40. Its first-order axial displacement is
reported as a percentage of tube length.

The [wave intensity chapter](wave-intensity.md) uses synchronised probe
increments to separate forward and backward wave activity.

<figure class="pulse-experiment" data-pulse-experiment>
  <div class="pulse-panel">
    <div class="pulse-legend" aria-hidden="true">
      <span class="pulse-forward-key">Forward →</span>
      <span class="pulse-backward-key">← Reflected</span>
      <span class="pulse-particle-key">Blood particles</span>
      <span class="pulse-tracer-key">Fluid tracer</span>
    </div>
    <svg class="pulse-vessel" viewBox="0 0 640 242" role="img" aria-label="Pressure-wave profiles along a tube of nondimensional length one. Red particles indicate fluid displacement, and arrows indicate axial flow direction. The white tracer starts at position 0.40. The probe is fixed at position 0.60.">
      <defs>
        <linearGradient id="pulse-lumen-fill" x1="0" x2="0" y1="0" y2="100%">
          <stop class="pulse-lumen-edge" offset="0" />
          <stop class="pulse-lumen-core" offset="0.5" />
          <stop class="pulse-lumen-edge" offset="1" />
        </linearGradient>
        <clipPath id="pulse-lumen-clip"><use href="#pulse-lumen" /></clipPath>
      </defs>
      <path class="pulse-guide pulse-dashed" d="M34 60 H606 M377.2 26 V190" />
      <text x="377.2" y="19" text-anchor="middle">Probe · 0.60</text>
      <path data-forward class="pulse-forward" d="M262.8 60 C305 60 328 31 377.2 31 S449 60 491.6 60" />
      <path data-backward class="pulse-backward" d="" />
      <path id="pulse-lumen" data-wall class="pulse-wall" fill="url(#pulse-lumen-fill)" d="M34 103 H263 C307 103 330 95 377 95 S448 103 492 103 H606 V157 H492 C448 157 426 165 377 165 S307 157 263 157 H34 Z" />
      <g clip-path="url(#pulse-lumen-clip)">
        <path class="pulse-guide pulse-dashed" d="M377.2 92 V168" />
        <g class="pulse-particles" data-particles>
          <circle cx="70" cy="116" r="2.3" /><circle cx="118" cy="143" r="2" />
          <circle cx="170" cy="119" r="2.6" /><circle cx="230" cy="145" r="2.2" />
          <circle cx="277" cy="114" r="2" /><circle cx="330" cy="146" r="2.3" />
          <circle cx="391" cy="115" r="2.6" /><circle cx="447" cy="148" r="2" />
          <circle cx="491" cy="116" r="2.2" /><circle cx="550" cy="143" r="2.6" />
          <circle cx="585" cy="118" r="2.2" />
        </g>
        <path data-flow class="pulse-flow" d="M315 130 h32 m-6 -4 6 4 -6 4 M372 130 h38 m-6 -4 6 4 -6 4 M429 130 h22 m-6 -4 6 4 -6 4" />
        <circle data-tracer class="pulse-tracer" cx="288" cy="138" r="5" />
      </g>
      <path class="pulse-axis" d="M34 190 H606 M34 187 v6 M320 187 v6 M606 187 v6" />
      <text x="34" y="212">0</text>
      <text x="320" y="212" text-anchor="middle">0.5</text>
      <text x="606" y="212" text-anchor="end">1</text>
      <text x="320" y="231" text-anchor="middle">Scaled position x/L</text>
    </svg>
    <p class="pulse-fallback" data-fallback>For the matched outlet, the incident pressure attains its peak at the probe at scaled time 0.80. The tracer displacement is approximately 0.31% of the tube length.</p>
    <div class="pulse-controls" data-controls hidden>
      <button type="button" data-play>Play</button>
      <label class="pulse-time">
        <span>Scaled time <span class="pulse-value" data-time>0.80</span></span>
        <input data-scrub type="range" min="0" max="2.4" step="0.01" value="0.8" aria-label="Scaled time" />
      </label>
      <label>
        <span>Outlet impedance</span>
        <select data-load>
          <option value="0.5">Lower (0.5 × tube)</option>
          <option value="1" selected>Matched (1 × tube)</option>
          <option value="2">Higher (2 × tube)</option>
        </select>
      </label>
    </div>
    <dl class="pulse-readouts" data-readouts hidden>
      <div><dt>Pressure reflection</dt><dd data-reflection>0</dd></div>
      <div><dt>Tracer displacement</dt><dd data-displacement>0.31%</dd></div>
    </dl>
  </div>
  <div class="pulse-charts" data-charts hidden></div>
  <figcaption>Incident and reflected pressure perturbations are shown as solid and dashed curves, respectively. Red markers denote fluid parcels, and arrows denote the local axial velocity direction. Axial parcel displacements are magnified by a factor of 14. Radial wall motion is exaggerated for visibility.</figcaption>
</figure>

## Numerical verification

The Python finite-volume solver starts from rest with α = 0.5 and Γ = 0.
The inlet prescribes only the forward characteristic and retains the
outgoing characteristic from the first cell. This admits the 600 Pa incident
pulse and lets the reflected wave leave through the inlet. The
[reference fixture](assets/pulse-reference.json) records the model inputs,
probe location, linear expectations and verification tolerances.

The time series at <var>x</var>/<var>L</var> = 0.60 uses linear interpolation
of area and flow between adjacent cell centres. The outlet series uses the
reconstructed boundary state. The pressure separation uses the reference
impedance from [Eq. (19)](#eq-tube-impedance). Each extremum is measured within
15 ms of its expected peak. Subtracting the 10 ms inlet peak time estimates
the travel time without depending on a threshold for first arrival.

With 320 cells and a target Courant number of 0.5, the one-way transit to the
outlet is about 49.14 ms, against the linear value of 50 ms. The incident peak
at the probe is 571.8 Pa, compared with the 600 Pa input. Half, matched and
double outlet impedance give reflected probe peaks of −173.6, +3.2 and
+180.6 Pa, respectively. The corresponding linear predictions are −200, 0
and +200 Pa. Across all runs, the largest discrepancy between the change in
vessel volume and the integrated boundary fluxes is 2.29 × 10<sup>−19</sup> m³.

### Spatial and temporal refinement

The following runs use double outlet impedance. The spatial sweep holds the
target Courant number at 0.5. The temporal sweep holds the grid at 80 cells.

| Cells | Target Courant number | Largest step (ms) | Incident peak at probe (Pa) | Reflected peak at probe (Pa) |
| ---: | ---: | ---: | ---: | ---: |
| 40 | 0.500 | 0.6250 | 420.18 | +107.07 |
| 80 | 0.500 | 0.3125 | 492.65 | +135.88 |
| 160 | 0.500 | 0.1562 | 542.49 | +161.78 |
| 320 | 0.500 | 0.0781 | 571.78 | +180.59 |
| 80 | 0.250 | 0.1562 | 454.10 | +119.39 |
| 80 | 0.125 | 0.0781 | 437.65 | +113.06 |

The first-order Rusanov flux reduces to upwinding for each characteristic
linearised about rest. The leading numerical diffusion scales with cell
width and with one minus the Courant number
([LeVeque, 2002, section 8.6](references.md#leveque-2002)). Refining the grid at
fixed Courant number reduces peak attenuation. At 80 cells, reducing the
time step increases the diffusion of the fully discrete scheme. The two
runs with a maximum step of 0.0781 ms show the effect of spatial resolution
at the same maximum time step.

Running the verification tests in a single process displays the peak times,
amplitudes and volume balance for every run.

```sh
uv run --locked pytest -n 0 -q -s tests/test_pulse_reference.py
```
