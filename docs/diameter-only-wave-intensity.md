# Reservoir wave intensity from diameter

The [pressure reservoir method](pressure-only-wave-intensity.md) combines
a volume balance with an empirical relation between excess pressure and
aortic inflow. An elastic wall law lets us express the same argument
directly in terms of diameter. The resulting equation identifies the
assumptions required to treat excess diameter as a velocity surrogate
([Hughes et al., 2020](references.md#hughes-et-al-2020) and
[Rowland and Weinberg, 2026, Discussion](references.md#rowland-weinberg-2026)).

## The reservoir balance in diameter coordinates

At the aortic measurement site, assume a circular lumen, a locally
elastic wall and constant external pressure. Let <var>F</var>(<var>D</var>)
be the elastic pressure–diameter law.
Its slope <var>S</var>(<var>D</var>) follows from the
[elastic wave speed](viscoelastic-wall.md#eq-wall-elastic-speed) and
<var>A</var> = π<var>D</var>²/4. Define
<var>G</var>(<var>a</var>, <var>b</var>) as the integral of this slope
from diameter <var>b</var> to diameter <var>a</var>. It gives the
pressure difference between the two states in Pa and can be evaluated
directly from the elastic wave-speed law.

<div class="docs-equation">
  <div class="equation-row" id="eq-d-reservoir-wall-slope">
    <math display="block">
      <mi>S</mi><mo stretchy="false">(</mo><mi>D</mi><mo stretchy="false">)</mo><mo>=</mo>
      <mfrac><mrow><mi>d</mi><mi>F</mi></mrow><mrow><mi>d</mi><mi>D</mi></mrow></mfrac><mo>=</mo>
      <mfrac><mrow><mn>2</mn><mi>ρ</mi><msup><mi>c</mi><mn>2</mn></msup><mo stretchy="false">(</mo><mi>D</mi><mo stretchy="false">)</mo></mrow><mi>D</mi></mfrac>
    </math>
    <a class="equation-label" href="#eq-d-reservoir-wall-slope" aria-label="Equation 1">(1)</a>
  </div>
  <div class="equation-row" id="eq-d-reservoir-wall-difference">
    <math display="block">
      <mi>G</mi><mo stretchy="false">(</mo><mi>a</mi><mo>,</mo><mi>b</mi><mo stretchy="false">)</mo><mo>=</mo>
      <msubsup><mo>∫</mo><mi>b</mi><mi>a</mi></msubsup><mi>S</mi><mo stretchy="false">(</mo><mi>z</mi><mo stretchy="false">)</mo><mi>d</mi><mi>z</mi>
    </math>
    <a class="equation-label" href="#eq-d-reservoir-wall-difference" aria-label="Equation 2">(2)</a>
  </div>
</div>

Define <var>D</var><sub>res</sub> as the diameter corresponding to the
modelled reservoir state and <var>D</var><sub>zf</sub> as the diameter
corresponding to the zero-flow pressure. These are equivalent diameters
under the local wall law. Both must lie within its admissible range. In the
[pressure reservoir equation](pressure-only-wave-intensity.md#eq-p-reservoir-ode),
the storage term becomes
<var>S</var>(<var>D</var><sub>res</sub>) d<var>D</var><sub>res</sub>/d<var>t</var>
by the chain rule. Replacing each pressure difference with [Eq. (2)](#eq-d-reservoir-wall-difference)
gives an equation driven by the measured diameter.

<div class="docs-equation">
  <div class="equation-row" id="eq-d-reservoir-ode">
    <math display="block">
      <mtable columnalign="right left" columnspacing="0.25em" rowspacing="0.25em">
        <mtr>
          <mtd>
            <mi>S</mi><mo stretchy="false">(</mo><msub><mi>D</mi><mi mathvariant="normal">res</mi></msub><mo stretchy="false">)</mo>
            <mfrac><mrow><mi>d</mi><msub><mi>D</mi><mi mathvariant="normal">res</mi></msub></mrow><mrow><mi>d</mi><mi>t</mi></mrow></mfrac>
          </mtd>
          <mtd><mo>=</mo><msub><mi>k</mi><mi mathvariant="normal">s</mi></msub><mi>G</mi><mo stretchy="false">(</mo><mi>D</mi><mo>,</mo><msub><mi>D</mi><mi mathvariant="normal">res</mi></msub><mo stretchy="false">)</mo></mtd>
        </mtr>
        <mtr>
          <mtd></mtd>
          <mtd><mo>−</mo><msub><mi>k</mi><mi mathvariant="normal">d</mi></msub><mi>G</mi><mo stretchy="false">(</mo><msub><mi>D</mi><mi mathvariant="normal">res</mi></msub><mo>,</mo><msub><mi>D</mi><mi mathvariant="normal">zf</mi></msub><mo stretchy="false">)</mo></mtd>
        </mtr>
      </mtable>
    </math>
    <a class="equation-label" href="#eq-d-reservoir-ode" aria-label="Equation 3">(3)</a>
  </div>
</div>

The systolic and diastolic rate constants <var>k</var><sub>s</sub> and
<var>k</var><sub>d</sub> retain their pressure-model definitions. Given
these constants, the calibrated wall slope, the zero-flow diameter
and an initial reservoir diameter, [Eq. (3)](#eq-d-reservoir-ode) can
be integrated entirely in diameter coordinates. In zero-inflow
diastole it is <var>G</var>(<var>D</var><sub>res</sub>, <var>D</var><sub>zf</sub>)
that decays exponentially. Fitting an exponential to the raw diameter
difference therefore adds a wall approximation.

## When excess diameter is proportional to velocity

The empirical pressure-method inflow relation carries over as
<var>Q</var><sub>in</sub> ≈ ζ<var>G</var>(<var>D</var>, <var>D</var><sub>res</sub>).
Assuming a fixed representative aortic area gives a constant velocity
gain <var>g</var>, as in the pressure method. The corresponding estimate
and rate-based diameter–velocity intensity are

<div class="docs-equation">
  <div class="equation-row" id="eq-d-reservoir-velocity">
    <math display="block">
      <mover><mi>U</mi><mo>^</mo></mover><mo>=</mo>
      <mi>g</mi><mi>G</mi><mo stretchy="false">(</mo><mi>D</mi><mo>,</mo><msub><mi>D</mi><mi mathvariant="normal">res</mi></msub><mo stretchy="false">)</mo>
    </math>
    <a class="equation-label" href="#eq-d-reservoir-velocity" aria-label="Equation 4">(4)</a>
  </div>
  <div class="equation-row" id="eq-d-reservoir-intensity">
    <math display="block">
      <msub><mover><mi>I</mi><mo>^</mo></mover><mi mathvariant="normal">DU</mi></msub><mo>=</mo>
      <mfrac><mrow><mo>∂</mo><mi>D</mi></mrow><mrow><mo>∂</mo><mi>t</mi></mrow></mfrac>
      <mfrac><mrow><mo>∂</mo><mover><mi>U</mi><mo>^</mo></mover></mrow><mrow><mo>∂</mo><mi>t</mi></mrow></mfrac>
    </math>
    <a class="equation-label" href="#eq-d-reservoir-intensity" aria-label="Equation 5">(5)</a>
  </div>
</div>

Multiplying [Eq. (5)](#eq-d-reservoir-intensity) by the local wall slope
gives the corresponding pressure–velocity estimate in W/(m²·s²)
for an elastic wall. The gain still requires a calibration or an
independent estimate of aortic admittance and area
([pressure-only velocity calibration](pressure-only-wave-intensity.md#eq-p-reservoir-intensity)).

If the elastic pressure–diameter slope is constant, it factors out
of [Eq. (2)](#eq-d-reservoir-wall-difference) and cancels in
[Eq. (3)](#eq-d-reservoir-ode). The reservoir equation then has the same
linear form in diameter, and estimated velocity is proportional to the
**excess diameter** <var>D</var> − <var>D</var><sub>res</sub>.
With constant wave speed, [Eq. (1)](#eq-d-reservoir-wall-slope) instead gives
<var>G</var>(<var>D</var>, <var>D</var><sub>res</sub>) =
2ρ<var>c</var>² ln(<var>D</var>/<var>D</var><sub>res</sub>).
In that case the linear balance holds in **log-diameter**, and the
velocity proxy is proportional to the log-diameter difference.

## Where the analogy breaks down

**Strain stiffening.** With a nonlinear elastic wall, the integral in
[Eq. (2)](#eq-d-reservoir-wall-difference) depends on both diameter
levels. The same excess diameter gives different pressure differences
at different reservoir diameters. A local linearisation gives
<var>G</var>(<var>D</var>, <var>D</var><sub>res</sub>) ≈
<var>S</var>(<var>D</var><sub>res</sub>)(<var>D</var> − <var>D</var><sub>res</sub>).
Even for small diameter differences, its gain varies as the reservoir
state changes unless the wall slope varies negligibly.

**Viscoelasticity.** For the
[Kelvin–Voigt wall](viscoelastic-wall.md#eq-wall-viscous-pressure),
mapping the reservoir state through the same wall law adds a rate
difference to [Eq. (2)](#eq-d-reservoir-wall-difference). The resulting
difference across the two states is

<div class="docs-equation">
  <div class="equation-row" id="eq-d-reservoir-viscous-difference">
    <math display="block">
      <mi>G</mi><mo stretchy="false">(</mo><mi>D</mi><mo>,</mo><msub><mi>D</mi><mi mathvariant="normal">res</mi></msub><mo stretchy="false">)</mo>
      <mo>+</mo><mi>Γ</mi><msqrt><mi>π</mi></msqrt>
      <mfrac><mrow><mi>d</mi><mo stretchy="false">(</mo><mi>D</mi><mo>−</mo><msub><mi>D</mi><mi mathvariant="normal">res</mi></msub><mo stretchy="false">)</mo></mrow><mrow><mi>d</mi><mi>t</mi></mrow></mfrac>
    </math>
    <a class="equation-label" href="#eq-d-reservoir-viscous-difference" aria-label="Equation 6">(6)</a>
  </div>
</div>

The storage term acquires a second time derivative of reservoir
diameter, and the outflow term involves its first derivative because
the zero-flow reference is static. An equivalent viscoelastic formulation
therefore needs an initial reservoir diameter rate and a rate-dependent
velocity proxy. The first-order diameter balance applies to the elastic case
([Reavette et al., 2020, Eqs. 3–7](references.md#reavette-2020)).

**Velocity identification.** A local diameter rise is compatible with
either a forward compression that accelerates flow or a backward
compression that decelerates it. The wall slope converts distension
to a pressure increment. The empirical relation to aortic inflow
supplies the missing velocity information. Rewriting that relation in
diameter coordinates preserves its assumptions about site, gain, and
the relation between excess pressure and inflow
([wave separation](wave-intensity.md#eq-wi-water-hammer) and
[Hughes et al., 2020](references.md#hughes-et-al-2020)).

## Relation to the D-only timing method

Rowland and Weinberg question the theoretical basis for a diameter
reservoir method. Their D-only analysis uses diameter increments
Δ<var>D</var> to locate carotid wave peaks and reports closer agreement
with conventional diameter–velocity analysis for peak timing than for
peak intensity. The diameter-coordinate derivation above is conditional
on the pressure reservoir assumptions. Its velocity estimates would
need separate validation against measured velocity
([Rowland and Weinberg, 2026, Eq. 10 and Discussion](references.md#rowland-weinberg-2026)).
