# Harmonic reference for a viscous Windkessel outlet

Take small perturbations in a tube at rest with reference area A₀ and
elastic wave speed c₀. Write area, flow and total pressure as a, q and p
with time dependence exp(iωt). Continuity and linear momentum give

```text
a = −q′ / (iω)
p′ = −iωρ q / A₀
p = (ρc₀²/A₀) a − Γ(x)q′/√A₀
q′ = −p / (ρc₀²/(iωA₀) + Γ(x)/√A₀)
```

At the inlet, prescribe the flow phasor. At the outlet, total pressure
equals the capacitor pressure plus the drop across the proximal
resistance. Eliminating the capacitor phasor gives the outlet impedance.

```text
p(L) = [Rₚ + 1/(1/R_d + iωC)] q(L)
```

The reproduction uses the geometry and resistances of the ventricular
example and puts the capacitor and distal reservoir at the wall
reference pressure at rest. Wall viscosity rises as Γ(x) = 20(x/L)²
Pa·s/m. This isolates the outlet with zero wall viscosity at the inlet.

Integrate backwards with unit outlet flow and scale the result to the
prescribed inlet flow. The real, cycle-averaged inlet work is
Re[p(0)conj(q(0))]/2. It balances the integrated wall loss
∫Γ|q′|²/(2√A₀) dx and the losses Rₚ|q(L)|²/2 and |p_c|²/(2R_d).
The viscous part of the pressure contributes to boundary work through
the same total pressure used by the Windkessel.

```sh
uv run --locked python -m tools.viscous_windkessel_reference
task test -- tests/test_viscous_windkessel_reference.py
```

The JSON report compares elastic and viscous phasors at the inlet,
midpoint and outlet. Doubling the shooting resolution from 1024 to 2048
changes the phasors by less than 1.5 × 10⁻¹³ relatively in both cases.
The viscous mean wall loss is 2.39 × 10⁻¹⁰ W, with a mean power residual
below 3 × 10⁻²¹ W. [Boundary derivation issue](https://github.com/reavette/bohaemia/issues/6)
