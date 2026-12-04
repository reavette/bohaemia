# Time integration and stability

The [case option](network-cases.md#integration-order) `accuracy_order`
selects first or third order. First order advances the finite-volume
fluxes by forward Euler and applies the friction and wall viscosity
updates in sequence. Third order uses SSPRK3 for explicit transport and
the [ARK3(2)4L[2]SA additive scheme](https://sundials.readthedocs.io/en/v7.4.0/arkode/Butcher_link.html)
when Kelvin–Voigt diffusion or inertial valve flow is present.

## Runge–Kutta stages

Each stage reconstructs vessel states and resolves the attached boundary
models. With the additive scheme, explicit rates describe elastic
transport, geometric and friction sources, Windkessel pressure, chamber
volume and valve opening. The diagonal implicit solves advance wall
diffusion and inertial valve flow. The accepted step combines the stage
rates with the scheme's weights.

<figure class="pulse-experiment docs-schematic">
  <svg viewBox="0 0 600 152" role="img" aria-labelledby="rk-stage-title">
    <title id="rk-stage-title">SSPRK3 evaluates at the start, end and midpoint in that computation order.</title>
    <path d="M65 87H535 M65 80V94 M300 80V94 M535 80V94" fill="none" stroke="currentColor" />
    <g fill="currentColor" text-anchor="middle">
      <text x="65" y="60">Stage 1</text><text x="300" y="60">Stage 3</text><text x="535" y="60">Stage 2</text>
      <text x="65" y="121">t</text><text x="300" y="121">t + Δt/2</text><text x="535" y="121">t + Δt</text>
    </g>
  </svg>
  <figcaption>SSPRK3 computes stages in numbered order. At a signal knot the endpoint stage uses the limit from within the step.</figcaption>
</figure>

## Step selection and output

The transport bound on a step is the target Courant number times the
cell width divided by the largest characteristic speed. Third order
checks reconstructed face speeds and explicit Gauss-point friction at
each stage, and retries a shorter trial if these bounds are exceeded.
Short vessels can control the step for the whole network.

The third-order network step is also bounded by the target Courant
number times the shortest Windkessel scale, formed from the compliance
and the parallel combination of the proximal and distal resistances.
Known signal knots and activation periods split the integration interval.
The integrator locates bracketed valve switches before accepting the
step. The third-order recorder also requests stops at the output times,
so changing the output cadence can change the steps taken. See
[Results and diagnostics](network-results.md) for the recording rules.

Third-order convergence describes smooth solutions. Compare spatial
refinement at sufficiently small steps and temporal refinement on a
fixed mesh. Report the sample clock and any signal or valve events
when comparing trajectories.
