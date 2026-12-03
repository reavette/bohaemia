# Network case files

Version 1 defines a one-dimensional arterial network and its initial state in
UTF-8 JSON. The file is the numerical input to the Python solver and the
contract for the future Rust reader. Two examples are available as
[prescribed flow](assets/prescribed-flow-case.json) and
[ventricular inflow](assets/ventricular-inlet-case.json). The ventricular
example starts a single beat from the normal case’s cold state in the
[cardiac waveform benchmark](cardiac-benchmark.md).

See [Run the solver](solver.md) for the Task workflow and
[Python API](python-api.md) for loading a case in a script. The
`task case:schema` command prints the version 1 JSON Schema.

## Units and time

All dimensional values use SI. Pressure is gauge pressure in Pa relative to a
single, fixed external pressure. Use the same datum for wall reference
pressures, vessel initial pressures, atrial and ventricular pressures,
terminal pressures and Windkessel states. Flow is positive along the
specified vessel orientation, from inlet to outlet. Cardiac flows are
positive from the atrium to the ventricle and from the ventricle to the aorta.

| Root field | Contents |
| --- | --- |
| `schema_version` | Integer `1`. |
| `density_kg_per_m3` | Common positive fluid density for vessels and dynamic valves. |
| `simulation` | `start_time_s`, `end_time_s`, `cfl` and optional `accuracy_order`. The end time is at or after the start time and 0 < CFL ≤ 1. |
| `vessels` | Object keyed by vessel identifier. |
| `nodes` | Object keyed by node identifier. |
| `probes` | Object keyed by probe name. It can be empty. |

Object member order has no meaning. The Python solver reads named objects
in identifier order. Case fields shown below are required unless marked
optional. Unsupported versions, unrecognised fields, duplicate JSON keys
and non-finite values raise `CaseFormatError`. The error includes the
file path and, where available, the location of the invalid field.

## Integration order

`simulation.accuracy_order` selects `3` (the default) or `1`. Third order
uses quadratic finite-volume reconstruction, the Rusanov interface flux,
and two-point Gauss quadrature for taper and friction. It uses explicit
Runge–Kutta stages for elastic transport and the
[ARK3(2)4L[2]SA additive method](https://sundials.readthedocs.io/en/v7.4.0/arkode/Butcher_link.html)
for Kelvin–Voigt diffusion and inertial valve flow. Junctions, terminal
loads and ventricular pressure are resolved at the stage time. The
conservation report uses the same Runge–Kutta weights as the solver.

Third-order convergence applies on intervals with smooth solutions.
The solver steps to tabulated inlet and atrial pressure knots, activation
cycle boundaries and bracketed valve switches. Use at least three cells
per vessel for third order. Set `accuracy_order` to `1` for one- or two-cell
vessels or to reproduce older results. In third order, the explicit
timestep is checked against the reconstructed face wave speeds and
Gauss-point friction in each Runge–Kutta stage. Windkessel loads can
further constrain it through their shortest time constant.

## Vessels and initial states

A vessel supplies its `inlet` and `outlet` node identifiers, `length_m`,
positive integer `cells`, `wall` and `initial` state. The finite-volume grid
has equal cell widths. Both wall laws use the same reference state fields.

| Field in `wall` | Meaning |
| --- | --- |
| `reference_area_m2` | Lumen area at the reference pressure. |
| `reference_pressure_pa` | Gauge pressure at the reference area. |
| `reference_wave_speed_m_per_s` | Elastic wave speed at the reference area. |

Set `kind` to `exponential` for the [exponential wave-speed wall law](viscoelastic-wall.md),
with dimensionless `alpha` and wall viscosity `gamma_pa_s_per_m`. An omitted
`kind` also selects this law. Set `kind` to `square_root` for the elastic law
used in [Boileau et al., Eq. (3)](https://doi.org/10.1002/cnm.2732).

<div class="docs-equation">
  <div class="equation-row" id="eq-case-square-root">
    <math display="block">
      <mi>P</mi><mo>=</mo><msub><mi>P</mi><mn>0</mn></msub><mo>+</mo>
      <mn>2</mn><mi>ρ</mi><msubsup><mi>c</mi><mn>0</mn><mn>2</mn></msubsup>
      <mo>(</mo><msqrt><mfrac><mi>A</mi><msub><mi>A</mi><mn>0</mn></msub></mfrac></msqrt>
      <mo>−</mo><mn>1</mn><mo>)</mo>
    </math>
    <a class="equation-label" href="#eq-case-square-root" aria-label="Equation 1">(1)</a>
  </div>
</div>

Here <var>c</var><sub>0</sub> is the wave speed at <var>A</var><sub>0</sub>.
In the notation of Boileau et al., the stiffness β is
2ρ<var>c</var><sub>0</sub>²√<var>A</var><sub>0</sub>. The square-root law
uses only the three reference state fields and `kind`.

For a uniform vessel, `wall` applies along its full length. An optional
`outlet_wall` supplies parameters for the same wall law at the outlet of a
tapered vessel. Each numeric field varies linearly from its value in `wall`
at the inlet to its value in `outlet_wall`. The solver evaluates these
fields at cell centres and faces. The optional `friction` object supplies
`dynamic_viscosity_pa_s` and the dimensionless `profile_exponent`.

The `initial` field takes one of two forms.

- An object with `pressure_pa` and `flow_m3_per_s` applies constant flow and
  pressure along the vessel. The first-order scheme inverts the wall law
  at each cell centre. The third-order scheme averages area within each
  cell using two-point Gauss quadrature.
- An array of objects with `area_m2` and `flow_m3_per_s` specifies one state
  per cell, ordered from inlet to outlet. This representation preserves a
  spatially varying state for a restart or a cross-language comparison.

## Boundary nodes

The node’s `kind` determines its fields and where it can connect.

| `kind` | Connections | Additional fields |
| --- | --- | --- |
| `prescribed_flow` | One inlet | `flow_m3_per_s` |
| `ventricular_inlet` | One inlet | `atrial_pressure_pa`, `ventricle`, `mitral_valve`, `aortic_valve`, `initial` |
| `lossless_junction` | At least two vessel ends | None |
| `terminal_impedance` | One outlet | `impedance_pa_s_per_m3`, `reference_pressure_pa`, `reference_flow_m3_per_s` |
| `windkessel` | One outlet | `proximal_resistance_pa_s_per_m3`, `distal_resistance_pa_s_per_m3`, `compliance_m3_per_pa`, `distal_pressure_pa`, `initial_capacitor_pressure_pa` |

Prescribed inlet flow and atrial pressure each accept a number for a
constant, or an array of `[time, value]` pairs with strictly increasing
times in seconds. Between knots the solver interpolates linearly. Before
the first knot or after the last knot it holds the nearest endpoint value.
The knots use the same physical clock as `start_time_s` and `end_time_s`.
To repeat an entire waveform, supply an object containing `period_s` and
`knots`. These knots span one period from zero to `period_s`.
The solver samples them at the physical time modulo the period, as in
the [ADAN56 inlet](adan56.md).

### Ventricular inlet

The `ventricle` object supplies `end_systolic_elastance_pa_per_m3`,
`systolic_volume_intercept_m3`, `passive_pressure_scale_pa` and
`passive_stiffness_per_m3`. Its `activation` object supplies `period_s`,
`rise_time_s`, `decay_time_s`, `rise_exponent` and `decay_exponent` for the
[normalised double-Hill activation](ventricular-inflow.md). The activation
phase is time modulo `period_s`.

Each valve is an object with a `kind` and its parameters. An `ideal` valve
uses `resistance_pa_s_per_m3`. A `mynard` valve uses `minimum_area_m2`,
`maximum_area_m2`, `effective_length_m`, `opening_rate_per_pa_s` and
`closing_rate_per_pa_s`. The dynamic model uses zero opening and closing
pressure thresholds. The ventricular `initial` object supplies `volume_m3`
and separate `mitral` and `aortic` state objects. Each state specifies
`opening` between zero and one and `flow_m3_per_s`.

## Probe locations

Each probe supplies a `vessel` identifier and `position_m` measured from
that vessel’s inlet. A position of zero selects the inlet and a position
equal to the vessel length selects the outlet.

## Network results

See [Results and diagnostics](network-results.md) for the output clock,
probe measurements and volume balances.
