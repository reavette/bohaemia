# Results and diagnostics

```sh
task case:run -- examples/ventricular-inlet.json --output results.json --sample-intervals 160
```

The version 1 result has a common `time_s` array in physical seconds. The
requested number of equal intervals spans the case start and end times,
with both ends included. Each probe, ventricular inlet and Windkessel has one
sample per output time. The Python equivalent is
`bohaemia.case.results.record_case(case, sample_intervals=160)`.

Pressure is reported in Pa relative to the [case pressure datum](network-cases.md#units-and-time).
Vessel flow in m³/s is positive towards the outlet. The sections
`probes`, `ventricles` and `windkessels` are keyed by their case names.
The `accepted_steps` count tracks the integration grid, while `time_s`
tracks the output grid.

First-order runs use the adjacent cell average and interpolate area and flow
linearly in time between accepted steps. Third-order runs take an accepted
step to each output time and evaluate the cell polynomial at the probe.
A probe exactly on an interior face uses the downstream cell.
Diameter follows from the circular-equivalent area and the mean
axial velocity is flow divided by area. The wall law gives pressure at
the sampled area. The Kelvin–Voigt contribution uses the area change
over a first-order step and the reconstructed axial flow gradient at
the sample time in third order.

Probes on resolved external faces use the characteristic boundary state,
including its elastic pressure and flow. A static-pressure junction
supplies its resolved face state. A lossless total-pressure junction uses
the cell on the specified vessel’s side. In first-order runs,
resolved face states and valve flows are held over the step that used them.
At a shared step boundary the next step supplies these quantities, and the
final sample uses the last accepted step. In third-order runs, resolved
external face states are evaluated at the sample time.

Ventricular volume and valve opening fractions are interpolated on the
same clock. Chamber pressure follows from that time and volume. The
ventricular trace and a probe on the aortic inlet face share the resolved
aortic root pressure and velocity. In third-order runs, the solver
locates ideal valve switches at zero pressure drop and dynamic valve
events at an opening fraction of 0.5. First-order runs interpolate each
crossing of half opening on the adaptive grid. Windkessel samples give the
capacitor pressure, outlet inflow and distal resistor flow. The inflow is
held over a first-order step and evaluated at the sample time in a third-order run.
The first-order capacitor pressure follows the exact response to that held
inflow over the elapsed part of the step.

For a zero-duration case the report has one initial sample. Face probes
use the initial adjacent cell average or reconstructed face state,
according to the integration order. Aortic root pressure and velocity and
Windkessel inflow are `null`.

## Volume balances

The conservation report integrates each accepted flow over its own
timestep. It gives the storage change, cumulative signed inflow and
outflow, and the residual Δstorage − inflow + outflow in m³ for each
vessel, the arterial network and each ventricle. The arterial network
balance uses its exterior flows. Each Windkessel balance records the
compliance storage change and the integrated proximal and distal flows.
The third-order solver uses the Runge–Kutta stage weights for those
flows. First-order integration uses the exact capacitor solution with
constant inflow on each accepted step. The whole-network balance includes
the arterial, ventricular and Windkessel storage changes. Its exterior flows
include prescribed arterial inflow, atrial inflow, terminal impedance outflow
and Windkessel distal outflow. The junction residuals give cumulative
inflow minus outflow at internal junctions.
