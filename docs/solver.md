# Run the solver

The Python reference solver advances a network of compliant vessels and
boundary models from a specified initial state. The supplied prescribed-flow
case sends an inlet pulse through a tapered vessel, a junction and a terminal
load.

## First run

Install [Task](https://task.dev/) and [uv](https://docs.astral.sh/uv/).
From the repository root, install the locked dependencies and run the case.

```sh
task install
task case:run -- examples/prescribed-flow.json --output prescribed-flow-results.json --sample-intervals 24
```

The command reports the output path and sample count. The JSON contains
`accepted_steps` and 25 sample times, including both endpoints. Under
`probes`, the `inlet` and `distal_midpoint` traces give `pressure_pa` and
`flow_m3_per_s` at each time. The inlet trace records the prescribed pulse.
The midpoint trace records the response after propagation through the
network. The [results reference](network-results.md) defines the pressure
datum, flow signs and volume residuals.

## Configure a network

Use the [case configuration reference](network-cases.md) to set vessel
geometry, wall properties, boundary conditions and probe locations. The
[ventricular example](assets/ventricular-inlet-case.json) couples a chamber
and two valves to the aorta and a Windkessel. Call the solver from a script
through the [Python API](python-api.md), or use the
[benchmark recipes](reproduce-benchmarks.md) to run a reference case.

The [theory manual](theory.md) derives the model and describes its
verification.
