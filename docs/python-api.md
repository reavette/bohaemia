# Python API

`load_case` validates a JSON case and constructs a `NetworkCase`. Its
`solve()` method yields the initial state and then each accepted network
step. Use `record_case` when the analysis requires probe traces on a common
output clock and accumulated volume balances.

```python
from bohaemia.case import load_case
from bohaemia.case.results import record_case

case = load_case("examples/prescribed-flow.json")
result = record_case(case, sample_intervals=24)
inlet = result.probes["inlet"].samples
pressure_pa = [sample.pressure_pa for sample in inlet]
```

Each call starts from the case's initial state. Time is in seconds and the
case and [result fields](network-results.md) use SI units. A malformed case
raises `CaseFormatError`, which carries the source path and any available
field location.

## Package layout

- `bohaemia.case` loads versioned cases and records synchronised results.
- `bohaemia.network` assembles vessels and advances them on a shared time grid.
- `bohaemia.discretisation` supplies finite-volume grids, fluxes and time integration.
- `bohaemia.vessel` defines vessel states, wall laws, friction and characteristic relations.
- `bohaemia.boundary_conditions` resolves prescribed flow, junctions, ventricular inlets and terminal loads.
- `bohaemia.heart` defines activation, chamber mechanics and valve models.
