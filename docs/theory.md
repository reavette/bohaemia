# Theory and verification

The theory manual describes the governing equations for one-dimensional flow
in compliant vessels, their coupling at network boundaries, and the evidence
used to assess the solver.

## Vessel mechanics

The [elastic pulse](elastic-pulse.md) introduces mass and momentum
conservation. The [method of characteristics](characteristics.md) describes
the forward and backward wave families and their role at a boundary. The
[viscoelastic wall law](viscoelastic-wall.md), [vessel taper](vessel-taper.md)
and [fluid friction](fluid-friction.md) extend the uniform elastic model.
[Wave intensity](wave-intensity.md) separates wave contributions from
synchronised pressure and velocity measurements.

## Boundary conditions

Network models use [prescribed flow](inlet-flow.md) or a
[ventricular inlet](ventricular-inflow.md) to supply inflow.
[Arterial bifurcations](bifurcations.md) transmit and reflect waves at
junctions. A [Windkessel](windkessel.md) represents distal resistance and
compliance at a terminal outlet.

## Benchmark cases

[ADAN56](adan56.md) compares pressure and flow in an arterial network against
published finite-volume traces. The [coupled cardiac case](cardiac-benchmark.md)
examines ventricular pressure–volume loops and proximal aortic waveforms.

The [solver documentation](solver.md) describes case files, Task commands
and recorded outputs.
