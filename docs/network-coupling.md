# Network coupling

The network advances the vessels and the states of its boundary models on
a shared clock. At each attached vessel end the reconstructed interior
state supplies one outgoing [elastic characteristic](characteristics.md).
Compatibility with the boundary model determines the end state and the
flow that enters the finite-volume balance. The sign of each flow follows
the individual vessel orientation.

## Coupling at a stage

1. Reconstruct the adjacent vessel states. Use the wall law at each end
   for its pressure and characteristic relations.
2. Resolve the incoming information from the model. A
   [prescribed inlet](inlet-flow.md) supplies flow. A
   [lossless junction](bifurcations.md) balances signed flow and matches
   total pressure. A [Windkessel](windkessel.md) relates terminal pressure
   and flow using the capacitor pressure at the stage.
3. At a [ventricular inlet](ventricular-inflow.md), chamber pressure and
   the aortic characteristic determine the root flow through the valve.
   Mitral and aortic flows update the chamber volume. The same aortic
   flow is used at the arterial inlet.
4. Use the resolved fluxes and rates in the stage update. In first order
   the Windkessel capacitor uses the exact update for the held inlet flow.
   In third order its pressure evolves with the Runge–Kutta stages.

## Switches and volume budgets

An ideal valve switches when its driving pressure drop crosses zero. A
dynamic valve has a continuous opening state and its reported opening
and closure times mark crossings of half opening. Third-order events
use the located switch time, including a root at a step boundary.

The accepted step supplies the *interval-average* fluxes used for volume
budgets. Third order weights stage flows using the same weights as the
state update. Internal flow transfers cancel in the whole-network
budget, which includes storage in vessels, chambers and Windkessel
compliances. The [result schema](network-results.md#volume-balances)
describes how these balances are reported.
