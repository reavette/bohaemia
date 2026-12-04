# Taper, friction and wall viscosity

## Taper and resting balance

An equilibrium of zero flow and constant pressure can have a spatially
varying area. The first-order update projects each adjacent cell pressure
onto the common face wall law. Its [discrete source](vessel-taper.md#eq-taper-discrete-source)
balances the difference in pressure flux across the cell.

Third order determines a constant pressure by matching the first cell's
mean area, integrating the local wall law at two Gauss points. It subtracts
the resulting equilibrium cell averages before reconstructing the area
perturbation. At each face and Gauss point, it restores the equilibrium
area from the local wall law. The geometric source integrates the axial
derivative of the pressure primitive at fixed pressure with the same
two-point rule. At equilibrium this recovers the face pressure flux
difference to floating-point precision.

## Distributed friction

The [friction source](fluid-friction.md#eq-friction-source) is linear in
flow at fixed area. First order freezes area after the flux update and
integrates the local damping exponentially. Third order evaluates the
source at the reconstructed Gauss states in each explicit stage. The
smallest Gauss-point area gives the largest local friction decay rate for
that vessel and can restrict the step.

## Kelvin–Voigt diffusion

Continuity gives a [viscous pressure and flow-diffusion term](viscoelastic-wall.md#eq-wall-momentum-diffusion).
Both schemes impose zero viscous pressure at each vessel end. For positive
wall viscosity this imposes a homogeneous Neumann condition on flow.
The hyperbolic boundary coupling uses the elastic pressure and
characteristics ([Wang et al., 2015, §3.6](references.md#wang-et-al-2015)).

First order uses a centred gradient with a harmonic face coefficient and
a backward Euler update after transport and friction. Third order
reconstructs the flow gradient from neighbouring cell averages, with
one-sided stencils near vessel ends. It integrates the area multiplier by
parts, using a shared face term and Gauss quadrature for the term involving
the area gradient. The implicit stage holds area fixed and solves a banded
linear system for flow. See [time integration](time-integration.md) for the
explicit and implicit partition.
