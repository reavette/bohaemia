"""Characteristic flux callback for a single vessel with prescribed inflow."""

from dataclasses import dataclass
from typing import TYPE_CHECKING

from bohaemia.boundary_conditions.inlet import prescribed_inlet_state
from bohaemia.discretisation import BoundaryFluxes
from bohaemia.vessel import VesselEnd

if TYPE_CHECKING:
    from collections.abc import Callable

    from bohaemia.boundary_conditions.impedance import TerminalImpedance
    from bohaemia.discretisation import VesselSnapshot
    from bohaemia.discretisation.finite_volume import ElasticOperator


@dataclass(frozen=True, slots=True)
class CharacteristicBoundaries:
    """Boundary callback coupling a prescribed inflow and a terminal impedance."""

    operator: ElasticOperator
    inlet_flow: Callable[[float], float]
    outlet: TerminalImpedance

    def __call__(self, snapshot: VesselSnapshot) -> BoundaryFluxes:
        """Return physical fluxes evaluated at the reconstructed vessel ends."""
        inlet_operator, inlet_interior = self.operator.endpoint(VesselEnd.INLET, snapshot.states[0])
        outlet_operator, outlet_interior = self.operator.endpoint(
            VesselEnd.OUTLET, snapshot.states[-1]
        )
        if snapshot.face_states is not None:
            inlet_interior, outlet_interior = snapshot.face_states
        inlet = prescribed_inlet_state(
            inlet_operator.wall, inlet_interior, flow=self.inlet_flow(snapshot.time)
        )
        outlet = self.outlet.state(outlet_operator.wall, outlet_interior)
        return BoundaryFluxes(
            inlet_operator.physical_flux(inlet), outlet_operator.physical_flux(outlet)
        )
