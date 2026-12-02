"""Conditions for vessel inlets, outlets and junctions."""

from bohaemia.boundary_conditions.impedance import TerminalImpedance
from bohaemia.boundary_conditions.inlet import NetworkInlet, prescribed_inlet_state
from bohaemia.boundary_conditions.junctions import (
    JunctionEndpoint,
    NetworkJunction,
    lossless_junction_fluxes,
    lossless_junction_states,
)
from bohaemia.boundary_conditions.single_vessel import CharacteristicBoundaries
from bohaemia.boundary_conditions.ventricular_inlet import VentricularInlet, VentricularInletState
from bohaemia.boundary_conditions.windkessel import WindkesselOutlet

__all__ = [
    'CharacteristicBoundaries',
    'JunctionEndpoint',
    'NetworkInlet',
    'NetworkJunction',
    'TerminalImpedance',
    'VentricularInlet',
    'VentricularInletState',
    'WindkesselOutlet',
    'lossless_junction_fluxes',
    'lossless_junction_states',
    'prescribed_inlet_state',
]
