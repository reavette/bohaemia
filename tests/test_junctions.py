from dataclasses import replace
from math import fsum
from typing import TYPE_CHECKING

import pytest

from bohaemia.boundary_conditions import (
    JunctionEndpoint,
    NetworkInlet,
    NetworkJunction,
    TerminalImpedance,
    lossless_junction_fluxes,
    lossless_junction_states,
)
from bohaemia.discretisation import (
    ElasticFiniteVolume,
    UniformGrid,
)
from bohaemia.network import (
    ElasticNetworkSolver,
    NetworkVessel,
)
from bohaemia.vessel import (
    CharacteristicPair,
    ElasticCharacteristics,
    ExponentialWaveSpeedWallLaw,
    VesselEnd,
    VesselState,
)

if TYPE_CHECKING:
    from collections.abc import Mapping


def _operator(wall: ExponentialWaveSpeedWallLaw) -> ElasticFiniteVolume:
    return ElasticFiniteVolume(UniformGrid(0.15, 4), wall)


def _check_balance(
    endpoints: Mapping[str, JunctionEndpoint], states: Mapping[str, VesselState]
) -> None:
    pressures = []
    signed_flows = []
    for name, endpoint in endpoints.items():
        wall = endpoint.operator.wall
        state = states[name]
        characteristics = ElasticCharacteristics(wall)
        before = characteristics.interior_invariant(endpoint.state, end=endpoint.end)
        after = characteristics.interior_invariant(state, end=endpoint.end)
        assert after == pytest.approx(before, abs=2e-14)
        pressures.append(wall.pressure(state.area) + 0.5 * wall.density * state.velocity**2)
        signed_flows.append(state.flow if endpoint.end is VesselEnd.INLET else -state.flow)

    assert max(pressures) - min(pressures) == pytest.approx(0, abs=1e-9)
    assert fsum(signed_flows) == pytest.approx(0, abs=1e-15)


@pytest.mark.parametrize(
    ('middle_end', 'last_velocity', 'last_flow_sign'),
    [(VesselEnd.INLET, 0.2, 1), (VesselEnd.OUTLET, 0.2, 1), (VesselEnd.INLET, -0.9, -1)],
    ids=['bifurcation', 'merger', 'reversed-daughter-flow'],
)
def test_lossless_bifurcation_and_merger(
    wall: ExponentialWaveSpeedWallLaw,
    middle_end: VesselEnd,
    last_velocity: float,
    last_flow_sign: int,
) -> None:
    walls = (
        wall,
        replace(wall, reference_area=0.45 * wall.reference_area, alpha=0),
        replace(
            wall, reference_area=0.65 * wall.reference_area, reference_wave_speed=5, alpha=-0.3
        ),
    )
    endpoints = {}
    for name, end, law, ratio, velocity in zip(
        ('first', 'middle', 'last'),
        (VesselEnd.OUTLET, middle_end, VesselEnd.INLET),
        walls,
        (1.03, 0.98, 1.01),
        (0.22, 0.5, last_velocity),
        strict=True,
    ):
        area = ratio * law.reference_area
        endpoints[name] = JunctionEndpoint(end, _operator(law), VesselState(area, area * velocity))

    states = lossless_junction_states(endpoints)
    _check_balance(endpoints, states)
    assert states['first'].flow > 0
    assert states['middle'].flow > 0
    assert last_flow_sign * states['last'].flow > 0


@pytest.mark.parametrize(('ratio', 'reflection'), [(0.5, 1 / 3), (1, 0), (2, -1 / 3)])
def test_linear_admittance_mismatch(
    wall: ExponentialWaveSpeedWallLaw, ratio: float, reflection: float
) -> None:
    characteristics = ElasticCharacteristics(wall)
    incident = CharacteristicPair(1e-5, 0)
    parent = characteristics.state_from_invariants(incident)
    endpoints = {'parent': JunctionEndpoint(VesselEnd.OUTLET, _operator(wall), parent)}
    for name, fraction in (('daughter1', 0.35), ('daughter2', 0.65)):
        law = replace(wall, reference_area=fraction * ratio * wall.reference_area)
        endpoints[name] = JunctionEndpoint(
            VesselEnd.INLET,
            _operator(law),
            VesselState(law.reference_area, 0),
        )

    states = lossless_junction_states(endpoints)
    invariants = characteristics.invariants(states['parent'])
    _check_balance(endpoints, states)
    assert -invariants.minus / invariants.plus == pytest.approx(reflection, abs=2e-6)


def test_lossless_fluxes_drive_the_network(wall: ExponentialWaveSpeedWallLaw) -> None:
    operator = _operator(wall)
    network = ElasticNetworkSolver(
        vessels={
            'upstream': NetworkVessel(operator, 'source', 'join'),
            'downstream': NetworkVessel(operator, 'join', 'terminal'),
        },
        nodes={
            'source': NetworkInlet(lambda _: 2e-5),
            'join': NetworkJunction(lossless_junction_fluxes),
            'terminal': TerminalImpedance.matched(wall),
        },
        accuracy_order=1,
    )
    rest = (VesselState(wall.reference_area, 0),) * operator.grid.cell_count
    end = 0.035
    snapshots = list(network.solve(dict.fromkeys(network.vessels, rest), end_time=end))

    assert snapshots[-1].time == end
    assert snapshots[-1].states['downstream'][0].flow > 0
    endpoints = {
        'upstream': JunctionEndpoint(
            VesselEnd.OUTLET, operator, snapshots[-1].states['upstream'][-1]
        ),
        'downstream': JunctionEndpoint(
            VesselEnd.INLET, operator, snapshots[-1].states['downstream'][0]
        ),
    }
    states = lossless_junction_states(endpoints)
    _check_balance(endpoints, states)
    assert states['upstream'].area == pytest.approx(states['downstream'].area, abs=1e-17)
    assert states['upstream'].flow == pytest.approx(states['downstream'].flow, abs=1e-15)


@pytest.mark.parametrize(
    ('offset', 'diagnostic'),
    [(90_000, 'no common subcritical total-pressure range'), (60_000, 'no flow balance')],
)
def test_reports_incompatible_junction(
    wall: ExponentialWaveSpeedWallLaw,
    offset: float,
    diagnostic: str,
) -> None:
    low = replace(wall, alpha=0)
    high = replace(low, reference_pressure=low.reference_pressure + offset)
    rest = VesselState(low.reference_area, 0)
    endpoints = {
        'low': JunctionEndpoint(VesselEnd.OUTLET, _operator(low), rest),
        'high': JunctionEndpoint(VesselEnd.INLET, _operator(high), rest),
    }
    with pytest.raises(ValueError, match=diagnostic):
        lossless_junction_states(endpoints)


def test_reports_supercritical_vessel(wall: ExponentialWaveSpeedWallLaw) -> None:
    operator = _operator(wall)
    area = wall.reference_area
    endpoints = {
        'left': JunctionEndpoint(VesselEnd.OUTLET, operator, VesselState(area, 8 * area)),
        'right': JunctionEndpoint(VesselEnd.INLET, operator, VesselState(area, 0)),
    }
    with pytest.raises(ValueError, match=r"vessel 'left' outlet: .*subcritical interior state"):
        lossless_junction_states(endpoints)
