from dataclasses import replace
from math import pi, sin
from typing import TYPE_CHECKING

import pytest

from bohaemia.boundary_conditions import (
    CharacteristicBoundaries,
    JunctionEndpoint,
    NetworkInlet,
    NetworkJunction,
    TerminalImpedance,
)
from bohaemia.discretisation import (
    ConservedPair,
    ElasticFiniteVolume,
    ElasticVesselSolver,
    UniformGrid,
)
from bohaemia.network import (
    ElasticNetworkSolver,
    NetworkVessel,
)
from bohaemia.vessel import (
    ExponentialWaveSpeedWallLaw,
    VesselEnd,
    VesselState,
)

if TYPE_CHECKING:
    from collections.abc import Mapping


def test_transparent_connection_reproduces_the_uniform_tube(
    wall: ExponentialWaveSpeedWallLaw,
) -> None:
    segment = ElasticFiniteVolume(UniformGrid(0.15, 8), wall)
    tube = ElasticFiniteVolume(UniformGrid(0.3, 16), wall)
    terminal = TerminalImpedance.matched(wall)
    rest = VesselState(wall.reference_area, 0)
    evaluations: list[tuple[float, VesselState, VesselState]] = []
    pulse_duration = 0.02

    def inlet(time: float) -> float:
        return 2e-5 * sin(pi * time / pulse_duration) ** 2 if 0 < time < pulse_duration else 0.0

    def transparent(
        time: float, endpoints: Mapping[str, JunctionEndpoint]
    ) -> Mapping[str, ConservedPair]:
        left, right = endpoints['left'], endpoints['right']
        assert left.end is VesselEnd.OUTLET
        assert right.end is VesselEnd.INLET
        evaluations.append((time, left.state, right.state))
        flux = left.operator.interface_flux(left.state, right.state)
        return {'left': flux, 'right': flux}

    network = ElasticNetworkSolver(
        vessels={
            'left': NetworkVessel(segment, 'source', 'join'),
            'right': NetworkVessel(segment, 'join', 'terminal'),
        },
        nodes={
            'source': NetworkInlet(inlet),
            'join': NetworkJunction(transparent),
            'terminal': terminal,
        },
        accuracy_order=1,
    )

    single = list(
        ElasticVesselSolver(tube, accuracy_order=1).solve(
            (rest,) * tube.grid.cell_count,
            end_time=0.068,
            boundary_fluxes=CharacteristicBoundaries(tube, inlet, terminal),
        )
    )
    segmented = list(
        network.solve(
            {'left': (rest,) * segment.grid.cell_count, 'right': (rest,) * segment.grid.cell_count},
            end_time=0.068,
        )
    )

    assert segmented[-1].states['right'] != (rest,) * segment.grid.cell_count
    assert [
        (step.time, step.states['left'][-1], step.states['right'][0]) for step in segmented[:-1]
    ] == evaluations
    for full, split in zip(single, segmented, strict=True):
        assert split.time == full.time
        assert split.states['left'] + split.states['right'] == full.states


def test_shared_step_uses_the_strictest_vessel_cfl(wall: ExponentialWaveSpeedWallLaw) -> None:
    short = ElasticFiniteVolume(UniformGrid(0.15, 1), replace(wall, reference_wave_speed=3))
    long = ElasticFiniteVolume(UniformGrid(0.6, 1), wall)
    rest = VesselState(wall.reference_area, 0)
    network = ElasticNetworkSolver(
        vessels={
            'short': NetworkVessel(short, 'source', 'join'),
            'long': NetworkVessel(long, 'join', 'terminal'),
        },
        nodes={
            'source': NetworkInlet(lambda _: 0),
            'join': NetworkJunction(
                lambda _, endpoints: dict.fromkeys(endpoints, ConservedPair(0, 0))
            ),
            'terminal': TerminalImpedance.matched(wall),
        },
        accuracy_order=1,
    )
    initial = {'short': (rest,), 'long': (rest,)}
    snapshots = list(network.solve(initial, end_time=0.061))

    assert [snapshot.time for snapshot in snapshots] == pytest.approx([0, 0.025, 0.05, 0.061])
    assert all(snapshot.states == initial for snapshot in snapshots)


def test_connectivity_reports_unknown_and_repeated_nodes(wall: ExponentialWaveSpeedWallLaw) -> None:
    operator = ElasticFiniteVolume(UniformGrid(0.3, 1), wall)
    terminal = TerminalImpedance.matched(wall)
    with pytest.raises(ValueError, match="vessel 'segment' inlet refers to unknown node 'source'"):
        ElasticNetworkSolver(
            {'segment': NetworkVessel(operator, 'source', 'out')},
            {'out': terminal},
            accuracy_order=1,
        )
    with pytest.raises(ValueError, match="vessel 'segment' has both endpoints on node 'out'"):
        ElasticNetworkSolver(
            {'segment': NetworkVessel(operator, 'out', 'out')}, {'out': terminal}, accuracy_order=1
        )


def test_reports_reversed_terminal_and_dangling_junction(wall: ExponentialWaveSpeedWallLaw) -> None:
    operator = ElasticFiniteVolume(UniformGrid(0.3, 1), wall)
    vessels = {'segment': NetworkVessel(operator, 'source', 'out')}
    terminal = TerminalImpedance.matched(wall)
    inlet = NetworkInlet(lambda _: 0)
    with pytest.raises(
        ValueError, match="outlet node 'source' requires one outlet, got vessel 'segment' inlet"
    ):
        ElasticNetworkSolver(vessels, {'source': terminal, 'out': inlet}, accuracy_order=1)
    with pytest.raises(
        ValueError,
        match="junction 'out' requires at least two endpoints, got vessel 'segment' outlet",
    ):
        ElasticNetworkSolver(
            vessels, {'source': inlet, 'out': NetworkJunction(lambda *_: {})}, accuracy_order=1
        )


def test_rejects_a_shared_external_inlet(wall: ExponentialWaveSpeedWallLaw) -> None:
    operator = ElasticFiniteVolume(UniformGrid(0.3, 1), wall)
    vessels = {
        'left': NetworkVessel(operator, 'source', 'left-out'),
        'right': NetworkVessel(operator, 'source', 'right-out'),
    }
    terminal = TerminalImpedance.matched(wall)
    nodes = {'source': NetworkInlet(lambda _: 0), 'left-out': terminal, 'right-out': terminal}
    with pytest.raises(
        ValueError, match=r"inlet node 'source'.*vessel 'left' inlet, vessel 'right' inlet"
    ):
        ElasticNetworkSolver(vessels, nodes, accuracy_order=1)


def test_rejects_an_unattached_node(wall: ExponentialWaveSpeedWallLaw) -> None:
    operator = ElasticFiniteVolume(UniformGrid(0.3, 1), wall)
    terminal = TerminalImpedance.matched(wall)
    with pytest.raises(ValueError, match="node 'unused' has no vessel endpoints"):
        ElasticNetworkSolver(
            {'segment': NetworkVessel(operator, 'source', 'out')},
            {'source': NetworkInlet(lambda _: 0), 'out': terminal, 'unused': terminal},
            accuracy_order=1,
        )


def test_rejects_missing_junction_flux_before_any_step(wall: ExponentialWaveSpeedWallLaw) -> None:
    operator = ElasticFiniteVolume(UniformGrid(0.15, 1), wall)
    rest = VesselState(wall.reference_area, 0)
    network = ElasticNetworkSolver(
        vessels={
            'left': NetworkVessel(operator, 'source', 'join'),
            'right': NetworkVessel(operator, 'join', 'out'),
        },
        nodes={
            'source': NetworkInlet(lambda _: 0),
            'join': NetworkJunction(lambda *_: {'left': ConservedPair(0, 0)}),
            'out': TerminalImpedance.matched(wall),
        },
        accuracy_order=1,
    )
    initial = {'left': (rest,), 'right': (rest,)}
    trajectory = network.solve(initial, end_time=0.02)
    assert next(trajectory).states == initial
    with pytest.raises(ValueError, match=r"node 'join'.*vessel 'right' inlet.*expected fluxes"):
        next(trajectory)


def test_initial_state_errors_identify_the_vessel(wall: ExponentialWaveSpeedWallLaw) -> None:
    operator = ElasticFiniteVolume(UniformGrid(0.3, 1), wall)
    network = ElasticNetworkSolver(
        {'segment': NetworkVessel(operator, 'source', 'out')},
        {'source': NetworkInlet(lambda _: 0), 'out': TerminalImpedance.matched(wall)},
        accuracy_order=1,
    )
    with pytest.raises(ValueError, match=r'expected initial states for .*segment'):
        next(network.solve({}, end_time=0))
    with pytest.raises(
        ValueError, match="vessel 'segment' must have one initial state per grid cell"
    ):
        next(network.solve({'segment': ()}, end_time=0))
    invalid = VesselState(10 * wall.reference_area, 0)
    with pytest.raises(ValueError, match=r"vessel 'segment': cell 0 at t=0: .*kappa"):
        next(network.solve({'segment': (invalid,)}, end_time=0))


def test_rejects_invalid_update_before_yielding_a_network_snapshot(
    wall: ExponentialWaveSpeedWallLaw,
) -> None:
    operator = ElasticFiniteVolume(UniformGrid(0.15, 1), wall)
    network = ElasticNetworkSolver(
        vessels={
            'left': NetworkVessel(operator, 'source', 'join'),
            'right': NetworkVessel(operator, 'join', 'out'),
        },
        nodes={
            'source': NetworkInlet(lambda _: 0),
            'join': NetworkJunction(
                lambda _, endpoints: dict.fromkeys(endpoints, ConservedPair(1, 0))
            ),
            'out': TerminalImpedance.matched(wall),
        },
        accuracy_order=1,
    )
    rest = VesselState(wall.reference_area, 0)
    initial = {'left': (rest,), 'right': (rest,)}
    trajectory = network.solve(initial, end_time=0.004)

    first = next(trajectory)
    with pytest.raises(
        ValueError, match=r"vessel 'left': cell 0 at t=0\.004: area must be finite and positive"
    ):
        next(trajectory)
    assert first.states == initial
