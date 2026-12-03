from dataclasses import replace
from itertools import pairwise
from math import fsum, inf, nan

import pytest

from bohaemia.boundary_conditions import (
    CharacteristicBoundaries,
    TerminalImpedance,
    prescribed_inlet_state,
)
from bohaemia.discretisation import (
    ElasticFiniteVolume,
    ElasticVesselSolver,
    UniformGrid,
)
from bohaemia.vessel import (
    CharacteristicPair,
    ElasticCharacteristics,
    ExponentialWaveSpeedWallLaw,
    VesselEnd,
    VesselState,
)


@pytest.mark.parametrize('alpha', [-0.4, 0.0, 0.5, 1.4])
@pytest.mark.parametrize('flow', [-5e-5, 0.0, 1e-4])
def test_prescribed_inlet_retains_outgoing_invariant(
    wall: ExponentialWaveSpeedWallLaw,
    alpha: float,
    flow: float,
) -> None:
    law = replace(wall, alpha=alpha)
    characteristics = ElasticCharacteristics(law, reference_velocity=0.25)
    interior = VesselState(0.98 * wall.reference_area, 7e-5)
    boundary = prescribed_inlet_state(law, interior, flow=flow)

    assert boundary.flow == pytest.approx(flow, abs=1e-17)
    assert characteristics.interior_invariant(boundary, end=VesselEnd.INLET) == pytest.approx(
        characteristics.invariants(interior).minus,
        abs=2e-14,
    )


@pytest.mark.parametrize('impedance', [0.0, 1.2e7])
def test_outlet_satisfies_load_with_nonzero_reference_flow(
    wall: ExponentialWaveSpeedWallLaw,
    impedance: float,
) -> None:
    characteristics = ElasticCharacteristics(wall, reference_velocity=0.25)
    interior = VesselState(1.01 * wall.reference_area, -3e-5)
    terminal = TerminalImpedance(impedance, reference_pressure=9_950, reference_flow=3e-5)
    boundary = terminal.state(wall, interior)
    pressure_change = wall.pressure(boundary.area) - terminal.reference_pressure

    assert pressure_change == pytest.approx(
        impedance * (boundary.flow - terminal.reference_flow), abs=1e-8
    )
    assert characteristics.interior_invariant(boundary, end=VesselEnd.OUTLET) == pytest.approx(
        characteristics.invariants(interior).plus,
        abs=2e-14,
    )


@pytest.mark.parametrize(('ratio', 'expected'), [(0.5, -1 / 3), (1.0, 0.0), (2.0, 1 / 3)])
def test_small_wave_reflection_at_terminal_impedance(
    wall: ExponentialWaveSpeedWallLaw,
    ratio: float,
    expected: float,
) -> None:
    characteristics = ElasticCharacteristics(wall)
    incident = CharacteristicPair(1e-5, 0)
    interior = characteristics.state_from_invariants(incident)
    matched = TerminalImpedance.matched(wall)
    assert matched.impedance == pytest.approx(
        wall.density * wall.reference_wave_speed / wall.reference_area
    )
    terminal = replace(matched, impedance=ratio * matched.impedance)
    invariants = characteristics.invariants(terminal.state(wall, interior))

    assert invariants.plus == pytest.approx(incident.plus, abs=2e-14)
    assert -invariants.minus / invariants.plus == pytest.approx(expected, abs=2e-6)


def test_matched_outlet_and_zero_inflow_reproduce_reference_rest(
    wall: ExponentialWaveSpeedWallLaw,
) -> None:
    rest = VesselState(wall.reference_area, 0)
    assert prescribed_inlet_state(wall, rest, flow=0) == rest
    assert TerminalImpedance.matched(wall).state(wall, rest) == rest


def test_solver_uses_characteristic_boundary_flux_callback(
    wall: ExponentialWaveSpeedWallLaw,
) -> None:
    grid = UniformGrid(0.3, 4)
    operator = ElasticFiniteVolume(grid, wall)
    boundaries = CharacteristicBoundaries(
        operator,
        lambda time: 2e-5 + 2e-4 * time,
        TerminalImpedance.matched(wall),
    )
    states = (VesselState(wall.reference_area, 0),) * grid.cell_count
    end_time = 0.02
    snapshots = list(
        ElasticVesselSolver(operator, accuracy_order=1).solve(
            states, end_time=end_time, boundary_fluxes=boundaries
        )
    )

    assert snapshots[-1].time == end_time
    assert snapshots[-1].states[0].flow > 0
    for before, after in pairwise(snapshots):
        fluxes = boundaries(before)
        assert fluxes.inlet.area == pytest.approx(boundaries.inlet_flow(before.time), abs=1e-17)
        change = grid.cell_width * fsum(
            new.area - old.area for old, new in zip(before.states, after.states, strict=True)
        )
        assert change == pytest.approx(
            (after.time - before.time) * (fluxes.inlet.area - fluxes.outlet.area),
            abs=1e-18,
        )


def test_rejects_root_on_disconnected_subcritical_branch(wall: ExponentialWaveSpeedWallLaw) -> None:
    law = replace(wall, alpha=0.49)
    characteristics = ElasticCharacteristics(law)
    rest = VesselState(law.reference_area, 0)
    shift = 3 * law.reference_wave_speed
    disconnected = characteristics.state_from_invariants(CharacteristicPair(2 * shift, 0))
    speeds = characteristics.speeds(disconnected)

    assert speeds.minus < 0 < speeds.plus
    with pytest.raises(ValueError, match='no solution on the connected subcritical branch'):
        prescribed_inlet_state(law, rest, flow=disconnected.flow)


def test_rejects_unattainable_outlet_pressure(wall: ExponentialWaveSpeedWallLaw) -> None:
    law = replace(wall, alpha=0)
    rest = VesselState(law.reference_area, 0)
    terminal = TerminalImpedance(0, reference_pressure=1e9)
    with pytest.raises(ValueError, match='outlet condition has no solution'):
        terminal.state(law, rest)


def test_rejects_supercritical_interior_states(wall: ExponentialWaveSpeedWallLaw) -> None:
    state = VesselState(wall.reference_area, 1.1 * wall.reference_area * wall.reference_wave_speed)
    with pytest.raises(ValueError, match='inlet boundary requires a subcritical interior state'):
        prescribed_inlet_state(wall, state, flow=0)
    with pytest.raises(ValueError, match='outlet boundary requires a subcritical interior state'):
        TerminalImpedance.matched(wall).state(wall, state)


@pytest.mark.parametrize('impedance', [-1, inf, nan])
def test_rejects_invalid_impedance(impedance: float) -> None:
    with pytest.raises(ValueError, match='impedance'):
        TerminalImpedance(impedance, reference_pressure=10_000)


def test_rejects_nonfinite_prescribed_flow(wall: ExponentialWaveSpeedWallLaw) -> None:
    rest = VesselState(wall.reference_area, 0)
    with pytest.raises(ValueError, match='inlet_flow must be finite'):
        prescribed_inlet_state(wall, rest, flow=inf)
