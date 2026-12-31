from collections import deque
from dataclasses import replace
from math import cos, fsum, pi

import pytest

from bohaemia.case import load_case
from bohaemia.discretisation import TaperedElasticFiniteVolume, UniformGrid
from bohaemia.discretisation._viscous import ViscousDiffusion
from bohaemia.vessel import VesselState
from tools._viscous_harmonics import _impedance, linear_reference
from tools.wall_viscosity_benchmark import (
    EXAMPLE,
    REFERENCE_WALL,
    VOLUME_LIMIT,
    WINDOW,
    _coupled_case,
    _coupled_trace,
    energy_case,
)


@pytest.mark.parametrize('tapered', [False, True])
def test_constant_flow_has_zero_viscous_power(*, tapered: bool) -> None:
    result = energy_case(9, 0, tapered=tapered)
    assert result['maximum_rate_m3_per_s2'] == 0
    assert result['reconstructed_power_w'] == 0
    assert result['zero_end_viscous_pressure_pa'] == [0, 0]


@pytest.mark.parametrize('tapered', [False, True])
def test_manufactured_diffusion_refines_at_both_ends(*, tapered: bool) -> None:
    coarse = energy_case(9, -1e-7, tapered=tapered)
    fine = energy_case(18, -1e-7, tapered=tapered)
    assert coarse['zero_end_viscous_pressure_pa'] == fine['zero_end_viscous_pressure_pa'] == [0, 0]
    for quantity in ('near_end_pressure_error_pa', 'end_cell_rate_error_m3_per_s2'):
        for a, b in zip(coarse[quantity], fine[quantity], strict=True):
            assert a > 6 * b


def test_energy_report_separates_the_terms_odd_and_even_in_flow_perturbation() -> None:
    negative, positive = [energy_case(9, sign * 1e-7, tapered=True) for sign in (-1, 1)]
    assert negative['continuum_power_w'] == positive['continuum_power_w'] < 0
    assert negative['baseline_flow_power_w'] == pytest.approx(
        -positive['baseline_flow_power_w'], abs=1e-18
    )
    assert negative['perturbation_power_w'] == pytest.approx(
        positive['perturbation_power_w'], abs=1e-18
    )
    assert negative['reconstructed_power_w'] == pytest.approx(
        negative['baseline_flow_power_w'] + negative['perturbation_power_w'], abs=1e-18
    )


@pytest.mark.parametrize('taper', [0.0, 0.35])
def test_linear_harmonic_reference_converges_and_matches_the_terminal_load(taper: float) -> None:
    coarse = linear_reference(taper, 128)
    fine = linear_reference(taper, 256)
    assert fine['outlet']['pressure_pa'] == pytest.approx(
        _impedance(taper) * fine['outlet']['flow_m3_per_s'], rel=1e-12
    )
    for probe, fields in coarse.items():
        for field, value in fields.items():
            assert value == pytest.approx(fine[probe][field], rel=1e-7, abs=0)


def test_smooth_viscous_coupling_preserves_volume() -> None:
    base = load_case(EXAMPLE)
    early = _coupled_case(base, 8, 0.4)
    start = deque(early.solve(), maxlen=1)[0]
    result = _coupled_trace(replace(early, initial=start, end_time=WINDOW[1]))
    assert (result['time_s'][0], result['time_s'][-1]) == WINDOW
    assert not any(events for valve in result['valve_events'].values() for events in valve.values())
    assert max(map(abs, result['volume_residual_m3'].values())) <= VOLUME_LIMIT


@pytest.mark.parametrize('cells', [3, 4, 9, 18, 36, 72])
@pytest.mark.parametrize('amplitude', [-1e-7, 1e-7, -1e-9, 1e-9, -1e-11, 1e-11])
def test_tapered_viscous_power_is_dissipative(cells: int, amplitude: float) -> None:
    result = energy_case(cells, amplitude, tapered=True)
    assert result['weighted_balance_meets_roundoff']
    assert result['reconstructed_power_w'] < 0
    assert result['dissipation_meets_roundoff']


def test_stiff_viscous_stage_preserves_weighted_flow_and_dissipates() -> None:
    grid = UniformGrid(0.2, 9)
    wall = replace(REFERENCE_WALL, gamma=1e8)
    diffusion = ViscousDiffusion(
        TaperedElasticFiniteVolume(
            grid,
            lambda x: replace(wall, reference_area=wall.reference_area * (1 - x / grid.length / 3)),
        )
    )
    initial = tuple(
        VesselState(
            wall.reference_area * (1 - x / grid.length / 3),
            50e-6 + 1e-5 * cos(pi * x / grid.length),
        )
        for x in grid.cell_centres
    )
    final, rates = diffusion.stage(initial, 1.0)

    def moment(states: tuple[VesselState, ...], power: int) -> float:
        values = diffusion.spline.transform.solve([state.flow for state in states])
        return fsum(
            point.weight
            * point.shape.value(values) ** power
            / (wall.reference_area * (1 - point.position / grid.cell_count / 3))
            for points in diffusion.spline.points
            for point in points
        )

    assert [state.area for state in final] == [state.area for state in initial]
    assert [state.flow for state in final] == pytest.approx(
        [state.flow + rate for state, rate in zip(initial, rates, strict=True)], abs=1e-16
    )
    assert moment(final, 1) == pytest.approx(moment(initial, 1), rel=1e-11)
    assert moment(final, 2) < moment(initial, 2)
