from dataclasses import replace
from math import exp, fsum, inf, log

import pytest

from bohaemia.discretisation import (
    ConservedPair,
    ElasticFiniteVolume,
    UniformGrid,
)
from bohaemia.vessel import (
    ExponentialWaveSpeedWallLaw,
    VesselState,
)


def test_uniform_grid_cell_centres() -> None:
    grid = UniformGrid(length=0.3, cell_count=3)
    assert grid.cell_width == pytest.approx(0.1)
    assert grid.cell_centres == pytest.approx((0.05, 0.15, 0.25))


@pytest.mark.parametrize(('length', 'cell_count'), [(0, 1), (inf, 1), (1, 0), (5e-324, 2)])
def test_invalid_grid_geometry(length: float, cell_count: int) -> None:
    with pytest.raises(ValueError, match=r'length|cell_count'):
        UniformGrid(length, cell_count)


def test_grid_rejects_boolean_cell_count() -> None:
    with pytest.raises(TypeError, match='integer'):
        UniformGrid(length=0.3, cell_count=True)


@pytest.mark.parametrize('alpha', [-0.4, 0.0, 0.5, 1.4])
@pytest.mark.parametrize('area_ratio', [0.55, 1.0, 1.5])
def test_pressure_primitive_derivative(
    wall: ExponentialWaveSpeedWallLaw, alpha: float, area_ratio: float
) -> None:
    law = replace(wall, alpha=alpha)
    area = area_ratio * law.reference_area
    step = 1e-5 * law.reference_area
    derivative = (
        law.pressure_flux_primitive(area + step) - law.pressure_flux_primitive(area - step)
    ) / (2 * step)
    expected = area / law.density * law.pressure_derivative(area)

    assert law.pressure_flux_primitive(law.reference_area) == 0
    assert derivative == pytest.approx(expected, rel=1e-8)


@pytest.mark.parametrize('alpha', [0.0, -5e-324, 5e-324])
def test_pressure_primitive_at_constant_wave_speed(
    wall: ExponentialWaveSpeedWallLaw, alpha: float
) -> None:
    law = replace(wall, alpha=alpha)
    area = 0.3 * law.reference_area
    expected = law.reference_wave_speed**2 * (area - law.reference_area)
    assert law.pressure_flux_primitive(area) == pytest.approx(expected, rel=1e-14, abs=0)


@pytest.mark.parametrize('alpha', [-1.0, 1.0])
def test_pressure_primitive_resolves_the_logarithmic_singularity(
    wall: ExponentialWaveSpeedWallLaw, alpha: float
) -> None:
    law = replace(wall, alpha=alpha, reference_area=1)
    limit_area = exp(1 / alpha)
    first_area = exp((1 - 1e-4) / alpha)
    second_area = exp((1 - 1e-7) / alpha)
    log_kappa_change = log(1 - alpha * log(second_area)) - log(1 - alpha * log(first_area))
    flux_change = law.pressure_flux_primitive(second_area) - law.pressure_flux_primitive(first_area)
    expected_slope = -(law.reference_wave_speed**2) * limit_area / alpha

    assert flux_change / log_kappa_change == pytest.approx(expected_slope, rel=2e-5)


def test_physical_flux_and_equal_state_consistency(wall: ExponentialWaveSpeedWallLaw) -> None:
    law = replace(wall, alpha=0)
    operator = ElasticFiniteVolume(UniformGrid(0.3, 1), law)
    area = 1.2 * law.reference_area
    state = VesselState(area, -0.3 * area)
    expected = ConservedPair(
        state.flow,
        state.flow**2 / area + law.reference_wave_speed**2 * (area - law.reference_area),
    )

    physical = operator.physical_flux(state)
    assert physical == pytest.approx(expected)
    assert operator.interface_flux(state, state) == physical


def test_rusanov_flux_uses_the_faster_face_state(wall: ExponentialWaveSpeedWallLaw) -> None:
    operator = ElasticFiniteVolume(UniformGrid(0.3, 2), wall)
    left_area, right_area = (0.9 * wall.reference_area, 1.1 * wall.reference_area)
    left, right = (
        VesselState(left_area, 0.2 * left_area),
        VesselState(right_area, -0.6 * right_area),
    )
    left_flux, right_flux = map(operator.physical_flux, (left, right))
    speed = 0.6 + wall.wave_speed(right.area)

    assert operator.signal_speed(left) < speed
    assert operator.interface_flux(left, right) == pytest.approx(
        (
            (left_flux.area + right_flux.area - speed * (right.area - left.area)) / 2,
            (left_flux.flow + right_flux.flow - speed * (right.flow - left.flow)) / 2,
        )
    )


def test_uniform_rest_has_zero_residual(wall: ExponentialWaveSpeedWallLaw) -> None:
    operator = ElasticFiniteVolume(UniformGrid(0.3, 4), wall)
    state = VesselState(1.1 * wall.reference_area, 0)
    boundary_flux = operator.physical_flux(state)

    assert boundary_flux.flow > 0
    assert (
        operator.residual((state,) * 4, inlet_flux=boundary_flux, outlet_flux=boundary_flux)
        == (ConservedPair(0, 0),) * 4
    )


@pytest.mark.parametrize('cell_count', [1, 4])
@pytest.mark.parametrize('boundary_flows', [(0.0, 0.0), (0.00018, 0.00007)])
def test_residual_telescopes_to_boundary_fluxes(
    wall: ExponentialWaveSpeedWallLaw, cell_count: int, boundary_flows: tuple[float, float]
) -> None:
    grid = UniformGrid(0.3, cell_count)
    operator = ElasticFiniteVolume(grid, wall)
    states = tuple(
        VesselState(wall.reference_area * (1 + 0.07 * index), 2e-5 * (index - 1))
        for index in range(cell_count)
    )
    inlet = ConservedPair(boundary_flows[0], 0.001)
    outlet = ConservedPair(boundary_flows[1], 0.003)
    residuals = operator.residual(states, inlet_flux=inlet, outlet_flux=outlet)

    assert len(residuals) == cell_count
    assert grid.cell_width * fsum(rate.area for rate in residuals) == pytest.approx(
        inlet.area - outlet.area,
        abs=1e-17,
    )
    assert grid.cell_width * fsum(rate.flow for rate in residuals) == pytest.approx(
        inlet.flow - outlet.flow,
        abs=1e-17,
    )


def test_rejects_invalid_states_or_boundary_fluxes(wall: ExponentialWaveSpeedWallLaw) -> None:
    operator = ElasticFiniteVolume(UniformGrid(0.3, 1), wall)
    state = VesselState(wall.reference_area, 0)
    outside_wall_domain = VesselState(wall.reference_area * 10, 0)
    zero = ConservedPair(0, 0)
    with pytest.raises(ValueError, match='one entry per grid cell'):
        operator.residual((), inlet_flux=zero, outlet_flux=zero)
    with pytest.raises(ValueError, match='inlet_area_flux must be finite'):
        operator.residual((state,), inlet_flux=ConservedPair(inf, 0), outlet_flux=zero)
    with pytest.raises(ValueError, match='outlet_momentum_flux must be finite'):
        operator.residual((state,), inlet_flux=zero, outlet_flux=ConservedPair(0, inf))
    with pytest.raises(ValueError, match='kappa'):
        operator.residual((outside_wall_domain,), inlet_flux=zero, outlet_flux=zero)
