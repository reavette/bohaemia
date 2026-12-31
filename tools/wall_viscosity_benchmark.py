# ruff: noqa: INP001
"""Verify Kelvin-Voigt diffusion, wave propagation and ventricular coupling."""

from argparse import ArgumentParser
from collections import deque
from dataclasses import replace
from itertools import pairwise
from math import cos, fsum, log2, pi, sin, sqrt
from pathlib import Path

from bohaemia.case import NetworkCase, load_case
from bohaemia.case.results import record_case
from bohaemia.discretisation import ElasticFiniteVolume, TaperedElasticFiniteVolume, UniformGrid
from bohaemia.discretisation._quadratic import gauss_positions
from bohaemia.discretisation._viscous import ViscousDiffusion, _product
from bohaemia.vessel import ExponentialWaveSpeedWallLaw, VesselState
from tools._benchmark_io import provenance, write_json
from tools._viscous_harmonics import harmonic_study

EXAMPLE = Path(__file__).resolve().parents[1] / 'examples' / 'ventricular-inlet.json'
ENERGY_CELLS = (9, 18, 36, 72)
AMPLITUDES = (0, 1e-7, -1e-7, 1e-9, -1e-9, 1e-11, -1e-11)
LENGTH = 0.2
DENSITY = 1040.0
GAMMA = 1000.0
BASE_FLOW = 50e-6
REFERENCE_WALL = ExponentialWaveSpeedWallLaw(1e-4, 10_000, 5, DENSITY, gamma=GAMMA)
COUPLED_GAMMA = 20.0
WINDOW = (0.120, 0.145)
SAMPLE_INTERVALS = 16
SPATIAL_CELLS = (8, 16, 32, 64)
SPATIAL_CFL = 0.4
TEMPORAL_CFLS = (0.4, 0.2, 0.1, 0.05)
REFERENCE_CFL = 0.002
VOLUME_LIMIT = 1e-14
TEMPORAL_FRACTION_LIMIT = 0.1
MINIMUM_ORDER = log2(6)


def energy_case(cells: int, amplitude: float, *, tapered: bool) -> dict:
    """Evaluate frozen-area viscous power and boundary errors for an exact cosine profile."""
    taper = 0.35 if tapered else 0.0
    grid = UniformGrid(LENGTH, cells)
    width = grid.cell_width
    k = pi / LENGTH
    sinc = sin(k * width / 2) / (k * width / 2)

    def area(x: float) -> float:
        return REFERENCE_WALL.reference_area * (1 - taper * x / LENGTH)

    def wall(x: float) -> ExponentialWaveSpeedWallLaw:
        return replace(REFERENCE_WALL, reference_area=area(x))

    operator = (
        TaperedElasticFiniteVolume(grid, wall)
        if tapered
        else ElasticFiniteVolume(grid, REFERENCE_WALL)
    )
    diffusion = ViscousDiffusion(operator)
    areas = tuple(area(x) for x in grid.cell_centres)
    perturbations = tuple(amplitude * sinc * cos(k * x) for x in grid.cell_centres)
    states = tuple(VesselState(a, BASE_FLOW + q) for a, q in zip(areas, perturbations, strict=True))
    _, rates = diffusion.stage(states, 0)
    midpoint = (
        DENSITY
        * width
        * fsum(state.flow * rate / state.area for state, rate in zip(states, rates, strict=True))
    )
    linear, quadratic = [], []
    for points in diffusion.quadrature:
        for point in points:
            weight = DENSITY * width / (2 * _product(point.area, areas))
            rate = _product(point.area, rates)
            linear.append(weight * BASE_FLOW * rate)
            quadratic.append(weight * _product(point.area, perturbations) * rate)

    # Integrate the analytical gradient on a separate, finer quadrature grid.
    quadrature_width = LENGTH / 256
    loss = (
        -GAMMA
        * quadrature_width
        / 2
        * fsum(
            (amplitude * k * sin(k * x)) ** 2 / sqrt(area(x))
            for i in range(256)
            for x in gauss_positions((i + 0.5) * quadrature_width, quadrature_width)
        )
    )

    def exact_rate(x: float) -> float:
        gradient = -amplitude * k * sin(k * x)
        second = -amplitude * k**2 * cos(k * x)
        area_gradient = -REFERENCE_WALL.reference_area * taper / LENGTH
        return (
            GAMMA
            / DENSITY
            * (sqrt(area(x)) * second - area_gradient / (2 * sqrt(area(x))) * gradient)
        )

    # Composite two-point Gauss quadrature of the two end-cell average rates.
    subcell = width / 8
    boundary_errors = []
    for cell in (0, cells - 1):
        expected = (
            fsum(
                exact_rate(x)
                for i in range(8)
                for x in gauss_positions(cell * width + (i + 0.5) * subcell, subcell)
            )
            / 16
        )
        boundary_errors.append(abs(rates[cell] - expected))
    probe_position = (width / 4, LENGTH - width / 4)
    pressures = [diffusion.pressure(states, x) for x in probe_position]
    expected_pressures = [
        GAMMA * amplitude * k * sin(k * x) / sqrt(area(x)) for x in probe_position
    ]
    power = fsum([*linear, *quadratic])
    return {
        'cells': cells,
        'tapered': tapered,
        'amplitude_m3_per_s': amplitude,
        'midpoint_power_w': midpoint,
        'reconstructed_power_w': power,
        'baseline_flow_power_w': fsum(linear),
        'perturbation_power_w': fsum(quadratic),
        'continuum_power_w': loss,
        'excess_power_w': power - loss,
        'zero_end_viscous_pressure_pa': [diffusion.pressure(states, x) for x in (0, LENGTH)],
        'near_end_position_m': probe_position,
        'near_end_pressure_error_pa': [
            abs(a - b) for a, b in zip(pressures, expected_pressures, strict=True)
        ],
        'end_cell_rate_error_m3_per_s2': boundary_errors,
        'maximum_rate_m3_per_s2': max(map(abs, rates)),
    }


def _coupled_case(base: NetworkCase, cells: int, cfl: float) -> NetworkCase:
    vessel = base.solver.vessels['aorta']
    operator = vessel.operator
    if not isinstance(operator, ElasticFiniteVolume):
        msg = 'the coupled verification case requires a uniform aorta'
        raise TypeError(msg)
    wall = replace(operator.wall, gamma=COUPLED_GAMMA)
    grid = UniformGrid(operator.grid.length, cells)
    solver = replace(
        base.solver,
        cfl=cfl,
        vessels={'aorta': replace(vessel, operator=ElasticFiniteVolume(grid, wall))},
    )
    resting_cell = base.initial.states['aorta'][0]
    initial = replace(base.initial, states={'aorta': (resting_cell,) * cells})
    return replace(base, solver=solver, initial=initial, end_time=WINDOW[0])


def _coupled_trace(case: NetworkCase) -> dict:
    result = record_case(case, sample_intervals=SAMPLE_INTERVALS)
    root = result.probes['root']
    ventricle = result.ventricles['root']
    budget = result.conservation
    if budget.network is None:
        msg = 'the coupled study requires a whole-network volume balance'
        raise ValueError(msg)
    return {
        'cells': case.solver.vessels['aorta'].operator.grid.cell_count,
        'cfl': case.solver.cfl,
        'time_s': result.time_s,
        'accepted_steps': result.accepted_steps,
        'valve_events': {
            'mitral': ventricle.mitral_events.model_dump(),
            'aortic': ventricle.aortic_events.model_dump(),
        },
        'traces_si': {
            'root_pressure_pa': [sample.pressure_pa for sample in root.samples],
            'root_flow_m3_per_s': [sample.flow_m3_per_s for sample in root.samples],
            'ventricular_volume_m3': [sample.volume_m3 for sample in ventricle.samples],
        },
        'volume_residual_m3': {
            'arteries': budget.arteries.residual_m3,
            'ventricle': budget.ventricles['root'].residual_m3,
            'windkessel': budget.windkessels['outlet'].residual_m3,
            'network': budget.network.residual_m3,
        },
    }


def _difference(left: dict, right: dict) -> dict[str, float]:
    if left['time_s'] != right['time_s']:
        msg = 'coupled verification requires identical sample times'
        raise ValueError(msg)
    return {
        name: sqrt(
            fsum((x - y) ** 2 for x, y in zip(values, right['traces_si'][name], strict=True))
            / len(values)
        )
        for name, values in left['traces_si'].items()
    }


def _orders(errors: list[dict[str, float]]) -> list[dict]:
    return [
        {name: log2(a[name] / b[name]) if a[name] and b[name] else None for name in a}
        for a, b in pairwise(errors)
    ]


def coupled_study() -> dict:
    """Separate temporal refinement on one restart from spatial refinement."""
    base = load_case(EXAMPLE)
    spatial = []
    for cells in SPATIAL_CELLS:
        early = _coupled_case(base, cells, SPATIAL_CFL)
        start = deque(early.solve(), maxlen=1)[0]
        case = replace(early, initial=start, end_time=WINDOW[1])
        spatial.append(_coupled_trace(case))
    fine = _coupled_trace(replace(case, solver=replace(case.solver, cfl=SPATIAL_CFL / 2)))

    # Every temporal run starts from this same state, including the reference.
    early = _coupled_case(base, SPATIAL_CELLS[0], base.solver.cfl)
    start = deque(early.solve(), maxlen=1)[0]
    temporal = [
        _coupled_trace(
            replace(early, solver=replace(early.solver, cfl=cfl), initial=start, end_time=WINDOW[1])
        )
        for cfl in (*TEMPORAL_CFLS, REFERENCE_CFL)
    ]
    timestep = _difference(spatial[-1], fine)
    mesh = [_difference(a, b) for a, b in pairwise(spatial)]
    time_errors = [_difference(run, temporal[-1]) for run in temporal[:-1]]
    spatial_order = _orders(mesh)
    temporal_order = _orders(time_errors)
    all_runs = [*spatial, fine, *temporal]
    return {
        'gamma_pa_s_per_m': COUPLED_GAMMA,
        'spatial_runs': spatial,
        'finest_half_cfl_run': fine,
        'temporal_runs': temporal,
        'spatial_rms_si': mesh,
        'spatial_observed_order': spatial_order,
        'spatial_finest_order_meets_limit': {
            name: order is not None and order >= MINIMUM_ORDER
            for name, order in spatial_order[-1].items()
        },
        'finest_half_cfl_rms_si': timestep,
        'temporal_rms_si': time_errors,
        'temporal_observed_order': temporal_order,
        'temporal_finest_order_meets_limit': {
            name: order is not None and order >= MINIMUM_ORDER
            for name, order in temporal_order[-1].items()
        },
        'half_cfl_meets_limit': {
            name: difference <= TEMPORAL_FRACTION_LIMIT * mesh[-1][name]
            for name, difference in timestep.items()
        },
        'window_is_switch_free': not any(
            events
            for run in all_runs
            for valve in run['valve_events'].values()
            for events in valve.values()
        ),
        'volume_meets_limit': all(
            abs(value) <= VOLUME_LIMIT
            for run in all_runs
            for value in run['volume_residual_m3'].values()
        ),
        'limits': {
            'half_cfl_to_last_mesh_pair': TEMPORAL_FRACTION_LIMIT,
            'volume_m3': VOLUME_LIMIT,
            'minimum_observed_order': MINIMUM_ORDER,
        },
    }


def main() -> None:
    """Record independent comparisons without treating the known defect as a passing check."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('build/wall-viscosity/report.json'))
    args = parser.parse_args()
    energy = [
        energy_case(cells, amplitude, tapered=tapered)
        for tapered in (False, True)
        for cells in ENERGY_CELLS
        for amplitude in AMPLITUDES
    ]
    write_json(
        args.output,
        {
            'schema_version': 1,
            'provenance': provenance(EXAMPLE),
            'energy': {
                'length_m': LENGTH,
                'density_kg_per_m3': DENSITY,
                'gamma_pa_s_per_m': GAMMA,
                'baseline_flow_m3_per_s': BASE_FLOW,
                'inlet_area_m2': REFERENCE_WALL.reference_area,
                'taper_outlet_to_inlet_area_ratio': 0.65,
                'cases': energy,
                'positive_reconstructed_power_observed': any(
                    row['reconstructed_power_w'] > 0 for row in energy
                ),
            },
            'harmonics': harmonic_study(),
            'coupled': coupled_study(),
        },
    )


if __name__ == '__main__':
    main()
