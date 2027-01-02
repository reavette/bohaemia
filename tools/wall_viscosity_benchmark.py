# ruff: noqa: INP001
"""Verify Kelvin-Voigt diffusion, wave propagation and ventricular coupling."""

from argparse import ArgumentParser
from collections import deque
from dataclasses import replace
from itertools import pairwise
from math import cos, fsum, log2, pi, sin, sqrt, ulp
from pathlib import Path

from bohaemia.case import NetworkCase, load_case
from bohaemia.case.results import record_case
from bohaemia.discretisation import ElasticFiniteVolume, TaperedElasticFiniteVolume, UniformGrid
from bohaemia.discretisation._quadratic import gauss_positions
from bohaemia.discretisation._viscous import ViscousDiffusion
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
    q = diffusion.spline.transform.solve([state.flow - BASE_FLOW for state in states])
    dq = diffusion.spline.transform.solve(rates)
    for i, points in enumerate(diffusion.spline.points):
        for point, weights in zip(points, diffusion.area_points[i], strict=True):
            area_sample = diffusion.area_at(areas, i, weights)
            weight = DENSITY * width * point.weight / area_sample
            rate = point.shape.value(dq)
            linear.append(weight * BASE_FLOW * rate)
            quadratic.append(weight * point.shape.value(q) * rate)
    roundoff_power = 128 * ulp(1.0) * fsum(abs(value) for value in linear + quadratic)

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
        'roundoff_power_w': roundoff_power,
        'weighted_balance_meets_roundoff': abs(fsum(linear)) <= roundoff_power,
        'dissipation_meets_roundoff': power <= roundoff_power,
        'zero_end_viscous_pressure_pa': [diffusion.pressure(states, x) for x in (0, LENGTH)],
        'near_end_position_m': probe_position,
        'near_end_pressure_error_pa': [
            abs(a - b) for a, b in zip(pressures, expected_pressures, strict=True)
        ],
        'end_cell_rate_error_m3_per_s2': boundary_errors,
        'maximum_rate_m3_per_s2': max(map(abs, rates)),
    }


def _coupled_case(
    base: NetworkCase, cells: int, cfl: float, *, gamma: float = COUPLED_GAMMA
) -> NetworkCase:
    vessel = base.solver.vessels['aorta']
    operator = vessel.operator
    if not isinstance(operator, ElasticFiniteVolume):
        msg = 'the coupled verification case requires a uniform aorta'
        raise TypeError(msg)
    wall = replace(operator.wall, gamma=gamma)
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


def matched_restart_study(gamma: float) -> dict:
    """Use restricted averages from one fine-grid restart for all three grids."""
    base = load_case(EXAMPLE)
    meshes = (32, 64, 128)
    fine_cells = meshes[-1]
    early = _coupled_case(base, fine_cells, SPATIAL_CFL, gamma=gamma)
    restart = deque(early.solve(), maxlen=1)[0]
    aorta = restart.states['aorta']
    runs = []
    for cells in meshes:
        case = _coupled_case(base, cells, SPATIAL_CFL, gamma=gamma)
        stride = fine_cells // cells
        restricted = tuple(
            VesselState(
                fsum(state.area for state in aorta[i : i + stride]) / stride,
                fsum(state.flow for state in aorta[i : i + stride]) / stride,
            )
            for i in range(0, fine_cells, stride)
        )
        case = replace(
            case, initial=replace(restart, states={'aorta': restricted}), end_time=WINDOW[1]
        )
        runs.append(_coupled_trace(case))
    half = _coupled_trace(replace(case, solver=replace(case.solver, cfl=SPATIAL_CFL / 2)))
    errors = [_difference(a, b) for a, b in pairwise(runs)]
    time_error = _difference(runs[-1], half)
    return {
        'gamma_pa_s_per_m': gamma,
        'runs': runs,
        'finest_half_cfl_run': half,
        'spatial_rms_si': errors,
        'spatial_observed_order': _orders(errors)[0],
        'finest_half_cfl_rms_si': time_error,
        'half_cfl_meets_limit': {
            name: value <= TEMPORAL_FRACTION_LIMIT * errors[-1][name]
            for name, value in time_error.items()
        },
    }


def main() -> None:
    """Record independent comparisons without treating the known defect as a passing check."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument(
        '--spatial-root',
        action='store_true',
        help='Run the focused matched-restart root pressure study',
    )
    modes.add_argument(
        '--root-transient',
        action='store_true',
        help='Compare viscous restart histories and local spatial rate defects',
    )
    modes.add_argument(
        '--windkessel-outlet',
        action='store_true',
        help='Compare the viscous Windkessel outlet with exact frozen profiles',
    )
    args = parser.parse_args()
    if args.windkessel_outlet:
        from tools._wall_windkessel import windkessel_study  # noqa: PLC0415

        result = windkessel_study()
        write_json(
            args.output or Path('build/wall-viscosity/windkessel-outlet.json'),
            {'provenance': provenance(EXAMPLE), **result},
        )
        return
    if args.root_transient:
        from tools._wall_root_transient import root_transient_study  # noqa: PLC0415

        result = root_transient_study()
        write_json(
            args.output or Path('build/wall-viscosity/root-transient.json'),
            {'provenance': provenance(EXAMPLE), **result},
        )
        return
    if args.spatial_root:
        from tools._wall_root_spatial import root_spatial_study  # noqa: PLC0415

        result = root_spatial_study()
        write_json(
            args.output or Path('build/wall-viscosity/spatial-root.json'),
            {'provenance': provenance(EXAMPLE), **result},
        )
        return
    energy = [
        energy_case(cells, amplitude, tapered=tapered)
        for tapered in (False, True)
        for cells in ENERGY_CELLS
        for amplitude in AMPLITUDES
    ]
    write_json(
        args.output or Path('build/wall-viscosity/report.json'),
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
                    not row['dissipation_meets_roundoff'] for row in energy
                ),
            },
            'harmonics': harmonic_study(),
            'coupled': coupled_study(),
            'matched_coupled_restarts': [
                matched_restart_study(gamma) for gamma in (0.0, COUPLED_GAMMA)
            ],
        },
    )


if __name__ == '__main__':
    main()
