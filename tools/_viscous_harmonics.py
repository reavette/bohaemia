# ruff: noqa: INP001
"""Compare Kelvin-Voigt harmonic traces with an independent spatial shooting solution."""

from cmath import exp, phase
from math import cos, pi, sin, sqrt
from typing import TYPE_CHECKING

from bohaemia.boundary_conditions import NetworkInlet, TerminalImpedance
from bohaemia.case import NetworkCase, Probe
from bohaemia.case.results import record_case, record_case_with_state
from bohaemia.discretisation import TaperedElasticFiniteVolume, UniformGrid
from bohaemia.network import ElasticNetworkSolver, NetworkSnapshot, NetworkVessel
from bohaemia.vessel import ExponentialWaveSpeedWallLaw, VesselState

if TYPE_CHECKING:
    from bohaemia.case.results import CaseResult

LENGTH = 0.2
DENSITY = 1040.0
WAVE_SPEED = 5.0
INLET_AREA = 1e-4
PRESSURE = 10_000.0
GAMMA = 1000.0
PERIOD = 0.1
OMEGA = 2 * pi / PERIOD
AMPLITUDE = 5e-7
PHASE_INTERVALS = 64
SHOOTING_STEPS = 1024
POSITIONS = {'quarter': LENGTH / 4, 'midpoint': LENGTH / 2, 'three_quarters': 3 * LENGTH / 4}
CELLS = (16, 32, 64)
CFL = 0.5
AMPLITUDE_LIMIT = 0.02
PHASE_LIMIT = 0.02
PERIODICITY_LIMIT = 1e-3
REFERENCE_LIMIT = 1e-6


def _area(x: float, taper: float) -> float:
    return INLET_AREA * (1 - taper * x / LENGTH)


def _gamma(x: float) -> float:
    return 0.0 if x in (0.0, LENGTH) else GAMMA * sin(pi * x / LENGTH) ** 2


def _impedance(taper: float) -> float:
    return DENSITY * WAVE_SPEED / _area(LENGTH, taper)


def _shoot(taper: float, inlet_pressure: float, inlet_flow: float, steps: int) -> dict:
    """Integrate the complex linear pressure and flow equations in space."""
    h = LENGTH / steps
    impedance = _impedance(taper)
    # Scale pressure by the distal impedance for comparable pressure and flow magnitudes.
    pressure, flow = complex(inlet_pressure), complex(inlet_flow)

    def derivative(x: float, p: complex, q: complex) -> tuple[complex, complex]:
        area = _area(x, taper)
        stiffness = DENSITY * WAVE_SPEED**2 / (1j * OMEGA * area) + _gamma(x) / sqrt(area)
        return -1j * OMEGA * DENSITY / (area * impedance) * q, -impedance / stiffness * p

    trace = {}
    for i in range(steps):
        x = i * h
        a, b = derivative(x, pressure, flow)
        c, d = derivative(x + h / 2, pressure + h * a / 2, flow + h * b / 2)
        e, f = derivative(x + h / 2, pressure + h * c / 2, flow + h * d / 2)
        g, k = derivative((i + 1) * h, pressure + h * e, flow + h * f)
        pressure += h / 6 * (a + 2 * c + 2 * e + g)
        flow += h / 6 * (b + 2 * d + 2 * f + k)
        for name, position in POSITIONS.items():
            if i + 1 == round(position / h):
                trace[name] = (pressure, flow)
    trace['outlet'] = (pressure, flow)
    return trace


def linear_reference(taper: float, steps: int = SHOOTING_STEPS) -> dict:
    """Impose unit inlet flow and matched outlet pressure to recover the phasors."""
    pressure = _shoot(taper, 1.0, 0.0, steps)
    flow = _shoot(taper, 0.0, 1.0, steps)
    p0, q0 = pressure['outlet']
    p1, q1 = flow['outlet']
    inlet_pressure = (q1 - p1) / (p0 - q0)
    return {
        name: {
            'pressure_pa': AMPLITUDE * _impedance(taper) * (inlet_pressure * p + flow[name][0]),
            'flow_m3_per_s': AMPLITUDE * (inlet_pressure * q + flow[name][1]),
        }
        for name, (p, q) in pressure.items()
    }


def _phasor(values: list[float], times: list[float]) -> complex:
    return (
        2
        / PHASE_INTERVALS
        * sum(
            value * exp(-1j * OMEGA * time)
            for value, time in zip(values[:-1], times[:-1], strict=True)
        )
    )


def _solve(taper: float, cells: int) -> tuple[dict, float]:
    grid = UniformGrid(LENGTH, cells)
    operator = TaperedElasticFiniteVolume(
        grid,
        lambda x: ExponentialWaveSpeedWallLaw(
            _area(x, taper), PRESSURE, WAVE_SPEED, DENSITY, gamma=_gamma(x)
        ),
    )

    def inlet(t: float) -> float:
        ramp = sin(pi / 2 * min(t / PERIOD, 1)) ** 2
        return ramp * AMPLITUDE * cos(OMEGA * t)

    solver = ElasticNetworkSolver(
        {'tube': NetworkVessel(operator, 'inlet', 'outlet')},
        {'inlet': NetworkInlet(inlet), 'outlet': TerminalImpedance(_impedance(taper), PRESSURE)},
        cfl=CFL,
        accuracy_order=3,
    )
    initial = NetworkSnapshot(
        0.0, {'tube': tuple(VesselState(_area(x, taper), 0) for x in grid.cell_centres)}
    )
    probes = {name: Probe('tube', position) for name, position in POSITIONS.items()}
    case = NetworkCase(solver, initial, 3 * PERIOD, probes)
    _, start = record_case_with_state(case, sample_intervals=3)
    previous, start = record_case_with_state(
        NetworkCase(solver, start, 4 * PERIOD, probes), sample_intervals=PHASE_INTERVALS
    )
    current = record_case(
        NetworkCase(solver, start, 5 * PERIOD, probes), sample_intervals=PHASE_INTERVALS
    )

    def coefficients(result: CaseResult, name: str) -> dict[str, complex]:
        samples = result.probes[name].samples
        return {
            'pressure_pa': _phasor(
                [sample.pressure_pa - PRESSURE for sample in samples], result.time_s
            ),
            'flow_m3_per_s': _phasor([sample.flow_m3_per_s for sample in samples], result.time_s),
        }

    values = {name: coefficients(current, name) for name in POSITIONS}
    prior = {name: coefficients(previous, name) for name in POSITIONS}
    drift = max(
        abs(value / prior[name][field] - 1)
        for name, quantities in values.items()
        for field, value in quantities.items()
    )
    return values, drift


def _errors(values: dict, expected: dict) -> dict:
    return {
        name: {
            field: {
                'amplitude_relative_error': abs(abs(value / expected[name][field]) - 1),
                'phase_error_rad': phase(value / expected[name][field]),
                'amplitude_si': abs(value),
                'phase_rad': phase(value),
            }
            for field, value in quantities.items()
        }
        for name, quantities in values.items()
    }


def harmonic_study() -> dict:
    """Check amplitude and phase against the linear reference on both geometries."""
    geometries = {}
    for name, taper in (('uniform', 0.0), ('tapered', 0.35)):
        expected = linear_reference(taper)
        coarse = linear_reference(taper, SHOOTING_STEPS // 2)
        reference_drift = max(
            abs(value / coarse[probe][field] - 1)
            for probe, quantities in expected.items()
            for field, value in quantities.items()
        )
        runs = []
        for cells in CELLS:
            values, drift = _solve(taper, cells)
            errors = _errors(values, expected)
            metrics = [entry for fields in errors.values() for entry in fields.values()]
            runs.append(
                {
                    'cells': cells,
                    'previous_period_phasor_relative_change': drift,
                    'probes': errors,
                    'maximum_amplitude_relative_error': max(
                        row['amplitude_relative_error'] for row in metrics
                    ),
                    'maximum_phase_error_rad': max(abs(row['phase_error_rad']) for row in metrics),
                }
            )
        last = runs[-1]
        geometries[name] = {
            'taper_outlet_to_inlet_area_ratio': 1 - taper,
            'reference_refinement_relative_change': reference_drift,
            'reference': _errors(expected, expected),
            'runs': runs,
            'finest_meets_limits': (
                last['maximum_amplitude_relative_error'] <= AMPLITUDE_LIMIT
                and last['maximum_phase_error_rad'] <= PHASE_LIMIT
                and last['previous_period_phasor_relative_change'] <= PERIODICITY_LIMIT
                and reference_drift <= REFERENCE_LIMIT
            ),
        }
    return {
        'length_m': LENGTH,
        'inlet_area_m2': INLET_AREA,
        'density_kg_per_m3': DENSITY,
        'wave_speed_m_per_s': WAVE_SPEED,
        'reference_pressure_pa': PRESSURE,
        'gamma_max_pa_s_per_m': GAMMA,
        'period_s': PERIOD,
        'inlet_amplitude_m3_per_s': AMPLITUDE,
        'cfl': CFL,
        'phase_intervals': PHASE_INTERVALS,
        'probe_positions_m': POSITIONS,
        'shooting_steps': SHOOTING_STEPS,
        'comparison_periods': [4, 5],
        'limits': {
            'amplitude_relative_error': AMPLITUDE_LIMIT,
            'phase_error_rad': PHASE_LIMIT,
            'previous_period_phasor_relative_change': PERIODICITY_LIMIT,
            'reference_refinement': REFERENCE_LIMIT,
        },
        'geometries': geometries,
    }
