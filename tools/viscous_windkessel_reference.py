# ruff: noqa: INP001
"""Independent harmonic reference for a Kelvin-Voigt tube with a Windkessel."""

from argparse import ArgumentParser
from dataclasses import asdict, dataclass, replace
from math import pi, sqrt
from pathlib import Path
from typing import NamedTuple

from bohaemia.boundary_conditions import WindkesselOutlet
from bohaemia.case import load_case
from bohaemia.discretisation import ElasticFiniteVolume
from tools._benchmark_io import provenance, write_json
from tools.wall_viscosity_benchmark import COUPLED_GAMMA, EXAMPLE

SHOOTING_STEPS = 1024
REFERENCE_LIMIT = 1e-6


@dataclass(frozen=True)
class HarmonicTube:
    """Rest-state parameters for linear perturbations in SI units."""

    length: float
    area: float
    wave_speed: float
    density: float
    reference_pressure: float
    proximal: float
    distal: float
    compliance: float
    gamma_outlet: float = COUPLED_GAMMA
    period: float = 0.1
    amplitude: float = 5e-7

    @property
    def omega(self) -> float:
        """Angular frequency in rad/s."""
        return 2 * pi / self.period

    @property
    def impedance(self) -> complex:
        """Input impedance of the three-element Windkessel."""
        return self.proximal + 1 / (1 / self.distal + 1j * self.omega * self.compliance)

    def gamma(self, x: float) -> float:
        """Set zero wall viscosity at the inlet and positive viscosity at the outlet."""
        return self.gamma_outlet * (x / self.length) ** 2


def fixture_tube() -> HarmonicTube:
    """Use the geometry, fluid properties and RCR values of the ventricular example."""
    case = load_case(EXAMPLE)
    operator = case.solver.vessels['aorta'].operator
    load = case.solver.nodes['outlet']
    if not isinstance(operator, ElasticFiniteVolume) or not isinstance(load, WindkesselOutlet):
        msg = 'harmonic reference requires a uniform Windkessel tube'
        raise TypeError(msg)
    wall = operator.wall
    return HarmonicTube(
        operator.grid.length,
        wall.reference_area,
        wall.reference_wave_speed,
        wall.density,
        wall.reference_pressure,
        load.proximal_resistance,
        load.distal_resistance,
        load.compliance,
    )


class Phase(NamedTuple):
    """Complex total pressure and flow amplitudes, plus integrated viscous power."""

    pressure: complex
    flow: complex
    power: float = 0.0

    def advance(self, derivative: Phase, step: float) -> Phase:
        """Apply a scaled spatial increment."""
        return Phase(
            self.pressure + step * derivative.pressure,
            self.flow + step * derivative.flow,
            self.power + step * derivative.power,
        )


def harmonic_reference(tube: HarmonicTube, steps: int = SHOOTING_STEPS) -> dict[str, Phase]:
    """Integrate backwards from the known outlet impedance, then scale to the inlet flow."""
    if steps <= 0 or steps % 2:
        msg = 'shooting steps must be a positive even number'
        raise ValueError(msg)
    h = -tube.length / steps
    compliance_coefficient = tube.density * tube.wave_speed**2 / (1j * tube.omega * tube.area)

    def derivative(x: float, phase: Phase) -> Phase:
        viscosity = tube.gamma(x) / sqrt(tube.area)
        dq = -phase.pressure / (compliance_coefficient + viscosity)
        return Phase(
            -1j * tube.omega * tube.density / tube.area * phase.flow,
            dq,
            -viscosity * abs(dq) ** 2 / 2,
        )

    state = Phase(tube.impedance, 1)
    samples = {'outlet': state}
    for i in range(steps):
        x = tube.length + i * h
        a = derivative(x, state)
        b = derivative(x + h / 2, state.advance(a, h / 2))
        c = derivative(x + h / 2, state.advance(b, h / 2))
        d = derivative(x + h, state.advance(c, h))
        for slope, weight in ((a, h / 6), (b, h / 3), (c, h / 3), (d, h / 6)):
            state = state.advance(slope, weight)
        if i + 1 == steps // 2:
            samples['midpoint'] = state
    samples['inlet'] = state
    scale = tube.amplitude / state.flow
    return {
        name: Phase(scale * phase.pressure, scale * phase.flow, abs(scale) ** 2 * phase.power)
        for name, phase in samples.items()
    }


def mean_power(tube: HarmonicTube, reference: dict[str, Phase]) -> dict[str, float]:
    """Balance mean inlet work against wall, proximal and distal dissipation."""
    inlet, outlet = reference['inlet'], reference['outlet']
    capacitor = outlet.pressure - tube.proximal * outlet.flow
    work = (inlet.pressure * inlet.flow.conjugate()).real / 2
    wall = inlet.power
    proximal = tube.proximal * abs(outlet.flow) ** 2 / 2
    distal = abs(capacitor) ** 2 / (2 * tube.distal)
    return {
        'inlet_w': work,
        'wall_w': wall,
        'proximal_w': proximal,
        'distal_w': distal,
        'residual_w': work - wall - proximal - distal,
    }


def _complex_si(value: complex) -> list[float]:
    return [value.real, value.imag]


def reference_report(tube: HarmonicTube) -> dict:
    """Record elastic and viscous phasors and verify the independent reference."""
    cases = {}
    for name, case in (('elastic', replace(tube, gamma_outlet=0)), ('viscous', tube)):
        coarse, fine = (harmonic_reference(case, n) for n in (SHOOTING_STEPS, 2 * SHOOTING_STEPS))
        drift = max(
            abs(getattr(fine[station], field) / getattr(coarse[station], field) - 1)
            for station in fine
            for field in ('pressure', 'flow')
        )
        power = mean_power(case, fine)
        cases[name] = {
            'phasors': {
                station: {
                    'pressure_pa': _complex_si(phase.pressure),
                    'flow_m3_per_s': _complex_si(phase.flow),
                }
                for station, phase in fine.items()
            },
            'fine_to_coarse_relative_change': drift,
            'mean_power': power,
            'meets_refinement_and_power_limits': (
                drift <= REFERENCE_LIMIT
                and abs(power['residual_w']) <= REFERENCE_LIMIT * abs(power['inlet_w'])
            ),
        }
    return {
        'schema_version': 1,
        'tube_si': asdict(tube),
        'shooting_steps': [SHOOTING_STEPS, 2 * SHOOTING_STEPS],
        'phasor_convention': 'real and imaginary parts for exp(i omega t)',
        'cases': cases,
    }


def main() -> None:
    """Write the independent reference for use in solver comparisons."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        '--output', type=Path, default=Path('build/wall-viscosity/windkessel-reference.json')
    )
    args = parser.parse_args()
    write_json(args.output, {'provenance': provenance(EXAMPLE), **reference_report(fixture_tube())})


if __name__ == '__main__':
    main()
