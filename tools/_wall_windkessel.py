# ruff: noqa: INP001
"""Compare the viscous Windkessel outlet with exact instantaneous profiles."""

from collections import deque
from dataclasses import asdict, dataclass, replace
from itertools import pairwise
from math import fsum, log, sqrt
from typing import TYPE_CHECKING, NamedTuple

from bohaemia.boundary_conditions import NetworkInlet, WindkesselOutlet
from bohaemia.case import load_case
from bohaemia.discretisation import ElasticFiniteVolume
from bohaemia.discretisation._quadratic import gauss_positions
from bohaemia.discretisation.finite_volume import ConservedPair
from bohaemia.vessel import VesselEnd, VesselState
from tools._benchmark_io import checksum
from tools._wall_root_spatial import restrict
from tools._wall_root_transient import rate_defects
from tools._wall_transient_checkpoints import (
    CHECKPOINTS,
    MESHES,
    _prepare_one,
    checkpoint_inputs,
    load_warm_states,
)
from tools.wall_viscosity_benchmark import (
    COUPLED_GAMMA,
    EXAMPLE,
    SPATIAL_CFL,
    WINDOW,
    _coupled_case,
)

if TYPE_CHECKING:
    from bohaemia.case import NetworkCase
    from bohaemia.network import NetworkSnapshot

FLOW_BASE = 3e-4
FLOW_SWING = 1.5e-4
END_REGION_FRACTION = 0.125
AREA_RATE_STEPS_S = (1e-6, 0.5e-6)


@dataclass(frozen=True)
class Profile:
    """Polynomial A and Q with zero inlet gradient and a selectable outlet gradient."""

    length_m: float
    area_m2: float
    slope: float

    def state(self, z: float) -> VesselState:
        """Return the exact state at dimensionless position z = x / L."""
        radius = 1 + 0.025 * z + 0.02 * z**2
        return VesselState(
            self.area_m2 * radius**2,
            FLOW_BASE + FLOW_SWING * z**2 * (3 + self.slope - 2 * z),
        )

    def cell_mean(self, cell: int, cells: int) -> VesselState:
        """Integrate both polynomials exactly with three-point Gauss quadrature."""
        centre = (cell + 0.5) / cells
        offset = sqrt(3 / 5) / (2 * cells)
        left, middle, right = (self.state(z) for z in (centre - offset, centre, centre + offset))
        return VesselState(
            (5 * left.area + 8 * middle.area + 5 * right.area) / 18,
            (5 * left.flow + 8 * middle.flow + 5 * right.flow) / 18,
        )

    def outlet_viscous_pressure(self, gamma: float) -> float:
        """Evaluate the exact Kelvin-Voigt pressure at the outlet."""
        gradient = 2 * FLOW_SWING * self.slope / self.length_m
        return -gamma * gradient / sqrt(self.state(1).area)

    def viscous_rate(self, z: float, gamma: float, density: float) -> float:
        """Evaluate the continuum viscous flow rate before cell averaging."""
        radius = 1 + 0.025 * z + 0.02 * z**2
        radius_gradient = 0.025 + 0.04 * z
        gradient = FLOW_SWING * z * (2 * (3 + self.slope) - 6 * z)
        second = FLOW_SWING * (2 * (3 + self.slope) - 12 * z)
        factor = gamma * sqrt(self.area_m2) / (density * self.length_m**2)
        return factor * (radius * second - radius_gradient * gradient)


class FrozenOutlet(NamedTuple):
    """The reconstruction, resolved boundary and rate split at one accepted clock."""

    trace: VesselState
    resolved: VesselState
    flux: ConservedPair
    transport: tuple[ConservedPair, ...]
    viscous: tuple[ConservedPair, ...]
    capacitor_rate_pa_per_s: float
    viscous_pressure_pa: float


def _outlet(case: NetworkCase) -> tuple[ElasticFiniteVolume, WindkesselOutlet]:
    operator = case.solver.vessels['aorta'].operator
    load = case.solver.nodes['outlet']
    if not isinstance(operator, ElasticFiniteVolume) or not isinstance(load, WindkesselOutlet):
        msg = 'the frozen boundary comparison requires a uniform Windkessel tube'
        raise TypeError(msg)
    return operator, load


def _observe(case: NetworkCase, phase: NetworkSnapshot) -> FrozenOutlet:
    solver = case.solver
    transport, viscous, boundary = solver._coupled_rates(phase, 0.0, 0.0)  # noqa: SLF001
    reconstruction = solver._reconstruct(phase)  # noqa: SLF001
    _, trace = solver._trace('aorta', VesselEnd.OUTLET, phase, reconstruction)  # noqa: SLF001
    operator = case.solver.vessels['aorta'].operator
    return FrozenOutlet(
        trace,
        boundary.states['aorta', VesselEnd.OUTLET].state,
        boundary.fluxes['aorta'].outlet,
        transport.cells['aorta'],
        viscous.cells['aorta'],
        transport.pressures['outlet'],
        solver.viscous_pressure('aorta', phase.states['aorta'], operator.grid.length),
    )


def _rate_fields(
    transport: tuple[ConservedPair, ...], viscous: tuple[ConservedPair, ...]
) -> dict[str, list[float]]:
    return {
        'area_transport_m2_per_s': [value.area for value in transport],
        'flow_transport_m3_per_s2': [value.flow for value in transport],
        'flow_viscous_m3_per_s2': [value.flow for value in viscous],
    }


def _rate_summary(observed: FrozenOutlet, expected: dict[str, list[float]]) -> dict:
    differences = rate_defects(_rate_fields(observed.transport, observed.viscous), expected)
    edge = max(1, round(len(observed.transport) * END_REGION_FRACTION))
    return {
        name: {
            'signed_last_cell': values[-1],
            'outlet_region_max_abs': max(map(abs, values[-edge:])),
            'interior_rms': sqrt(
                fsum(value**2 for value in values[edge:-edge]) / (len(values) - 2 * edge)
            ),
        }
        for name, values in differences.items()
    }


def _flux_contribution(value: ConservedPair, reference: ConservedPair, width: float) -> dict:
    # The outward flux enters the last cell residual with a minus sign.
    return {
        'area_transport_m2_per_s': (reference.area - value.area) / width,
        'flow_transport_m3_per_s2': (reference.flow - value.flow) / width,
    }


def _last_cell_without_flux_error(summary: dict, contribution: dict) -> dict:
    return {name: summary[name]['signed_last_cell'] - delta for name, delta in contribution.items()}


def _exact_flux(state: VesselState, operator: ElasticFiniteVolume) -> ConservedPair:
    wall = operator.wall
    return ConservedPair(
        state.flow,
        state.flow**2 / state.area
        + wall.reference_wave_speed**2 * (state.area - wall.reference_area),
    )


def _reference_rates(profile: Profile, operator: ElasticFiniteVolume) -> dict[str, list[float]]:
    cells = operator.grid.cell_count
    width = operator.grid.cell_width
    faces = [_exact_flux(profile.state(i / cells), operator) for i in range(cells + 1)]
    wall = operator.wall
    # The exact viscous rate is cubic in z, so two-point Gauss is exact in each cell.
    viscous = [
        fsum(
            profile.viscous_rate(z, wall.gamma, wall.density)
            for z in gauss_positions((i + 0.5) / cells, 1 / cells)
        )
        / 2
        for i in range(cells)
    ]
    return {
        'area_transport_m2_per_s': [(a.area - b.area) / width for a, b in pairwise(faces)],
        'flow_transport_m3_per_s2': [(a.flow - b.flow) / width for a, b in pairwise(faces)],
        'flow_viscous_m3_per_s2': viscous,
    }


def manufactured_case(base: NetworkCase, cells: int, slope: float) -> dict:
    """Test smooth data with either zero or prescribed nonzero outlet viscosity."""
    case = _coupled_case(base, cells, SPATIAL_CFL)
    operator, load = _outlet(case)
    wall = replace(operator.wall, alpha=0.0)
    operator = replace(operator, wall=wall)
    profile = Profile(operator.grid.length, wall.reference_area, slope)
    exact = profile.state(1)
    viscous_pressure = profile.outlet_viscous_pressure(wall.gamma)
    elastic = wall.reference_pressure + wall.density * wall.reference_wave_speed**2 * log(
        exact.area / wall.reference_area
    )
    capacitor = elastic + viscous_pressure - load.proximal_resistance * exact.flow
    vessel = replace(case.solver.vessels['aorta'], operator=operator)
    solver = replace(
        case.solver,
        vessels={'aorta': vessel},
        nodes={'root': NetworkInlet(lambda _: FLOW_BASE), 'outlet': load},
    )
    case = replace(case, solver=solver)
    phase = replace(
        case.initial,
        states={'aorta': tuple(profile.cell_mean(i, cells) for i in range(cells))},
        ventricular_states={},
        capacitor_pressures={'outlet': capacitor},
    )
    observed = _observe(case, phase)
    exact_trace = load.instantaneous_state(wall, exact, capacitor_pressure=capacitor)
    with_viscous_offset = load.instantaneous_state(
        wall, exact, capacitor_pressure=capacitor - viscous_pressure
    )
    exact_flux = _exact_flux(exact, operator)
    exact_trace_flux = _exact_flux(exact_trace, operator)
    rates = _rate_summary(observed, _reference_rates(profile, operator))
    width = operator.grid.cell_width
    reconstruction = _flux_contribution(observed.flux, exact_trace_flux, width)
    closure = _flux_contribution(exact_trace_flux, exact_flux, width)
    return {
        'cells': cells,
        'exact_outlet': {
            'area_m2': exact.area,
            'flow_m3_per_s': exact.flow,
            'elastic_pressure_pa': elastic,
            'viscous_pressure_pa': viscous_pressure,
        },
        'signed_outlet_errors': {
            'raw_area_m2': observed.trace.area - exact.area,
            'raw_flow_m3_per_s': observed.trace.flow - exact.flow,
            'resolved_flow_m3_per_s': observed.resolved.flow - exact.flow,
            'resolved_elastic_pressure_pa': wall.pressure(observed.resolved.area) - elastic,
            'exact_trace_flow_m3_per_s': exact_trace.flow - exact.flow,
            'exact_trace_elastic_pressure_pa': wall.pressure(exact_trace.area) - elastic,
            'exact_trace_with_viscous_offset_flow_m3_per_s': with_viscous_offset.flow - exact.flow,
            'exact_trace_with_viscous_offset_pressure_pa': wall.pressure(with_viscous_offset.area)
            - elastic,
            'viscous_pressure_pa': observed.viscous_pressure_pa - viscous_pressure,
            'capacitor_rate_pa_per_s': observed.capacitor_rate_pa_per_s
            - load.pressure_rate(capacitor, exact.flow),
        },
        'cell_rate_errors': rates,
        'last_cell_outlet_flux_reconstruction': reconstruction,
        'last_cell_outlet_flux_closure': closure,
        'last_cell_transport_with_exact_outlet_flux': _last_cell_without_flux_error(
            rates, _flux_contribution(observed.flux, exact_flux, width)
        ),
    }


def _area_rate_control(case: NetworkCase, phase: NetworkSnapshot, observed: FrozenOutlet) -> dict:
    operator, _ = _outlet(case)
    area = observed.resolved.area
    samples = []
    for step in AREA_RATE_STEPS_S:
        short = replace(case, initial=phase, end_time=phase.time + step)
        final = deque(short.solve(), maxlen=1)[0]
        outlet = case.solver.instantaneous_boundary_states(final)['aorta', VesselEnd.OUTLET]
        elapsed = final.time - phase.time
        area_rate = (outlet.state.area - area) / elapsed
        samples.append(
            {
                'elapsed_s': elapsed,
                'boundary_area_rate_m2_per_s': area_rate,
                'viscous_pressure_implied_by_smooth_continuity_pa': operator.wall.gamma
                * area_rate
                / sqrt(area),
            }
        )
    return {'imposed_viscous_pressure_pa': observed.viscous_pressure_pa, 'samples': samples}


def _evolved_report(base: NetworkCase, phase: NetworkSnapshot) -> dict:
    finest = len(phase.states['aorta'])
    cases = {cells: _coupled_case(base, cells, SPATIAL_CFL) for cells in MESHES}
    observations = {cells: _observe(case, restrict(phase, cells)) for cells, case in cases.items()}
    fine = observations[finest]
    expected = _rate_fields(fine.transport, fine.viscous)
    rows = {}
    for cells, observed in observations.items():
        summary = _rate_summary(observed, expected)
        width = base.solver.vessels['aorta'].operator.grid.length / cells
        contribution = _flux_contribution(observed.flux, fine.flux, width)
        rows[cells] = {
            'outgoing_trace': asdict(observed.trace),
            'windkessel_state': asdict(observed.resolved),
            'capacitor_rate_pa_per_s': observed.capacitor_rate_pa_per_s,
            'rate_defects': summary,
            'last_cell_outlet_flux_contribution': contribution,
            'last_cell_transport_with_fine_outlet_flux': _last_cell_without_flux_error(
                summary, contribution
            ),
        }
    return {
        'cells': rows,
        'finest_outlet_area_rate_control': _area_rate_control(cases[finest], phase, fine),
    }


def windkessel_study() -> dict:
    """Run exact-profile controls and reproduce the evolved restart hotspot."""
    base = load_case(EXAMPLE)
    finest = MESHES[-1]
    _prepare_one(finest, CHECKPOINTS, checkpoint_inputs())
    phase = load_warm_states(CHECKPOINTS, finest)[WINDOW[0]]
    return {
        'schema_version': 1,
        'gamma_pa_s_per_m': COUPLED_GAMMA,
        'mesh_cells': MESHES,
        'end_region_length_fraction': END_REGION_FRACTION,
        'manufactured': {
            'zero_outlet_gradient': [manufactured_case(base, n, 0.0) for n in MESHES],
            'nonzero_outlet_gradient': [manufactured_case(base, n, 1.0) for n in MESHES],
        },
        'evolved_restart': {
            'time_s': phase.time,
            'checkpoint_sha256': checksum(CHECKPOINTS / f'{finest}.json'),
            **_evolved_report(base, phase),
        },
    }
