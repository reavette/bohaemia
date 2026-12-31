# ruff: noqa: INP001
"""Audit a coupled Reymond case against the published inputs."""

import json
import sys
from argparse import ArgumentParser
from collections import defaultdict
from math import isclose
from pathlib import Path
from typing import TYPE_CHECKING

from bohaemia.case import load_case
from tools._benchmark_io import write_json
from tools.reymond_benchmark import (
    DEAD_VOLUME,
    E_MAX,
    E_MIN,
    EJECTION_COEFFICIENT,
    FILLING_PRESSURE,
    FILLING_RESISTANCE,
    PEAK_TIME,
    PERIOD,
    ROOT,
    case_document,
    read_topology,
)
from tools.reymond_data import (
    DENSITY,
    MAX_PROXIMAL_FRACTION,
    MIN_PROXIMAL_FRACTION,
    ML,
    MMHG,
    VISCOSITY,
    read_segments,
)

if TYPE_CHECKING:
    from tools.reymond_benchmark import Connection
    from tools.reymond_data import Segment

REFLECTION_LIMIT = 0.1
MIN_DAUGHTERS = 2
UNRESOLVED = (
    'Original terminal resistance components or the effective outlet impedances used in Eq. 14.',
    'Final junction areas used in Eq. 16 and whether Table 2 includes the adjustments.',
    'Numerical coronary modulation coefficients used in Eq. 21.',
    'Original isovolumic elastance samples and the valve closure convention.',
    'Exact vessel, side and axial sampling location for each published model trace.',
)


def _match(expected: dict, actual: object, prefix: str = '') -> list[dict]:
    """Report differences in the specified fields while allowing other case properties."""
    differences = []
    values = actual if isinstance(actual, dict) else {}
    for key, target in expected.items():
        path = f'{prefix}.{key}' if prefix else key
        value = values.get(key)
        if isinstance(target, dict):
            differences.extend(_match(target, value, path))
        elif not (
            isclose(target, value, rel_tol=1e-12)
            if isinstance(target, (int, float)) and isinstance(value, (int, float))
            else target == value
        ):
            differences.append({'field': path, 'expected': target, 'actual': value})
    return differences


def _wall(segment: Segment, position: float, external: float) -> dict:
    wall = segment.wall_at(position)
    return {
        'reference_area_m2': wall.reference_area,
        'reference_distensibility_per_pa': wall.reference_distensibility,
        'reference_pressure_pa': wall.reference_pressure,
        'creep_coefficient': wall.creep_coefficient,
        'external_pressure_pa': external,
    }


def _junctions(segments: dict[int, Segment], topology: dict[int, Connection]) -> list[dict]:
    parents = defaultdict(list)
    daughters = defaultdict(list)
    for name, connection in topology.items():
        parents[connection.outlet].append(name)
        daughters[connection.inlet].append(name)

    def admittance(name: int, *, proximal: bool) -> float:
        segment = segments[name]
        wall = segment.wall_at(0 if proximal else segment.length)
        # Y = A/(rho*c), with c evaluated at the tabulated transmural reference.
        return (wall.reference_area * wall.compliance(wall.reference_pressure) / DENSITY) ** 0.5

    rows = []
    for node, incoming in parents.items():
        outgoing = daughters[node]
        if len(incoming) != 1 or len(outgoing) < MIN_DAUGHTERS:
            continue
        upstream = admittance(incoming[0], proximal=False)
        downstream = sum(admittance(name, proximal=True) for name in outgoing)
        reflection = (upstream - downstream) / (upstream + downstream)
        rows.append(
            {
                'node': node,
                'parent': incoming[0],
                'daughters': outgoing,
                'reference_reflection': reflection,
                'within_reported_limit': abs(reflection) <= REFLECTION_LIMIT,
            }
        )
    return rows


def _table_fields(segments: dict[int, Segment], topology: dict[int, Connection]) -> dict:
    vessels = {}
    for number, segment in segments.items():
        connection = topology[number]
        vessels[str(number)] = {
            'length_m': segment.length,
            'inlet': connection.inlet,
            'outlet': connection.outlet,
            'wall': _wall(segment, 0, connection.external_pressure),
            'outlet_wall': _wall(segment, segment.length, connection.external_pressure),
            'friction': {'dynamic_viscosity_pa_s': VISCOSITY},
        }
    return {
        'density_kg_per_m3': DENSITY,
        'vessels': vessels,
        'nodes': {
            ROOT: {
                'kind': 'reymond_ventricular_inlet',
                'dead_volume_m3': DEAD_VOLUME,
                'filling_pressure_pa': FILLING_PRESSURE,
                'filling_resistance_pa_s_per_m3': FILLING_RESISTANCE,
                'resistance_coefficient_s_per_m3': EJECTION_COEFFICIENT,
                'elastance_pa_per_m3': {'period_s': PERIOD},
            }
        },
    }


def _terminal(
    number: int, segment: Segment, resistance: float, node: str, load: dict
) -> tuple[dict, list[dict]]:
    proximal = load.get('proximal_resistance_pa_s_per_m3')
    distal = load.get('distal_resistance_pa_s_per_m3')
    total = (
        proximal + distal
        if isinstance(proximal, (int, float)) and isinstance(distal, (int, float))
        else None
    )
    impedance = segment.characteristic_impedance()
    fraction = impedance / resistance
    row = {
        'segment': number,
        'node': node,
        'table_total_resistance_pa_s_per_m3': resistance,
        'table_compliance_m3_per_pa': segment.terminal_compliance,
        'eq14_proximal_resistance_pa_s_per_m3': impedance,
        'eq14_distal_resistance_pa_s_per_m3': resistance - impedance,
        'eq14_fraction_within_reported_range': (
            MIN_PROXIMAL_FRACTION <= fraction <= MAX_PROXIMAL_FRACTION
        ),
        'case_proximal_resistance_pa_s_per_m3': proximal,
        'case_distal_resistance_pa_s_per_m3': distal,
        'case_proximal_matches_eq14': (
            isinstance(proximal, (int, float)) and isclose(impedance, proximal, rel_tol=1e-12)
        ),
    }
    differences = _match(
        {
            'kind': 'windkessel',
            'compliance_m3_per_pa': segment.terminal_compliance,
            'total_resistance_pa_s_per_m3': resistance,
        },
        {**load, 'total_resistance_pa_s_per_m3': total},
        f'nodes.{node}',
    )
    return row, differences


def audit_case(case: dict) -> dict:
    """Check case inputs and expose the incomplete reconstruction."""
    segments = read_segments()
    topology = read_topology(segments)
    expected = _table_fields(segments, topology)
    differences = _match(expected, case)
    for name in sorted(case.get('vessels', {}).keys() - expected['vessels'].keys()):
        differences.append(
            {
                'field': f'vessels.{name}',
                'expected': None,
                'actual': 'extra segment',
            }
        )

    terminals = []
    nodes = case.get('nodes', {})
    signal = nodes.get(ROOT, {}).get('elastance_pa_per_m3', {})
    if knots := signal.get('knots'):
        time, peak = max(knots, key=lambda knot: knot[1])
        differences.extend(
            _match(
                {
                    'minimum': E_MIN * MMHG / ML,
                    'maximum': E_MAX * MMHG / ML,
                    'peak_time_s': PEAK_TIME,
                },
                {'minimum': min(value for _, value in knots), 'maximum': peak, 'peak_time_s': time},
                f'nodes.{ROOT}.elastance_pa_per_m3',
            )
        )
    for number, segment in segments.items():
        if (resistance := segment.terminal_resistance) is not None:
            node = topology[number].outlet
            row, changes = _terminal(number, segment, resistance, node, nodes.get(node, {}))
            terminals.append(row)
            differences.extend(changes)

    return {
        'case_matches_checked_inputs': not differences,
        'compared_segments': len(segments),
        'compared_terminal_beds': len(terminals),
        'differences': differences,
        'terminal_impedance': terminals,
        'junction_reflection_at_reference_pressure': _junctions(segments, topology),
        'unresolved_for_exact_reproduction': UNRESOLVED,
    }


def main() -> None:
    """Print an audit summary and write its machine-readable details."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--case', type=Path, help='Resolved 103-segment coupled case to audit.')
    parser.add_argument('--output', type=Path, default=Path('build/reymond-input-audit.json'))
    args = parser.parse_args()
    if args.case:
        load_case(args.case)
        case = json.loads(args.case.read_text(encoding='utf-8'))
    else:
        case = case_document(duration=PERIOD, maximum_cell_width=0.03, cfl=0.35, wall_memory=True)
    report = audit_case(case)
    write_json(args.output, report)
    discrepancies = len(report['differences'])
    outside_range = sum(
        not row['eq14_fraction_within_reported_range'] for row in report['terminal_impedance']
    )
    sys.stdout.write(
        f'{args.output}: {discrepancies} input differences, '
        f'{outside_range} Eq. 14 fractions outside the reported range\n'
    )
    sys.exit(bool(discrepancies))


if __name__ == '__main__':
    main()
