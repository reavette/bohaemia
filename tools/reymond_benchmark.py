# ruff: noqa: INP001
"""Assemble the Reymond 2009 elastic control from the published inputs."""

import json
from argparse import ArgumentParser
from collections import Counter, defaultdict
from csv import DictReader
from math import ceil
from pathlib import Path
from typing import TYPE_CHECKING, NamedTuple

from bohaemia._validation import require_finite
from bohaemia.discretisation._quadratic import QUADRATIC_MIN_CELLS, THIRD_ORDER
from tools.reymond_data import (
    DENSITY,
    ML,
    MMHG,
    REFERENCE_PRESSURE,
    SOURCE,
    VISCOSITY,
    read_segments,
)

if TYPE_CHECKING:
    from collections.abc import Mapping

    from tools.reymond_data import Segment

ASSETS = SOURCE.parent
PERIOD = 60 / 75
PEAK_TIME = 0.340
E_MIN = 0.08
E_MAX = 2.6
FILLING_PRESSURE = 14 * MMHG
FILLING_RESISTANCE = 0.003 * MMHG / ML
DEAD_VOLUME = 15 * ML
EJECTION_COEFFICIENT = 0.0005 / ML
ROOT = 'ventricle'
INTERNAL_NODES = 52
PROBES = {
    'ascending_aorta': 95,
    'thoracic_aorta': 27,
    'infrarenal_abdominal_aorta': 39,
    'iliac_artery': 42,
    'femoral_artery': 52,
    'common_carotid': 5,
    'internal_carotid': 12,
    'vertebral_artery': 6,
    'middle_cerebral_artery': 70,
    'radial_artery': 8,
    'superficial_temporal_artery': 87,
}


class Connection(NamedTuple):
    """Vessel orientation and external pressure in SI."""

    inlet: str
    outlet: str
    external_pressure: float


def read_topology(segments: Mapping[int, Segment]) -> dict[int, Connection]:
    """Check the 103-vessel graph and agree its terminal IDs with Table 2."""
    connections = {}
    adjacency = defaultdict(set)
    with (ASSETS / 'topology.csv').open(newline='', encoding='utf-8') as stream:
        for row in DictReader(stream):
            identifier = int(row['segment_id'])
            inlet, outlet = row['inlet'], row['outlet']
            if identifier in connections or not inlet or not outlet or inlet == outlet:
                msg = f'invalid topology row for vessel {identifier}'
                raise ValueError(msg)
            pressure = float(row['external_pressure_mmhg']) * MMHG
            require_finite(external_pressure=pressure)
            connections[identifier] = Connection(inlet, outlet, pressure)
            adjacency[inlet].add(outlet)
            adjacency[outlet].add(inlet)
    if connections.keys() != segments.keys() or connections[1].inlet != ROOT:
        msg = 'topology must resolve every Table 2 vessel and attach segment 1 to the ventricle'
        raise ValueError(msg)
    node_degree = Counter(node for connection in connections.values() for node in connection[:2])
    terminal_nodes = {ROOT}
    for identifier, connection in connections.items():
        if segments[identifier].terminal_resistance is not None:
            terminal_nodes.add(connection.outlet)
            if node_degree[connection.outlet] != 1:
                msg = f'Table 2 terminal vessel {identifier} must have a dedicated outlet'
                raise ValueError(msg)
    leaves = {name for name, degree in node_degree.items() if degree == 1}
    if leaves != terminal_nodes or len(node_degree) - len(leaves) != INTERNAL_NODES:
        msg = 'topology requires one root, the 47 Table 2 outlets and 52 internal nodes'
        raise ValueError(msg)

    visited, pending = set(), {ROOT}
    while pending:
        node = pending.pop()
        visited.add(node)
        pending.update(adjacency[node] - visited)
    if visited != adjacency.keys():
        msg = 'the Reymond network must be connected'
        raise ValueError(msg)
    return connections


def elastance_knots(*, ejecting: bool = False) -> list[list[float]]:
    """Apply the reported extrema and timing to a digitised elastance shape."""
    column = 'normalised_ejecting_elastance' if ejecting else 'normalised_elastance'
    with (ASSETS / 'elastance.csv').open(newline='', encoding='utf-8') as stream:
        samples = [
            (float(row['normalised_time']), float(row[column])) for row in DictReader(stream)
        ]
    baseline = min(value for _, value in samples)
    peak_time, peak = max(samples, key=lambda point: point[1])
    conversion = MMHG / ML
    knots = [[0.0, E_MIN * conversion]]
    for time, value in samples:
        seconds = time * PEAK_TIME / peak_time
        if 0 < seconds < PERIOD:
            elastance = E_MIN + (E_MAX - E_MIN) * (value - baseline) / (peak - baseline)
            knots.append([seconds, elastance * conversion])
    return [*knots, [PERIOD, E_MIN * conversion]]


def _wall(
    segment: Segment, position: float, external: float, *, wall_memory: bool
) -> dict[str, float | str]:
    material = segment.wall_at(position)
    creep = material.creep_coefficient if wall_memory else 0.0
    return {
        'kind': 'reymond_viscoelastic' if creep else 'reymond_elastic',
        'reference_pressure_pa': material.reference_pressure,
        'reference_area_m2': material.reference_area,
        'reference_distensibility_per_pa': material.reference_distensibility,
        'external_pressure_pa': external,
        'creep_coefficient': creep,
    }


def case_document(
    *, duration: float, maximum_cell_width: float, cfl: float, wall_memory: bool = False
) -> dict[str, object]:
    """Build a case using the digitised heart and static-pressure joins."""
    require_finite(duration=duration, maximum_cell_width=maximum_cell_width, positive=True)
    segments = read_segments()
    topology = read_topology(segments)
    vessels = {}
    nodes: dict[str, dict[str, object]] = {
        ROOT: {
            'kind': 'reymond_ventricular_inlet',
            'elastance_pa_per_m3': {'period_s': PERIOD, 'knots': elastance_knots()},
            'dead_volume_m3': DEAD_VOLUME,
            'filling_pressure_pa': FILLING_PRESSURE,
            'filling_resistance_pa_s_per_m3': FILLING_RESISTANCE,
            'resistance_coefficient_s_per_m3': EJECTION_COEFFICIENT,
            'initial_volume_m3': DEAD_VOLUME + (FILLING_PRESSURE / MMHG) * ML / E_MIN,
        },
    }
    for identifier, segment in segments.items():
        inlet, outlet, external = topology[identifier]
        vessels[str(identifier)] = {
            'inlet': inlet,
            'outlet': outlet,
            'length_m': segment.length,
            'cells': max(QUADRATIC_MIN_CELLS, ceil(segment.length / maximum_cell_width)),
            'wall': _wall(segment, 0, external, wall_memory=wall_memory),
            'outlet_wall': _wall(segment, segment.length, external, wall_memory=wall_memory),
            'initial': {'pressure_pa': REFERENCE_PRESSURE, 'flow_m3_per_s': ML},
            'friction': {'dynamic_viscosity_pa_s': VISCOSITY, 'profile_exponent': 2},
        }
        nodes.setdefault(inlet, {'kind': 'static_pressure_junction'})
        load = segment.outlet()
        if load is None:
            nodes.setdefault(outlet, {'kind': 'static_pressure_junction'})
        else:
            nodes[outlet] = {
                'kind': 'windkessel',
                'proximal_resistance_pa_s_per_m3': load.proximal_resistance,
                'distal_resistance_pa_s_per_m3': load.distal_resistance,
                'compliance_m3_per_pa': load.compliance,
                'distal_pressure_pa': load.distal_pressure,
                'initial_capacitor_pressure_pa': REFERENCE_PRESSURE,
            }
    return {
        'schema_version': 1,
        'density_kg_per_m3': DENSITY,
        'simulation': {
            'start_time_s': 0,
            'end_time_s': duration,
            'cfl': cfl,
            'accuracy_order': THIRD_ORDER,
        },
        'vessels': vessels,
        'nodes': nodes,
        'probes': {
            name: {'vessel': str(identifier), 'position_m': segments[identifier].length / 2}
            for name, identifier in PROBES.items()
        },
    }


def main() -> None:
    """Write a versioned elastic control case."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--duration-s', type=float, default=PERIOD)
    parser.add_argument('--maximum-cell-width-m', type=float, default=0.03)
    parser.add_argument('--cfl', type=float, default=0.35)
    parser.add_argument('--wall-memory', action='store_true')
    args = parser.parse_args()
    document = case_document(
        duration=args.duration_s,
        maximum_cell_width=args.maximum_cell_width_m,
        cfl=args.cfl,
        wall_memory=args.wall_memory,
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(document, indent=2) + '\n', encoding='utf-8')


if __name__ == '__main__':
    main()
