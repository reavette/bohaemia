# ruff: noqa: INP001
"""Cache the independent warm states used by the viscous restart study."""

import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from hashlib import sha256
from inspect import getsource
from pathlib import Path
from sys import stdout
from typing import TYPE_CHECKING

from bohaemia.case import load_case
from tools._benchmark_io import provenance, write_json
from tools.adan56_cardiac import _checkpoint, _restore
from tools.wall_viscosity_benchmark import COUPLED_GAMMA, EXAMPLE, SPATIAL_CFL, _coupled_case

if TYPE_CHECKING:
    from bohaemia.network import NetworkSnapshot

MESHES = (64, 128, 256)
WARM_PHASES = (0.115, 0.120)
CHECKPOINTS = Path('build/wall-viscosity/root-transient-checkpoints')


def checkpoint_inputs() -> dict:
    """Identify the model, warm-up parameters and numerical implementation."""
    inputs = provenance(EXAMPLE)
    return {
        'schema_version': 1,
        'gamma_pa_s_per_m': COUPLED_GAMMA,
        'cfl': SPATIAL_CFL,
        'warm_phases_s': list(WARM_PHASES),
        'python': inputs['python'],
        'architecture': inputs['architecture'],
        'input_sha256': inputs['input_sha256'],
        'case_builder_sha256': sha256(getsource(_coupled_case).encode()).hexdigest(),
        'source_sha256': {
            path: digest
            for path, digest in inputs['source_sha256'].items()
            if path.startswith('src/bohaemia/') or path == 'tools/adan56_cardiac.py'
        },
    }


def _prepare_one(cells: int, directory: Path, inputs: dict) -> None:
    path = directory / f'{cells}.json'
    if path.exists():
        document = json.loads(path.read_text())
        if document['inputs'] == inputs and document['cells'] == cells:
            stdout.write(f'Reusing {cells}-cell warm states\n')
            stdout.flush()
            return
    stdout.write(f'Warming {cells} cells to {WARM_PHASES[-1]} s\n')
    stdout.flush()
    case = replace(_coupled_case(load_case(EXAMPLE), cells, SPATIAL_CFL), end_time=WARM_PHASES[-1])
    phases = [
        _checkpoint(phase)
        for phase in case.solve(time_stops=WARM_PHASES[:-1])
        if phase.time in WARM_PHASES
    ]
    if [phase['time'] for phase in phases] != list(WARM_PHASES):
        msg = 'warm states do not match the selected phases'
        raise ValueError(msg)
    write_json(path, {'inputs': inputs, 'cells': cells, 'phases': phases})
    stdout.write(f'Saved {cells}-cell warm states to {path}\n')
    stdout.flush()


def prepare(directory: Path = CHECKPOINTS) -> None:
    """Prepare all warm states, reusing complete files with matching inputs."""
    inputs = checkpoint_inputs()
    with ProcessPoolExecutor(max_workers=len(MESHES)) as pool:
        jobs = [pool.submit(_prepare_one, cells, directory, inputs) for cells in MESHES]
        for job in jobs:
            job.result()


def load_warm_states(directory: Path, cells: int) -> dict[float, NetworkSnapshot]:
    """Restore the solver clock, vessel and lumped states from the warm phases."""
    document = json.loads((directory / f'{cells}.json').read_text())
    return {phase['time']: _restore(phase) for phase in document['phases']}


if __name__ == '__main__':
    prepare()
