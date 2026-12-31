# ruff: noqa: INP001
"""Generate compact third-order solver references from versioned benchmark inputs."""

from argparse import ArgumentParser
from pathlib import Path
from typing import Literal

from pydantic import Field, PositiveInt

from bohaemia.case import load_case
from bohaemia.case._json import StrictDocument, read_document
from bohaemia.case.results import CaseResult, record_case
from bohaemia.discretisation._quadratic import THIRD_ORDER
from tools._benchmark_io import provenance, write_json
from tools._uniform_wave import smooth_wave
from tools.adan56_benchmark import ASSET_INPUTS, PROBES, _recipe_case, _RunRecipe
from tools.cardiac_benchmark import generate

ASSETS = Path(__file__).resolve().parents[1] / 'assets'


class Recipe(StrictDocument):
    """Settings for the compact replays. Cardiac controls come from its own recipe."""

    schema_version: Literal[1]
    uniform_cells: list[PositiveInt] = Field(min_length=2, max_length=2)
    adan56: _RunRecipe


def adan56_trace(result: CaseResult) -> dict:
    """Keep the pressure and flow columns and their fixed sampling locations."""
    return {
        'time_s': result.time_s,
        'probes': {
            name: {
                'vessel': result.probes[name].vessel,
                'position_m': result.probes[name].position_m,
                'pressure_pa': [sample.pressure_pa for sample in result.probes[name].samples],
                'flow_m3_per_s': [sample.flow_m3_per_s for sample in result.probes[name].samples],
            }
            for name in PROBES
        },
        'conservation': result.conservation.model_dump(),
    }


def main() -> None:
    """Write the compact replay fixture and its resolved ADAN56 case."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('build/reference-fixtures'))
    args = parser.parse_args()
    recipe_path = ASSETS / 'third-order-recipe.json'
    recipe = read_document(Recipe, recipe_path)
    if recipe.adan56.accuracy_order != THIRD_ORDER:
        msg = 'the reference fixture requires third-order ADAN56 integration'
        raise ValueError(msg)

    document = _recipe_case(recipe.adan56)
    case_path = args.output / 'adan56-case.json'
    write_json(case_path, document)
    result = record_case(load_case(case_path), sample_intervals=recipe.adan56.sample_intervals)

    cardiac = generate(3)
    for case in cardiac['cases'].values():
        for refinement in case['refinements']:
            refinement.pop('wall_time_s', None)

    write_json(
        args.output / 'third-order.json',
        {
            'schema_version': 1,
            'accuracy_order': 3,
            'provenance': provenance(recipe_path, ASSETS / 'cardiac-benchmark.json', *ASSET_INPUTS),
            'recipe': recipe.model_dump(),
            'uniform_tube': [smooth_wave(count) for count in recipe.uniform_cells],
            'adan56': {'case': document, 'replay': adan56_trace(result)},
            'cardiac': cardiac,
        },
    )


if __name__ == '__main__':
    main()
