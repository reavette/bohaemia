"""Run a case to its final time."""

import sys
from argparse import ArgumentParser
from json import dumps
from pathlib import Path
from tempfile import NamedTemporaryFile

from bohaemia.case import load_case
from bohaemia.case._schema import CaseInput
from bohaemia.case.results import record_case


def _write_result(path: Path, document: str) -> None:
    with NamedTemporaryFile(dir=path.parent, mode='w', encoding='utf-8', delete=False) as file:
        temporary = Path(file.name)
        try:
            file.write(document)
            file.close()
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


def main() -> None:
    """Run the requested network case and report its final time and step count."""
    parser = ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('path', type=Path, nargs='?', help='Path to a JSON case file')
    source.add_argument('--schema', action='store_true', help='Print the JSON Schema')
    parser.add_argument('--output', type=Path, help='Write synchronised measurements to JSON')
    parser.add_argument(
        '--sample-intervals', type=int, help='Number of output intervals (default: 160)'
    )
    arguments = parser.parse_args()
    if arguments.sample_intervals is not None and arguments.output is None:
        parser.error('--sample-intervals requires --output')
    if arguments.schema:
        if arguments.output is not None:
            parser.error('--schema cannot be combined with --output')
        sys.stdout.write(dumps(CaseInput.model_json_schema(), indent=2) + '\n')
        return
    try:
        case = load_case(arguments.path)
        if arguments.output is not None:
            if arguments.output.resolve() == arguments.path.resolve():
                parser.error('the result path must differ from the input case path')
            options = (
                {}
                if arguments.sample_intervals is None
                else {
                    'sample_intervals': arguments.sample_intervals,
                }
            )
            result = record_case(case, **options)
            _write_result(arguments.output, result.model_dump_json(indent=2) + '\n')
            sys.stdout.write(f'Wrote {len(result.time_s)} samples to {arguments.output}.\n')
            return
        start = final = case.initial.time
        snapshots = case.solve()
        next(snapshots)
        steps = 0
        for snapshot in snapshots:
            final = snapshot.time
            steps += 1
    except (OSError, ValueError, ArithmeticError) as error:
        parser.error(str(error))
    sys.stdout.write(f'Advanced from {start:g} to {final:g} s in {steps} steps.\n')


if __name__ == '__main__':
    main()
