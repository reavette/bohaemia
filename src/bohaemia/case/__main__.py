"""Run a case to its final time."""

import sys
from argparse import ArgumentParser
from json import dumps

from bohaemia.case import load_case
from bohaemia.case._schema import CaseInput


def main() -> None:
    """Run the requested network case and report its final time and step count."""
    parser = ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('path', nargs='?', help='Path to a JSON case file')
    source.add_argument('--schema', action='store_true', help='Print the JSON Schema')
    arguments = parser.parse_args()
    if arguments.schema:
        sys.stdout.write(dumps(CaseInput.model_json_schema(), indent=2) + '\n')
        return
    try:
        case = load_case(arguments.path)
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
