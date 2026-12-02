"""Run a case to its final time."""

from argparse import ArgumentParser
from sys import stdout

from bohaemia.case import load_case


def main() -> None:
    """Run the requested network case and report its final time and step count."""
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('path', help='Path to a JSON case file')
    arguments = parser.parse_args()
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
    stdout.write(f'Advanced from {start:g} to {final:g} s in {steps} steps.\n')


if __name__ == '__main__':
    main()
