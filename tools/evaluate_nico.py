"""Export four independent abundance diagnostics and three structural comparisons."""

import argparse
from pathlib import Path

from accrediff.trace_elements.release import export


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--development", action="store_true", required=True)
    parser.add_argument("--goals", type=int, nargs="+", default=[4189])
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    export(
        Path(__file__).resolve().parents[1],
        "Ni_Co",
        args.goals,
        args.output,
        development=args.development,
        ru_mode=getattr(args, "ru_mode", None),
    )


if __name__ == "__main__":
    main()
