"""Explicit Mode 4 whole-planet comparison plus isolated Mo fixture."""

import argparse
from pathlib import Path

from accrediff.trace_elements.release import export


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--development", required=True, action="store_true")
    parser.add_argument("--ru-mode", type=int, choices=(4,), required=True)
    parser.add_argument("--goals", type=int, nargs="+", default=[4189])
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if len(set(args.goals)) != len(args.goals):
        parser.error("duplicate goal")
    export(
        Path(__file__).resolve().parents[1],
        "Mo_Ru",
        args.goals,
        args.output,
        development=args.development,
        ru_mode=getattr(args, "ru_mode", None),
    )


if __name__ == "__main__":
    main()
