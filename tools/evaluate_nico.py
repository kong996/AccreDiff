"""Export four independent abundance diagnostics and three structural comparisons."""

from pathlib import Path

from accrediff.trace_elements.release import export_cli

if __name__ == "__main__":
    export_cli("Ni_Co", Path(__file__).resolve().parents[1])
