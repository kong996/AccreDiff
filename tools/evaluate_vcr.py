"""V/Cr bulk constraints, restricted subtrees and laboratory replay."""

from pathlib import Path

from accrediff.trace_elements.release import export_cli

if __name__ == "__main__":
    export_cli("V_Cr", Path(__file__).resolve().parents[1])
