"""Explicit Mode 4 whole-planet comparison plus isolated Mo fixture."""

from pathlib import Path

from accrediff.trace_elements.release import export_cli

if __name__ == "__main__":
    export_cli("Mo_Ru", Path(__file__).resolve().parents[1])
