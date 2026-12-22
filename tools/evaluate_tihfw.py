"""Ti-Hf paired stresses plus isolated W(VI) fixture."""

from pathlib import Path

from accrediff.trace_elements.release import export_cli

if __name__ == "__main__":
    export_cli("Ti_Hf_W", Path(__file__).resolve().parents[1])
