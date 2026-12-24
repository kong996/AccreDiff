"""Replay Quickstart 01–08 in a temporary copy of the examples."""

import json
import os
import shutil
import sys
import sysconfig
import tempfile
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib.pyplot as plt
import pandas as pd


def main():
    root = Path(__file__).resolve().parents[1]
    if sys.argv[1:] not in ([], ["--installed"]):
        raise SystemExit("usage: check_quickstart.py [--installed]")
    installed = bool(sys.argv[1:])
    if not installed:
        sys.path.insert(0, str(root / "src"))
    import accrediff

    module = Path(accrediff.__file__).resolve()
    package = Path(sysconfig.get_path("purelib")) if installed else root / "src"
    if module != (package / "accrediff/__init__.py").resolve():
        raise RuntimeError(f"Wrong AccreDiff module {module}")
    print("Module", module)
    source = root / "examples"
    original = Path.cwd()
    with tempfile.TemporaryDirectory() as tmp:
        stage = Path(tmp)
        work = stage / "examples"
        shutil.copy(root / "pyproject.toml", stage)
        shutil.copytree(root / "docs/trace_elements", stage / "docs/trace_elements")
        # Expose only the selected module, including in wheel-only checks.
        (stage / "src").mkdir()
        (stage / "src/accrediff").symlink_to(module.parent, target_is_directory=True)
        shutil.copytree(source, work)
        try:
            os.chdir(work / "quickstart")
            notebooks = sorted(Path.cwd().glob("0[1-8]_*.ipynb"))
            tables = {
                p: p.stat().st_mtime_ns
                for p in Path("Tables").iterdir()
                if p.suffix in {".xlsx", ".csv"}
            }
            assert len(notebooks) == 8 and len(tables) == 6
            for notebook in notebooks:
                env = {"display": lambda *args, **kwargs: None, "__name__": "__main__"}
                for i, cell in enumerate(json.loads(notebook.read_text())["cells"]):
                    if cell["cell_type"] == "code":
                        code = compile(
                            "".join(cell["source"]), f"{notebook.name} cell {i}", "exec"
                        )
                        exec(code, env)  # noqa: S102 - tracked notebook cells
                        plt.close("all")
                print("PASSED", notebook.name, flush=True)
            for path, stamp in tables.items():
                assert path.stat().st_mtime_ns != stamp, path
                paths = (source / "quickstart" / path, path)
                if path.suffix == ".csv":
                    a, b = [{"csv": pd.read_csv(p)} for p in paths]
                else:
                    a, b = [pd.read_excel(p, sheet_name=None) for p in paths]
                assert a.keys() == b.keys()
                for key in a:
                    pd.testing.assert_frame_equal(
                        a[key], b[key], check_dtype=False, rtol=1e-8, atol=1e-10
                    )
                print("MATCH", path, sum(map(len, a.values())))
        finally:
            os.chdir(original)


if __name__ == "__main__":
    main()
