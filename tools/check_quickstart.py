"""Replay the seven GMD notebooks in a temporary copy of the examples."""
import json
import os
from pathlib import Path
import shutil
import tempfile

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib.pyplot as plt
import pandas as pd
import accrediff


def main():
    root = Path(__file__).resolve().parents[1]
    import sys
    module = Path(accrediff.__file__).resolve()
    if sys.argv[1:] == ["--installed"]:
        assert module.is_relative_to(Path(sys.prefix).resolve()), module
    else:
        assert module.parent == root / "src/accrediff"
    print("Module", module)
    source = root / "examples"
    original = Path.cwd()
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp) / "examples"
        shutil.copytree(source, work)
        try:
            os.chdir(work / "quickstart")
            notebooks = sorted(Path.cwd().glob("0[1-7]_*.ipynb"))
            tables = {p: p.stat().st_mtime_ns for p in Path("Tables").iterdir()
                      if p.suffix in {".xlsx", ".csv"}}
            assert len(notebooks) == 7 and len(tables) == 6
            for notebook in notebooks:
                env = dict(display=lambda *args, **kwargs: None, __name__="__main__")
                for i, cell in enumerate(json.loads(notebook.read_text())["cells"]):
                    if cell["cell_type"] == "code":
                        code = compile("".join(cell["source"]), f"{notebook.name} cell {i}", "exec")
                        exec(code, env)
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
                    pd.testing.assert_frame_equal(a[key], b[key], check_dtype=False,
                                                  rtol=1e-8, atol=1e-10)
                print("MATCH", path, sum(map(len, a.values())))
        finally:
            os.chdir(original)


if __name__ == "__main__":
    main()
