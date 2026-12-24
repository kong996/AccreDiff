import json
from pathlib import Path

import pytest

from accrediff.trace_elements import release

HEADER = "source,element,bulk_kg,core_kg,mantle_kg\n"


def test_cli_inventory(tmp_path, capsys):
    p = tmp_path / "input.csv"
    p.write_text(HEADER + "A,Ni,5,2,3\nB,Ni,6,5,1\nA,Ru,1,1,0\n")
    release.main(["inventory", str(p)])
    x = json.loads(capsys.readouterr().out)["elements"]
    assert x["Ni"]["mantle_share"] == {"A": 0.75, "B": 0.25}
    assert x["Ru"]["mantle_share"] == {"A": None}


@pytest.mark.parametrize(
    "line",
    [
        "",
        "A,Ni,1,0,1\nA,Ni,1,0,1",
        "A,Ni,1,0,2",
        "A,Ni,1,-1,2",
        "A,Ni,nan,0,0",
        "A,Ni,inf,inf,1",
        "A,Fe,1,1,0",
        ",Co,1,0,1",
    ],
)
def test_bad_inventory(tmp_path, line):
    p = tmp_path / "input.csv"
    p.write_text(HEADER + line)
    with pytest.raises(ValueError):
        release.inventory(p)


def test_no_implicit_model(tmp_path):
    with pytest.raises(PermissionError):
        release.export(tmp_path, "Ni_Co", [4189], tmp_path)
    with pytest.raises(ValueError):
        release.export(tmp_path, "Mo_Ru", [4189], tmp_path, development=True)
    with pytest.raises(SystemExit):
        release.main(["replay", "--output", str(tmp_path), "--ru-mode", "4"])
    assert not list(tmp_path.iterdir())


def test_missing_or_tampered_snapshot(tmp_path, monkeypatch):
    monkeypatch.setattr(release, "__file__", str(tmp_path / "release.py"))
    for x in (None, b"bad"):
        if x:
            (tmp_path / "quickstart.zip").write_bytes(x)
        with pytest.raises(SystemExit):
            release.main(["audit"])


def test_release_snapshot():
    with release.snapshot() as root:
        docs = root / "docs/trace_elements"
        assert len(release.parameters(docs)) == 4
        data = release.benchmarks(docs)
        assert data["RB03_pairs"] == 396 and len(data["D17_max_CDF_error"]) == 12
        path = docs / "M1.3_literature_review/parameters/Co_Fischer2017_M01.yaml"
        path.write_text("approved: true")
        with pytest.raises(ValueError):
            release.parameters(docs)


def test_pack_matches_checkout():
    project = Path(__file__).resolve().parents[1]
    with release.snapshot() as root:
        for name in (
            (project / "docs/trace_elements/Phase2_release/inputs.txt")
            .read_text()
            .splitlines()
        ):
            assert (root / name).read_bytes() == (project / name).read_bytes()


def test_external_nico(tmp_path, capsys):
    p = tmp_path / "phases.csv"
    p.write_text(HEADER + "a,Ni,5,2,3\na,Co,2,1,1\n")
    args = ["evaluate", str(p), "--mass-kg", "10000", "--cmf", "0.25"]
    release.main(args)
    report = json.loads(capsys.readouterr().out)
    assert report["residuals"][0]["prediction_ppm"] == 400
    assert len(report["structure"]) == 3 and len(report["scores"]) == 4
    assert all(
        not x["rankable"] and x["formal_log_rmse"] is None for x in report["scores"]
    )
    with pytest.raises(SystemExit):
        release.main(args[:-1] + ["0"])
    p.write_text(HEADER + "a,Ni,5,2,3\nb,Co,2,1,1\n")
    with pytest.raises(SystemExit):
        release.main(args)


def test_frozen_supply_export(tmp_path):
    from hashlib import sha256

    with release.snapshot() as root:
        output = tmp_path / "Mo_Ru"
        release.export(
            root, "Mo_Ru", [4189, 2768, 4755], output, development=True, ru_mode=4
        )
        manifest = release.rows(root / "docs/trace_elements/Quickstart_KE/replay.csv")
        expected = next(
            entry["sha256"]
            for entry in manifest
            if entry["batch"] == "Mo_Ru" and entry["file"] == "supply.csv"
        )
        assert sha256((output / "supply.csv").read_bytes()).hexdigest() == expected
