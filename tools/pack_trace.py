"""Build the pinned Quickstart snapshot from reviewed paths only."""

import hashlib
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

root = Path(__file__).resolve().parents[1]
target = root / "src/accrediff/trace_elements/quickstart.zip"
paths = (
    (root / "docs/trace_elements/Phase2_release/inputs.txt").read_text().splitlines()
)
with ZipFile(target, "w") as archive:
    for name in paths:
        if (
            not name.startswith(("docs/trace_elements/", "examples/quickstart/"))
            or ".." in Path(name).parts
        ):
            raise ValueError(name)
        archive.writestr(
            ZipInfo(name), (root / name).read_bytes(), compress_type=ZIP_DEFLATED
        )
print(hashlib.sha256(target.read_bytes()).hexdigest())
