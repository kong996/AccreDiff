#!/bin/bash
set -eu
cd "$(dirname "$0")/.."
prefix="$PWD/.integration"
test ! -e "$prefix" || { echo "Existing prefix: $prefix"; exit 1; }
export CONDA_PKGS_DIRS="$PWD/.cache/pkgs" CONDA_ENVS_PATH="$PWD/.cache/envs" HOME="$PWD/.cache/home" CONDA_NO_PLUGINS=true CONDA_SOLVER=classic
mkdir -p "$HOME" "$CONDA_PKGS_DIRS"
base=${BASE_CONDA:-/opt/anaconda3}
"$base/bin/python" -B - "$base" <<'PY'
from pathlib import Path
import sys,hashlib
packages=Path(sys.argv[1])/'pkgs'
rows=['@EXPLICIT']
for line in Path('environments/conda-osx-arm64.lock').read_text().splitlines()[1:]:
 url,sha=line.split('#')
 p=packages/url.split('/')[-1]
 if not p.exists(): raise SystemExit(f'Missing cached archive {p}')
 if hashlib.sha256(p.read_bytes()).hexdigest()!=sha: raise SystemExit(f'Checksum mismatch {p}')
 rows.append(p.as_uri()+'#'+sha)
Path('.cache/local.lock').write_text('\n'.join(rows)+'\n')
print('Verified',len(rows)-1,'archives')
PY
"$base/bin/conda" create --offline --copy -y -p "$prefix" --file .cache/local.lock
"$prefix/bin/python" -m pip install --no-index --no-build-isolation --no-deps -e .
"$prefix/bin/python" -m pip check
