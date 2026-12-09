#!/usr/bin/env bash
set -euo pipefail
project_root="$(cd -- "$(dirname -- "$0")/.." && pwd)"
cd "$project_root"
# numpy, pandas and scipy are pinned to the versions the test suite ran with; they need Python 3.12+.
if ! python3 -c 'import sys; raise SystemExit(0 if sys.version_info[:2] >= (3, 12) else 1)'; then
  echo "Python 3.12 or 3.13 is required for the pinned packages; found: $(python3 --version 2>&1)" >&2
  exit 1
fi
if ! python3 -c 'import sys; raise SystemExit(0 if sys.version_info[:2] <= (3, 13) else 1)'; then
  echo "Note: this package was tested with Python 3.13; $(python3 --version 2>&1) is newer and untested. Continuing." >&2
fi
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r environment/requirements.txt
python scripts/configure.py "$@"
python scripts/split_spec.py --check
python scripts/sync_agents.py --check
python -m unittest discover -s tests
python -m ygstress doctor --config project.local.json
echo "Local configuration is ready. Next: python scripts/build_images.py"
