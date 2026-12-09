#!/usr/bin/env bash
# Usage: bash scripts/start.sh smoke                      one small live call that tests the launch path
#        bash scripts/start.sh --mode pilot|pre|all|confirm|post
set -euo pipefail
project_root="$(cd -- "$(dirname -- "$0")/.." && pwd)"
cd "$project_root"
. .venv/bin/activate
export PYTHONUNBUFFERED=1
ask_secret() {
  # The secret is typed by a person; without a terminal there is nobody to ask, so say so plainly.
  if [ ! -t 0 ]; then
    echo "start.sh: $1 is not set and there is no terminal to type it into." >&2
    echo "Run this script in an ordinary terminal window (not in the background or through Claude's '!')." >&2
    exit 2
  fi
}
secret_dir="${YGSTRESS_SECRET_DIR:-$HOME/.config/ygstress}"
load_secret() {
  # Optional per-user store written by scripts/save_secret.sh: outside the project, mode 600.
  local file="$secret_dir/$2"
  if [ -z "${!1:-}" ] && [ -f "$file" ]; then
    if [ "$(stat -c %a "$file")" != "600" ]; then
      echo "start.sh: $file must have mode 600 (chmod 600 \"$file\")." >&2
      exit 2
    fi
    export "$1"="$(cat "$file")"
  fi
}
# claude_cli.auth in project.local.json decides which credential the roles use. It comes from the
# environment, else from the per-user store of scripts/save_secret.sh, else it is typed here; it is
# never written inside the project, the runtime directory or a container image.
auth="$(python -c 'import json; print(json.load(open("project.local.json")).get("claude_cli", {}).get("auth", "api_key"))')"
if [ "$auth" = "subscription" ]; then
  load_secret CLAUDE_CODE_OAUTH_TOKEN claude_oauth_token
  if ! printenv CLAUDE_CODE_OAUTH_TOKEN >/dev/null; then
    ask_secret CLAUDE_CODE_OAUTH_TOKEN
    read -r -s -p "Claude subscription token from 'claude setup-token' (not stored): " CLAUDE_CODE_OAUTH_TOKEN
    echo
    export CLAUDE_CODE_OAUTH_TOKEN
  fi
else
  load_secret ANTHROPIC_API_KEY anthropic_api_key
  if ! printenv ANTHROPIC_API_KEY >/dev/null; then
    ask_secret ANTHROPIC_API_KEY
    read -r -s -p "Anthropic API key (not stored): " ANTHROPIC_API_KEY
    echo
    export ANTHROPIC_API_KEY
  fi
fi
if [ "${1:-}" = "smoke" ]; then
  shift
  python -m ygstress smoke --config project.local.json "$@"
else
  python -m ygstress run --config project.local.json "$@"
fi
