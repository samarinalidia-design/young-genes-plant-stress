#!/usr/bin/env bash
# Usage: bash scripts/save_secret.sh
# Run once by a person in an ordinary terminal. Stores the credential that claude_cli.auth in
# project.local.json asks for in a file readable only by this user, outside the project, so that
# scripts/start.sh no longer asks for it. Delete the file to go back to typing it each time.
set -euo pipefail
project_root="$(cd -- "$(dirname -- "$0")/.." && pwd)"
cd "$project_root"
auth="$(python3 -c 'import json; print(json.load(open("project.local.json")).get("claude_cli", {}).get("auth", "api_key"))')"
dir="${YGSTRESS_SECRET_DIR:-$HOME/.config/ygstress}"
if [ "$auth" = "subscription" ]; then
  name=claude_oauth_token; label="Claude subscription token from 'claude setup-token'"
else
  name=anthropic_api_key; label="Anthropic API key"
fi
if [ ! -t 0 ]; then
  echo "save_secret.sh must be run in an ordinary terminal window." >&2
  exit 2
fi
umask 077
mkdir -p "$dir"
chmod 700 "$dir"
read -r -s -p "$label (stored in $dir/$name, mode 600): " secret
echo
if [ -z "$secret" ]; then
  echo "Nothing was entered; nothing was stored." >&2
  exit 1
fi
printf '%s' "$secret" > "$dir/$name"
chmod 600 "$dir/$name"
echo "Saved. scripts/start.sh will read it from $dir/$name."
