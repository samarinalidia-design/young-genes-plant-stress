from pathlib import Path
import argparse
import json
import math
import os
import re
import shutil

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description="Create or update project.local.json; makes no paid request")
parser.add_argument("--budget-usd", type=float, default=None, help="total allowance for paid Claude calls")
parser.add_argument("--email", default=None, help="contact address sent to NCBI and other archives")
parser.add_argument("--cpus", type=int, default=None, help="CPU cores given to each container")
parser.add_argument("--memory", default=None, help="memory given to each container, for example 32g")
parser.add_argument("--auth", choices=["api_key", "subscription"], default=None,
                    help="how the roles authenticate: an Anthropic API key (pay as you go or included credits), or "
                         "the token of a Claude subscription made by `claude setup-token` (no API bill)")
parser.add_argument("--reset-limits", action="store_true",
                    help="replace call, token and autonomy limits by the shipped defaults (the USD budget is kept)")
args = parser.parse_args()
example = json.loads((root / "project.example.json").read_text())
target = root / "project.local.json"
fresh = not target.exists()
config = json.loads((root / "project.example.json" if fresh else target).read_text())


def fill(current, defaults):
    """Add keys introduced by a newer package version; never overwrite a local choice."""
    for key, value in defaults.items():
        if key not in current:
            current[key] = value
        elif isinstance(value, dict) and isinstance(current[key], dict):
            fill(current[key], value)


fill(config, example)
if args.reset_limits:
    kept = config["budget"]["total_usd"]
    config["budget"] = dict(example["budget"], total_usd=kept)
    config["autonomy"] = dict(example["autonomy"])
if args.budget_usd is not None:
    if not math.isfinite(args.budget_usd) or args.budget_usd < 0:
        parser.error("Budget must be nonnegative")
    config["budget"]["total_usd"] = args.budget_usd
if args.auth is not None:
    config["claude_cli"]["auth"] = args.auth
if args.email is not None:
    if not re.fullmatch(r"[^@\s]+@[^@\s]+\.[^@\s]+", args.email) or args.email.endswith("@example.org"):
        parser.error("Give your real contact address; archives use it to reach you about heavy use")
    config["retrieval"]["contact_email"] = args.email
if args.cpus is not None:
    if args.cpus < 1:
        parser.error("CPU count must be positive")
    config["resources"]["cpus"] = args.cpus
elif fresh:
    config["resources"]["cpus"] = min(4, os.cpu_count() or 2)
if args.memory is not None:
    if not re.fullmatch(r"[1-9][0-9]*[gm]", args.memory):
        parser.error("Memory looks like 8g or 32g")
    config["resources"]["memory"] = args.memory
if hasattr(os, "getuid"):
    config["worker_uid"], config["worker_gid"] = os.getuid() or 1000, os.getgid() or 1000
target.write_text(json.dumps(config, indent=2, ensure_ascii=False) + "\n")
author_target = root / "author_info.local.json"
if not author_target.exists():
    shutil.copy2(root / "templates/author_info.example.json", author_target)
supplied = root / "user_supplied"
supplied.mkdir(exist_ok=True)
note = supplied / "README.txt"
if not note.exists():
    note.write_text("Place here files that the system cannot download by itself: full texts of paywalled\n"
                    "papers, supplementary tables, your own count matrices. Roles see the list of file names and\n"
                    "request a file with an evidence request of kind local_file; every use is logged with SHA256.\n")
tight = config["budget"]["max_opus_calls"] < 6 or config["autonomy"]["max_rounds_per_task"] < 4
subscription = config["claude_cli"].get("auth") == "subscription"
print("Wrote project.local.json. No key or token was saved and no paid request was made.")
print("Budget: %s USD%s; containers: %s CPU, %s; contact e-mail %s." % (
    config["budget"]["total_usd"], " (a cap counted at API prices; nothing is billed)" if subscription else "",
    config["resources"]["cpus"], config["resources"]["memory"],
    "set" if config["retrieval"].get("contact_email") else "NOT set (use --email)"))
print("Authentication: %s." % ("Claude subscription token, variable CLAUDE_CODE_OAUTH_TOKEN (claude setup-token)"
                               if subscription else "Anthropic API key, variable ANTHROPIC_API_KEY"))
if tight:
    print("Note: this file keeps limits of an earlier version under which the pipeline cannot finish; "
          "run again with --reset-limits to take the current defaults.")
