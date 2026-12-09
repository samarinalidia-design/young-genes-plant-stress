from __future__ import annotations
import argparse
import getpass
import json
import os
from pathlib import Path
import shutil
from .common import read_json, write_json
from .executor import auth_mode, credential_variable
from .runner import load_config, Runner, PACKAGE


def operator():
    try:
        return getpass.getuser()
    except Exception:  # noqa: BLE001 - no passwd entry inside minimal environments
        return "unknown"


def doctor(config, check_images=False):
    work = Path(config["work_dir"])
    work.mkdir(parents=True, exist_ok=True)
    result = {
        "platform_requirement": "Linux or Windows WSL2 with Docker; macOS requires a compatible image",
        "cpu_count": os.cpu_count(), "free_disk_gb": round(shutil.disk_usage(work).free / 1e9, 1),
        "docker_command": bool(shutil.which("docker")),
        "auth_mode": auth_mode(config), "credential_variable": credential_variable(config),
        "credential_present": bool(os.environ.get(credential_variable(config))),
        "ncbi_key_present": bool(os.environ.get("NCBI_API_KEY")),
        "budget_usd": config["budget"]["total_usd"],
        "contact_email_set": bool(config["retrieval"].get("contact_email")),
        "worker_has_shell_tool": False, "scientific_executor_has_network": False
    }
    if check_images:
        from .preflight import preflight
        result["preflight"] = preflight(Runner(config))
    return result


def main():
    parser = argparse.ArgumentParser(description="Public-data young gene study for New Phytologist")
    parser.add_argument("command", choices=["doctor", "plan", "smoke", "run", "status", "budget",
                                            "approve-freeze", "reopen", "amend", "package"])
    parser.add_argument("--config", default="project.local.json")
    parser.add_argument("--mode", choices=["pilot", "pre", "all", "confirm", "post"], default="all")
    parser.add_argument("--check-images", action="store_true",
                        help="doctor: run the free offline preflight of both containers")
    parser.add_argument("--note", default="", help="approve-freeze: what was reviewed, by whom")
    parser.add_argument("--task", default="", help="reopen: the task to be redone, for example 02_cohorts")
    parser.add_argument("--reason", default="",
                        help="amend: the technical defect being corrected; reopen: what the role has to change")
    parser.add_argument("--file", action="append", default=[], metavar="FROZEN_NAME=NEW_FILE",
                        help="amend: replace one frozen derivation file (repeatable)")
    args = parser.parse_args()
    config = load_config(args.config)
    if args.command == "doctor":
        result = doctor(config, args.check_images)
        print(json.dumps(result, ensure_ascii=False, indent=2))
        if args.check_images and result["preflight"]["status"] != "passed":
            raise SystemExit("Preflight failed: see the checks above. No paid call was made.")
    elif args.command == "plan":
        roles = read_json(PACKAGE / "config/roles.json")
        default_rounds = config["autonomy"]["max_rounds_per_task"]
        for task in read_json(PACKAGE / "config/tasks.json"):
            role = roles[task["role"]]
            print(task["id"], task["phase"], task["role"], role["model"],
                  "calls<=%d" % int(task.get("max_rounds") or default_rounds),
                  "turns<=%d" % role["max_turns"], ",".join(task.get("depends_on", [])))
        print("Order of a launch: doctor --check-images (free) -> smoke (one small call) -> run --mode pilot "
              "(stops after 05_bias_pilot) -> run --mode pre (stops before the freeze) -> approve-freeze -> "
              "run --mode all. Send an accepted task back: reopen --task ID --reason \"...\".")
    elif args.command == "smoke":
        from .preflight import smoke
        record = smoke(Runner(config))
        print(json.dumps(record, ensure_ascii=False, indent=2))
        if record["status"] != "passed":
            raise SystemExit("Smoke test failed; the pipeline will not start until it passes.")
    elif args.command == "run":
        import signal
        def stop(signum, frame):  # noqa: ARG001 - a terminated run releases its lock like any other stop
            raise SystemExit("Stopped by signal %d" % signum)
        signal.signal(signal.SIGTERM, stop)
        Runner(config).run(args.mode)
        state = read_json(Path(config["control_dir"]) / "state.json")
        print("Status:", state.get("status"))
        if state.get("next_action"):
            print("Next:", state["next_action"])
    elif args.command == "status":
        path = Path(config["control_dir"]) / "state.json"
        print(json.dumps(read_json(path) if path.exists() else {"status": "NOT_STARTED"},
                         ensure_ascii=False, indent=2))
    elif args.command == "budget":
        from .budget import Ledger
        ledger = Ledger(Path(config["control_dir"]) / "token_cost_ledger.json", config["budget"])
        print(json.dumps({"spent": ledger.totals(), "remaining": ledger.remaining()}, indent=2))
    elif args.command == "approve-freeze":
        runner = Runner(config)
        if runner.lock_active():
            raise SystemExit("A controller run is active; wait for it to stop.")
        approval = runner.approve_freeze(args.note or "approved by " + operator())
        print(json.dumps(approval, ensure_ascii=False, indent=2))
        print("The freeze is released. Continue with: bash scripts/start.sh --mode all")
    elif args.command == "reopen":
        runner = Runner(config)
        if runner.lock_active():
            raise SystemExit("A controller run is active; wait for it to stop.")
        record = runner.reopen_task(args.task, args.reason, operator=operator())
        print(json.dumps(record, ensure_ascii=False, indent=2))
        print("Reopened. Continue with the same start command as before (bash scripts/start.sh --mode ...).")
    elif args.command == "amend":
        replacements = {}
        for item in args.file:
            name, separator, source = item.partition("=")
            if not separator or not name or not source:
                raise SystemExit("--file expects FROZEN_NAME=NEW_FILE, for example derive_effects.py=fixed/derive_effects.py")
            replacements[name] = Path(source).expanduser().resolve()
        runner = Runner(config)
        if runner.lock_active():
            raise SystemExit("A controller run is active; wait for it to stop.")
        entry = runner.amend(args.reason, replacements, operator=operator())
        print(json.dumps(entry, ensure_ascii=False, indent=2))
        print("Amendment recorded. Continue with: bash scripts/start.sh --mode confirm")
    else:
        from .publication import validate, ARCHIVE_NAME
        from .packaging import archive_submission
        root = Path(config["control_dir"]) / "submission_work"
        result = validate(root, author_info=config["author_info"])
        write_json(root / "readiness.json", result)
        archive = archive_submission(root, Path(config["control_dir"]) / ARCHIVE_NAME)
        print(archive)
