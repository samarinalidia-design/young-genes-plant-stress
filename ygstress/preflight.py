"""Checks before any pipeline call: a free offline preflight and a one-call live smoke test.

``preflight`` never contacts the Anthropic API: the Claude container runs without a network
and only reports which tools the session would have; the scientific container runs the R
adapter on synthetic counts and lists the installed programs.
``smoke`` makes one small real call that reads, writes and hands a job to the scientific
container, so the first paid action is a test and not the pilot.
"""
from __future__ import annotations
import json
import secrets
import shutil
import subprocess
import time
import jsonschema
from .common import read_json, write_json, now
from .executor import auth_mode, execute, judge_probe, probe_command, read_probe
from .runner import PACKAGE, describe, CONFIG_ARTIFACTS

SMOKE_ROLE = "metadata"


def _no_active_run(runner):
    if runner.lock_active():
        raise RuntimeError("A controller run is active (or left a stale controller.lock in %s); finish or clear it "
                           "first" % runner.control)


def _image_check(config):
    found = {}
    for label, image in config["images"].items():
        p = subprocess.run(["docker", "image", "inspect", image, "--format", "{{.Id}}"],
                           capture_output=True, text=True, timeout=60, check=False)
        found[label] = {"available": p.returncode == 0, "image_id": p.stdout.strip() if p.returncode == 0 else None}
    passed = all(v["available"] for v in found.values())
    result = {"passed": passed, "images": found}
    if not passed:
        result["reasons"] = ["container images are missing or Docker is not running; start Docker and run "
                             "python scripts/build_images.py"]
    return result


def _cli_probe(runner, base):
    work, inputs = base / "probe", base / "inputs"
    work.mkdir(parents=True)
    inputs.mkdir(parents=True, exist_ok=True)
    write_json(inputs / "index.json", [])
    prompt = runner.control / "prompts" / "_preflight.md"
    prompt.parent.mkdir(exist_ok=True)
    prompt.write_text("Offline preflight; no request is sent.\n", encoding="utf-8")
    command = probe_command(runner.config, runner.roles[SMOKE_ROLE], work, inputs, runner.reference, prompt)
    logs = runner.control / "logs" / ("preflight-probe-" + str(time.time_ns()))
    try:
        execute(command, 300, logs)
    except subprocess.TimeoutExpired:
        return {"passed": False, "reasons": ["Claude Code did not answer within 300 s inside its container"]}
    stdout = logs.with_suffix(".stdout").read_text(encoding="utf-8", errors="replace")
    stderr = logs.with_suffix(".stderr").read_text(encoding="utf-8", errors="replace")
    probe = read_probe(stdout)
    reasons = judge_probe(probe)
    result = {"passed": not reasons, "reasons": reasons, "session": probe}
    if reasons:
        result["stderr_tail"] = stderr[-1500:]
        result["stdout_tail"] = stdout[-600:]
    return result


def _science_selftest(runner, base):
    work, inputs = base / "science", base / "inputs"
    work.mkdir(parents=True)
    inputs.mkdir(parents=True, exist_ok=True)
    shutil.copy2(PACKAGE / "science/selftest_environment.py", work / "selftest_environment.py")
    job = {"runtime": "python", "script": "selftest_environment.py",
           "args": ["--out", "/work/selftest.json", "--adapter", "/reference/science/effects_from_counts.R"],
           "outputs": ["selftest.json"], "timeout_seconds": 2400}
    try:
        runner.compute_jobs([job], work, inputs, "pre", "preflight-science")
        result = read_json(work / "selftest.json")
    except Exception as exc:  # noqa: BLE001 - reported, never raised: the preflight is a report
        return {"passed": False, "error": describe(exc)[-2500:]}, None
    summary = {"passed": result.get("status") == "passed",
               "python": result.get("python"), "estimator": result.get("estimator"),
               "r_adapter": result.get("r_adapter"),
               "missing_tools": sorted(k for k, v in (result.get("tools") or {}).items() if not v.get("available"))}
    return summary, result.get("tools")


def preflight(runner):
    """Free, offline. Writes control/preflight.json; a run is refused until it has passed."""
    _no_active_run(runner)
    config = runner.config
    record = {"utc": now(), "images": config["images"], "checks": {}}
    if not shutil.which("docker"):
        record["checks"]["docker"] = {"passed": False, "reasons": ["the docker command was not found"]}
    else:
        record["checks"]["docker"] = {"passed": True}
        record["checks"]["images"] = _image_check(config)
        if record["checks"]["images"]["passed"]:
            base = runner.work / "_preflight"
            shutil.rmtree(base, ignore_errors=True)
            record["checks"]["claude_cli"] = _cli_probe(runner, base)
            science, tools = _science_selftest(runner, base)
            record["checks"]["science_image"] = science
            if tools:
                write_json(runner.control / "tools.json", tools)
                runner.build_reference()
    record["status"] = "passed" if all(c.get("passed") for c in record["checks"].values()) and \
        {"images", "claude_cli", "science_image"} <= set(record["checks"]) else "failed"
    write_json(runner.control / "preflight.json", record)
    return record


def smoke(runner):
    """One small paid call through the real launch path; recorded in state.json."""
    _no_active_run(runner)
    runner.require_credential()
    runner.require_ready(smoke=False)
    token = secrets.token_hex(8)
    base = runner.work / "_smoke" / str(time.time_ns())
    work, inputs = base / "work", base / "inputs"
    work.mkdir(parents=True)
    (inputs / "smoke").mkdir(parents=True)
    (inputs / "smoke/token.txt").write_text(token + "\n", encoding="utf-8")
    write_json(inputs / "index.json", [])
    task = {"id": "smoke", "role": SMOKE_ROLE, "phase": "pre", "depends_on": [],
            "outputs": ["echo.txt", "job_ok.json"], "required_checks": ["smoke_roundtrip"],
            "instruction": (
                "Connectivity test only, no science and no archive requests. "
                "1) Read /inputs/smoke/token.txt. 2) List /reference/templates/*.json with Glob. "
                "3) Write /work/echo.txt containing exactly the token and nothing else. "
                "4) Write /work/smoke_job.py: a Python script that writes /work/job_ok.json holding the JSON "
                "object {\"ok\": true}. 5) Write /work/report.json with status \"complete\", the check "
                "smoke_roundtrip (passed true, artifact \"echo.txt\"), code_files [\"smoke_job.py\"] and one "
                "compute job that runs smoke_job.py with outputs [\"job_ok.json\"]. Then stop.")}
    role = runner.roles[SMOKE_ROLE]
    prompt = runner.write_prompt(task)
    brief = runner.brief(task, [], {"note": "Smoke test"}, 0, 1, role)
    record = {"utc": now(), "images": runner.config["images"], "auth": auth_mode(runner.config),
              "status": "failed", "checks": {}}
    checks = record["checks"]
    try:
        provider, stopped = runner.invoke("smoke", role, work, inputs, prompt, brief)
        record.update(cost_usd=provider.get("total_cost_usd"), turns=provider.get("num_turns"),
                      stopped_early=stopped, models=sorted((provider.get("modelUsage") or {}).keys()))
        record["model"] = runner.pin_model(role, provider)
        checks["single_requested_model"] = True
        leftovers = [p.name for p in work.rglob("*") if p.name in CONFIG_ARTIFACTS]
        checks["no_configuration_files_left"] = not leftovers
        report = read_json(work / "report.json")
        jsonschema.validate(report, runner.schema)
        report = runner.normalize_report(report)
        checks["report_matches_schema"] = True
        checks["read_outside_working_directory"] = (work / "echo.txt").read_text(encoding="utf-8").strip() == token
        runner.compute_jobs(report["compute_jobs"], work, inputs, "pre", "smoke")
        checks["scientific_job_ran_offline"] = read_json(work / "job_ok.json").get("ok") is True
        record["status"] = "passed" if all(checks.values()) else "failed"
    except Exception as exc:  # noqa: BLE001 - every failure is the result of the test
        record["error"] = describe(exc)[:2500]
    runner.state["smoke"] = record
    runner.save()
    return record


def describe_record(record):
    return json.dumps(record, ensure_ascii=False, indent=2)
