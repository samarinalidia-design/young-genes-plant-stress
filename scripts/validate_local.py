"""Run the no-cost checks of the package and record exactly what was and was not executed.

Nothing here starts Docker, calls the Anthropic API or reaches an archive. The checks that need
this computer's Docker and API key are ``python -m ygstress doctor --check-images`` (free) and
``bash scripts/start.sh smoke`` (one small call).
"""
from pathlib import Path
import ast
import importlib.metadata
import json
import os
import platform
import shutil
import subprocess
import sys
import unittest
from datetime import datetime, timezone

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root))
target = root / "tests/VALIDATION_REPORT.json"


def docker_daemon():
    if not shutil.which("docker"):
        return False
    try:
        return subprocess.run(["docker", "info"], capture_output=True, timeout=30, check=False).returncode == 0
    except (OSError, subprocess.TimeoutExpired):
        return False


# Recorded before the tests run: they replace Docker and the API key by stand-ins.
observed = {"docker_command": bool(shutil.which("docker")), "docker_daemon_reachable": docker_daemon(),
            "Rscript": bool(shutil.which("Rscript")),
            "anthropic_key_present": bool(os.environ.get("ANTHROPIC_API_KEY"))}
suite = unittest.defaultTestLoader.discover(str(root / "tests"), pattern="test_*.py")
result = unittest.TextTestRunner(verbosity=1).run(suite)
parsed = []
for path in sorted(root.rglob("*.py")):
    if {".venv", "runtime", ".git", "__pycache__"} & set(path.parts):
        continue
    ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    parsed.append(path.relative_to(root).as_posix())
shell_checks = []
for name in ("setup.sh", "start.sh"):
    code = subprocess.run(["bash", "-n", str(root / "scripts" / name)], check=False).returncode
    shell_checks.append({"script": name, "syntax_passed": code == 0})
generated = []
for name in ("split_spec.py", "sync_agents.py", "build_spec_docx.py"):
    done = subprocess.run([sys.executable, str(root / "scripts" / name), "--check"],
                          capture_output=True, text=True, check=False)
    generated.append({"script": name, "current": done.returncode == 0})
libraries = {}
for name in ("numpy", "pandas", "scipy", "jsonschema"):
    try:
        libraries[name] = importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        libraries[name] = None
pinned = dict(line.strip().split("==") for line in (root / "environment/requirements.txt").read_text().splitlines()
              if "==" in line)
passed = (result.wasSuccessful() and all(x["syntax_passed"] for x in shell_checks)
          and all(x["current"] for x in generated))
report = {
    "package_version": "1.2",
    "recorded_utc": datetime.now(timezone.utc).isoformat(),
    "status": "passed" if passed else "failed",
    "tests_run": result.testsRun, "failures": len(result.failures), "errors": len(result.errors),
    "python": platform.python_version(), "libraries": libraries,
    "python_files_parsed": parsed, "shell_checks": shell_checks,
    "generated_files_current": generated,
    "libraries_match_requirements": all(pinned.get(name) == version for name, version in libraries.items()),
    "fixture_data_kind": "test", "paid_model_calls_made": 0,
    "observed_environment": observed,
    "not_executed": [
        "Docker image builds and real container isolation (python scripts/build_images.py)",
        "The Claude Code launch inside its container and the scientific self-test with the DESeq2 "
        "adapter (python -m ygstress doctor --check-images)",
        "Any Anthropic API call (bash scripts/start.sh smoke is the first one)",
        "Live public archive requests through the broker",
        "Data-specific genomics and RNA adapters, which the roles write during the project",
        "Real biological analysis, figures and manuscript",
        "New Phytologist editorial review or submission"],
    "interpretation": "The tests verify the controller, the reference statistics and the interface given to the "
                      "roles on synthetic fixtures, including complete controller runs with stand-ins for Docker "
                      "and Claude. They do not validate future scientific conclusions."
}
# Checks made once when the package was prepared (outside this script) stay on record.
if target.exists():
    try:
        earlier = json.loads(target.read_text(encoding="utf-8"))
        if "preparation_checks" in earlier:
            report["preparation_checks"] = earlier["preparation_checks"]
    except (OSError, json.JSONDecodeError):
        pass
target.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
print("status=%s tests_run=%d" % (report["status"], report["tests_run"]))
raise SystemExit(0 if passed else 1)
