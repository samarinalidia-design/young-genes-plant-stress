"""Resolve exact upstream versions once, build locally, retain a deployment lock."""
from pathlib import Path
import argparse
import hashlib
import json
import re
import shutil
import subprocess
import urllib.request

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument("--claude-version", default=None)
parser.add_argument("--node-image", default="node:22-bookworm")
parser.add_argument("--python-image", default="python:3.12-bookworm")
parser.add_argument("--mamba-image", default="mambaorg/micromamba:latest")
args = parser.parse_args()
if not shutil.which("docker"):
    raise SystemExit("Install and start local Docker, then repeat this command. No paid API is called.")
config_path = root / "project.local.json"
if not config_path.exists():
    raise SystemExit("Run bash scripts/setup.sh first: project.local.json does not exist yet.")
lock_path = root / "environment/deployment.lock.json"
if lock_path.exists() and args.claude_version is None:
    previous = json.loads(lock_path.read_text())
    version = previous["claude_code_version"]
else:
    if args.claude_version:
        version = args.claude_version
    else:
        try:
            with urllib.request.urlopen("https://registry.npmjs.org/@anthropic-ai%2fclaude-code/latest", timeout=30) as r:
                version = json.load(r)["version"]
        except (OSError, ValueError, KeyError) as exc:
            raise SystemExit("Cannot read the current Claude Code version from registry.npmjs.org (%s). Check the "
                             "network, or name a version: python scripts/build_images.py --claude-version X.Y.Z" % exc)
if not re.fullmatch(r"\d+\.\d+\.\d+(?:[-.][A-Za-z0-9.]+)?", version):
    raise SystemExit("Invalid upstream Claude Code version")


def docker(arguments, failure):
    if subprocess.run(["docker"] + arguments, cwd=root, check=False).returncode:
        raise SystemExit(failure + " The messages of Docker are above. No paid API was called.")


def locked_image(image):
    docker(["pull", image], "Could not pull %s: is Docker running and is the network reachable?" % image)
    result = subprocess.check_output(["docker", "image", "inspect", image, "--format", "{{index .RepoDigests 0}}"], text=True).strip()
    if "@sha256:" not in result:
        raise SystemExit("An immutable upstream image digest is required")
    return result


images = {}
for label, image in (("node", args.node_image), ("python", args.python_image), ("mamba", args.mamba_image)):
    if lock_path.exists() and args.claude_version is None:
        image = previous["base_images"][label]
    images[label] = locked_image(image)
config = json.loads(config_path.read_text())
# The containers run as this numeric identity (written by configure.py); both images get a
# passwd entry for it.
identity = ["--build-arg", "WORKER_UID=%d" % int(config.get("worker_uid", 1000)),
            "--build-arg", "WORKER_GID=%d" % int(config.get("worker_gid", 1000))]
docker(["build", "-f", "environment/Dockerfile.claude",
        "--build-arg", "NODE_IMAGE=" + images["node"],
        "--build-arg", "CLAUDE_CODE_VERSION=" + version, *identity,
        "-t", "yg-claude:locked", "."],
       "The Claude Code image was not built (version %s)." % version)
docker(["build", "-f", "environment/Dockerfile.science",
        "--build-arg", "PYTHON_IMAGE=" + images["python"],
        "--build-arg", "MAMBA_IMAGE=" + images["mamba"], *identity,
        "-t", "yg-science:locked", "."],
       "The scientific image was not built. If conda could not solve a package of environment/bio_env.yml "
       "on this platform, correct that line and repeat.")
resolved = {}
for key, image in (("claude", "yg-claude:locked"), ("science", "yg-science:locked")):
    image_id = subprocess.check_output(["docker", "image", "inspect", image, "--format", "{{.Id}}"], text=True).strip()
    resolved[key] = image_id
config["images"] = resolved
config_path.write_text(json.dumps(config, indent=2) + "\n")
# The lock is written as soon as the images exist; the package bookkeeping below is best
# effort and can no longer lose the build.
lock = {"claude_code_version": version, "base_images": images, "built_image_ids": resolved,
        "bio_lock_sha256": None}
lock_path.write_text(json.dumps(lock, indent=2) + "\n")


def capture(arguments):
    try:
        return subprocess.check_output(["docker", "run", "--rm", resolved["science"]] + arguments,
                                       text=True, stderr=subprocess.DEVNULL)
    except (subprocess.CalledProcessError, OSError):
        return None


explicit = None
for arguments in (["micromamba", "env", "export", "-n", "bio", "--explicit"],
                  ["micromamba", "list", "-n", "bio", "--explicit"]):
    text = capture(arguments)
    if text and "@EXPLICIT" in text:
        explicit = text[text.index("@EXPLICIT"):] if not text.lstrip().startswith(("#", "@")) else text
        break
if explicit:
    (root / "environment/bio.explicit.lock.txt").write_text(explicit)
    lock["bio_lock_sha256"] = hashlib.sha256(explicit.encode()).hexdigest()
else:
    print("Warning: the explicit conda lock could not be exported; the built image is still pinned by its ID.")
frozen = capture(["python3", "-m", "pip", "freeze"])
if frozen:
    (root / "environment/pip.lock.txt").write_text(frozen)
    lock["pip_lock_sha256"] = hashlib.sha256(frozen.encode()).hexdigest()
skipped = capture(["sh", "-c", "cat /opt/conda/optional_not_installed.txt 2>/dev/null || true"])
lock["optional_tools_not_installed"] = sorted((skipped or "").split())
lock_path.write_text(json.dumps(lock, indent=2) + "\n")
print("Pinned local container images and package versions.")
if lock["optional_tools_not_installed"]:
    print("Optional tools that could not be installed: " + ", ".join(lock["optional_tools_not_installed"]))
print("Next, free of charge: python -m ygstress doctor --config project.local.json --check-images")
