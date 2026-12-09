"""Two separate containers: Claude planning and network-free, key-free computation."""
from __future__ import annotations
import json
import os
from pathlib import Path
import subprocess
import uuid
from .common import safe_path


TOOLS = ["Read", "Write", "Edit", "Glob", "Grep"]
# Tools the CLI may list although they were not requested and that give no reach beyond the
# conversation itself. Anything else in the session's tool list fails the preflight.
HARMLESS_EXTRA_TOOLS = {"EndConversation"}
DENIED = [
    "Bash", "PowerShell", "Agent", "Task", "WebFetch", "WebSearch", "NotebookEdit", "Skill",
    "Read(//proc/**)", "Read(//sys/**)", "Read(//dev/**)",
    # A planner must never leave behind files that a later Claude Code session would treat
    # as configuration (settings with hooks, memory files, MCP servers).
    "Edit(//work/.claude/**)", "Edit(//work/**/.claude/**)", "Edit(//work/CLAUDE.md)",
    "Edit(//work/**/CLAUDE.md)", "Edit(//work/CLAUDE.local.md)", "Edit(//work/.mcp.json)"
]
SCRATCH = ".scratch"


def identity(config):
    uid = int(config.get("worker_uid", (os.getuid() if hasattr(os, "getuid") else 1000) or 1000))
    gid = int(config.get("worker_gid", (os.getgid() if hasattr(os, "getgid") else 1000) or 1000))
    if uid <= 0 or gid <= 0:
        raise ValueError("Use a positive non-root worker UID and GID")
    return str(uid) + ":" + str(gid)


def base_container(config, work, inputs, reference, name, image, previous=None):
    worker = identity(config)
    uid, gid = map(int, worker.split(":"))
    # WSL installations sometimes invoke the host controller as root. Only its
    # dedicated work tree is made writable by the non-root container identity.
    if hasattr(os, "getuid") and os.getuid() == 0:
        work_root = Path(work).resolve()
        os.chown(work_root, uid, gid)
        for item in work_root.rglob("*"):
            if item.is_symlink():
                raise ValueError("Symlinks are forbidden in the worker workspace")
            os.chown(item, uid, gid)
    command = [
        "docker", "run", "--rm", "--init", "--name", name,
        "--user", worker, "--cap-drop", "ALL",
        "--security-opt", "no-new-privileges", "--pids-limit", "512",
        # Docker mounts a tmpfs noexec by default; programs that unpack and load helper
        # libraries from their temporary or home directory would then fail. The root file system
        # stays read-only and every capability is dropped.
        "--read-only", "--tmpfs", "/tmp:rw,exec,size=" + str(config["resources"].get("tmpfs", "2g")),
        "--cpus", str(config["resources"]["cpus"]),
        "--memory", config["resources"]["memory"],
        "--mount", "type=bind,src=" + str(Path(work).resolve()) + ",dst=/work",
        "--mount", "type=bind,src=" + str(Path(inputs).resolve()) + ",dst=/inputs,readonly",
        "--mount", "type=bind,src=" + str(Path(reference).resolve()) + ",dst=/reference,readonly",
    ]
    if previous is not None:
        command += ["--mount", "type=bind,src=" + str(Path(previous).resolve()) + ",dst=/previous,readonly"]
    return command + ["--workdir", "/work", "--env", "HOME=/tmp/worker-home"]


def claude_settings():
    return {"permissions": {"defaultMode": "dontAsk", "deny": list(DENIED)}}


def claude_flags(config, role, *, has_previous=False, output_format="json"):
    """Arguments after the ``claude`` executable, without the final prompt.

    No ``--bare``: bare mode leaves only Bash, Read and Edit, so Write, Glob and Grep would be
    missing. ``--restricted`` instead removes every tool that runs code and ignores user,
    project and local settings files, so nothing written into /work can configure a later call.
    """
    options = config.get("claude_cli", {})
    directories = ["/inputs", "/reference"] + (["/previous"] if has_previous else [])
    flags = []
    if options.get("restricted", True):
        flags += ["--restricted"]
    flags += [
        "-p", "--add-dir", *directories,
        "--append-system-prompt-file", "/task/system.md",
        "--tools", ",".join(TOOLS), "--allowedTools", ",".join(TOOLS),
        "--settings", json.dumps(claude_settings()),
        "--permission-mode", "dontAsk",
    ]
    if options.get("permission_prompts_none", True):
        flags += ["--permission-prompts", "none"]
    flags += [
        "--disable-slash-commands", "--strict-mcp-config",
        "--mcp-config", '{"mcpServers":{}}', "--no-session-persistence",
        "--output-format", output_format,
    ]
    if output_format == "stream-json":
        flags += ["--verbose"]
    flags += list(options.get("extra_args", []))
    flags += ["--model", role["model"], "--max-turns", str(role["max_turns"]),
              "--max-budget-usd", str(role["max_usd"])]
    return flags


# How the planner authenticates. The container receives exactly one of these variables: with
# both present Claude Code would always use the API key and bill it, whatever the subscription.
CREDENTIALS = {"api_key": "ANTHROPIC_API_KEY", "subscription": "CLAUDE_CODE_OAUTH_TOKEN"}


def auth_mode(config):
    mode = config.get("claude_cli", {}).get("auth", "api_key")
    if mode not in CREDENTIALS:
        raise ValueError("claude_cli.auth must be one of: " + ", ".join(CREDENTIALS))
    return mode


def credential_variable(config):
    """Name of the environment variable that carries the credential of the configured mode."""
    return CREDENTIALS[auth_mode(config)]


def claude_environment(role):
    return [
        "--env", "CLAUDE_CONFIG_DIR=/tmp/claude-config",
        "--env", "DISABLE_AUTOUPDATER=1",
        "--env", "DISABLE_TELEMETRY=1",
        "--env", "DISABLE_ERROR_REPORTING=1",
        "--env", "CLAUDE_CODE_DISABLE_NONESSENTIAL_TRAFFIC=1",
        "--env", "CLAUDE_CODE_DISABLE_CLAUDE_MDS=1",
        "--env", "CLAUDE_CODE_DISABLE_AUTO_MEMORY=1",
        "--env", "CLAUDE_CODE_DISABLE_BACKGROUND_TASKS=1",
        "--env", "CLAUDE_CODE_MAX_OUTPUT_TOKENS=" + str(role["max_output_tokens"]),
    ]


def claude_command(config, role, work, inputs, reference, prompt, task_text, name=None, previous=None):
    name = name or "yg-claude-" + uuid.uuid4().hex
    command = base_container(config, work, inputs, reference, name, config["images"]["claude"], previous)
    command += ["--mount", "type=bind,src=" + str(Path(prompt).resolve()) + ",dst=/task/system.md,readonly",
                "--env", credential_variable(config)]
    command += claude_environment(role)
    command += [config["images"]["claude"], "claude"]
    command += claude_flags(config, role, has_previous=previous is not None)
    return command + [task_text]


def probe_command(config, role, work, inputs, reference, prompt, name=None):
    """The same launch, cut off from every network: only the session's tool list is read.

    The key is a placeholder and the API address is unreachable, so nothing is sent and
    nothing is billed; Claude Code still prints its ``system/init`` event before it fails.
    """
    name = name or "yg-probe-" + uuid.uuid4().hex
    command = base_container(config, work, inputs, reference, name, config["images"]["claude"])
    command += ["--network", "none",
                "--mount", "type=bind,src=" + str(Path(prompt).resolve()) + ",dst=/task/system.md,readonly",
                "--env", "ANTHROPIC_API_KEY=offline-preflight-placeholder",
                "--env", "ANTHROPIC_BASE_URL=http://127.0.0.1:9",
                "--env", "CLAUDE_CODE_MAX_RETRIES=0"]
    command += claude_environment(role)
    command += [config["images"]["claude"], "claude"]
    command += claude_flags(config, role, output_format="stream-json")
    return command + ["offline tool-list probe"]


def read_probe(stdout_text):
    """Tools and permission mode from the ``system/init`` event of a stream-json run."""
    for line in stdout_text.splitlines():
        line = line.strip()
        if not line.startswith("{"):
            continue
        try:
            event = json.loads(line)
        except json.JSONDecodeError:
            continue
        if event.get("type") == "system" and event.get("subtype") == "init":
            return {"tools": sorted(event.get("tools", [])), "permission_mode": event.get("permissionMode"),
                    "mcp_servers": event.get("mcp_servers", []), "model": event.get("model"),
                    "version": event.get("claude_code_version")}
    return None


def read_result(stdout_text):
    """The result object of a finished Claude Code run, or None.

    ``--output-format json`` prints one object. A message list, or lines of events ending with
    the result (as some versions print), are accepted as well, so that a finished and billed call
    is never discarded because of how its output was framed.
    """
    try:
        value = json.loads(stdout_text)
    except json.JSONDecodeError:
        value = None
    if isinstance(value, dict):
        # Another kind of event on its own (for example only system/init) is not a result.
        return value if value.get("type", "result") == "result" else None
    if isinstance(value, list):
        for item in reversed(value):
            if isinstance(item, dict) and item.get("type") == "result":
                return item
        return None
    for line in reversed(stdout_text.splitlines()):
        line = line.strip()
        if not line.startswith("{"):
            continue
        try:
            item = json.loads(line)
        except json.JSONDecodeError:
            continue
        if isinstance(item, dict) and item.get("type") == "result":
            return item
    return None


def judge_probe(probe):
    """Reasons why a probed session must not be used; an empty list means it is acceptable."""
    if probe is None:
        return ["Claude Code printed no system/init event; the launch flags were probably rejected"]
    reasons = []
    tools = set(probe["tools"])
    missing = sorted(set(TOOLS) - tools)
    unexpected = sorted(tools - set(TOOLS) - HARMLESS_EXTRA_TOOLS)
    if missing:
        reasons.append("planner tools missing from the session: " + ", ".join(missing))
    if unexpected:
        reasons.append("unexpected tools in the session: " + ", ".join(unexpected))
    if probe.get("permission_mode") != "dontAsk":
        reasons.append("permission mode is %r, expected dontAsk" % probe.get("permission_mode"))
    if probe.get("mcp_servers"):
        reasons.append("MCP servers are connected although none was configured")
    return reasons


def compute_command(config, job, work, inputs, reference, datasets, name=None, *, validation_open=False,
                    previous=None):
    name = name or "yg-compute-" + uuid.uuid4().hex
    runtime = job.get("runtime", "python")
    interpreters = {"python": "python3", "r": "Rscript", "snakemake": "snakemake"}
    if runtime not in interpreters:
        raise ValueError("Unsupported local scientific runtime")
    script = safe_path(work, job["script"], must_exist=True)
    args = job.get("args", [])
    if not isinstance(args, list) or not all(isinstance(v, str) and "\x00" not in v for v in args):
        raise ValueError("Scientific arguments must be a list of strings")
    command = base_container(config, work, inputs, reference, name, config["images"]["science"], previous)
    command += ["--network", "none"]
    groups = ["metadata", "reference", "discovery"]
    if validation_open:
        groups += ["validation", "exploratory"]
    for group in groups:
        source = Path(datasets).resolve() / group
        source.mkdir(parents=True, exist_ok=True)
        command += ["--mount", "type=bind,src=" + str(source) + ",dst=/datasets/" + group + ",readonly"]
    command += ["--env", "PYTHONDONTWRITEBYTECODE=1", "--env", "PYTHONPATH=/reference",
                # Large temporary files belong on disk in the task folder, not in the small
                # in-memory /tmp, which counts against the container's memory limit.
                "--env", "TMPDIR=/work/" + SCRATCH, "--env", "MPLBACKEND=Agg",
                "--env", "MPLCONFIGDIR=/tmp/matplotlib",
                "--env", "YG_CPUS=" + str(config["resources"]["cpus"]),
                "--env", "YG_MEMORY=" + str(config["resources"]["memory"]),
                config["images"]["science"], interpreters[runtime]]
    if runtime == "snakemake":
        command += ["-s", "/work/" + script.relative_to(Path(work).resolve()).as_posix(),
                    "--cores", str(config["resources"]["cpus"])]
    else:
        command += ["/work/" + script.relative_to(Path(work).resolve()).as_posix()]
    command += args
    return command


def mounted_groups(validation_open):
    return ["metadata", "reference", "discovery"] + (["validation", "exploratory"] if validation_open else [])


def execute(command, timeout, log_prefix):
    prefix = Path(log_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    name = command[command.index("--name") + 1]
    try:
        with prefix.with_suffix(".stdout").open("w") as stdout, prefix.with_suffix(".stderr").open("w") as stderr:
            proc = subprocess.run(command, stdout=stdout, stderr=stderr, stdin=subprocess.DEVNULL,
                                  timeout=timeout, check=False)
        return proc.returncode
    except BaseException:
        try:
            subprocess.run(["docker", "rm", "-f", name], capture_output=True, timeout=20, check=False)
        except (OSError, subprocess.TimeoutExpired):
            pass
        raise
