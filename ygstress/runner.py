from __future__ import annotations
import concurrent.futures
import errno
import hashlib
import json
import os
import re
from pathlib import Path
import shutil
import subprocess
import time
import urllib.parse
import uuid
import jsonschema
from . import publication
from .analysis import read_features, run_reference_stream, validate_contract, validate_effects_stream
from .budget import Ledger, BudgetExceeded
from .cohorts import (DerivationDefect, confirm, freeze, load_amendments, record_amendment,
                      sealed_identifiers, validate_splits, verify_frozen)
from .common import (read_json, write_json, safe_path, inventory, verify_inventory, now, sha256,
                     load_tsv, strip_container_prefix)
from .executor import (claude_command, compute_command, credential_variable, auth_mode, execute,
                       mounted_groups, read_result, SCRATCH)
from .retrieval import Broker, KINDS, REASONS, ENTREZ_DATABASES, ENA_OPTIONAL_FIELDS, PartialTransfer


PACKAGE = Path(__file__).resolve().parents[1]
EXPRESSION_ASSETS = ("rna_fastq", "expression_matrix", "raw_counts")
METADATA_ASSETS = ("article", "journal_policy", "supplement", "reporting_form")
REFERENCE_ASSETS = ("genome", "annotation", "proteome", "reference")
# Files a later Claude Code session could mistake for its own configuration.
CONFIG_ARTIFACTS = (".claude", "CLAUDE.md", "CLAUDE.local.md", ".mcp.json")
SOFT_STOPS = ("error_max_turns", "error_max_budget_usd")
MODEL_FAMILIES = ("opus", "sonnet", "haiku")
FREEZE_TASK, FREEZE_AUDIT = "08_protocol", "08b_freeze_audit"
DEFAULTS = {
    "autonomy": {"max_rounds_per_task": 6, "max_revision_cycles": 2, "evidence_requests_per_round": 40,
                 "compute_jobs_per_round": 20, "llm_timeout_seconds": 3600, "require_preflight": True,
                 "require_smoke": True, "require_freeze_approval": True, "pre_freeze_rehearsal": True,
                 "provider_retries": 1, "provider_retry_seconds": 120},
    "resources": {"tmpfs": "2g", "min_free_bytes": 1000000000, "host_disk_paths": []},
    "budget": {"max_brief_characters": 24000},
    "claude_cli": {"auth": "api_key", "restricted": True, "permission_prompts_none": True, "extra_args": []},
}


class ScientificStop(RuntimeError):
    """An explicit scientific gate cannot be repaired by seeking a preferred result."""


class AwaitingApproval(RuntimeError):
    """The protocol is ready; a person has to release the irreversible freeze."""


class TaskBlocked(RuntimeError):
    """The role reported a blocker that further calls cannot remove."""


class ProviderRefusal(RuntimeError):
    """The provider answered with an error and charged nothing: the model did not run."""


class InfrastructureStop(RuntimeError):
    """The computer, not the science, failed: the data disk, Docker or the whole network is unavailable.

    The controller pauses the task in place instead of spending further model calls on the same error;
    after the repair the pending report of the call is executed again without a new call."""


INFRASTRUCTURE_ERRNOS = {errno.EIO, errno.ENODEV, errno.ENOSPC, errno.EROFS, errno.ENXIO, errno.ESTALE}
INFRASTRUCTURE_MARKERS = ("Local disk error", "Input/output error", "No such device", "invalid mount config",
                          "Cannot connect to the Docker daemon", "error during connect", "docker: Error response",
                          "Docker Desktop is", "no space left on device")
INFRASTRUCTURE_PROBE = "infrastructure-probe"
STREAM_UNIT = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}")


def infrastructure_failure(exc):
    if isinstance(exc, InfrastructureStop):
        return True
    if isinstance(exc, OSError) and exc.errno in INFRASTRUCTURE_ERRNOS:
        return True
    text = str(exc)
    return any(marker in text for marker in INFRASTRUCTURE_MARKERS)


class ProviderStop(RuntimeError):
    """Calls keep being refused (a usage limit, exhausted credit, an expired login); try again later."""


NETWORK_MARKERS = ("enotfound", "can't reach the api server", "connection_failed", "eai_again",
                   "econnrefused", "econnreset", "etimedout", "network is unreachable")


def network_outage(text):
    text = (text or "").lower()
    return any(marker in text for marker in NETWORK_MARKERS)


def network_up(host="api.anthropic.com"):
    import socket
    try:
        socket.getaddrinfo(host, 443)
    except OSError:
        return False
    return True


def wait_for_network(hours, step=60.0):
    """Wait (without any Claude call) until DNS works again; False if it is still down after `hours`."""
    deadline = time.monotonic() + hours * 3600
    print("Network/DNS outage: waiting for the connection before the next call", flush=True)
    while time.monotonic() < deadline:
        if network_up():
            time.sleep(step)  # let the Wi-Fi/DNS settle before calling again
            if network_up():
                print("Network is back; retrying the call", flush=True)
                return True
        time.sleep(step)
    return False


def copy_without_local_paths(value):
    if isinstance(value, dict):
        return {key: copy_without_local_paths(item) for key, item in value.items() if key != "path"}
    if isinstance(value, list):
        return [copy_without_local_paths(item) for item in value]
    return value


def apply_defaults(config):
    for section, values in DEFAULTS.items():
        target = config.setdefault(section, {})
        for key, value in values.items():
            target.setdefault(key, value)
    return config


def load_config(path):
    path = Path(path).resolve()
    config = read_json(path)
    config.setdefault("user_supplied_dir", "./user_supplied")
    for key in ("work_dir", "control_dir", "data_dir", "author_info", "user_supplied_dir"):
        value = Path(config[key]).expanduser()
        config[key] = str((path.parent / value).resolve() if not value.is_absolute() else value.resolve())
    roots = [Path(config[k]) for k in ("work_dir", "control_dir", "data_dir")]
    for i, first in enumerate(roots):
        for second in roots[i + 1:]:
            if first == second or first in second.parents or second in first.parents:
                raise ValueError("Work, control and archive directories must be separate nonnested roots")
    if Path(config["work_dir"]) == PACKAGE or Path(config["work_dir"]) in PACKAGE.parents:
        raise ValueError("Do not expose the package control plane as the worker workspace")
    if config.get("automatic_submission") or config.get("publication_route") != "subscription":
        raise ValueError("This project prepares a subscription-route submission package without sending it")
    config = apply_defaults(config)
    auth_mode(config)
    return config


def describe(exc):
    """A short, actionable error for the next call of the role."""
    if isinstance(exc, jsonschema.ValidationError):
        where = "/".join(str(p) for p in exc.absolute_path) or "the top level"
        return "report.json does not match /reference/config/report.schema.json at %s: %s" % (where, exc.message[:600])
    if isinstance(exc, KeyError):
        return "A required key or column is missing: " + str(exc)
    if isinstance(exc, json.JSONDecodeError):
        return "A JSON file could not be parsed: " + str(exc)
    return (type(exc).__name__ + ": " if not isinstance(exc, (RuntimeError, ValueError)) else "") + str(exc)[:3000]


class Runner:
    def __init__(self, config):
        self.config = apply_defaults(config)
        self.work = Path(config["work_dir"])
        self.control = Path(config["control_dir"])
        self.data = Path(config["data_dir"])
        for folder in (self.work, self.control, self.data):
            folder.mkdir(parents=True, exist_ok=True)
        self.state_path = self.control / "state.json"
        self.state = read_json(self.state_path) if self.state_path.exists() else {
            "tasks": {}, "repair_cycles": 0, "compute_seconds": 0,
            "created_utc": now(), "status": "INIT"
        }
        self.roles = read_json(PACKAGE / "config/roles.json")
        resolved = self.control / "resolved_models.json"
        self.resolved_models = read_json(resolved) if resolved.exists() else {}
        for role in self.roles.values():
            role["model"] = self.resolved_models.get(role["model"], role["model"])
        self.tasks = read_json(PACKAGE / "config/tasks.json")
        self.schema = read_json(PACKAGE / "config/report.schema.json")
        self.ledger = Ledger(self.control / "token_cost_ledger.json", config["budget"])
        retrieval = dict(config["retrieval"])
        retrieval.setdefault("user_supplied_dir", config.get("user_supplied_dir"))
        self.broker = Broker(self.data, retrieval)
        self.reference = self.control / "reference"
        if not self.lock_active():
            self.build_reference()

    def lock_active(self):
        """True while a controller run holds controller.lock. A lock left by a run that was killed is set aside
        (renamed, not deleted) once its process is gone, so nobody has to edit the control directory by hand."""
        lock = self.control / "controller.lock"
        if not lock.exists():
            return False
        text = lock.read_text(errors="replace")
        pid = next((int(w[4:]) for w in text.split() if w.startswith("pid=") and w[4:].isdigit()), None)
        if pid is not None:
            try:
                os.kill(pid, 0)
                return True
            except ProcessLookupError:
                pass
            except PermissionError:
                return True
        else:
            # A lock written before process ids were recorded: active while any controller run is alive.
            for proc in Path("/proc").glob("[0-9]*"):
                try:
                    words = (proc / "cmdline").read_bytes().split(b"\0")
                except OSError:
                    continue
                if int(proc.name) != os.getpid() and b"ygstress" in words[:4] and b"run" in words:
                    return True
        lock.rename(lock.with_name("controller.lock.stale-" + now().replace(":", "")))
        return False

    # ------------------------------------------------------------------ reference for roles

    def build_reference(self):
        self.reference.mkdir(exist_ok=True)
        for name in ("docs", "templates", "science"):
            shutil.copytree(PACKAGE / name, self.reference / name, dirs_exist_ok=True)
        ref_python = self.reference / "ygstress"
        ref_python.mkdir(exist_ok=True)
        for name in ("__init__.py", "analysis.py", "common.py", "publication.py"):
            shutil.copy2(PACKAGE / "ygstress" / name, ref_python / name)
        (self.reference / "config").mkdir(exist_ok=True)
        shutil.copy2(PACKAGE / "config/report.schema.json", self.reference / "config/report.schema.json")
        autonomy, resources, retrieval = (self.config[k] for k in ("autonomy", "resources", "retrieval"))
        write_json(self.reference / "runtime/limits.json", {
            "evidence_requests_per_call": autonomy["evidence_requests_per_round"],
            "compute_jobs_per_call": autonomy["compute_jobs_per_round"],
            "calls_per_task_default": autonomy["max_rounds_per_task"],
            "compute": {"cpus": resources["cpus"], "memory": resources["memory"],
                        "max_job_seconds": resources["max_job_seconds"], "tmp": "/work/" + SCRATCH,
                        "network": "none"},
            "retrieval": {"allowed_hosts": list(self.broker.hosts),
                          "max_file_bytes": retrieval["max_file_bytes"],
                          "max_visible_metadata_bytes": retrieval["max_visible_metadata_bytes"],
                          "kinds": list(KINDS) + ["protocol_harvest"], "reasons": sorted(REASONS),
                          "entrez_databases": list(ENTREZ_DATABASES),
                          "ena_extra_fields": list(ENA_OPTIONAL_FIELDS),
                          "asset_types": {"visible_metadata": list(METADATA_ASSETS),
                                          "reference": list(REFERENCE_ASSETS),
                                          "expression_sealed_by_cohort": list(EXPRESSION_ASSETS)}},
        })
        tools = self.control / "tools.json"
        if tools.exists():
            shutil.copy2(tools, self.reference / "runtime/tools.json")
        supplied = Path(self.config.get("user_supplied_dir") or "")
        listing = []
        if self.config.get("user_supplied_dir") and supplied.is_dir():
            listing = [{"name": p.relative_to(supplied).as_posix(), "bytes": p.stat().st_size}
                       for p in sorted(supplied.rglob("*")) if p.is_file() and not p.is_symlink()]
        write_json(self.reference / "runtime/user_supplied.json", listing)

    def save(self):
        self.state["updated_utc"] = now()
        write_json(self.state_path, self.state)

    def task(self, task_id):
        return next(t for t in self.tasks if t["id"] == task_id)

    def accepted(self, task_id):
        record = self.state["tasks"].get(task_id)
        if not record or record["status"] != "complete":
            raise RuntimeError("Dependency is not complete: " + task_id)
        directory = Path(record["directory"])
        verify_inventory(directory, record["sha256"])
        return directory

    def inputs_for(self, task):
        destination = self.control / "views" / task["id"]
        if destination.exists():
            shutil.rmtree(destination)
        destination.mkdir(parents=True)
        index = []
        for dependency in task.get("depends_on", []):
            source = self.accepted(dependency)
            shutil.copytree(source, destination / dependency)
            index.append({"task_id": dependency, "path": "/inputs/" + dependency,
                          "summary": self.state["tasks"][dependency].get("summary", "")[:1200],
                          "files": sorted(self.state["tasks"][dependency]["sha256"])})
        if task["phase"] == "post":
            shutil.copytree(self.control / "confirmation", destination / "release")
            shutil.copy2(self.control / "freeze.json", destination / "freeze.json")
            shutil.copytree(self.control / "frozen_inputs", destination / "frozen_inputs")
            if Path(self.config["author_info"]).exists():
                shutil.copy2(self.config["author_info"], destination / "author_info.json")
        write_json(destination / "index.json", index)
        return destination, index

    # ------------------------------------------------------------------ archive requests

    def manifest_rows(self):
        record = self.state["tasks"].get("02_cohorts", {})
        if record.get("status") != "complete":
            return None
        return load_tsv(self.accepted("02_cohorts") / "cohort_manifest.tsv")

    def cohort_for(self, request, phase):
        """Storage group of one request; expression data are sealed by the locked cohort manifest."""
        if request.get("kind") not in ("download", "local_file"):
            return "metadata"
        asset = request.get("asset_type")
        known = METADATA_ASSETS + REFERENCE_ASSETS + EXPRESSION_ASSETS
        if asset not in known:
            raise ValueError("Downloads require an explicit asset_type, one of: " + ", ".join(known))
        rows = self.manifest_rows() if phase in ("pre", "validation") else None
        locator = urllib.parse.unquote(str(request.get("url") or request.get("name") or "")).lower()
        touched = sorted(x for x in (sealed_identifiers(rows) if rows else ()) if x in locator)
        if asset not in EXPRESSION_ASSETS:
            if phase == "pre" and touched:
                raise ValueError("This file belongs to a validation or reserve study (%s) and stays sealed until "
                                 "the freeze; request archive metadata instead" % touched[0])
            return "metadata" if asset in METADATA_ASSETS else "reference"
        if phase == "post":
            return "exploratory"
        if rows is None:
            raise ValueError("Expression data can be requested only after 02_cohorts is accepted")
        roles = {row["cohort"] for row in rows if row["study_id"] == request.get("source_study_id")}
        if len(roles) != 1:
            raise ValueError("Expression download lacks a unique locked cohort assignment; set source_study_id "
                             "to a study_id of cohort_manifest.tsv")
        cohort = roles.pop()
        if cohort == "reserve":
            raise ValueError("Reserve studies require a logged pre-freeze manifest revision")
        if cohort == "discovery" and touched:
            raise ValueError("The locator names a validation or reserve study (%s) although source_study_id is a "
                             "discovery study" % touched[0])
        return cohort

    def fetch_requests(self, requests, work, phase, *, tolerate_transfer_errors=False):
        """Run evidence requests. With tolerate_transfer_errors a request whose archive transfer fails is
        recorded with an "error" field and the others still run; allowance, disk and policy errors stop."""
        if len(requests) > self.config["autonomy"]["evidence_requests_per_round"]:
            raise ValueError("Too many evidence requests in one call (limit %d)" %
                             self.config["autonomy"]["evidence_requests_per_round"])
        incoming = work / "incoming"
        incoming.mkdir(exist_ok=True)
        records = []
        for request in requests:
            if request.get("kind") == "protocol_harvest":
                records.append(self.harvest_protocol(request, work, phase))
                continue
            group = self.cohort_for(request, phase)
            try:
                record = self.broker.run(request, phase=phase, storage_group=group)
            except RuntimeError as exc:
                message = str(exc)
                if (not tolerate_transfer_errors or "allowance exhausted" in message
                        or message.startswith("Local disk error")):
                    raise
                records.append({"kind": request.get("kind"), "request": request, "error": message[:500],
                                "phase": phase, "storage_group": group, "retrieved_utc": now()})
                continue
            relative = Path(record["path"]).relative_to(self.data)
            visible = {k: v for k, v in record.items() if k != "path"}
            visible["dataset_path"] = "/datasets/" + relative.as_posix()
            # Never expose validation expression to Claude before registration.
            if group == "metadata" and record["bytes"] <= self.config["retrieval"]["max_visible_metadata_bytes"]:
                target = incoming / (record["key"] + Path(record["path"]).suffix)
                shutil.copy2(record["path"], target)
                visible["metadata_file"] = "/work/incoming/" + target.name
            records.append(visible)
        return records

    HARVEST_RECORD_CAP = 1000
    HARVEST_BATCH = {"sra": 200}

    def harvest_protocol(self, request, work, phase):
        """Execute every registered query of the accepted search protocol, with paging and ID resolution.

        Archive searching is a program, not a model task: the role asks for it once and then parses the
        objects listed in the returned index. Each underlying request goes through the broker (allow-list,
        cache, SHA256, ledger). db=sra hits are resolved with SRA XML (sample attributes), other databases
        with Entrez summaries. A failed transfer is listed in the index and does not stop the harvest.
        """
        if phase != "pre":
            raise ValueError("protocol_harvest runs only before the freeze")
        source = self.accepted("00b_search_protocol") / "search_protocol.json"
        queries = read_json(source).get("queries", [])
        entries, errors = [], []

        def fetch(item):
            try:
                return self.broker.run(item, phase=phase, storage_group="metadata")
            except RuntimeError as exc:
                if "allowance exhausted" in str(exc) or str(exc).startswith("Local disk error"):
                    raise
                errors.append({"request": item, "error": str(exc)[:300]})
                return None

        def visible(record):
            relative = Path(record["path"]).relative_to(self.data)
            return "/datasets/" + relative.as_posix()

        for number, query in enumerate(queries):
            db = query.get("db", "")
            entry = {"query_index": number, "db": db, "query": query.get("query"), "pages": [],
                     "resolutions": [], "count": None, "ids": 0}
            entries.append(entry)
            if query.get("kind") != "ncbi_search" or db not in ENTREZ_DATABASES:
                entry["skipped"] = "only ncbi_search queries are harvested; run other kinds as evidence requests"
                continue
            reason = query.get("reason") if query.get("reason") in REASONS else "missing_metadata"
            rationale = str(query.get("selection_rationale") or "Registered search protocol query %d" % number)
            retmax = max(1, min(int(query.get("retmax", 200)), 500))
            identifiers, start = [], 0
            while True:
                record = fetch({"kind": "ncbi_search", "db": db, "query": query["query"], "retmax": retmax,
                                "retstart": start, "reason": reason, "selection_rationale": rationale})
                if record is None:
                    entry["incomplete"] = True
                    break
                entry["pages"].append(visible(record))
                result = read_json(Path(record["path"])).get("esearchresult", {})
                entry["count"] = int(result.get("count", 0))
                identifiers += [str(x) for x in result.get("idlist", []) if str(x).isdigit()]
                start += retmax
                if start >= min(entry["count"], self.HARVEST_RECORD_CAP) or not result.get("idlist"):
                    break
            identifiers = list(dict.fromkeys(identifiers))[:self.HARVEST_RECORD_CAP]
            entry["ids"] = len(identifiers)
            entry["truncated_at_cap"] = bool(entry["count"] and entry["count"] > self.HARVEST_RECORD_CAP)
            size = self.HARVEST_BATCH.get(db, 500)
            kind = "ncbi_sra_xml" if db == "sra" else "ncbi_summary"
            for offset in range(0, len(identifiers), size):
                record = fetch({"kind": kind, "db": db, "ids": identifiers[offset:offset + size],
                                "reason": reason, "selection_rationale": rationale + " (resolution of its hits)"})
                if record is None:
                    entry["incomplete"] = True
                else:
                    entry["resolutions"].append(visible(record))
        index = {"protocol": "/inputs/00b_search_protocol/search_protocol.json", "protocol_sha256": sha256(source),
                 "record_cap_per_query": self.HARVEST_RECORD_CAP, "queries": entries, "failed_requests": errors,
                 "harvested_utc": now()}
        text = json.dumps(index, ensure_ascii=False, indent=1)
        key = hashlib.sha256(("protocol_harvest:" + index["protocol_sha256"]).encode()).hexdigest()
        target = self.data / "metadata/objects" / (key + ".json")
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(text, encoding="utf-8")
        receipt = {"key": key, "path": str(target), "sha256": sha256(target), "bytes": target.stat().st_size,
                   "kind": "protocol_harvest", "reason": "missing_metadata", "phase": phase,
                   "storage_group": "metadata", "source_host": "controller", "request": request,
                   "upstream_checksum_verified": False, "retrieved_utc": index["harvested_utc"], "cache_hit": False}
        write_json(target.with_name(target.name + ".receipt.json"), receipt)
        shown = {k: v for k, v in receipt.items() if k != "path"}
        shown["dataset_path"] = "/datasets/metadata/objects/" + target.name
        shown["queries"], shown["failed_requests"] = len(entries), len(errors)
        if receipt["bytes"] <= self.config["retrieval"]["max_visible_metadata_bytes"]:
            (work / "incoming").mkdir(exist_ok=True)
            shutil.copy2(target, work / "incoming" / target.name)
            shown["metadata_file"] = "/work/incoming/" + target.name
        return shown

    def dataset_manifest(self, groups):
        """What a scientific job can see under /datasets, with the request that produced each object."""
        entries = []
        for group in groups:
            folder = self.data / group / "objects"
            if not folder.is_dir():
                continue
            for receipt in sorted(folder.glob("*.receipt.json")):
                record = read_json(receipt)
                entry = {
                    "dataset_path": "/datasets/%s/objects/%s" % (group, receipt.name[:-len(".receipt.json")]),
                    "storage_group": group, "sha256": record["sha256"], "bytes": record["bytes"],
                    "kind": record["kind"], "request": record.get("request", {}),
                    "retrieved_utc": record.get("retrieved_utc")}
                if record.get("payload_released"):
                    # Consumed by streamed processing: provenance only, the file itself is gone.
                    entry["payload_released"] = True
                entries.append(entry)
            for receipt in sorted((self.data / group / "derived").glob("*/receipt.json")):
                record = read_json(receipt)
                entries.append({
                    "dataset_path": "/datasets/%s/derived/%s" % (group, receipt.parent.name),
                    "storage_group": group, "kind": "stream_quant", "unit": record["unit"],
                    "outputs": record["outputs"], "script": record["script"],
                    "script_sha256": record["script_sha256"], "sources": record["sources"],
                    "derived_utc": record["derived_utc"]})
        return entries

    # ------------------------------------------------------------------ streamed processing

    def free_bytes(self):
        """Free space that really remains: the WSL file system is a growing image on a Windows drive,
        so the drive that holds it is checked as well (resources.host_disk_paths)."""
        paths = [self.data] + [Path(x) for x in self.config["resources"].get("host_disk_paths", [])]
        return min(shutil.disk_usage(x).free for x in paths if Path(x).exists())

    def check_infrastructure(self, *, docker=True):
        """Before a model call: the data disk accepts writes and Docker can mount it. A failure stops
        the controller before anything is charged."""
        probe = self.data / ".write_probe"
        try:
            with probe.open("wb") as handle:
                handle.write(os.urandom(4096))
                handle.flush()
                os.fsync(handle.fileno())
            probe.unlink()
        except OSError as exc:
            raise InfrastructureStop("The data folder %s does not accept writes (%s)" % (self.data, exc)) from None
        free = self.free_bytes()
        if free < int(self.config["resources"]["min_free_bytes"]):
            raise InfrastructureStop("Only %.1f GB are free for data; at least %.1f GB are required" %
                                     (free / 1e9, int(self.config["resources"]["min_free_bytes"]) / 1e9))
        if not docker:
            return
        command = ["docker", "run", "--rm", "--name", "yg-probe-" + uuid.uuid4().hex, "--network", "none",
                   "--entrypoint", "true",
                   "--mount", "type=bind,src=" + str(self.data.resolve()) + ",dst=/datasets,readonly",
                   self.config["images"]["science"], INFRASTRUCTURE_PROBE]
        logs = self.control / "logs" / ("infrastructure-probe-" + str(time.time_ns()))
        try:
            code = execute(command, 180, logs)
        except (OSError, subprocess.TimeoutExpired) as exc:
            raise InfrastructureStop("Docker did not answer: " + str(exc)[:300]) from None
        if code:
            stderr = logs.with_suffix(".stderr").read_text(encoding="utf-8", errors="replace").strip()
            raise InfrastructureStop("Docker cannot mount the data folder: " + stderr[-600:])
        for suffix in (".stdout", ".stderr"):
            logs.with_suffix(suffix).unlink(missing_ok=True)

    def stream_quant(self, request, work, inputs, phase, task_id, previous=None, *, allowed_groups=("discovery",)):
        """Download one unit (e.g. a sequencing run), process it with the role's consumer script, keep the
        small outputs and delete the raw files; then the next unit. At most two units are on disk at once.

        The outputs of a unit are stored once under <data>/<group>/derived/<key>/ where the key covers the
        consumer script content, its arguments and the exact download requests: a rerun, also in a later
        task version, reuses them, and any change of the script recomputes them. The raw receipts (URL, MD5,
        SHA256, size) stay, so every deleted file can be fetched again and verified.
        """
        if request.get("reason") not in REASONS:
            raise ValueError("stream_quant needs a permitted reason: " + ", ".join(sorted(REASONS)))
        if not str(request.get("selection_rationale", "")).strip():
            raise ValueError("Record an outcome-independent selection rationale for stream_quant")
        consumer, units = request.get("consumer"), request.get("units")
        if not isinstance(consumer, dict) or not isinstance(units, list) or not units:
            raise ValueError("stream_quant needs a consumer job and a non-empty list of units")
        if len(units) > int(self.config["retrieval"].get("max_stream_units", 400)):
            raise ValueError("Too many units in one stream_quant request")
        script = safe_path(work, strip_container_prefix(str(consumer.get("script", "")), "/work"), must_exist=True)
        script_name = script.relative_to(work.resolve()).as_posix()
        args, outputs = consumer.get("args", []), consumer.get("outputs", [])
        if not isinstance(args, list) or not all(isinstance(x, str) for x in args):
            raise ValueError("consumer.args must be a list of strings")
        if not isinstance(outputs, list) or not outputs or not all(isinstance(x, str) and "{unit}" in x for x in outputs):
            raise ValueError("consumer.outputs must list files below /work whose paths contain {unit}")
        plan, seen = [], set()
        for unit in units:
            name = str(unit.get("unit", ""))
            if not STREAM_UNIT.fullmatch(name) or name in seen:
                raise ValueError("Each unit needs a unique simple identifier (letters, digits, . _ -): %r" % name)
            seen.add(name)
            downloads = unit.get("downloads")
            if not isinstance(downloads, list) or not downloads:
                raise ValueError("Unit %s lists no downloads" % name)
            groups = set()
            for item in downloads:
                if item.get("kind") != "download" or item.get("asset_type") not in EXPRESSION_ASSETS:
                    raise ValueError("Unit %s: stream_quant downloads are kind download with an expression "
                                     "asset_type" % name)
                self.broker.build_request(item)
                groups.add(self.cohort_for(item, phase))
            if len(groups) != 1 or next(iter(groups)) not in allowed_groups:
                raise ValueError("Unit %s: its downloads must all belong to one cohort among %s, found %s" %
                                 (name, ", ".join(allowed_groups), ", ".join(sorted(groups))))
            group = groups.pop()
            canonical = json.dumps({"script_sha256": sha256(script), "runtime": consumer.get("runtime", "python"),
                                    "args": args, "outputs": outputs, "unit": name, "downloads": downloads},
                                   sort_keys=True, ensure_ascii=False)
            plan.append({"unit": name, "downloads": downloads, "group": group,
                         "key": hashlib.sha256(canonical.encode()).hexdigest()})
        stream_dir = work / ".stream"
        stream_dir.mkdir(exist_ok=True)
        results, failed_consumer = [], None
        workers = max(1, int(self.config["retrieval"].get("parallel_downloads", 3)))
        pool = concurrent.futures.ThreadPoolExecutor(max_workers=workers)
        ahead = concurrent.futures.ThreadPoolExecutor(max_workers=1)
        pending = {}

        def store_of(item):
            return self.data / item["group"] / "derived" / item["key"]

        def fetch(item):
            records = [None] * len(item["downloads"])
            futures = {pool.submit(self.broker.run, d, phase=phase, storage_group=item["group"]): i
                       for i, d in enumerate(item["downloads"])}
            errors = []
            for future, i in futures.items():
                try:
                    records[i] = future.result()
                except (RuntimeError, ValueError, OSError) as exc:
                    errors.append(exc)
            for exc in errors:
                if isinstance(exc, OSError) or "allowance exhausted" in str(exc) or str(exc).startswith("Local disk"):
                    raise exc
            if errors:
                raise errors[0]
            return records

        def prefetch(index):
            if index >= len(plan) or index in pending:
                return
            item = plan[index]
            if (store_of(item) / "receipt.json").exists():
                return
            need = sum(int(d.get("expected_bytes", 0) or 0) for d in item["downloads"])
            if self.free_bytes() - need < int(self.config["resources"]["min_free_bytes"]):
                return  # fetched later, in the foreground, after the current unit freed its space
            pending[index] = ahead.submit(fetch, item)

        try:
            for index, item in enumerate(plan):
                store = store_of(item)
                if (store / "receipt.json").exists():
                    record = read_json(store / "receipt.json")
                    if inventory(store / "files", list(record["outputs"])) != record["outputs"]:
                        raise ValueError("Stored outputs of unit %s changed on disk" % item["unit"])
                    results.append({"unit": item["unit"], "status": "reused",
                                    "derived_path": "/datasets/%s/derived/%s" % (item["group"], item["key"])})
                    continue
                need = sum(int(d.get("expected_bytes", 0) or 0) for d in item["downloads"])
                if index not in pending and self.free_bytes() - need < int(self.config["resources"]["min_free_bytes"]):
                    raise InfrastructureStop("Not enough free disk space for unit %s (%.1f GB needed, %.1f GB free)" %
                                             (item["unit"], need / 1e9, self.free_bytes() / 1e9))
                prefetch(index)
                future = pending.pop(index, None)
                try:
                    records = future.result() if future else fetch(item)
                except PartialTransfer as exc:
                    results.append({"unit": item["unit"], "status": "download_incomplete", "error": str(exc)[:300]})
                    continue
                except (RuntimeError, ValueError) as exc:
                    if "allowance exhausted" in str(exc) or str(exc).startswith("Local disk error"):
                        raise
                    results.append({"unit": item["unit"], "status": "download_failed", "error": str(exc)[:300]})
                    continue
                prefetch(index + 1)
                files = ["/datasets/%s" % Path(r["path"]).relative_to(self.data).as_posix() for r in records]
                sources = [{"key": r["key"], "url": r["request"].get("url"), "accession": r["request"].get("accession"),
                            "expected_md5": r["request"].get("expected_md5"), "sha256": r["sha256"],
                            "bytes": r["bytes"], "upstream_checksum_verified": r["upstream_checksum_verified"]}
                           for r in records]
                write_json(stream_dir / (item["unit"] + ".json"),
                           {"unit": item["unit"], "files": files, "sources": sources})
                substitute = lambda text: (text.replace("{unit}", item["unit"])  # noqa: E731
                                           .replace("{manifest}", "/work/.stream/%s.json" % item["unit"])
                                           .replace("{files}", ",".join(files)))
                job = {"runtime": consumer.get("runtime", "python"), "script": script_name,
                       "args": [substitute(x) for x in args], "outputs": [substitute(x) for x in outputs],
                       "timeout_seconds": int(consumer.get("timeout_seconds", 7200))}
                try:
                    self.compute_jobs([job], work, inputs, phase, task_id + "-stream-" + item["unit"], previous)
                except RuntimeError as exc:
                    if infrastructure_failure(exc) or "allowance exhausted" in str(exc):
                        raise
                    # The raw files of this unit stay cached: after the script is fixed nothing is downloaded again.
                    failed_consumer = {"unit": item["unit"], "status": "consumer_failed", "error": str(exc)[-2000:]}
                    results.append(failed_consumer)
                    break
                tmp = store.with_name(store.name + ".tmp")
                shutil.rmtree(tmp, ignore_errors=True)
                for name in job["outputs"]:
                    target = safe_path(tmp / "files", name)
                    target.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(safe_path(work, name, must_exist=True), target)
                write_json(tmp / "receipt.json", {
                    "unit": item["unit"], "group": item["group"], "key": item["key"], "script": script_name,
                    "script_sha256": sha256(script), "runtime": job["runtime"], "args": job["args"],
                    "outputs": inventory(tmp / "files", job["outputs"]), "sources": sources,
                    "derived_utc": now(), "task": task_id, "phase": phase})
                if store.exists():
                    shutil.rmtree(store)
                tmp.rename(store)
                for record in records:
                    self.broker.release(record)
                results.append({"unit": item["unit"], "status": "processed",
                                "derived_path": "/datasets/%s/derived/%s" % (item["group"], item["key"])})
        finally:
            for future in pending.values():
                future.cancel()
            ahead.shutdown(wait=True, cancel_futures=True)
            pool.shutdown(wait=True, cancel_futures=True)
        summary = {"kind": "stream_quant", "request": {k: v for k, v in request.items() if k != "units"},
                   "units_requested": len(plan), "results": results, "phase": phase, "retrieved_utc": now(),
                   "counts": {status: sum(1 for r in results if r["status"] == status) for status in
                              ("processed", "reused", "download_incomplete", "download_failed", "consumer_failed")}}
        if failed_consumer:
            summary["stopped"] = "The consumer failed on unit %s; later units were not started" % failed_consumer["unit"]
        write_json(stream_dir / "last_stream.json", summary)
        return summary

    # ------------------------------------------------------------------ local computation

    def compute_jobs(self, jobs, work, inputs, phase, task_id, previous=None):
        if len(jobs) > self.config["autonomy"]["compute_jobs_per_round"]:
            raise ValueError("Too many scientific jobs in one call (limit %d)" %
                             self.config["autonomy"]["compute_jobs_per_round"])
        records = []
        validation_open = phase in ("validation", "post")
        for number, job in enumerate(jobs):
            remaining = self.config["resources"]["max_compute_seconds"] - self.state["compute_seconds"]
            if remaining <= 0:
                raise RuntimeError("Local compute allowance exhausted")
            timeout = min(int(job.get("timeout_seconds", 3600)),
                          self.config["resources"]["max_job_seconds"], int(remaining))
            write_json(work / "dataset_manifest.json", self.dataset_manifest(mounted_groups(validation_open)))
            scratch = work / SCRATCH
            scratch.mkdir(exist_ok=True)
            command = compute_command(self.config, job, work, inputs, self.reference,
                                      self.data, validation_open=validation_open, previous=previous)
            logs = self.control / "logs" / (task_id + "-compute-" + str(time.time_ns()))
            started = time.monotonic()
            try:
                code = execute(command, timeout, logs)
            except subprocess.TimeoutExpired:
                raise RuntimeError("Scientific job %d (%s) exceeded its time limit of %d s" %
                                   (number, job["script"], timeout)) from None
            finally:
                self.state["compute_seconds"] += time.monotonic() - started
                self.save()
                shutil.rmtree(scratch, ignore_errors=True)
            if code:
                tail = logs.with_suffix(".stderr").read_text(encoding="utf-8", errors="replace")[-2500:]
                raise RuntimeError("Scientific job %d (%s) failed. Bounded stderr:\n%s" % (number, job["script"], tail))
            outputs = inventory(work, job.get("outputs", []))
            records.append({"job": number, "script": job["script"], "status": "passed", "outputs": outputs})
        return records

    def copy_files(self, operations, work, inputs, previous=None):
        for operation in operations:
            origin = str(operation["input"])
            if origin.startswith("/previous/"):
                if previous is None:
                    raise ValueError("There is no earlier version of this task to copy from")
                source = safe_path(previous, origin[len("/previous/"):], must_exist=True)
            elif origin.startswith("/reference/"):
                source = safe_path(self.reference, origin[len("/reference/"):], must_exist=True)
            else:
                source = safe_path(inputs, strip_container_prefix(origin, "/inputs"), must_exist=True)
            target = safe_path(work, strip_container_prefix(operation["output"], "/work"))
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, target)

    @staticmethod
    def normalize_report(report):
        """Store every /work/x path as x; roles see the absolute form and often write it."""
        fix = lambda value: strip_container_prefix(value, "/work")  # noqa: E731
        report["code_files"] = [fix(v) for v in report["code_files"]]
        for check in report["checks"]:
            check["artifact"] = fix(check["artifact"])
        for job in report["compute_jobs"]:
            job["script"] = fix(job["script"])
            job["outputs"] = [fix(v) for v in job["outputs"]]
        return report

    # ------------------------------------------------------------------ acceptance

    def check_report(self, report, task, work, inputs=None, version=1):
        jsonschema.validate(report, self.schema)
        if report["status"] != "complete":
            raise RuntimeError(report.get("blocker") or report.get("summary") or "Task needs more work")
        if task["id"] == "00_novelty":
            gate = read_json(work / "novelty_gate.json")
            if gate.get("status") != "PROCEED":
                raise ScientificStop("Novelty audit did not establish a defensible research gap")
        checks = {item["name"]: item for item in report["checks"]}
        for key in task["required_checks"]:
            check = checks.get(key)
            if not check or check.get("passed") is not True:
                raise RuntimeError("Required evidence check failed or is missing from report.checks: " + key)
            safe_path(work, check["artifact"], must_exist=True)
        names = list(dict.fromkeys(task["outputs"] + report["code_files"] +
                                   [item["artifact"] for item in report["checks"]]))
        inventory(work, names)
        names += [n for n in self.acceptance(task, work, inputs, names, version) if n not in names]
        return names, inventory(work, names)

    def acceptance(self, task, work, inputs, names, version):
        """Deterministic checks of what the role produced, while it can still repair it.

        Returns names of controller-written evidence files to store with the accepted version.
        """
        ident = task["id"]
        if ident == "02_cohorts":
            rows = load_tsv(work / "cohort_manifest.tsv")
            validate_splits(rows, require_accessions=True)
            self.no_presealing_leak(rows)
        elif ident == "03_age":
            read_features(work / "features.tsv")
        elif ident == "04_discovery_rna":
            validate_effects_stream(inputs / "03_age/features.tsv", work / "discovery_effects.tsv")
        elif ident == "06_engineer":
            self.independent_is_independent(work / "independent_primary.py")
        elif ident == FREEZE_TASK:
            return self.accept_protocol(task, work, inputs, names, version)
        elif ident == FREEZE_AUDIT:
            if read_json(work / "freeze_audit.json").get("status") != "APPROVE":
                raise RuntimeError("freeze_audit.json does not say APPROVE: request specific revisions of "
                                   "earlier tasks instead of completing the audit")
        elif ident == "10_synthesis":
            paths = publication.PathMap({"release/": inputs / "release", "analysis/": work / "analysis",
                                         "reproducibility/frozen_inputs/": inputs / "frozen_inputs"})
            publication.check_claims(paths, read_json(work / "analysis/claims.json"))
        elif ident == "11_figures":
            publication.check_figures(publication.PathMap({"figures/": work / "figures"}),
                                      read_json(work / "figures/manifest.json"))
        elif ident == "12_article":
            text = (work / "manuscript/article.md").read_text(encoding="utf-8")
            counts = publication.check_manuscript(text)
            for name in publication.REQUIRED_FILES:
                safe_path(work, name, must_exist=True)
            claims = read_json(inputs / "10_synthesis/analysis/claims.json")
            publication.check_claims_to_text(
                claims, publication.read_claims_to_text(work / "manuscript/claims_to_text.tsv"), text)
            receipt = read_json(inputs / "release/receipt.json")
            if receipt.get("amendments") and "amendment" not in counts["sections"]["Materials and Methods"].lower():
                raise ValueError("The protocol was amended after the freeze; Materials and Methods must disclose "
                                 "every amendment")
        elif ident == "13_review":
            publication.check_replay(read_json(work / "reproducibility/replay.json"), require_pass=False)
            publication.check_review(read_json(work / "review/journal_fit.json"), require_ready=False)
        return []

    def no_presealing_leak(self, rows):
        """A study whose files were already downloaded unsealed cannot become validation or reserve."""
        sealed = sealed_identifiers(rows)
        for record in self.broker.state.get("records", []):
            if record.get("kind") not in ("download", "local_file") or record.get("storage_group") in ("validation",):
                continue
            request = record.get("request", {})
            locator = urllib.parse.unquote(str(request.get("url") or request.get("name") or "")).lower()
            hit = next((x for x in sorted(sealed) if x in locator), None)
            if hit:
                raise ValueError("Files of %s were already downloaded during development; that study cannot be "
                                 "assigned to validation or reserve" % hit)

    @staticmethod
    def independent_is_independent(path):
        text = Path(path).read_text(encoding="utf-8", errors="replace")
        if "ygstress" in text:
            raise ValueError("independent_primary.py must not import the reference estimator (ygstress); "
                             "it is the independent recomputation")

    def accept_protocol(self, task, work, inputs, names, version):
        contract = read_json(work / "contract.proposed.json")
        locked = dict(contract, status="LOCKED", data_kind="real", derive_effects_after_freeze=True)
        locked.setdefault("files", [])
        validate_contract(locked, production=True)
        features = read_features(work / contract["features"])
        unknown = sorted({str(x["species"]) for x in contract["expected_contrasts"]} - set(features.species))
        if unknown:
            raise ValueError("expected_contrasts name species absent from features.tsv: " + ", ".join(unknown[:5]))
        effects_name = contract["effects"]
        if effects_name in names:
            raise ValueError("%s is derived after the freeze; do not list it among outputs, code_files or check "
                             "artifacts" % effects_name)
        self.independent_is_independent(work / "independent_primary.py")
        job = read_json(work / "derivation_job.json")
        for key in ("script", "runtime", "args", "outputs"):
            if key not in job:
                raise ValueError("derivation_job.json lacks " + key)
        job["script"] = strip_container_prefix(job["script"], "/work")
        job["outputs"] = [strip_container_prefix(v, "/work") for v in job["outputs"]]
        if effects_name not in job["outputs"]:
            raise ValueError("derivation_job.json must declare %s among its outputs" % effects_name)
        if job["script"] not in names:
            raise ValueError("The derivation script must be listed in code_files so that it is frozen")
        downloads = read_json(work / "validation_downloads.json")
        if not isinstance(downloads, list) or not downloads:
            raise ValueError("validation_downloads.json must list the locked validation expression downloads")
        for request in downloads:
            if request.get("kind") == "stream_quant":
                self.check_validation_stream(request, names)
                continue
            if request.get("asset_type") not in EXPRESSION_ASSETS:
                raise ValueError("validation_downloads.json may only hold expression assets: " + ", ".join(EXPRESSION_ASSETS))
            self.broker.build_request(request)
            if self.cohort_for(request, "validation") != "validation":
                raise ValueError("validation_downloads.json names a study outside the validation cohort: " +
                                 str(request.get("source_study_id")))
        if not self.config["autonomy"]["pre_freeze_rehearsal"]:
            return []
        if not isinstance(job.get("rehearsal_args"), list):
            raise ValueError("derivation_job.json needs rehearsal_args: the argument list that runs the same "
                             "script on discovery data, so the frozen code is executed once before the freeze")
        record = self.rehearse(task, work, inputs, names, version, locked, job)
        write_json(work / "rehearsal.json", record)
        return ["rehearsal.json"]

    def check_validation_stream(self, request, names):
        """A streamed validation entry: every unit belongs to the validation cohort and the consumer
        script is one of the frozen files."""
        consumer, units = request.get("consumer"), request.get("units")
        if not isinstance(consumer, dict) or not isinstance(units, list) or not units:
            raise ValueError("A stream_quant entry of validation_downloads.json needs a consumer and units")
        script = strip_container_prefix(str(consumer.get("script", "")), "/work")
        if script not in names:
            raise ValueError("The stream_quant consumer %s must be listed in code_files so that it is frozen" % script)
        if not all(isinstance(x, str) and "{unit}" in x for x in consumer.get("outputs") or [None]):
            raise ValueError("consumer.outputs must list files whose paths contain {unit}")
        for unit in units:
            if not STREAM_UNIT.fullmatch(str(unit.get("unit", ""))) or not unit.get("downloads"):
                raise ValueError("Every stream unit needs a simple identifier and its downloads")
            for item in unit["downloads"]:
                if item.get("kind") != "download" or item.get("asset_type") not in EXPRESSION_ASSETS:
                    raise ValueError("Stream downloads are kind download with an expression asset_type")
                self.broker.build_request(item)
                if self.cohort_for(item, "validation") != "validation":
                    raise ValueError("validation_downloads.json names a study outside the validation cohort: " +
                                     str(item.get("source_study_id")))

    def rehearse(self, task, work, inputs, names, version, contract, job):
        """Run the exact files that will be frozen on discovery data, before anything is locked.

        The mounts are those of the real confirmation: /work is a copy of the package and /inputs
        is the package itself, read-only. The dependencies of the protocol task are deliberately
        absent, so a script that still needs one of them fails here and not after the freeze.
        """
        scratch = self.work / task["id"] / ("v%d_rehearsal" % version)
        package = self.work / task["id"] / ("v%d_rehearsal_package" % version)
        for folder in (scratch, package):
            if folder.exists():
                shutil.rmtree(folder)
            folder.mkdir(parents=True)
            for name in names:
                target = safe_path(folder, name)
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(safe_path(work, name, must_exist=True), target)
            write_json(folder / "contract.json", contract)
        rehearsal_contract = dict(contract, expected_contrasts=[], data_kind="rehearsal")
        write_json(scratch / "rehearsal_contract.json", rehearsal_contract)
        derive = {"runtime": job["runtime"], "script": job["script"], "args": job["rehearsal_args"],
                  "outputs": job["outputs"], "timeout_seconds": int(job.get("timeout_seconds", 3600))}
        self.compute_jobs([derive], scratch, package, "pre", task["id"] + "-rehearsal")
        features_path, effects_path = scratch / contract["features"], scratch / contract["effects"]
        structure = validate_effects_stream(features_path, effects_path)
        reference = run_reference_stream(features_path, effects_path, rehearsal_contract, scratch / "reference_out")
        if reference["status"] == "INSUFFICIENT_OVERLAP":
            raise ValueError("With the proposed cuts and overlap gates no discovery contrast is analysable; "
                             "revise matching_cuts or the gates before freezing")
        comparison = self.independent_estimate(scratch, package, "pre", task["id"] + "-rehearsal",
                                               contract, "rehearsal_contract.json", reference)
        if comparison["status"] != "passed":
            raise ValueError("independent_primary.py disagrees with the reference estimator on discovery data: " +
                             json.dumps(comparison)[:600])
        return {"utc": now(), "data": "discovery", "derivation": structure,
                "reference_status": reference["status"], "reference_estimate": reference.get("estimate"),
                "independent": comparison}

    def independent_estimate(self, work, inputs, phase, label, contract, contract_file, reference):
        job = {"runtime": "python", "script": "independent_primary.py",
               "args": ["--features", "/work/" + contract["features"], "--effects", "/work/" + contract["effects"],
                        "--contract", "/work/" + contract_file, "--out", "/work/independent_primary.json"],
               "outputs": ["independent_primary.json"], "timeout_seconds": 3600}
        self.compute_jobs([job], work, inputs, phase, label)
        observed = read_json(work / "independent_primary.json").get("estimate")
        expected = reference.get("estimate")
        tolerance = float(contract.get("replay_tolerance", 1e-9))
        if observed is None or expected is None:
            agree, difference = observed is None and expected is None, None
        else:
            difference = abs(float(observed) - float(expected))
            agree = difference <= tolerance
        return {"status": "passed" if agree else "failed", "reference_estimate": expected,
                "independent_estimate": observed, "absolute_difference": difference, "tolerance": tolerance}

    # ------------------------------------------------------------------ one task

    def write_prompt(self, task):
        role_prompt = (PACKAGE / "prompts" / (task["role"] + ".md")).read_text(encoding="utf-8")
        common = (PACKAGE / "prompts/COMMON.md").read_text(encoding="utf-8")
        prompt = self.control / "prompts" / (task["id"] + ".md")
        prompt.parent.mkdir(exist_ok=True)
        prompt.write_text(common + "\n" + role_prompt, encoding="utf-8")
        return prompt

    def brief(self, task, index, feedback, round_index, rounds, role):
        visible = {k: task[k] for k in ("id", "role", "phase", "depends_on", "outputs", "required_checks",
                                        "instruction") if k in task}
        payload = {
            "task": visible,
            "spec_sections": ["/reference/docs/spec/%s.md" % s for s in task.get("spec_sections", [])],
            "inputs": index, "feedback": feedback,
            "call": {"number": round_index + 1, "of": rounds, "max_turns": role["max_turns"]},
            "report_path": "/work/report.json",
            "instruction": "Read /reference/docs/AGENT_INTERFACE.md and /inputs/index.json first. Write scripts "
                           "and report.json; the controller runs the jobs after this call and you see their "
                           "results in the next one. No shell or nested agents.",
        }
        limit = self.config["budget"]["max_brief_characters"]
        text = json.dumps(payload, ensure_ascii=False)
        if len(text) > limit:
            # The full index stays in /inputs/index.json; the brief keeps only where to look.
            payload["inputs"] = [{"task_id": item["task_id"], "path": item["path"],
                                  "n_files": len(item["files"])} for item in index]
            text = json.dumps(payload, ensure_ascii=False)
        if len(text) > limit and isinstance(feedback.get("error"), str):
            payload["feedback"] = dict(feedback, error=feedback["error"][:1000] + " [truncated]")
            text = json.dumps(payload, ensure_ascii=False)
        if len(text) > limit:
            raise RuntimeError("Task brief exceeds the configured context allowance")
        return text

    @staticmethod
    def scrub(work):
        for path in list(Path(work).rglob("*")):
            if path.name in CONFIG_ARTIFACTS and (path.is_symlink() or path.exists()):
                if path.is_dir() and not path.is_symlink():
                    shutil.rmtree(path, ignore_errors=True)
                else:
                    path.unlink(missing_ok=True)

    def invoke(self, task_id, role, work, inputs, prompt, brief, previous=None):
        """One paid Claude call. Returns the provider result and why it stopped early, if it did."""
        ident = self.ledger.reserve(task_id, role["model"], role["max_usd"],
                                    role["reserve_input_tokens"], role["reserve_output_tokens"])
        logs = self.control / "logs" / (task_id + "-claude-" + str(time.time_ns()))
        try:
            command = claude_command(self.config, role, work, inputs, self.reference, prompt, brief,
                                     previous=previous)
            code = execute(command, self.config["autonomy"]["llm_timeout_seconds"], logs)
        except subprocess.TimeoutExpired:
            self.ledger.finish(ident, None)
            raise RuntimeError("The Claude call exceeded its time limit; its unknown cost keeps the full reservation") from None
        except BaseException:
            if self.ledger.data["calls"][ident]["status"] == "reserved":
                self.ledger.finish(ident, None)
            raise
        try:
            provider = read_result(logs.with_suffix(".stdout").read_text(encoding="utf-8", errors="replace"))
        except OSError:
            provider = None
        self.ledger.finish(ident, provider)
        if provider is None:
            raise RuntimeError("Claude Code returned no result (exit code %s); the full unknown-cost reservation "
                               "is retained" % code)
        subtype = provider.get("subtype")
        if subtype in SOFT_STOPS:
            return provider, subtype
        if code or provider.get("is_error"):
            reason = str(provider.get("result") or provider.get("api_error") or subtype)[:500]
            if self.ledger.data["calls"][ident].get("void"):
                raise ProviderRefusal(reason)
            raise RuntimeError("The Claude call failed: " + reason)
        return provider, None

    def pin_model(self, role, provider):
        used = list((provider.get("modelUsage") or {}).keys())
        if not used:
            return None
        requested = role["model"]
        family = next((f for f in MODEL_FAMILIES if f in requested.lower()), None)
        primary = [m for m in used if m == requested or (family and family in m.lower())]
        if len(primary) != 1:
            raise RuntimeError("Unexpected model for this call: asked for %s, served by %s; costs retained" %
                               (requested, ", ".join(used)))
        actual = primary[0]
        auxiliary = sorted(m for m in used if m != actual)
        if auxiliary:
            known = set(self.state.setdefault("auxiliary_models", []))
            self.state["auxiliary_models"] = sorted(known | set(auxiliary))
        if actual != requested:
            self.resolved_models[requested] = actual
            for other in self.roles.values():
                if other["model"] == requested:
                    other["model"] = actual
            write_json(self.control / "resolved_models.json", self.resolved_models)
        return actual

    def append_receipts(self, work, round_index, evidence, jobs):
        path = work / "execution_receipts.json"
        history = read_json(path) if path.exists() else {"calls": []}
        if "calls" not in history:
            history = {"calls": []}
        history["calls"].append({"call": round_index + 1, "retrieval": evidence, "compute": jobs})
        write_json(path, history)

    def execute_task(self, task):
        old = self.state["tasks"].get(task["id"], {})
        if old.get("status") == "complete":
            self.accepted(task["id"])
            return
        if task["phase"] == "pre" and (self.control / "freeze.json").exists():
            raise RuntimeError("Scientific development is closed after freezing")
        resumed = self.resume_point(task, old)
        version = resumed["version"] if resumed else int(old.get("version", 0)) + 1
        work = self.work / task["id"] / ("v" + str(version))
        work.mkdir(parents=True, exist_ok=True)
        previous = self.work / task["id"] / ("v" + str(version - 1))
        previous = previous if version > 1 and previous.is_dir() else None
        inputs, index = self.inputs_for(task)
        role = self.roles[task["role"]]
        prompt = self.write_prompt(task)
        rounds = int(task.get("max_rounds") or self.config["autonomy"]["max_rounds_per_task"])
        feedback = resumed["feedback"] if resumed else {"note": "First attempt",
                                                        "revision_request": old.get("revision_reason")}
        hint = ("Your earlier version of this task is readable at /previous. Reuse unchanged files with "
                "copy_files (input \"/previous/<file>\").")
        autonomy = self.config["autonomy"]
        round_index, refusals = (resumed["round_index"] if resumed else 0), 0
        outages = 0
        replay = bool(resumed and resumed.get("pending_report"))
        while round_index < rounds:
            if previous is not None:
                feedback["previous_version"] = hint
            try:
                outcome, feedback = self.run_round(task, role, work, inputs, index, prompt, feedback,
                                                   version, round_index, rounds, previous, replay_report=replay)
                replay = False
            except InfrastructureStop as exc:
                # The report of this call (if any) is executed again after the repair, without a new call.
                self.pause(task, version, round_index, feedback, pending_report=(work / "report.json").is_file())
                self.state["tasks"][task["id"]]["infrastructure_error"] = str(exc)[:1500]
                self.save()
                raise
            except ProviderRefusal as exc:
                # Nothing ran and nothing was charged, so the call of the task is not used up.
                if network_outage(str(exc)) and outages < 30 and wait_for_network(
                        float(autonomy.get("network_wait_hours", 24))):
                    outages += 1
                    # The connection is back after a DNS/Wi-Fi outage: retry without counting a refusal.
                    continue
                refusals += 1
                if refusals > int(autonomy["provider_retries"]):
                    self.pause(task, version, round_index, feedback)
                    raise ProviderStop(str(exc)) from None
                time.sleep(float(autonomy["provider_retry_seconds"]))
                continue
            except BudgetExceeded:
                self.pause(task, version, round_index, feedback)
                raise
            refusals = 0
            if outcome in ("accepted", "revisions"):
                return
            round_index += 1
        reason = str(feedback.get("error") or feedback.get("your_previous_summary") or "no completed report")[:3000]
        self.state["tasks"][task["id"]].update(status="blocked", error=reason)
        self.save()
        raise RuntimeError("Task %s did not complete within %d calls. Last state: %s" % (task["id"], rounds, reason))

    def pause(self, task, version, round_index, feedback, *, pending_report=False):
        """Remember where a task stopped before a call that never ran, so that it continues in place.
        With pending_report the call did run; its report.json is executed again on resumption."""
        folder = self.control / "paused"
        folder.mkdir(exist_ok=True)
        write_json(folder / (task["id"] + ".json"),
                   {"version": version, "round_index": round_index, "feedback": feedback, "utc": now(),
                    "pending_report": bool(pending_report)})
        self.state["tasks"][task["id"]] = {"status": "paused", "version": version, "round": round_index + 1}
        self.save()

    def resume_point(self, task, old):
        """Where a paused task continues: same working folder, same call number, same feedback."""
        path = self.control / "paused" / (task["id"] + ".json")
        if old.get("status") != "paused" or not path.is_file():
            return None
        saved = read_json(path)
        work = self.work / task["id"] / ("v" + str(saved.get("version")))
        if saved.get("version") != old.get("version") or not work.is_dir():
            return None
        return {"version": int(saved["version"]), "round_index": int(saved["round_index"]),
                "feedback": dict(saved.get("feedback") or {}), "pending_report": bool(saved.get("pending_report"))}

    def run_round(self, task, role, work, inputs, index, prompt, feedback, version, round_index, rounds, previous,
                  *, replay_report=False):
        replay_report = replay_report and (work / "report.json").is_file()
        if not replay_report:
            # Nothing is charged when the computer itself is not ready.
            self.check_infrastructure(docker=bool(self.config.get("images", {}).get("science")))
            brief = self.brief(task, index, feedback, round_index, rounds, role)
            (work / "report.json").unlink(missing_ok=True)
        self.scrub(work)
        self.state["tasks"][task["id"]] = {"status": "running", "version": version, "round": round_index + 1}
        self.save()
        left = rounds - round_index - 1
        try:
            if not replay_report:
                provider, stopped = self.invoke(task["id"], role, work, inputs, prompt, brief, previous)
                self.pin_model(role, provider)
            else:
                stopped = False
            self.scrub(work)
            if not (work / "report.json").is_file():
                raise RuntimeError(("The call reached its turn or cost limit" if stopped else "The call ended") +
                                   " without /work/report.json. Everything already written to /work is kept: "
                                   "continue from it and write report.json first.")
            report = read_json(work / "report.json")
            jsonschema.validate(report, self.schema)
            report = self.normalize_report(report)
            self.copy_files(report["copy_files"], work, inputs, previous)
            streams = [r for r in report["evidence_requests"] if r.get("kind") == "stream_quant"]
            requests = [r for r in report["evidence_requests"] if r.get("kind") != "stream_quant"]
            evidence = self.fetch_requests(requests, work, task["phase"], tolerate_transfer_errors=True)
            failures = [r for r in evidence if "Archive connection failed" in str(r.get("error", ""))]
            if evidence and len(failures) == len(evidence):
                raise InfrastructureStop("Every archive request failed to connect (network or DNS outage)")
            for stream in streams:
                record = self.stream_quant(stream, work, inputs, task["phase"], task["id"], previous)
                evidence.append(record)
                results = record["results"]
                offline = [r for r in results if r["status"] in ("download_incomplete", "download_failed")
                           and "connection" in r.get("error", "").lower()]
                if results and len(offline) == len(results):
                    raise InfrastructureStop("Every streamed download failed to connect (network or DNS outage)")
            jobs = self.compute_jobs(report["compute_jobs"], work, inputs, task["phase"], task["id"], previous)
            self.append_receipts(work, round_index, evidence, jobs)
            if report.get("revision_requests"):
                self.request_revisions(report["revision_requests"], task)
                return "revisions", feedback
            if report["status"] == "blocked":
                raise TaskBlocked(report.get("blocker") or report.get("summary") or "The role reported a blocker")
            if report["status"] == "needs_work":
                return "continue", {"note": "Continuation of your own unfinished work",
                                    "your_previous_summary": report["summary"],
                                    "receipts": "/work/execution_receipts.json", "calls_left": left}
            names, _ = self.check_report(report, task, work, inputs, version)
            names += [n for n in ("report.json", "execution_receipts.json") if n not in names]
            destination = self.control / "accepted" / task["id"] / ("v" + str(version))
            destination.mkdir(parents=True, exist_ok=False)
            for name in names:
                source = safe_path(work, name, must_exist=True)
                target = safe_path(destination, name)
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(source, target)
            self.state["tasks"][task["id"]] = {
                "status": "complete", "version": version, "directory": str(destination),
                "sha256": inventory(destination, names), "summary": report["summary"][:1200],
                "completed_utc": now(), "calls": round_index + 1
            }
            self.save()
            return "accepted", feedback
        except (BudgetExceeded, ProviderRefusal, InfrastructureStop):
            raise
        except ScientificStop as exc:
            self.state["tasks"][task["id"]].update(status="scientific_stop", error=str(exc))
            self.save()
            raise
        except TaskBlocked as exc:
            self.state["tasks"][task["id"]].update(status="blocked", error=str(exc)[:3000])
            self.save()
            raise RuntimeError("Task %s is blocked: %s" % (task["id"], str(exc)[:1500])) from None
        except Exception as exc:
            if infrastructure_failure(exc):
                raise InfrastructureStop(describe(exc)) from None
            feedback = {"error": describe(exc), "previous_work": "/work",
                        "receipts": "/work/execution_receipts.json", "calls_left": left}
            write_json(work / "feedback.json", feedback)
            return "continue", feedback

    def request_revisions(self, requests, current):
        if (self.control / "freeze.json").exists() and current["phase"] != "post":
            raise RuntimeError("No predictive or confirmatory analysis revisions after freeze")
        if self.state["repair_cycles"] >= self.config["autonomy"]["max_revision_cycles"]:
            raise RuntimeError("Bounded inter-role revision allowance exhausted")
        phase_tasks = [t for t in self.tasks if t["phase"] == current["phase"]]
        order = {t["id"]: i for i, t in enumerate(phase_tasks)}
        targets = [r["task_id"] for r in requests]
        if not targets or any(t not in order or order[t] >= order[current["id"]] for t in targets):
            raise ValueError("Revision targets must be earlier tasks in the same scientific phase")
        if current["phase"] == "post" and any(t not in {"11_figures", "12_article"} for t in targets):
            raise ValueError("After release only figure or manuscript corrections can be requested")
        first = min(order[t] for t in targets)
        revision = {"requested_by": current["id"], "requests": requests, "utc": now()}
        self.state["repair_cycles"] += 1
        self.invalidate(phase_tasks[first:], revision)
        self.save()

    def invalidate(self, tasks, revision):
        """Send tasks back: the accepted versions stay on disk and in the history, the tasks run again."""
        self.state.setdefault("revisions", []).append(revision)
        for task in tasks:
            record = self.state["tasks"].get(task["id"], {})
            if record:
                self.state.setdefault("history", []).append({"task_id": task["id"], **record})
            self.state["tasks"][task["id"]] = {
                "status": "revision_required", "version": record.get("version", 0),
                "revision_reason": revision
            }

    def reopen_task(self, task_id, reason, operator=""):
        """A person sends a task back with an instruction; it and the later tasks of its phase are redone.

        Unlike a revision requested by a role this is a logged human decision and does not use the
        automatic revision allowance. Development tasks cannot be reopened once the protocol is frozen.
        """
        task = next((t for t in self.tasks if t["id"] == task_id), None)
        if task is None:
            raise ValueError("Unknown task %s; valid: %s" % (task_id, ", ".join(t["id"] for t in self.tasks)))
        reason = str(reason).strip()
        if len(reason) < 20:
            raise ValueError("Give a specific reason of at least 20 characters; the role receives it as its instruction")
        if task["phase"] == "pre" and (self.control / "freeze.json").exists():
            raise RuntimeError("The protocol is frozen: development tasks can no longer be reopened")
        if task_id not in self.state["tasks"]:
            raise ValueError("Task %s has not run yet; there is nothing to reopen" % task_id)
        phase_tasks = [t for t in self.tasks if t["phase"] == task["phase"]]
        position = [t["id"] for t in phase_tasks].index(task_id)
        affected = [t for t in phase_tasks[position:] if t["id"] in self.state["tasks"]]
        revision = {"requested_by": "operator:" + (operator or "unknown"),
                    "requests": [{"task_id": task_id, "reason": reason}], "utc": now()}
        self.invalidate(affected, revision)
        self.state["status"] = "REOPENED"
        self.state.pop("blocker", None)
        self.state["next_action"] = ("Run the controller again; %s and the later tasks of its phase will be redone "
                                     "(%s)" % (task_id, ", ".join(t["id"] for t in affected)))
        self.save()
        return {"reopened": [t["id"] for t in affected], **revision}

    def run_phase(self, phase, *, stop_at=None):
        tasks = [t for t in self.tasks if t["phase"] == phase]
        done = lambda t: self.state["tasks"].get(t["id"], {}).get("status") == "complete"  # noqa: E731
        while not all(done(t) for t in tasks):
            for task in tasks:
                for dependency in task.get("depends_on", []):
                    self.accepted(dependency)
                self.execute_task(task)
                if not done(task):
                    break
                if stop_at == task["id"]:
                    return

    # ------------------------------------------------------------------ freeze and confirmation

    def protocol_fingerprint(self):
        payload = {name: self.state["tasks"][name]["sha256"] for name in (FREEZE_TASK, FREEZE_AUDIT)}
        return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()

    def approve_freeze(self, note=""):
        for name in (FREEZE_TASK, FREEZE_AUDIT):
            self.accepted(name)
        if (self.control / "freeze.json").exists():
            raise RuntimeError("The protocol is already frozen")
        approval = {"approved_utc": now(), "note": str(note), "protocol_fingerprint": self.protocol_fingerprint(),
                    "protocol_directory": self.state["tasks"][FREEZE_TASK]["directory"],
                    "audit_directory": self.state["tasks"][FREEZE_AUDIT]["directory"]}
        write_json(self.control / "freeze_approval.json", approval)
        self.state["status"] = "FREEZE_APPROVED"
        self.save()
        return approval

    def check_freeze_approval(self):
        if not self.config["autonomy"]["require_freeze_approval"]:
            return
        path = self.control / "freeze_approval.json"
        if not path.exists() or read_json(path).get("protocol_fingerprint") != self.protocol_fingerprint():
            raise AwaitingApproval(
                "The protocol passed its audit and the discovery rehearsal. Review %s (contract.proposed.json, "
                "protocol.md, rehearsal.json) and %s (freeze_audit.json), then run: python -m ygstress "
                "approve-freeze --config project.local.json" % (
                    self.state["tasks"][FREEZE_TASK]["directory"], self.state["tasks"][FREEZE_AUDIT]["directory"]))

    def amend(self, reason, replacements, operator=""):
        entry = record_amendment(self.control / "frozen_inputs", self.control / "freeze.json",
                                 self.control / "amendments.json", self.control / "amendments", reason,
                                 replacements, lock_path=self.control / "confirmation/one_shot.lock",
                                 operator=operator)
        defect = self.control / "derivation_defect.json"
        if defect.exists():
            defect.replace(self.control / ("derivation_defect.resolved_%03d.json" % entry["number"]))
        self.state["amendments"] = entry["number"]
        self.state["status"] = "AMENDED"
        self.state.pop("blocker", None)
        self.save()
        return entry

    def derivation_defect(self, message):
        write_json(self.control / "derivation_defect.json", {
            "utc": now(), "error": message[:3000],
            "one_shot_reserved": (self.control / "confirmation/one_shot.lock").exists(),
            "next_action": "The primary analysis has not run. Correct the frozen derivation file and register it: "
                           "python -m ygstress amend --config project.local.json --reason \"...\" "
                           "--file derive_effects.py=/path/to/corrected.py ; then start confirm again. "
                           "Statistical choices, gene ages and the validation list cannot be amended."})

    def confirmation(self):
        source = self.accepted(FREEZE_TASK)
        self.accepted(FREEZE_AUDIT)
        frozen_inputs = self.control / "frozen_inputs"
        frozen = self.control / "freeze.json"
        if not frozen.exists():
            self.check_freeze_approval()
            if frozen_inputs.exists():
                shutil.rmtree(frozen_inputs)
            shutil.copytree(source, frozen_inputs)
            contract = read_json(frozen_inputs / "contract.proposed.json")
            contract.update(status="LOCKED", data_kind="real", derive_effects_after_freeze=True)
            contract["files"] = sorted(p.relative_to(frozen_inputs).as_posix()
                                       for p in frozen_inputs.rglob("*") if p.is_file() and
                                       p.name not in {"contract.proposed.json", "contract.json"})
            write_json(frozen_inputs / "contract.json", contract)
            freeze(frozen_inputs, frozen_inputs / "contract.json", frozen)
            self.state["status"] = "FROZEN"
            self.save()
        envelope = read_json(frozen)
        amendments = load_amendments(self.control / "amendments.json")
        verify_frozen(frozen_inputs, envelope, amendments)
        result_dir = self.control / "confirmation"
        if (result_dir / "receipt.json").exists():
            receipt = read_json(result_dir / "receipt.json")
            if (receipt["freeze_sha256"] != sha256(frozen) or
                    receipt["result_sha256"] != sha256(result_dir / "primary_result.json")):
                raise RuntimeError("Stored confirmation receipt differs from the freeze")
            return
        if (result_dir / "one_shot.lock").exists():
            raise RuntimeError("Confirmation incident: preserve the reserved analysis and inspect incident.json")
        requests = read_json(frozen_inputs / "validation_downloads.json")
        incoming = self.work / "validation_retrieval"
        incoming.mkdir(exist_ok=True)
        contract = envelope["contract"]
        effects_name = contract["effects"]
        derive_work = self.work / "frozen_derivation"
        marker = self.work / "frozen_derivation.amendment_level"
        level = str(len(amendments))
        if derive_work.exists() and (not marker.exists() or marker.read_text() != level):
            shutil.rmtree(derive_work)
        if not derive_work.exists():
            shutil.copytree(frozen_inputs, derive_work,
                            ignore=shutil.ignore_patterns(effects_name, "derivation_receipt.json"))
            marker.write_text(level)
        # The broker can fetch only studies assigned to validation in the locked cohort manifest.
        for request in requests:
            if request.get("kind") == "stream_quant":
                # Raw reads are processed one unit at a time by the frozen consumer and then deleted;
                # the per-unit outputs persist, so an interrupted confirmation resumes where it stopped.
                summary = self.stream_quant(request, derive_work, frozen_inputs, "validation",
                                            "09_confirmation", allowed_groups=("validation",))
                missing = [r for r in summary["results"] if r["status"] not in ("processed", "reused")]
                if missing:
                    raise RuntimeError("Validation streaming is incomplete (%d of %d units; first: %s). Run the "
                                       "same command again: finished units are kept and not downloaded again." %
                                       (len(missing), summary["units_requested"], json.dumps(missing[0])[:600]))
                continue
            if self.cohort_for(request, "validation") != "validation":
                raise ValueError("Confirmation download is not assigned to the validation cohort")
            self.fetch_requests([request], incoming, "validation")
        job = read_json(frozen_inputs / "derivation_job.json")
        job = {"runtime": job["runtime"], "script": strip_container_prefix(job["script"], "/work"),
               "args": job["args"], "outputs": [strip_container_prefix(v, "/work") for v in job["outputs"]],
               "timeout_seconds": int(job.get("timeout_seconds", 3600))}
        try:
            self.compute_jobs([job], derive_work, frozen_inputs, "validation", "09_confirmation")
            derived = safe_path(derive_work, effects_name, must_exist=True)
        except (RuntimeError, ValueError) as exc:
            self.derivation_defect(str(exc))
            raise DerivationDefect("The frozen derivation did not produce the effect table: " + str(exc)[:1500]) from None
        shutil.copy2(derived, frozen_inputs / effects_name)
        write_json(frozen_inputs / "derivation_receipt.json", {
            "freeze_sha256": sha256(frozen),
            "effects_sha256": sha256(frozen_inputs / effects_name),
            "raw_download_ledger_sha256": sha256(self.data / "retrieval_ledger.json"),
            "derived_utc": now(), "network_disabled": True, "api_key_exposed": False,
            "amendments": len(amendments)
        })
        try:
            confirm(frozen_inputs, frozen, result_dir, amendments=amendments)
        except DerivationDefect as exc:
            self.derivation_defect(str(exc))
            raise
        self.independent_replay(frozen_inputs, result_dir, contract)
        self.state["confirmation"] = {"status": "complete", "receipt_sha256": sha256(result_dir / "receipt.json")}
        self.save()

    def independent_replay(self, frozen_inputs, result_dir, contract):
        """A second implementation recomputes the primary estimate; it cannot alter the result."""
        try:
            scratch = self.work / "independent_replay"
            if scratch.exists():
                shutil.rmtree(scratch)
            shutil.copytree(frozen_inputs, scratch)
            record = self.independent_estimate(scratch, frozen_inputs, "validation", "09_independent_replay",
                                               contract, "contract.json", read_json(result_dir / "primary_result.json"))
        except Exception as exc:  # noqa: BLE001 - the replay is evidence, never a gate on the result itself
            record = {"status": "error", "error": describe(exc)[:1500]}
        record["utc"] = now()
        write_json(result_dir / "independent_replay.json", record)
        return record

    def publication_root(self):
        root = self.control / "submission_work"
        if root.exists():
            shutil.rmtree(root)
        root.mkdir(exist_ok=True)
        shutil.copytree(self.control / "confirmation", root / "release", dirs_exist_ok=True)
        mappings = {
            "10_synthesis": [("analysis", "analysis")],
            "11_figures": [("figures", "figures")],
            "12_article": [("manuscript", "manuscript")],
            "13_review": [("review", "review"), ("reproducibility", "reproducibility")]
        }
        for task, folders in mappings.items():
            source = self.accepted(task)
            for origin, target in folders:
                shutil.copytree(source / origin, root / target, dirs_exist_ok=True)
        # Intermediate tables and frozen code make the estimator replayable without raw FASTQ.
        shutil.copytree(self.control / "frozen_inputs", root / "reproducibility/frozen_inputs", dirs_exist_ok=True)
        shutil.copy2(self.control / "freeze.json", root / "reproducibility/freeze.json")
        if (self.control / "amendments.json").exists():
            shutil.copy2(self.control / "amendments.json", root / "reproducibility/amendments.json")
            shutil.copytree(self.control / "amendments", root / "reproducibility/amendments", dirs_exist_ok=True)
        environment = root / "reproducibility/environment"
        environment.mkdir(parents=True, exist_ok=True)
        for source in (PACKAGE / "environment").iterdir():
            if source.is_file():
                shutil.copy2(source, environment / source.name)
        write_json(environment / "runtime_images.json", self.config["images"])
        ledger = read_json(self.data / "retrieval_ledger.json")
        public_ledger = copy_without_local_paths(ledger)
        write_json(root / "reproducibility/archive_ledger.json", public_ledger)
        return root

    # ------------------------------------------------------------------ run

    def require_ready(self, *, smoke=True):
        autonomy = self.config["autonomy"]
        if autonomy["require_preflight"]:
            path = self.control / "preflight.json"
            record = read_json(path) if path.exists() else {}
            if record.get("status") != "passed" or record.get("images") != self.config["images"]:
                raise RuntimeError("The free local preflight has not passed for the current images. Run: "
                                   "python -m ygstress doctor --config project.local.json --check-images")
        if smoke and autonomy["require_smoke"]:
            record = self.state.get("smoke", {})
            if (record.get("status") != "passed" or record.get("images") != self.config["images"]
                    or record.get("auth", "api_key") != auth_mode(self.config)):
                raise RuntimeError("The one-call live smoke test has not passed for the current images and way of "
                                   "authentication (%s). Run: bash scripts/start.sh smoke" % auth_mode(self.config))

    def require_credential(self):
        variable = credential_variable(self.config)
        if not shutil.which("docker") or not os.environ.get(variable):
            raise RuntimeError("Local Docker and %s are required (claude_cli.auth is \"%s\"); no call was made"
                               % (variable, auth_mode(self.config)))

    def run(self, mode="all"):
        self.require_credential()
        if self.config["budget"]["total_usd"] <= 0:
            raise BudgetExceeded("Set a local monetary allowance before paid execution")
        self.require_ready()
        lock = self.control / "controller.lock"
        self.lock_active()
        with lock.open("x") as handle:
            handle.write("%s pid=%d" % (now(), os.getpid()))
        try:
            self.state["status"] = "RUNNING"
            self.state.pop("blocker", None)
            self.state.pop("next_action", None)
            self.save()
            if mode in {"all", "pilot", "pre"}:
                self.run_phase("pre", stop_at="05_bias_pilot" if mode == "pilot" else None)
                if mode == "pilot":
                    self.state["status"] = "PILOT_COMPLETE"
                    self.save()
                    return
                if mode == "pre":
                    self.state["status"] = "PROTOCOL_READY_FOR_FREEZE"
                    self.state["next_action"] = "Review the accepted protocol, then: python -m ygstress approve-freeze"
                    self.save()
                    return
            if mode in {"all", "confirm"}:
                self.confirmation()
            if mode in {"all", "post"}:
                if not (self.control / "confirmation/receipt.json").exists():
                    raise RuntimeError("A completed confirmation is required before manuscript tasks")
                self.run_phase("post")
                root = self.publication_root()
                review = read_json(root / "review/journal_fit.json")
                if review.get("status") == "SUBMISSION_READY":
                    readiness = publication.validate(root, author_info=self.config["author_info"])
                    write_json(root / "readiness.json", readiness)
                    from .packaging import archive_submission
                    archive = archive_submission(root, self.control / publication.ARCHIVE_NAME)
                    self.state["submission_archive"] = str(archive)
                    self.state["status"] = readiness["status"]
                else:
                    self.state["status"] = review.get("status", "REVISION_REQUIRED")
                self.save()
            elif mode == "confirm":
                self.state["status"] = "CONFIRMATION_COMPLETE"
                self.save()
        except AwaitingApproval as exc:
            self.state["status"] = "AWAITING_FREEZE_APPROVAL"
            self.state["next_action"] = str(exc)
            self.save()
            print(str(exc))
        except Exception as exc:
            self.state["status"] = ("BUDGET_STOP" if isinstance(exc, BudgetExceeded) else
                                    "PROVIDER_STOP" if isinstance(exc, ProviderStop) else
                                    "BELOW_TARGET_EVIDENCE" if isinstance(exc, ScientificStop) else
                                    "DERIVATION_DEFECT" if isinstance(exc, DerivationDefect) else "BLOCKED")
            self.state["blocker"] = str(exc)[:3000]
            if isinstance(exc, ProviderStop):
                self.state["next_action"] = (
                    "The provider refused the call and charged nothing. If this is the usage limit of the "
                    "subscription or the monthly API credit, repeat the same command after it resets; if the login "
                    "or key is no longer valid, renew it first. The task continues from the call that did not run.")
            elif isinstance(exc, BudgetExceeded):
                self.state["next_action"] = ("Raise the limit (python scripts/configure.py --budget-usd N) and repeat "
                                             "the same command; the task continues from the call that did not run.")
            self.save()
            raise
        finally:
            lock.unlink(missing_ok=True)
