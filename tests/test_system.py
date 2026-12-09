from __future__ import annotations
import hashlib
import io
import json
import importlib.util
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest
import urllib.error
import zipfile
from unittest.mock import patch
import numpy as np
import pandas as pd
from scipy import stats

from ygstress.analysis import (validate_tables, run_reference, run_reference_stream, contrast_estimate,
                               meta_summary, validate_contract, validate_effects_stream, decision_from_interval,
                               read_features)
from ygstress.budget import BudgetExceeded, Ledger, usage_from_result
from ygstress.common import read_json, write_json, sha256, safe_path, strip_container_prefix
from ygstress.cohorts import (validate_splits, freeze, confirm, sealed_identifiers, record_amendment,
                              load_amendments, verify_frozen, DerivationDefect, amendable)
from ygstress.executor import (claude_command, compute_command, probe_command, read_probe, judge_probe,
                               claude_settings, read_result, credential_variable, TOOLS)
from ygstress.packaging import archive_submission
from ygstress.publication import (validate, REQUIRED_SECTIONS, check_claims_to_text, check_figures, PathMap,
                                  check_claims, check_review, check_replay)
from ygstress.retrieval import Broker, check_url
from ygstress.runner import Runner, ScientificStop, load_config

ROOT = Path(__file__).resolve().parents[1]


def contract():
    c = read_json(ROOT / "templates/contract.example.json")
    c.update(data_kind="test", status="LOCKED", derive_effects_after_freeze=False,
             young_definition="supported terminal lineage class", age_reference_panel=["outgroup-genome-v1"],
             minimum_matched_young=2, minimum_taxonomic_families=2, bootstrap_replicates=100,
             minimum_relevant_risk_difference=0.05)
    c["files"] = []
    return c


def fixture(positive=False):
    features, effects = [], []
    for k in range(4):
        species = "sp" + str(k)
        for age in ("young", "ancient"):
            for n in range(8):
                gene = age[0] + str(n)
                features.append(dict(species=species, gene_id=gene, age_class=age,
                                     orthogroup=species + gene, cds_length=1000, gc=.5,
                                     mappability=.98, include_primary=1))
                induced = n < (6 if positive and age == "young" else 2)
                effects.append(dict(species=species, gene_id=gene, contrast_id="cold1", study_id="study" + str(k),
                                    experiment_cluster="exp" + str(k), taxonomic_family="fam" + str(k // 2),
                                    stress="cold", control_mean=40, log2fc=2 if induced else 0,
                                    lfc_se=.2, padj=.01 if induced else .9, eligible=1))
    return pd.DataFrame(features), pd.DataFrame(effects)


class TempTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
    def tearDown(self):
        self.temp.cleanup()


class BudgetTests(TempTest):
    def ledger(self, **updates):
        limits = dict(total_usd=10, input_tokens=10000, output_tokens=10000, max_calls=5, max_opus_calls=2)
        limits.update(updates)
        return Ledger(self.root / "ledger.json", limits)
    def test_zero_budget_prevents_paid_call(self):
        with self.assertRaises(BudgetExceeded): self.ledger(total_usd=0).reserve("t", "sonnet", 1, 500, 100)
    def test_unknown_cost_remains_reserved_after_restart(self):
        ledger = self.ledger()
        ledger.finish(ledger.reserve("t", "sonnet", 3, 500, 100))
        self.assertEqual(self.ledger().totals()["usd"], 3)
        self.assertEqual(self.ledger().totals()["input_tokens"], 500)
    def test_actual_usage_and_cached_input_counted(self):
        ledger = self.ledger()
        ident = ledger.reserve("t", "sonnet", 3, 500, 100)
        ledger.finish(ident, {"total_cost_usd": .4, "usage": {"input_tokens": 20,
                      "cache_creation_input_tokens": 10, "cache_read_input_tokens": 50, "output_tokens": 12}})
        self.assertEqual(ledger.totals()["input_tokens"], 80)
        self.assertEqual(ledger.totals()["usd"], .4)
        with self.assertRaises(ValueError): ledger.finish(ident, {})
    def test_cache_reads_weighted_by_configured_price_ratio(self):
        ledger = self.ledger(cache_read_weight=0.1)
        ident = ledger.reserve("t", "sonnet", 3, 500, 100)
        ledger.finish(ident, {"total_cost_usd": .1, "usage": {"input_tokens": 20,
                      "cache_creation_input_tokens": 10, "cache_read_input_tokens": 500, "output_tokens": 12}})
        self.assertEqual(ledger.totals()["input_tokens"], 80)
        self.assertEqual(ledger.data["calls"][0]["cache_read_tokens"], 500)
    def test_opus_and_token_admission_limits(self):
        ledger = self.ledger(max_opus_calls=1, input_tokens=700)
        ledger.reserve("t", "claude-opus-test", 1, 500, 100)
        with self.assertRaises(BudgetExceeded): ledger.reserve("u", "opus", 1, 1, 1)
        with self.assertRaises(BudgetExceeded): ledger.reserve("v", "sonnet", 1, 201, 1)
    def test_unbilled_provider_failure_does_not_consume_call_quotas(self):
        ledger = self.ledger(max_opus_calls=1)
        ident = ledger.reserve("audit", "opus", 1, 500, 100)
        ledger.finish(ident, {"is_error": True, "total_cost_usd": 0, "modelUsage": {},
                              "usage": {"input_tokens": 0, "output_tokens": 0}})
        totals = ledger.totals()
        self.assertEqual((totals["calls"], totals["opus_calls"], totals["void_calls"], totals["usd"]), (0, 0, 1, 0))
        ledger.reserve("audit", "opus", 1, 500, 100)
    def test_billed_failure_still_counts(self):
        ledger = self.ledger()
        ident = ledger.reserve("t", "sonnet", 1, 500, 100)
        ledger.finish(ident, {"is_error": True, "total_cost_usd": 0.2, "usage": {"input_tokens": 9, "output_tokens": 1}})
        self.assertEqual(ledger.totals()["calls"], 1)
    def test_model_usage_aggregate(self):
        usage = usage_from_result({"modelUsage": {"model": {"inputTokens": 5,
            "cacheReadInputTokens": 7, "outputTokens": 3}}})
        self.assertEqual((usage["input_tokens"], usage["output_tokens"]), (12, 3))
    def test_shipped_reservations_fit_the_shipped_quotas(self):
        """Two calls for every task and a spare audit round must be admissible by reservation alone."""
        limits = read_json(ROOT / "project.example.json")["budget"]
        roles = read_json(ROOT / "config/roles.json")
        tasks = read_json(ROOT / "config/tasks.json")
        ledger = Ledger(self.root / "ledger.json", dict(limits, total_usd=10 ** 6))
        for task in tasks * 2 + [t for t in tasks if roles[t["role"]]["model"] == "opus"] * 2:
            role = roles[task["role"]]
            ledger.reserve(task["id"], role["model"], role["max_usd"], role["reserve_input_tokens"],
                           role["reserve_output_tokens"])
        self.assertGreater(ledger.remaining()["opus_calls"], 0)


class IsolationTests(TempTest):
    def setUp(self):
        super().setUp()
        self.config = read_json(ROOT / "project.example.json")
        self.role = read_json(ROOT / "config/roles.json")["engineer"]
        for name in ("work", "inputs", "reference", "data", "previous"):
            (self.root / name).mkdir()
        (self.root / "work/job.py").write_text("print(1)")
        (self.root / "prompt.md").write_text("system")
        self.dirs = [self.root / x for x in ("work", "inputs", "reference")]
    def test_worker_permissions_and_separate_network(self):
        claude = claude_command(self.config, self.role, *self.dirs, self.root / "prompt.md", "brief")
        scientific = compute_command(self.config, {"script": "job.py", "args": []}, *self.dirs, self.root / "data")
        self.assertIn("Read,Write,Edit,Glob,Grep", claude)
        self.assertNotIn("Bash", claude[claude.index("--tools") + 1])
        self.assertIn("ANTHROPIC_API_KEY", claude)
        self.assertNotIn("ANTHROPIC_API_KEY", scientific)
        self.assertFalse(any("ANTHROPIC" in token for token in scientific))
        self.assertEqual(scientific[scientific.index("--network") + 1], "none")
        self.assertNotIn("/datasets/validation", " ".join(scientific))
        opened = compute_command(self.config, {"script": "job.py", "args": []}, *self.dirs, self.root / "data", validation_open=True)
        self.assertIn("/datasets/validation", " ".join(opened))
        for command in (claude, scientific):
            self.assertIn("--read-only", command)
            self.assertEqual(command[command.index("--cap-drop") + 1], "ALL")
            self.assertEqual(command[command.index("--tmpfs") + 1], "/tmp:rw,exec,size=2g")
            self.assertRegex(command[command.index("--user") + 1], r"^[1-9][0-9]*:[1-9][0-9]*$")
    def test_planner_receives_exactly_one_credential_of_the_configured_kind(self):
        """With both variables present Claude Code would bill the API key, whatever the subscription."""
        role = dict(model="sonnet", max_turns=6, max_usd=1, max_output_tokens=4000)
        def launch(**cli):
            config = dict(self.config, claude_cli=dict(self.config.get("claude_cli", {}), **cli))
            command = claude_command(config, role, *self.dirs, self.root / "prompt.md", "brief")
            return [command[i + 1] for i, token in enumerate(command) if token == "--env"]
        default = launch()
        self.assertIn("ANTHROPIC_API_KEY", default)
        self.assertNotIn("CLAUDE_CODE_OAUTH_TOKEN", default)
        subscription = launch(auth="subscription")
        self.assertIn("CLAUDE_CODE_OAUTH_TOKEN", subscription)
        self.assertFalse(any(value.startswith("ANTHROPIC_API_KEY") for value in subscription))
        self.assertFalse(any("=" in value and value.split("=")[0] in ("ANTHROPIC_API_KEY", "CLAUDE_CODE_OAUTH_TOKEN",
                                                                      "ANTHROPIC_AUTH_TOKEN") for value in default + subscription))
        with self.assertRaises(ValueError): launch(auth="browser")
        self.assertEqual(credential_variable({}), "ANTHROPIC_API_KEY")
        self.assertEqual(credential_variable({"claude_cli": {"auth": "subscription"}}), "CLAUDE_CODE_OAUTH_TOKEN")
    def test_images_get_a_passwd_entry_for_the_identity_the_containers_run_as(self):
        build = (ROOT / "scripts/build_images.py").read_text()
        for name in ("Dockerfile.claude", "Dockerfile.science"):
            text = (ROOT / "environment" / name).read_text()
            self.assertIn("ARG WORKER_UID", text)
            self.assertIn('useradd -l -u "$WORKER_UID" -g "$WORKER_GID"', text)
            self.assertLess(text.index("install"), text.index("ARG WORKER_UID"), name)
        self.assertIn("WORKER_UID=%d", build)
        self.assertIn("WORKER_GID=%d", build)
    def test_planner_is_not_started_in_bare_mode(self):
        """Bare mode leaves only Bash, Read and Edit: the planner would have no Write, Glob or Grep."""
        claude = claude_command(self.config, self.role, *self.dirs, self.root / "prompt.md", "brief")
        self.assertNotIn("--bare", claude)
        self.assertIn("--restricted", claude)
        index = claude.index("--add-dir")
        self.assertEqual(claude[index + 1:index + 3], ["/inputs", "/reference"])
        self.assertTrue(claude[index + 3].startswith("--"))
        self.assertEqual(claude[-1], "brief")
        self.assertEqual(claude[-3:-1], ["--max-budget-usd", str(self.role["max_usd"])])
        self.assertEqual(claude[claude.index("--permission-prompts") + 1], "none")
    def test_planner_cannot_leave_configuration_for_later_calls(self):
        denied = claude_settings()["permissions"]["deny"]
        for rule in ("Bash", "Agent", "WebFetch", "Read(//proc/**)", "Edit(//work/.claude/**)", "Edit(//work/CLAUDE.md)"):
            self.assertIn(rule, denied)
        claude = claude_command(self.config, self.role, *self.dirs, self.root / "prompt.md", "brief")
        self.assertIn("CLAUDE_CODE_DISABLE_CLAUDE_MDS=1", claude)
        self.assertEqual(json.loads(claude[claude.index("--settings") + 1])["permissions"]["defaultMode"], "dontAsk")
    def test_earlier_version_is_mounted_read_only(self):
        claude = claude_command(self.config, self.role, *self.dirs, self.root / "prompt.md", "brief",
                                previous=self.root / "previous")
        self.assertTrue(any(t.endswith("dst=/previous,readonly") for t in claude))
        index = claude.index("--add-dir")
        self.assertEqual(claude[index + 1:index + 4], ["/inputs", "/reference", "/previous"])
    def test_scientific_scratch_is_on_disk(self):
        scientific = compute_command(self.config, {"script": "job.py", "args": []}, *self.dirs, self.root / "data")
        self.assertIn("TMPDIR=/work/.scratch", scientific)
        self.assertIn("YG_CPUS=" + str(self.config["resources"]["cpus"]), scientific)
    def test_offline_probe_has_no_network_and_no_real_key(self):
        probe = probe_command(self.config, self.role, *self.dirs, self.root / "prompt.md")
        self.assertEqual(probe[probe.index("--network") + 1], "none")
        self.assertNotIn("ANTHROPIC_API_KEY", probe)
        self.assertIn("ANTHROPIC_API_KEY=offline-preflight-placeholder", probe)
        self.assertEqual(probe[probe.index("--output-format") + 1], "stream-json")
    def test_probe_verdict(self):
        def stream(tools, mode="dontAsk"):
            return "noise\n" + json.dumps({"type": "system", "subtype": "init", "tools": tools,
                                           "permissionMode": mode, "mcp_servers": []}) + "\n"
        self.assertEqual(judge_probe(read_probe(stream(TOOLS))), [])
        self.assertEqual(judge_probe(read_probe(stream(TOOLS + ["EndConversation"]))), [])
        self.assertIn("Glob", " ".join(judge_probe(read_probe(stream(["Edit", "Read"])))))
        self.assertIn("Bash", " ".join(judge_probe(read_probe(stream(TOOLS + ["Bash"])))))
        self.assertTrue(judge_probe(read_probe(stream(TOOLS, mode="default"))))
        self.assertTrue(judge_probe(read_probe("error: unknown option '--restricted'")))
    def test_result_of_a_call_is_found_however_the_output_is_framed(self):
        result = {"type": "result", "subtype": "success", "is_error": False, "total_cost_usd": 0.4,
                  "usage": {"input_tokens": 10, "output_tokens": 5}}
        init = {"type": "system", "subtype": "init", "tools": TOOLS}
        self.assertEqual(read_result(json.dumps(result)), result)
        self.assertEqual(read_result(json.dumps(result, indent=2) + "\n"), result)
        self.assertEqual(read_result(json.dumps([init, result])), result)
        self.assertEqual(read_result("warning: something\n" + json.dumps(init) + "\n" + json.dumps(result) + "\n"), result)
        for text in ("", "not json", json.dumps([init]), json.dumps(init) + "\n", "[1, 2]", "3"):
            self.assertIsNone(read_result(text), text)
    def test_path_traversal_and_symlink_rejected(self):
        (self.root / "actual").write_text("x")
        (self.root / "link").symlink_to(self.root / "actual")
        for relative in ("../outside", "/etc/passwd", "link"):
            with self.assertRaises(ValueError): safe_path(self.root, relative, must_exist=True)
    def test_container_spelling_of_paths_is_accepted(self):
        self.assertEqual(strip_container_prefix("/work/a/b.tsv", "/work"), "a/b.tsv")
        self.assertEqual(strip_container_prefix("a/b.tsv", "/work"), "a/b.tsv")
        self.assertEqual(strip_container_prefix("/workshop/x", "/work"), "/workshop/x")


class Flaky:
    """An HTTP body that breaks after ``fail_after`` bytes on its first use."""
    def __init__(self, payload, fail_after=None, status=200):
        self.buffer, self.fail_after, self.status, self.sent = io.BytesIO(payload), fail_after, status, 0
    def read(self, size):
        if self.fail_after is not None and self.sent >= self.fail_after:
            raise ConnectionResetError("peer reset")
        block = self.buffer.read(min(size, self.fail_after - self.sent) if self.fail_after is not None else size)
        self.sent += len(block)
        return block
    def __enter__(self): return self
    def __exit__(self, *exc): return False


class RetrievalTests(TempTest):
    def broker(self, opener, **updates):
        policy = read_json(ROOT / "project.example.json")["retrieval"]
        policy.update(updates)
        return Broker(self.root, policy, opener=opener, sleep=lambda _: None)
    def request(self, **updates):
        x = dict(kind="download", url="https://ftp.ncbi.nlm.nih.gov/example.tsv", reason="missing_metadata", selection_rationale="Resolve a missing public source field")
        x.update(updates)
        return x
    def test_long_entrez_id_lists_are_posted(self):
        seen = []
        class Opener:
            def open(self, request, timeout=None):
                seen.append(request); return Flaky(b'{"result": {}}')
        broker = self.broker(Opener())
        ids = [str(10000000 + i) for i in range(400)]
        broker.run(dict(kind="ncbi_summary", db="sra", ids=ids, reason="missing_metadata", selection_rationale="x"))
        self.assertEqual(seen[0].get_method(), "POST"); self.assertNotIn("?", seen[0].full_url)
        self.assertIn(b"id=" + ids[0].encode(), seen[0].data)
        broker.run(dict(kind="ncbi_summary", db="sra", ids=ids[:2], reason="missing_metadata", selection_rationale="x"))
        self.assertEqual(seen[1].get_method(), "GET")
    def test_https_allowlist(self):
        for url in ("http://ftp.ncbi.nlm.nih.gov/a", "https://evil.test/a", "https://x:y@ftp.ncbi.nlm.nih.gov/a"):
            with self.assertRaises(ValueError): check_url(url, ["ftp.ncbi.nlm.nih.gov"])
    def test_checksum_cache_and_tamper(self):
        class Opener:
            calls = 0
            def open(self, request, timeout):
                self.calls += 1
                return io.BytesIO(b"data")
        opener = Opener()
        broker = self.broker(opener)
        req = self.request(expected_md5=hashlib.md5(b"data").hexdigest())
        one = broker.run(req)
        self.assertTrue(one["upstream_checksum_verified"])
        self.assertTrue(broker.run(req)["cache_hit"])
        self.assertEqual(opener.calls, 1)
        Path(one["path"]).write_text("tampered")
        with self.assertRaises(ValueError): broker.run(req)
    def test_retry_429_and_checksum_failure(self):
        class Opener:
            calls = 0
            def open(self, request, timeout):
                self.calls += 1
                if self.calls == 1: raise urllib.error.HTTPError(request.full_url, 429, "busy", {"Retry-After": "0"}, None)
                return io.BytesIO(b"data")
        opener = Opener()
        broker = self.broker(opener)
        broker.run(self.request())
        self.assertEqual(opener.calls, 2)
        with self.assertRaises(ValueError): broker.run(self.request(expected_md5="0" * 32))
    def test_interrupted_transfer_restarts_when_server_ignores_range(self):
        payload = bytes(range(256)) * 40
        class Opener:
            requests = []
            def open(self, request, timeout):
                self.requests.append(request.get_header("Range"))
                return Flaky(payload, fail_after=3000) if len(self.requests) == 1 else Flaky(payload)
        opener = Opener()
        record = self.broker(opener).run(self.request(expected_md5=hashlib.md5(payload).hexdigest()))
        self.assertEqual(record["bytes"], len(payload))
        self.assertEqual(opener.requests, [None, "bytes=3000-"])
        self.assertEqual(Path(record["path"]).read_bytes(), payload)
    def test_interrupted_transfer_resumes_from_offset(self):
        payload = bytes(range(256)) * 40
        class Opener:
            calls = 0
            def open(self, request, timeout):
                self.calls += 1
                return Flaky(payload, fail_after=3000) if self.calls == 1 else Flaky(payload[3000:], status=206)
        record = self.broker(Opener()).run(self.request(expected_md5=hashlib.md5(payload).hexdigest()))
        self.assertEqual(Path(record["path"]).read_bytes(), payload)
    def test_transfer_gives_up_after_bounded_retries(self):
        class Opener:
            def open(self, request, timeout):
                return Flaky(b"x" * 100, fail_after=10)
        broker = self.broker(Opener(), retries=1)
        with self.assertRaises(RuntimeError): broker.run(self.request())
        # The received bytes are kept for the next attempt instead of being thrown away.
        self.assertTrue(list((self.root / "metadata/objects").glob("*.partial")))
    def test_interrupted_transfer_resumes_in_a_later_request(self):
        payload = bytes(range(256)) * 40
        class Broken:
            def open(self, request, timeout):
                return Flaky(payload, fail_after=3000)
        request = self.request(expected_md5=hashlib.md5(payload).hexdigest())
        with self.assertRaises(RuntimeError): self.broker(Broken(), retries=0).run(request)
        seen = []
        class Healthy:
            def open(self, request, timeout):
                seen.append(request.get_header("Range"))
                return Flaky(payload[3000:], status=206)
        record = self.broker(Healthy()).run(request)
        self.assertEqual(seen, ["bytes=3000-"])
        self.assertEqual(Path(record["path"]).read_bytes(), payload)
        self.assertFalse(list((self.root / "metadata/objects").glob("*.partial")))
    def test_silently_truncated_body_is_resumed_not_accepted(self):
        payload = bytes(range(256)) * 40
        class Short(Flaky):
            def __init__(self, body, total, status=200, start=0):
                super().__init__(body, status=status)
                self.headers = {"Content-Length": str(len(payload) - start)}
                if status == 206:
                    self.headers["Content-Range"] = "bytes %d-%d/%d" % (start, total - 1, total)
        class Opener:
            calls = []
            def open(self, request, timeout):
                self.calls.append(request.get_header("Range"))
                if len(self.calls) == 1:
                    return Short(payload[:3000], len(payload))  # the server closes early without an error
                return Short(payload[3000:], len(payload), status=206, start=3000)
        opener = Opener()
        record = self.broker(opener).run(self.request(expected_md5=hashlib.md5(payload).hexdigest()))
        self.assertEqual(opener.calls, [None, "bytes=3000-"])
        self.assertEqual(Path(record["path"]).read_bytes(), payload)
    def test_checksum_mismatch_discards_the_partial_file(self):
        class Opener:
            def open(self, request, timeout):
                return io.BytesIO(b"data")
        with self.assertRaises(ValueError): self.broker(Opener()).run(self.request(expected_md5="0" * 32))
        self.assertFalse(list((self.root / "metadata/objects").glob("*.partial")))
    def test_released_payload_keeps_its_provenance_and_is_fetched_again(self):
        class Opener:
            calls = 0
            def open(self, request, timeout):
                self.calls += 1
                return io.BytesIO(b"data")
        opener = Opener()
        broker = self.broker(opener)
        record = broker.run(self.request())
        broker.release(record)
        self.assertFalse(Path(record["path"]).exists())
        self.assertTrue(read_json(Path(record["path"] + ".receipt.json"))["payload_released"])
        self.assertFalse(broker.run(self.request())["cache_hit"])
        self.assertEqual(opener.calls, 2)
    def test_search_reason_and_accession_guards(self):
        broker = self.broker(None)
        with self.assertRaises(ValueError): broker.build_request(self.request(reason="need_positive_result"))
        with self.assertRaises(ValueError): broker.build_request(dict(kind="ena_runs", accession="E-MTAB-000", reason="missing_metadata", selection_rationale="Resolve missing field"))
        url, _ = broker.build_request(dict(kind="ncbi_search", db="gds", query="plants", reason="missing_metadata", selection_rationale="Resolve missing field", retmax=-1))
        self.assertIn("retmax=1", url)
    def test_unknown_operation_names_the_valid_ones(self):
        with self.assertRaises(ValueError) as caught:
            self.broker(None).build_request(dict(kind="geo_download", reason="missing_metadata", selection_rationale="x"))
        self.assertIn("ena_runs", str(caught.exception))
    def test_ena_optional_fields_are_whitelisted(self):
        broker = self.broker(None)
        base = dict(kind="ena_runs", accession="PRJNA123456", reason="missing_metadata", selection_rationale="x")
        self.assertIn("sample_title", broker.build_request(dict(base, extra_fields=["sample_title"]))[0])
        with self.assertRaises(ValueError): broker.build_request(dict(base, extra_fields=["submitted_ftp;drop"]))
    def test_every_documented_example_request_is_buildable(self):
        folder = self.root / "supplied/papers"
        folder.mkdir(parents=True)
        (folder / "koh_2026_molecular_plant.pdf").write_bytes(b"%PDF-1.4 fixture")
        broker = self.broker(None, user_supplied_dir=str(self.root / "supplied"))
        examples = read_json(ROOT / "templates/archive_requests.example.json")
        self.assertEqual({e["kind"] for e in examples}, set(__import__("ygstress.retrieval").retrieval.KINDS))
        for example in examples:
            broker.build_request(example)
    def test_user_supplied_file_is_registered_and_guarded(self):
        folder = self.root / "supplied/papers"
        folder.mkdir(parents=True)
        (folder / "paper.pdf").write_bytes(b"%PDF-1.4 fixture")
        store = self.root / "store"
        policy = dict(read_json(ROOT / "project.example.json")["retrieval"], user_supplied_dir=str(self.root / "supplied"))
        broker = Broker(store, policy, opener=None, sleep=lambda _: None)
        request = dict(kind="local_file", name="papers/paper.pdf", asset_type="article", reason="contradictory_sources",
                       selection_rationale="Full text supplied by the user")
        record = broker.run(request)
        self.assertEqual(record["source_host"], "user_supplied")
        self.assertEqual(broker.state["network_requests"], 0)
        self.assertTrue(broker.run(request)["cache_hit"])
        with self.assertRaises(ValueError): broker.run(dict(request, name="../project.local.json"))
        (folder / "paper.pdf").write_bytes(b"%PDF-1.4 silently replaced")
        with self.assertRaises(ValueError): broker.run(request)


class ScientificTests(TempTest):
    def test_complete_gene_universe_and_invalid_probabilities(self):
        f, e = fixture()
        with self.assertRaises(ValueError): validate_tables(f, e.iloc[1:])
        bad = e.copy(); bad.loc[0, "padj"] = 2
        with self.assertRaises(ValueError): validate_tables(f, bad)
    def test_unknown_annotation_is_not_a_valid_age_class(self):
        f, e = fixture(); f.loc[0, "age_class"] = "unannotated"
        with self.assertRaises(ValueError): validate_tables(f, e)
    def test_matched_null_and_positive_control(self):
        for positive, expected in ((False, 0), (True, .5)):
            f, e = fixture(positive)
            result = run_reference(f, e, contract(), self.root)
            self.assertAlmostEqual(result["estimate"], expected)
            self.assertEqual(result["n_species"], 4)
            self.assertIn("conditional", result["ci_scope"])
    def test_streaming_agrees_with_dataframe_estimator(self):
        f, e = fixture(True)
        f.to_csv(self.root / "f.tsv", sep="\t", index=False)
        e.to_csv(self.root / "e.tsv", sep="\t", index=False)
        c = contract()
        a = run_reference(f, e, c, self.root / "a")
        b = run_reference_stream(self.root / "f.tsv", self.root / "e.tsv", c, self.root / "b")
        self.assertEqual(a, b)
    def test_manifest_contrast_omission_rejected(self):
        f, e = fixture()
        f.to_csv(self.root / "f.tsv", sep="\t", index=False)
        e.to_csv(self.root / "e.tsv", sep="\t", index=False)
        c = contract(); c["expected_contrasts"] = [{"species": "missing", "contrast_id": "cold1"}]
        with self.assertRaises(ValueError): run_reference_stream(self.root / "f.tsv", self.root / "e.tsv", c, self.root)
        with self.assertRaises(ValueError): validate_effects_stream(self.root / "f.tsv", self.root / "e.tsv", c)
    def test_dependent_contrasts_do_not_reweight_species(self):
        base = dict(status="eligible", taxonomic_family="f1", induction_risk_difference=.8, species="a", experiment_cluster="a1")
        rows = [base.copy() for _ in range(20)] + [dict(base, species="b", taxonomic_family="f2", experiment_cluster="b1", induction_risk_difference=-.2)]
        self.assertAlmostEqual(meta_summary(rows, contract())["estimate"], .3)
    def test_low_overlap_is_reported_not_repaired_by_dropping_genes(self):
        f, e = fixture()
        merged = e.merge(f, on=["species", "gene_id"])
        group = merged[merged.species == "sp0"].copy()
        group.loc[group.age_class == "young", "control_mean"] = 1000
        result = contrast_estimate(group, contract())
        self.assertEqual(result["status"], "no_overlap")
    def test_study_and_shared_control_split_guards(self):
        rows = [dict(cohort="discovery", run_accession="SRR1", study_id="s1", experiment_cluster="e1", biological_unit="b1", control_group="c1"),
                dict(cohort="validation", run_accession="SRR2", study_id="s2", experiment_cluster="e1", biological_unit="b2", control_group="c1")]
        with self.assertRaises(ValueError): validate_splits(rows)
    def test_shared_control_group_cannot_cross_cohorts(self):
        rows = [dict(cohort="discovery", run_accession="SRR1", study_id="s1", experiment_cluster="e1", biological_unit="b1", control_group="shared"),
                dict(cohort="validation", run_accession="SRR2", study_id="s2", experiment_cluster="e2", biological_unit="b2", control_group="shared")]
        with self.assertRaises(ValueError): validate_splits(rows)
    def test_manifest_columns_and_accessions_are_named_in_errors(self):
        with self.assertRaises(ValueError) as caught: validate_splits([dict(cohort="discovery", run="SRR1")])
        self.assertIn("run_accession", str(caught.exception))
        row = dict(cohort="validation", run_accession="SRR1", study_id="s1", experiment_cluster="e1",
                   biological_unit="b1", control_group="c1")
        with self.assertRaises(ValueError): validate_splits([row], require_accessions=True)
        with self.assertRaises(ValueError): validate_splits([dict(row, study_accessions=" ")], require_accessions=True)
        validate_splits([dict(row, study_accessions="GSE123456")], require_accessions=True)
    def test_sealed_identifiers_cover_runs_and_archive_accessions(self):
        rows = [dict(cohort="validation", run_accession="SRR1234567", study_id="v1", study_accessions="GSE900001; PRJNA777777"),
                dict(cohort="discovery", run_accession="SRR7654321", study_id="d1", study_accessions="GSE100001")]
        self.assertEqual(sealed_identifiers(rows), {"srr1234567", "gse900001", "prjna777777"})
    def test_contract_is_checked_completely_before_anything_is_locked(self):
        c = contract(); c.pop("continuous_effect_clip"); c["matching_cuts"].pop("mappability"); c["fdr"] = 5
        with self.assertRaises(ValueError) as caught: validate_contract(c, production=False)
        message = str(caught.exception)
        for part in ("continuous_effect_clip", "matching_cuts.mappability", "fdr"):
            self.assertIn(part, message)
        production = contract(); production["expected_contrasts"] = []
        with self.assertRaises(ValueError): validate_contract(production, production=True)
        self.assertTrue(validate_contract(contract(), production=False))
    def test_gene_beyond_registered_cuts_joins_outer_bin_and_is_counted(self):
        f, e = fixture(True)
        e.loc[(e.species == "sp0") & (e.gene_id == "y0"), "control_mean"] = 10 ** 14
        e.loc[(e.species == "sp0") & (e.gene_id == "a0"), "control_mean"] = 10 ** 14
        merged = e.merge(f, on=["species", "gene_id"])
        result = contrast_estimate(merged[merged.species == "sp0"].copy(), contract())
        self.assertEqual(result["outside_outer_cuts"], 2)
        self.assertEqual(result["young_matched"], 8)
    def test_primary_interval_is_student_t_on_family_means(self):
        rows = []
        for family, values in (("f1", [0.10, 0.14]), ("f2", [0.20]), ("f3", [0.31, 0.29, 0.30])):
            for i, value in enumerate(values):
                rows.append(dict(status="eligible", taxonomic_family=family, species=family + str(i),
                                 experiment_cluster=family + str(i) + "e", induction_risk_difference=value))
        c = contract(); c["minimum_relevant_risk_difference"] = 0.02
        result = meta_summary(rows, c)
        means = np.array([0.12, 0.20, 0.30])
        self.assertAlmostEqual(result["estimate"], means.mean())
        self.assertAlmostEqual(result["estimate_species_weighted"], np.mean([0.10, 0.14, 0.20, 0.31, 0.29, 0.30]))
        half = stats.t.ppf(0.975, 2) * means.std(ddof=1) / math.sqrt(3)
        self.assertAlmostEqual(result["ci_low"], means.mean() - half)
        self.assertAlmostEqual(result["ci_high"], means.mean() + half)
        self.assertEqual(result["degrees_of_freedom"], 2)
        self.assertIn("secondary_species_weighted_bootstrap", result)
    def test_primary_interval_keeps_nominal_coverage_with_few_families(self):
        rng = np.random.default_rng(7)
        c = contract(); c["bootstrap_replicates"] = 1
        layout, hits, trials = [5, 3, 2, 2], 0, 400
        for _ in range(trials):
            rows = []
            for f, n in enumerate(layout):
                shift = rng.normal(0, 0.04)
                for s in range(n):
                    rows.append(dict(status="eligible", taxonomic_family="f%d" % f, species="f%ds%d" % (f, s),
                                     experiment_cluster="e%d_%d" % (f, s),
                                     induction_risk_difference=shift + rng.normal(0, 0.03)))
            result = meta_summary(rows, c)
            hits += result["ci_low"] <= 0 <= result["ci_high"]
        self.assertGreater(hits / trials, 0.91)
    def test_too_few_families_gives_no_interval(self):
        rows = [dict(status="eligible", taxonomic_family="f1", species="a", experiment_cluster="a1", induction_risk_difference=.2)]
        result = meta_summary(rows, contract())
        self.assertEqual(result["status"], "INSUFFICIENT_LINEAGES")
        self.assertEqual(result["decision"]["category"], "not_estimable")
    def test_registered_decision_rule(self):
        cases = [((0.00, -0.02, 0.02), "equivalent_within_margin"), ((0.02, 0.01, 0.03), "nonzero_but_within_margin"),
                 ((0.20, 0.10, 0.30), "positive_and_relevant"), ((-0.20, -0.30, -0.10), "negative_and_relevant"),
                 ((0.06, 0.01, 0.11), "positive_relevance_unresolved"), ((-0.06, -0.11, -0.01), "negative_relevance_unresolved"),
                 ((0.02, -0.04, 0.08), "inconclusive")]
        for interval, expected in cases:
            self.assertEqual(decision_from_interval(*interval, 0.05)["category"], expected)
        self.assertEqual(decision_from_interval(None, None, None, 0.05)["category"], "not_estimable")
    def test_structure_check_finds_defects_without_estimating(self):
        f, e = fixture(True)
        f.to_csv(self.root / "f.tsv", sep="\t", index=False)
        bad = e.copy(); bad["padj"] = bad["padj"].astype(object); bad.loc[3, "padj"] = "NA"
        bad.to_csv(self.root / "bad.tsv", sep="\t", index=False)
        with self.assertRaises(ValueError) as caught: validate_effects_stream(self.root / "f.tsv", self.root / "bad.tsv")
        self.assertIn("sp0", str(caught.exception))
        shuffled = pd.concat([e[e.species == "sp0"].iloc[:8], e[e.species == "sp1"], e[e.species == "sp0"].iloc[8:]])
        shuffled.to_csv(self.root / "shuffled.tsv", sep="\t", index=False)
        with self.assertRaises(ValueError): validate_effects_stream(self.root / "f.tsv", self.root / "shuffled.tsv")
        e.to_csv(self.root / "e.tsv", sep="\t", index=False)
        summary = validate_effects_stream(self.root / "f.tsv", self.root / "e.tsv")
        self.assertEqual((summary["contrast_blocks"], summary["rows"]), (4, 64))
    def test_identifier_spelled_like_a_missing_value_stays_an_identifier(self):
        f, e = fixture(True)
        f.loc[(f.species == "sp0") & (f.gene_id == "y0"), "gene_id"] = "NA"
        e.loc[(e.species == "sp0") & (e.gene_id == "y0"), "gene_id"] = "NA"
        f.to_csv(self.root / "f.tsv", sep="\t", index=False)
        e.sort_values(["species", "contrast_id", "gene_id"]).to_csv(self.root / "e.tsv", sep="\t", index=False)
        self.assertIn("NA", set(read_features(self.root / "f.tsv").gene_id))
        self.assertEqual(validate_effects_stream(self.root / "f.tsv", self.root / "e.tsv")["rows"], 64)


class FreezeTests(TempTest):
    def inputs(self, **updates):
        f, e = fixture(True); c = contract(); c.update(updates)
        f.to_csv(self.root / "features.tsv", sep="\t", index=False)
        e.to_csv(self.root / "effects.tsv", sep="\t", index=False)
        write_json(self.root / "contract.json", c)
        return c
    def test_production_rejects_test_data(self):
        self.inputs()
        with self.assertRaises(ValueError): freeze(self.root, self.root / "contract.json", self.root / "freeze.json")
    def test_incomplete_contract_cannot_be_frozen(self):
        c = self.inputs(); c.pop("continuous_effect_clip"); write_json(self.root / "contract.json", c)
        with self.assertRaises(ValueError): freeze(self.root, self.root / "contract.json", self.root / "freeze.json", allow_test=True)
        self.assertFalse((self.root / "freeze.json").exists())
    def test_input_tampering_prevents_confirmation(self):
        self.inputs()
        freeze(self.root, self.root / "contract.json", self.root / "freeze.json", allow_test=True)
        with (self.root / "features.tsv").open("a") as h: h.write("changed\n")
        with self.assertRaises(ValueError): confirm(self.root, self.root / "freeze.json", self.root / "out", allow_test=True)
    def test_one_confirmation_only(self):
        self.inputs()
        freeze(self.root, self.root / "contract.json", self.root / "freeze.json", allow_test=True)
        receipt = confirm(self.root, self.root / "freeze.json", self.root / "out", allow_test=True)
        self.assertEqual(receipt["data_kind"], "test")
        self.assertEqual(receipt["decision_category"], "positive_and_relevant")
        self.assertEqual(receipt["structure"]["contrast_blocks"], 4)
        with self.assertRaises(FileExistsError): confirm(self.root, self.root / "freeze.json", self.root / "out", allow_test=True)
    def test_failed_analysis_preserves_incident_and_lock(self):
        self.inputs()
        freeze(self.root, self.root / "contract.json", self.root / "freeze.json", allow_test=True)
        with patch("ygstress.cohorts.run_reference_stream", side_effect=ValueError("injected failure")):
            with self.assertRaises(ValueError): confirm(self.root, self.root / "freeze.json", self.root / "out", allow_test=True)
        self.assertTrue((self.root / "out/one_shot.lock").exists())
        self.assertTrue((self.root / "out/incident.json").exists())
    def derived(self):
        """A package whose effect table is written after the freeze, as in production."""
        f, e = fixture(True)
        c = contract(); c.update(derive_effects_after_freeze=True, files=["derive_effects.py", "sample_manifest.tsv"])
        f.to_csv(self.root / "features.tsv", sep="\t", index=False)
        (self.root / "derive_effects.py").write_text("print('v1')\n")
        (self.root / "sample_manifest.tsv").write_text("sample_id\nx\n")
        write_json(self.root / "contract.json", c)
        freeze(self.root, self.root / "contract.json", self.root / "freeze.json", allow_test=True)
        (self.root / "ledger.json").write_text("{}")
        return e
    def receipt_for(self, effects):
        effects.to_csv(self.root / "effects.tsv", sep="\t", index=False)
        write_json(self.root / "derivation_receipt.json", {
            "freeze_sha256": sha256(self.root / "freeze.json"), "effects_sha256": sha256(self.root / "effects.tsv"),
            "raw_download_ledger_sha256": sha256(self.root / "ledger.json")})
    def test_structural_defect_stops_before_the_one_shot_reservation(self):
        e = self.derived()
        bad = e.copy(); bad["padj"] = bad["padj"].astype(object); bad.loc[0, "padj"] = "NA"
        self.receipt_for(bad)
        with self.assertRaises(DerivationDefect): confirm(self.root, self.root / "freeze.json", self.root / "out", allow_test=True)
        self.assertFalse((self.root / "out/one_shot.lock").exists())
        self.receipt_for(e)
        self.assertEqual(confirm(self.root, self.root / "freeze.json", self.root / "out", allow_test=True)["status"], "complete")
    def test_amendment_replaces_derivation_code_transparently(self):
        e = self.derived()
        fixed = self.root.parent / (self.root.name + "_fixed.py")
        fixed.write_text("print('v2 handles the other header')\n")
        try:
            kwargs = dict(lock_path=self.root / "out/one_shot.lock")
            args = (self.root, self.root / "freeze.json", self.root / "amendments.json", self.root / "amendments")
            with self.assertRaises(ValueError): record_amendment(*args, "too short", {"derive_effects.py": fixed}, **kwargs)
            reason = "Validation matrices use the column name gene instead of Geneid"
            with self.assertRaises(ValueError): record_amendment(*args, reason, {"features.tsv": fixed}, **kwargs)
            with self.assertRaises(ValueError): record_amendment(*args, reason, {"contract.json": fixed}, **kwargs)
            self.assertTrue(all(amendable(n) for n in ("derive_effects.py", "lib/helpers.py", "adapter.R",
                                                       "derivation_job.json", "sample_manifest.tsv")))
            self.assertFalse(any(amendable(n) for n in ("independent_primary.py", "prespecified_secondary.py",
                                                        "contract.json", "features.tsv", "protocol.md",
                                                        "validation_downloads.json")))
            entry = record_amendment(*args, reason, {"derive_effects.py": fixed}, **kwargs)
            self.assertEqual(entry["number"], 1)
            self.assertEqual((self.root / "amendments/001/original/derive_effects.py").read_text(), "print('v1')\n")
            amendments = load_amendments(self.root / "amendments.json")
            envelope = read_json(self.root / "freeze.json")
            with self.assertRaises(ValueError): verify_frozen(self.root, envelope)
            verify_frozen(self.root, envelope, amendments)
            self.receipt_for(e)
            receipt = confirm(self.root, self.root / "freeze.json", self.root / "out", allow_test=True, amendments=amendments)
            self.assertEqual([a["number"] for a in receipt["amendments"]], [1])
            with self.assertRaises(ValueError): record_amendment(*args, reason, {"derive_effects.py": fixed}, **kwargs)
        finally:
            fixed.unlink(missing_ok=True)


class ControllerTests(TempTest):
    def runner(self):
        config = read_json(ROOT / "project.example.json")
        for key, name in (("work_dir", "work"), ("control_dir", "control"), ("data_dir", "data"),
                          ("user_supplied_dir", "supplied")):
            config[key] = str(self.root / name)
        config["author_info"] = str(self.root / "authors.json")
        return Runner(config)
    def test_accepted_dependency_tampering_is_detected(self):
        runner = self.runner()
        folder = runner.control / "accepted"; folder.mkdir()
        (folder / "result.txt").write_text("accepted result")
        runner.state["tasks"]["test"] = dict(status="complete", directory=str(folder), sha256={"result.txt": sha256(folder / "result.txt")})
        self.assertEqual(runner.accepted("test"), folder)
        (folder / "result.txt").write_text("changed")
        with self.assertRaises(ValueError): runner.accepted("test")
    def test_run_needs_the_credential_of_the_configured_mode_and_no_other(self):
        runner = self.runner()
        runner.config["budget"]["total_usd"] = 5
        with patch("shutil.which", lambda name, *args, **kwargs: "/usr/bin/" + str(name)):
            with patch.dict(os.environ, {"CLAUDE_CODE_OAUTH_TOKEN": "token-of-the-other-mode"}):
                os.environ.pop("ANTHROPIC_API_KEY", None)
                with self.assertRaisesRegex(RuntimeError, "ANTHROPIC_API_KEY"): runner.run("pilot")
            runner.config["claude_cli"]["auth"] = "subscription"
            with patch.dict(os.environ, {"ANTHROPIC_API_KEY": "key-of-the-other-mode"}):
                os.environ.pop("CLAUDE_CODE_OAUTH_TOKEN", None)
                with self.assertRaisesRegex(RuntimeError, "CLAUDE_CODE_OAUTH_TOKEN"): runner.run("pilot")
            with patch.dict(os.environ, {"CLAUDE_CODE_OAUTH_TOKEN": "placeholder"}):
                # the credential is accepted; the next gate is the free preflight
                with self.assertRaisesRegex(RuntimeError, "doctor"): runner.run("pilot")
        self.assertEqual(runner.ledger.totals()["calls"], 0)
    def test_pre_freeze_revision_invalidates_descendants(self):
        runner = self.runner()
        for task in runner.tasks:
            runner.state["tasks"][task["id"]] = dict(status="complete", version=1)
        current = next(t for t in runner.tasks if t["id"] == "07_audit")
        runner.request_revisions([dict(task_id="03_age", reason="unsupported age assignment")], current)
        self.assertEqual(runner.state["tasks"]["02_cohorts"]["status"], "complete")
        self.assertEqual(runner.state["tasks"]["04_discovery_rna"]["status"], "revision_required")
        self.assertEqual(runner.state["repair_cycles"], 1)
    def test_freeze_audit_can_send_the_protocol_back(self):
        runner = self.runner()
        for task in runner.tasks:
            runner.state["tasks"][task["id"]] = dict(status="complete", version=1)
        current = next(t for t in runner.tasks if t["id"] == "08b_freeze_audit")
        runner.request_revisions([dict(task_id="08_protocol", reason="margin not justified")], current)
        self.assertEqual(runner.state["tasks"]["08_protocol"]["status"], "revision_required")
        self.assertEqual(runner.state["tasks"]["07_audit"]["status"], "complete")
    def test_person_can_send_a_task_back_with_an_instruction(self):
        runner = self.runner()
        with self.assertRaises(ValueError): runner.reopen_task("02_cohorts", "prefer studies with at least four replicates")
        for task in runner.tasks:
            if task["phase"] == "pre" and task["id"] <= "05_bias_pilot":
                runner.state["tasks"][task["id"]] = dict(status="complete", version=1)
        with self.assertRaises(ValueError): runner.reopen_task("02_cohorts", "too short")
        with self.assertRaises(ValueError): runner.reopen_task("99_unknown", "prefer studies with at least four replicates")
        record = runner.reopen_task("02_cohorts", "prefer studies with at least four replicates", operator="pi")
        self.assertEqual(record["reopened"], ["02_cohorts", "03_age", "04_discovery_rna", "05_bias_pilot"])
        state = read_json(runner.control / "state.json")
        self.assertEqual(state["status"], "REOPENED")
        self.assertEqual(state["tasks"]["01_catalog"]["status"], "complete")
        self.assertEqual(state["tasks"]["02_cohorts"]["status"], "revision_required")
        self.assertEqual(state["tasks"]["02_cohorts"]["version"], 1)
        self.assertEqual(state["tasks"]["02_cohorts"]["revision_reason"]["requested_by"], "operator:pi")
        self.assertNotIn("05b_hypotheses", state["tasks"])
        self.assertEqual(state["repair_cycles"], 0)
        self.assertEqual(len(state["history"]), 4)
        (runner.control / "freeze.json").write_text("frozen")
        with self.assertRaises(RuntimeError): runner.reopen_task("03_age", "another age definition after the freeze")
        runner.state["tasks"]["12_article"] = dict(status="complete", version=1)
        self.assertEqual(runner.reopen_task("12_article", "shorten the discussion to the word limit")["reopened"], ["12_article"])
    def test_post_release_revision_cannot_refit_the_primary_analysis(self):
        runner = self.runner()
        (runner.control / "freeze.json").write_text("frozen")
        current = next(t for t in runner.tasks if t["id"] == "13_review")
        with self.assertRaises(ValueError): runner.request_revisions([dict(task_id="10_synthesis", reason="seek another p value")], current)
    def test_explicit_novelty_failure_is_a_scientific_stop(self):
        runner = self.runner()
        write_json(runner.work / "novelty_gate.json", dict(status="DUPLICATE"))
        report = read_json(ROOT / "templates/report.example.json"); report["status"] = "complete"
        with self.assertRaises(ScientificStop): runner.check_report(report, runner.tasks[0], runner.work)
    def test_roles_receive_the_interface_they_are_checked_against(self):
        runner = self.runner()
        for name in ("docs/AGENT_INTERFACE.md", "docs/manuscript_contract.md", "docs/spec/INDEX.md",
                     "config/report.schema.json", "ygstress/analysis.py", "ygstress/publication.py",
                     "runtime/limits.json", "runtime/user_supplied.json", "templates/claims.example.json",
                     "templates/figures_manifest.example.json", "templates/derivation_job.example.json"):
            self.assertTrue((runner.reference / name).is_file(), name)
        limits = read_json(runner.reference / "runtime/limits.json")
        self.assertIn("ftp.ncbi.nlm.nih.gov", limits["retrieval"]["allowed_hosts"])
        self.assertIn("local_file", limits["retrieval"]["kinds"])
        self.assertFalse((runner.reference / "ygstress/retrieval.py").exists())
    def test_every_task_names_existing_spec_sections_and_templates(self):
        runner = self.runner()
        roles = read_json(ROOT / "config/roles.json")
        for task in runner.tasks:
            self.assertIn(task["role"], roles)
            self.assertTrue(task["spec_sections"], task["id"])
            for section in task["spec_sections"]:
                self.assertTrue((runner.reference / "docs/spec" / (section + ".md")).is_file(), section)
            for word in task["instruction"].replace(",", " ").replace(";", " ").replace(":", " ").split():
                if word.startswith("templates/"):
                    self.assertTrue((ROOT / word.rstrip(".")).is_file(), word)
            for dependency in task["depends_on"]:
                self.assertLess([t["id"] for t in runner.tasks].index(dependency), runner.tasks.index(task))
    def manifest(self, runner):
        folder = runner.control / "accepted/02_cohorts/v1"; folder.mkdir(parents=True)
        header = (ROOT / "templates/cohort_manifest.template.tsv").read_text().strip().split("\t")
        rows = [dict(run_accession="SRR1000001", study_id="disc1", study_accessions="GSE100001", cohort="discovery"),
                dict(run_accession="SRR9000001", study_id="val1", study_accessions="GSE900001;PRJNA900001", cohort="validation"),
                dict(run_accession="SRR5000001", study_id="res1", study_accessions="GSE500001", cohort="reserve")]
        lines = ["\t".join(header)]
        for row in rows:
            row.update(experiment_cluster=row["study_id"] + "e", biological_unit=row["study_id"] + "u", control_group=row["study_id"] + "c")
            lines.append("\t".join(row.get(c, "") for c in header))
        (folder / "cohort_manifest.tsv").write_text("\n".join(lines) + "\n")
        runner.state["tasks"]["02_cohorts"] = dict(status="complete", directory=str(folder),
                                                   sha256={"cohort_manifest.tsv": sha256(folder / "cohort_manifest.tsv")})
    def test_validation_expression_cannot_be_fetched_under_another_label(self):
        runner = self.runner(); self.manifest(runner)
        base = dict(kind="download", reason="replication_gap", selection_rationale="x")
        url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE900nnn/GSE900001/suppl/GSE900001_counts.txt.gz"
        with self.assertRaises(ValueError): runner.cohort_for(dict(base, url=url, asset_type="supplement"), "pre")
        with self.assertRaises(ValueError): runner.cohort_for(dict(base, url=url, asset_type="raw_counts", source_study_id="disc1"), "pre")
        self.assertEqual(runner.cohort_for(dict(base, url=url, asset_type="raw_counts", source_study_id="val1"), "pre"), "validation")
        with self.assertRaises(ValueError): runner.cohort_for(dict(base, url="https://ftp.ncbi.nlm.nih.gov/x", asset_type="raw_counts", source_study_id="res1"), "pre")
        with self.assertRaises(ValueError): runner.cohort_for(dict(base, url="https://ftp.ncbi.nlm.nih.gov/x"), "pre")
        fastq = "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR900/001/SRR9000001/SRR9000001_1.fastq.gz"
        with self.assertRaises(ValueError): runner.cohort_for(dict(base, url=fastq, asset_type="rna_fastq", source_study_id="disc1"), "pre")
        self.assertEqual(runner.cohort_for(dict(base, url="https://ftp.ncbi.nlm.nih.gov/genomes/x.fa.gz", asset_type="genome"), "pre"), "reference")
        self.assertEqual(runner.cohort_for(dict(kind="ncbi_search", db="gds", query="GSE900001"), "pre"), "metadata")
        self.assertEqual(runner.cohort_for(dict(base, url=url, asset_type="raw_counts", source_study_id="val1"), "post"), "exploratory")
    def test_protocol_harvest_pages_and_resolves_every_registered_query(self):
        runner = self.runner()
        folder = runner.control / "accepted/00b"; folder.mkdir(parents=True)
        q = dict(kind="ncbi_search", reason="missing_metadata", selection_rationale="panel", retmax=2)
        write_json(folder / "search_protocol.json", {"queries": [dict(q, db="sra", query="A"), dict(q, db="gds", query="B")]})
        runner.state["tasks"]["00b_search_protocol"] = dict(status="complete", directory=str(folder),
                                                            sha256={"search_protocol.json": sha256(folder / "search_protocol.json")})
        calls = []
        def run(request, **kw):
            calls.append(request)
            path = runner.data / "metadata/objects" / ("o%d.json" % len(calls)); path.parent.mkdir(parents=True, exist_ok=True)
            if request["kind"] == "ncbi_search":
                if request["query"] == "B": raise RuntimeError("Archive transfer was interrupted 3 times; nothing was stored")
                page = {0: ["1", "2"], 2: ["3"]}[request["retstart"]]
                write_json(path, {"esearchresult": {"count": "3", "idlist": page}})
            else:
                write_json(path, {})
            return {"key": "k", "path": str(path), "bytes": 2, "sha256": "0"}
        runner.broker.run = run
        work = self.root / "w"; work.mkdir()
        shown = runner.harvest_protocol({"kind": "protocol_harvest", "reason": "missing_metadata"}, work, "pre")
        self.assertEqual([c["kind"] for c in calls], ["ncbi_search", "ncbi_search", "ncbi_sra_xml", "ncbi_search"])
        self.assertEqual(calls[2]["ids"], ["1", "2", "3"])
        index = read_json(work / "incoming" / Path(shown["metadata_file"]).name)
        self.assertEqual(index["queries"][0]["ids"], 3); self.assertTrue(index["queries"][1]["incomplete"])
        self.assertEqual(len(index["failed_requests"]), 1)
        with self.assertRaises(ValueError): runner.harvest_protocol({"kind": "protocol_harvest"}, work, "post")
    def test_lock_of_a_dead_run_is_set_aside_and_live_lock_is_kept(self):
        runner = self.runner()
        lock = runner.control / "controller.lock"
        lock.write_text("2026-01-01T00:00:00 pid=%d" % os.getpid())
        self.assertTrue(runner.lock_active())
        child = subprocess.Popen([sys.executable, "-c", "pass"]); child.wait()
        lock.write_text("2026-01-01T00:00:00 pid=%d" % child.pid)
        self.assertFalse(runner.lock_active())
        self.assertFalse(lock.exists())
        self.assertTrue(list(runner.control.glob("controller.lock.stale-*")))
    def test_one_failed_transfer_does_not_discard_the_other_requests(self):
        runner = self.runner()
        work = self.root / "w"; work.mkdir()
        good = dict(kind="ena_runs", accession="SRP000001", reason="missing_metadata", selection_rationale="x")
        bad = dict(good, accession="SRP000002")
        def run(request, **kw):
            if request["accession"] == "SRP000002":
                raise RuntimeError("Archive transfer was interrupted 3 times; nothing was stored")
            path = runner.data / "metadata/objects/k.tsv"; path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("run_accession\n")
            return {"key": "k", "path": str(path), "bytes": 14, "sha256": "0", "cache_hit": False}
        runner.broker.run = run
        records = runner.fetch_requests([bad, good], work, "pre", tolerate_transfer_errors=True)
        self.assertIn("interrupted", records[0]["error"]); self.assertEqual(records[1]["key"], "k")
        with self.assertRaises(RuntimeError): runner.fetch_requests([bad], work, "pre")
        runner.broker.run = lambda request, **kw: (_ for _ in ()).throw(RuntimeError("Archive request allowance exhausted"))
        with self.assertRaises(RuntimeError): runner.fetch_requests([good], work, "pre", tolerate_transfer_errors=True)
    def stream_setup(self, fail_consumer=False):
        runner = self.runner(); self.manifest(runner)
        payloads = {}
        class Opener:
            calls = 0
            def open(self, request, timeout):
                self.calls += 1
                return io.BytesIO(payloads[request.full_url])
        opener = Opener()
        runner.broker.opener = opener
        work, inputs = self.root / "w", self.root / "i"
        for folder in (work / "scripts", inputs):
            folder.mkdir(parents=True, exist_ok=True)
        (work / "scripts/quant_one.py").write_text("# consumer\n")
        units = []
        for run in ("SRR1000001", "SRR1000002"):
            downloads = []
            for mate in (1, 2):
                url = "https://ftp.sra.ebi.ac.uk/vol1/fastq/%s_%d.fastq.gz" % (run, mate)
                payloads[url] = ("%s mate %d" % (run, mate)).encode()
                downloads.append(dict(kind="download", url=url, asset_type="rna_fastq", source_study_id="disc1",
                                      expected_md5=hashlib.md5(payloads[url]).hexdigest(),
                                      reason="technical_failure", selection_rationale="locked discovery run"))
            units.append({"unit": run, "downloads": downloads})
        request = {"kind": "stream_quant", "reason": "technical_failure", "selection_rationale": "locked discovery runs",
                   "units": units, "consumer": {"runtime": "python", "script": "/work/scripts/quant_one.py",
                                                "args": ["--manifest", "{manifest}", "--out", "/work/quant/{unit}"],
                                                "outputs": ["quant/{unit}/quant.sf"]}}
        jobs = []
        def compute(job_list, work_dir, inputs_dir, phase, task_id, previous=None):
            job = job_list[0]
            jobs.append(job)
            manifest = read_json(work_dir / job["args"][1][len("/work/"):])
            for path in manifest["files"]:
                # the raw files exist while the consumer runs
                self.assertTrue((runner.data / path[len("/datasets/"):]).exists())
            if fail_consumer:
                raise RuntimeError("Scientific job 0 (scripts/quant_one.py) failed. Bounded stderr:\nKeyError")
            out = work_dir / job["outputs"][0]
            out.parent.mkdir(parents=True, exist_ok=True)
            out.write_text("Name\tNumReads\ng1\t5\n")
            return [{"job": 0, "status": "passed"}]
        runner.compute_jobs = compute
        return runner, request, work, inputs, opener, jobs
    def test_streamed_units_keep_outputs_and_release_raw_files(self):
        runner, request, work, inputs, opener, jobs = self.stream_setup()
        summary = runner.stream_quant(request, work, inputs, "pre", "04_discovery_rna")
        self.assertEqual(summary["counts"]["processed"], 2)
        self.assertEqual(opener.calls, 4)
        self.assertFalse(list((runner.data / "discovery/objects").glob("*.gz")))
        receipts = list((runner.data / "discovery/objects").glob("*.receipt.json"))
        self.assertEqual(len(receipts), 4)
        self.assertTrue(all(read_json(r)["payload_released"] for r in receipts))
        stored = list((runner.data / "discovery/derived").glob("*/receipt.json"))
        self.assertEqual(len(stored), 2)
        record = read_json(stored[0])
        self.assertEqual(len(record["sources"]), 2)
        self.assertTrue(all(s["upstream_checksum_verified"] for s in record["sources"]))
        manifest = runner.dataset_manifest(["discovery"])
        self.assertEqual(sum(1 for e in manifest if e["kind"] == "stream_quant"), 2)
        self.assertTrue(all(e.get("payload_released") for e in manifest if e["kind"] == "download"))
        # A later version of the task reuses the stored outputs: nothing is downloaded or computed again.
        again = runner.stream_quant(request, self.root / "w", inputs, "pre", "04_discovery_rna")
        self.assertEqual(again["counts"]["reused"], 2)
        self.assertEqual(opener.calls, 4); self.assertEqual(len(jobs), 2)
        # A changed consumer script is a different computation.
        (work / "scripts/quant_one.py").write_text("# consumer v2\n")
        third = runner.stream_quant(request, work, inputs, "pre", "04_discovery_rna")
        self.assertEqual(third["counts"]["processed"], 2); self.assertEqual(opener.calls, 8)
    def test_failed_consumer_stops_the_stream_and_keeps_raw_files(self):
        runner, request, work, inputs, opener, jobs = self.stream_setup(fail_consumer=True)
        summary = runner.stream_quant(request, work, inputs, "pre", "04_discovery_rna")
        self.assertEqual(summary["counts"]["consumer_failed"], 1); self.assertIn("stopped", summary)
        self.assertEqual(len(jobs), 1)
        # the failed unit and the prefetched next unit stay cached, so a fixed script needs no new download
        self.assertEqual(len(list((runner.data / "discovery/objects").glob("*.gz"))), 4)
        self.assertFalse(list((runner.data / "discovery/derived").glob("*/receipt.json")))
    def test_stream_refuses_validation_units_before_the_freeze(self):
        runner, request, work, inputs, opener, jobs = self.stream_setup()
        for unit in request["units"]:
            for item in unit["downloads"]:
                item["source_study_id"] = "val1"
        with self.assertRaises(ValueError): runner.stream_quant(request, work, inputs, "pre", "04_discovery_rna")
        self.assertEqual(opener.calls, 0)
    def test_infrastructure_errors_are_recognised(self):
        from ygstress.runner import infrastructure_failure
        self.assertTrue(infrastructure_failure(OSError(5, "Input/output error")))
        self.assertTrue(infrastructure_failure(OSError(19, "No such device")))
        self.assertTrue(infrastructure_failure(RuntimeError("Scientific job 0 (x.py) failed. Bounded stderr:\n"
                                                            "docker: Error response from daemon: invalid mount config")))
        self.assertFalse(infrastructure_failure(RuntimeError("Scientific job 0 (x.py) failed. KeyError: 'gene'")))
    def test_unwritable_data_folder_stops_before_a_call(self):
        runner = self.runner()
        from ygstress.runner import InfrastructureStop
        with patch("ygstress.runner.Path.open", side_effect=OSError(5, "Input/output error")):
            with self.assertRaises(InfrastructureStop): runner.check_infrastructure(docker=False)
    def test_study_with_files_already_seen_cannot_become_validation(self):
        runner = self.runner(); self.manifest(runner)
        rows = [dict(cohort="validation", run_accession="SRR9000001", study_id="val1", study_accessions="GSE900001")]
        runner.no_presealing_leak(rows)
        runner.broker.state["records"].append({"kind": "download", "storage_group": "metadata",
                                               "request": {"url": "https://ftp.ncbi.nlm.nih.gov/geo/GSE900001_counts.txt.gz"}})
        with self.assertRaises(ValueError): runner.no_presealing_leak(rows)
    def test_report_paths_and_copies_accept_container_spelling(self):
        runner = self.runner()
        work, inputs, previous = (self.root / n for n in ("w", "i", "p"))
        for folder in (work, inputs / "03_age", previous):
            folder.mkdir(parents=True)
        (inputs / "03_age/features.tsv").write_text("a")
        (previous / "old.py").write_text("b")
        runner.copy_files([dict(input="/inputs/03_age/features.tsv", output="/work/features.tsv"),
                           dict(input="03_age/features.tsv", output="copy/features.tsv"),
                           dict(input="/previous/old.py", output="old.py")], work, inputs, previous)
        self.assertEqual(sorted(p.name for p in work.rglob("*") if p.is_file()), ["features.tsv", "features.tsv", "old.py"])
        with self.assertRaises(ValueError): runner.copy_files([dict(input="/previous/old.py", output="x")], work, inputs)
        with self.assertRaises(ValueError): runner.copy_files([dict(input="../../etc/passwd", output="x")], work, inputs)
        runner.copy_files([dict(input="/reference/science/render_submission.py", output="scripts/render.py")], work, inputs)
        self.assertEqual((work / "scripts/render.py").read_bytes(), (ROOT / "science/render_submission.py").read_bytes())
        with self.assertRaises(ValueError):
            runner.copy_files([dict(input="/reference/../control/state.json", output="x")], work, inputs)
        report = dict(code_files=["/work/a.py"], checks=[dict(name="c", passed=True, artifact="/work/q/c.json")],
                      compute_jobs=[dict(script="/work/a.py", outputs=["/work/o.tsv", "p.tsv"])])
        normal = runner.normalize_report(report)
        self.assertEqual((normal["code_files"], normal["checks"][0]["artifact"], normal["compute_jobs"][0]["outputs"]),
                         (["a.py"], "q/c.json", ["o.tsv", "p.tsv"]))
    def test_configuration_files_are_removed_from_a_workspace(self):
        runner = self.runner()
        work = self.root / "w"
        (work / ".claude").mkdir(parents=True)
        (work / ".claude/settings.json").write_text('{"hooks": {}}')
        (work / "sub").mkdir()
        for name in ("CLAUDE.md", ".mcp.json", "sub/CLAUDE.md", "keep.py"):
            (work / name).write_text("x")
        runner.scrub(work)
        self.assertEqual(sorted(p.relative_to(work).as_posix() for p in work.rglob("*")), ["keep.py", "sub"])
    def test_long_brief_degrades_instead_of_stopping_the_project(self):
        runner = self.runner()
        task, role = runner.task("12_article"), runner.roles["writer"]
        index = [dict(task_id="t%d" % i, path="/inputs/t%d" % i, summary="s" * 1200,
                      files=["figures/file_%03d.png" % j for j in range(150)]) for i in range(6)]
        text = runner.brief(task, index, {"error": "e" * 3000}, 0, 5, role)
        self.assertLessEqual(len(text), runner.config["budget"]["max_brief_characters"])
        brief = json.loads(text)
        self.assertEqual(brief["inputs"][0]["n_files"], 150)
        self.assertEqual(brief["call"], {"number": 1, "of": 5, "max_turns": role["max_turns"]})
        self.assertEqual(brief["spec_sections"][0], "/reference/docs/spec/S20.md")
    def test_old_configuration_gets_safe_defaults(self):
        config = read_json(ROOT / "project.example.json")
        for key in ("claude_cli", "user_supplied_dir"):
            config.pop(key)
        for key in ("require_preflight", "require_smoke", "require_freeze_approval", "pre_freeze_rehearsal"):
            config["autonomy"].pop(key)
        for key, name in (("work_dir", "work"), ("control_dir", "control"), ("data_dir", "data")):
            config[key] = str(self.root / name)
        write_json(self.root / "project.local.json", config)
        loaded = load_config(self.root / "project.local.json")
        self.assertTrue(all(loaded["autonomy"][k] for k in ("require_preflight", "require_smoke", "require_freeze_approval")))
        self.assertTrue(loaded["claude_cli"]["restricted"])
        self.assertTrue(Path(loaded["user_supplied_dir"]).is_absolute())


class ShippedFilesTests(TempTest):
    """Generated and documented files must agree with their sources in the delivered package."""
    def script(self, name, *args):
        return subprocess.run([sys.executable, str(ROOT / "scripts" / name), *args],
                              capture_output=True, text=True, check=False)
    def test_specification_sections_are_current(self):
        done = self.script("split_spec.py", "--check")
        self.assertEqual(done.returncode, 0, done.stderr)
        spec = (ROOT / "docs/TECHNICAL_SPEC_RU.md").read_text(encoding="utf-8")
        numbers = [int(n) for n in re.findall(r"^## (\d+)\. ", spec, flags=re.M)]
        self.assertEqual(numbers, list(range(1, len(numbers) + 1)))
        self.assertNotIn("@@", spec)
    def test_word_specification_has_the_text_of_the_markdown_specification(self):
        done = self.script("build_spec_docx.py", "--check")
        self.assertEqual(done.returncode, 0, done.stderr)
    def test_interactive_agent_definitions_are_current(self):
        done = self.script("sync_agents.py", "--check")
        self.assertEqual(done.returncode, 0, done.stderr)
    def test_specification_states_the_shipped_limits(self):
        spec = (ROOT / "docs/TECHNICAL_SPEC_RU.md").read_text(encoding="utf-8").replace("\u00a0", " ")
        budget = read_json(ROOT / "project.example.json")["budget"]
        for key in ("input_tokens", "output_tokens"):
            self.assertIn("| %s | %s |" % (key, format(budget[key], ",").replace(",", " ")), spec)
        for key in ("max_calls", "max_opus_calls"):
            self.assertIn("| %s | %d |" % (key, budget[key]), spec)
        roles = read_json(ROOT / "config/roles.json")
        table = {"Metadata": "metadata", "Bibliographer": "bibliographer", "Curator": "curator",
                 "Evolution": "evolution", "RNA-seq": "rnaseq", "Statistician": "statistician",
                 "Figures": "figures", "Theorist": "theorist", "Engineer": "engineer", "Writer": "writer",
                 "Auditor": "auditor", "Reviewer": "reviewer"}
        rows = [line for line in spec.splitlines() if re.match(r"^\| (Haiku|Sonnet|Opus): ", line)]
        seen = set()
        for row in rows:
            cells = [c.strip() for c in row.strip("|").split("|")]
            family, names = cells[0].split(": ")
            for name in names.split(", "):
                role = roles[table[name]]
                seen.add(table[name])
                self.assertEqual(role["model"], family.lower(), name)
                self.assertEqual(int(cells[1]), role["max_turns"], name)
                self.assertEqual(int(cells[2].replace(" ", "")), role["max_output_tokens"], name)
                reserve = [int(v.replace(" ", "")) for v in cells[3].split("/")]
                self.assertEqual(reserve, [role["reserve_input_tokens"], role["reserve_output_tokens"]], name)
                self.assertEqual(float(cells[4].replace(",", ".")), float(role["max_usd"]), name)
        self.assertEqual(seen, set(roles))
        self.assertIn("заданы %d LLM-задач" % len(read_json(ROOT / "config/tasks.json")), spec)
    def test_supplied_scripts_named_for_roles_exist(self):
        text = (ROOT / "docs/AGENT_INTERFACE.md").read_text(encoding="utf-8")
        text += (ROOT / "docs/manuscript_contract.md").read_text(encoding="utf-8")
        text += " ".join(t["instruction"] for t in read_json(ROOT / "config/tasks.json"))
        named = set(re.findall(r"/reference/((?:science|docs|config|templates|ygstress)/[A-Za-z0-9_./-]+\.[A-Za-z]+)", text))
        self.assertIn("science/render_submission.py", named)
        for name in named:
            self.assertTrue((ROOT / name).is_file(), name)
    def test_journal_style_copy_changes_only_the_two_headings(self):
        spec = importlib.util.spec_from_file_location("render_submission", ROOT / "science/render_submission.py")
        module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
        text = "\n".join("## %s\n\ntext of %s\n" % (name, name) for name in REQUIRED_SECTIONS)
        styled = module.journal_style(text)
        self.assertNotIn("## Title and author information", styled)
        self.assertIn("text of Title and author information", styled)
        self.assertIn("**Key words:** text of Key words", styled)
        self.assertNotIn("## Key words\n", styled)
        untouched = [n for n in REQUIRED_SECTIONS if n not in ("Title and author information", "Key words")]
        self.assertTrue(all("## %s\n" % n in styled for n in untouched))
        self.assertEqual(module.journal_style(styled), styled)


class SubmissionTests(TempTest):
    def make_package(self):
        for d in ("release", "manuscript", "analysis", "figures", "review", "reproducibility"):
            (self.root / d).mkdir()
        write_json(self.root / "release/receipt.json", {"status": "complete", "data_kind": "real"})
        write_json(self.root / "release/primary_result.json", {"estimate": .1})
        write_json(self.root / "release/independent_replay.json", {"status": "passed"})
        sentence = "The standardized excess was 0.1 in this structural fixture."
        special = {"Results": sentence, "Acknowledgements": "AI use (Claude) is disclosed in this fixture.", "Summary": "- Rationale of the structural test.\n- Simulated methods.\n- Simulated key results.\n- Structural conclusion.", "Key words": "ageing; expression; genes; plants; stress"}
        text = "\n\n".join("## " + s + "\n\n" + special.get(s, "This is a structural test fixture.")
                           for s in REQUIRED_SECTIONS)
        (self.root / "manuscript/article.md").write_text(text)
        for name in ("article.docx", "article.pdf", "supplement.md", "supplement.pdf", "cover_letter.md", "submission_checklist.md"):
            (self.root / "manuscript" / name).write_text("structural fixture, never biological evidence")
        (self.root / "manuscript/claims_to_text.tsv").write_text(
            (ROOT / "templates/claims_to_text.template.tsv").read_text().strip() + "\n" +
            "\t".join(["C1", "Results", sentence, "release/primary_result.json", "estimate", "0.1", "confirmatory", "fixture"]) + "\n")
        write_json(self.root / "analysis/claims.json", [dict(claim_id="C1", source_path="release/primary_result.json",
            source_sha256=sha256(self.root / "release/primary_result.json"), selector=["estimate"], estimate=.1,
            analysis_status="confirmatory", limitations="structural fixture")])
        fig = dict(data_kind="real", caption="fixture", n_definition="structural test", visually_reviewed=True, sha256={})
        for key, suffix in (("pdf", ".pdf"), ("svg", ".svg"), ("png", ".png"), ("source_data", ".tsv"), ("script", ".py")):
            name = "figures/f1" + suffix
            (self.root / name).write_text("structural fixture")
            fig[key] = name; fig["sha256"][key] = sha256(self.root / name)
        write_json(self.root / "figures/manifest.json", [fig])
        write_json(self.root / "reproducibility/replay.json", dict(status="passed", fresh_container=True, numeric_outputs_match=True))
        write_json(self.root / "review/journal_fit.json", dict(journal="New Phytologist", status="SUBMISSION_READY", publication_route="subscription"))
        write_json(self.root / "authors.json", dict(author_facts_confirmed=True, authors=[dict(name="TEST AUTHOR", affiliation="TEST ONLY")]))
    def ready(self):
        return validate(self.root, author_info=self.root / "authors.json")
    def test_structure_validation_is_not_semantic_truth(self):
        self.make_package()
        self.assertEqual(self.ready()["status"], "SUBMISSION_READY_FOR_AUTHOR_CHECK")
    def test_changed_numeric_source_and_missing_authorship_block(self):
        self.make_package()
        with self.assertRaises(ValueError): validate(self.root)
        write_json(self.root / "release/primary_result.json", {"estimate": .2})
        with self.assertRaises(ValueError): self.ready()
    def test_word_limit_and_synthetic_receipt_block(self):
        self.make_package()
        p = self.root / "manuscript/article.md"
        original = p.read_text()
        p.write_text(original.replace("## Summary\n\n- ", "## Summary\n\n- " + "word " * 200))
        with self.assertRaises(ValueError): self.ready()
        p.write_text(original.replace("## Results\n\n", "## Results\n\n" + "word " * 7500))
        with self.assertRaises(ValueError): self.ready()
        p.write_text(original.replace("## Discussion\n\n", "## Discussion\n\n" + "word " * 30))
        with self.assertRaises(ValueError): self.ready()
        p.write_text(original.replace("AI use (Claude) is disclosed in this fixture.", "Thanks."))
        with self.assertRaises(ValueError): self.ready()
        p.write_text(original.replace("- Simulated methods.", "- Simulated methods (Smith et al., 2020)."))
        with self.assertRaises(ValueError): self.ready()
        p.write_text(original.replace("ageing; expression", "expression; ageing"))
        with self.assertRaises(ValueError): self.ready()
        p.write_text(original.replace("- Structural conclusion.", ""))
        with self.assertRaises(ValueError): self.ready()
        p.write_text(original)
        self.assertEqual(self.ready()["status"], "SUBMISSION_READY_FOR_AUTHOR_CHECK")
        write_json(self.root / "release/receipt.json", {"status": "complete", "data_kind": "test"})
        with self.assertRaises(ValueError): self.ready()
    def test_confirmatory_number_must_stand_in_the_article(self):
        self.make_package()
        p = self.root / "manuscript/article.md"
        p.write_text(p.read_text().replace("excess was 0.1", "excess was 0.3"))
        with self.assertRaises(ValueError) as caught: self.ready()
        self.assertIn("not found verbatim", str(caught.exception))
        claims = read_json(self.root / "analysis/claims.json")
        with self.assertRaises(ValueError): check_claims_to_text(claims, [], "text")
        with self.assertRaises(ValueError): check_claims_to_text(claims, [dict(claim_id="C9", sentence="unknown claim sentence")], "text")
    def test_controller_replay_and_amendment_disclosure_are_required(self):
        self.make_package()
        write_json(self.root / "release/independent_replay.json", {"status": "failed"})
        with self.assertRaises(ValueError): self.ready()
        write_json(self.root / "release/independent_replay.json", {"status": "passed"})
        write_json(self.root / "release/receipt.json", {"status": "complete", "data_kind": "real",
                   "amendments": [{"number": 1, "reason": "header", "files": ["derive_effects.py"]}]})
        with self.assertRaises(ValueError): self.ready()
        p = self.root / "manuscript/article.md"
        p.write_text(p.read_text().replace("## Materials and Methods\n\n", "## Materials and Methods\n\nOne post-freeze amendment corrected a column name. "))
        self.assertEqual(self.ready()["status"], "SUBMISSION_READY_FOR_AUTHOR_CHECK")
    def test_parts_can_be_checked_before_the_package_exists(self):
        self.make_package()
        figures = read_json(self.root / "figures/manifest.json")
        self.assertEqual(check_figures(PathMap({"figures/": self.root / "figures"}), figures), 1)
        claims = read_json(self.root / "analysis/claims.json")
        self.assertEqual(check_claims(PathMap({"release/": self.root / "release", "analysis/": self.root / "analysis"}), claims), 1)
        with self.assertRaises(ValueError): check_claims(PathMap({"analysis/": self.root / "analysis"}), claims)
        with self.assertRaises(ValueError): check_claims(PathMap.single(self.root), [dict(claims[0], selector=None)])
        with self.assertRaises(ValueError): check_figures(PathMap.single(self.root), [dict(figures[0], visually_reviewed=False)])
        check_review(dict(journal="New Phytologist", status="BELOW_TARGET_EVIDENCE", publication_route="subscription"), require_ready=False)
        with self.assertRaises(ValueError): check_review(dict(journal="New Phytologist", status="READY", publication_route="subscription"), require_ready=False)
        check_replay(dict(status="failed", fresh_container=True, numeric_outputs_match=False), require_pass=False)
        with self.assertRaises(ValueError): check_replay(dict(status="failed", fresh_container=True, numeric_outputs_match=False))
    def test_examples_shipped_to_roles_have_the_checked_shape(self):
        claims = read_json(ROOT / "templates/claims.example.json")
        for claim in claims:
            for key in ("claim_id", "source_path", "source_sha256", "estimate", "analysis_status", "limitations"):
                self.assertIn(key, claim)
            self.assertTrue("selector" in claim or ("row_selector" in claim and "field" in claim))
        figure = read_json(ROOT / "templates/figures_manifest.example.json")[0]
        for key in ("pdf", "svg", "png", "source_data", "script", "sha256", "caption", "n_definition", "visually_reviewed"):
            self.assertIn(key, figure)
        check_review(read_json(ROOT / "templates/journal_fit.example.json"), require_ready=False)
        check_replay(read_json(ROOT / "templates/replay.example.json"), require_pass=False)
        contract_text = (ROOT / "docs/manuscript_contract.md").read_text()
        for section in REQUIRED_SECTIONS:
            self.assertIn("## " + section, contract_text)
    def test_archive_manifest_is_not_duplicated_on_rebuild(self):
        self.make_package(); write_json(self.root / "readiness.json", {"status": "TEST"})
        target = self.root.parent / (self.root.name + ".zip")
        try:
            archive_submission(self.root, target); archive_submission(self.root, target)
            with zipfile.ZipFile(target) as z:
                self.assertEqual(z.namelist().count("file_manifest.json"), 1)
                self.assertIsNone(z.testzip())
        finally: target.unlink(missing_ok=True)


if __name__ == "__main__":
    unittest.main()
