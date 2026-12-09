"""Local stand-ins for Docker and Claude so the whole controller can be exercised for free.

Nothing here talks to a network. ``FakeLab.execute`` replaces ``ygstress.executor.execute``:
- a Claude launch is answered by a deterministic "role" that writes the files a well-behaved
  agent would write (two calls per task: scripts and jobs first, inspection and report second);
- a scientific job is really executed with the local Python interpreter after the container
  paths in its arguments have been mapped to host folders;
- the offline preflight probe gets a canned ``system/init`` event.
All fixtures are synthetic (data_kind=test) and exist only to test controller mechanics.
"""
from __future__ import annotations
import io
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MODEL_IDS = {"sonnet": "claude-sonnet-5-5", "opus": "claude-opus-5-5", "haiku": "claude-haiku-5-5"}
SPECIES = ["sp0", "sp1", "sp2", "sp3"]
FIVE_TOOLS = ["Edit", "Glob", "Grep", "Read", "Write"]

GENERIC_JOB = '''"""Write the files listed in a JSON plan: {relative path: text}."""
import json, sys
from pathlib import Path
plan, root = json.loads(Path(sys.argv[1]).read_text()), Path(sys.argv[2])
for name, text in plan.items():
    target = root / name
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(text)
'''

DERIVE = '''"""Synthetic stand-in for a data-specific adapter (test fixture, not science)."""
import argparse, json, sys
from pathlib import Path
p = argparse.ArgumentParser()
p.add_argument("--group"); p.add_argument("--manifest"); p.add_argument("--features"); p.add_argument("--out")
a = p.parse_args()
entries = [e for e in json.loads(Path(a.manifest).read_text())
           if e["storage_group"] == a.group and e["request"].get("asset_type") == "raw_counts"]
if not entries:
    sys.exit("no raw_counts object for group " + a.group)
MODE = "__MODE__"
if MODE == "fail_on_validation" and a.group == "validation":
    raise KeyError("Geneid -- validation matrix has another header")
prefix = "disc" if a.group == "discovery" else "val"
lines = Path(a.features).read_text().splitlines()
header = lines[0].split("\\t")
rows = [dict(zip(header, line.split("\\t"))) for line in lines[1:]]
species = sorted({r["species"] for r in rows})
out = ["\\t".join(["species", "gene_id", "contrast_id", "study_id", "experiment_cluster", "taxonomic_family",
                   "stress", "control_mean", "log2fc", "lfc_se", "padj", "eligible"])]
first = True
for k, sp in enumerate(species):
    for r in sorted((r for r in rows if r["species"] == sp), key=lambda r: r["gene_id"]):
        n = int(r["gene_id"][1:])
        induced = n < (6 if r["age_class"] == "young" else 2)
        padj = "0.01" if induced else "0.9"
        if MODE == "nan_on_validation" and a.group == "validation" and first:
            padj, first = "NA", False
        out.append("\\t".join([sp, r["gene_id"], "cold1", "%s%d" % (prefix, k), "%se%d" % (prefix, k),
                               "fam%d" % (k // 2), "cold", "40", "2" if induced else "0", "0.2", padj, "1"]))
Path(a.out).write_text("\\n".join(out) + "\\n")
'''

INDEPENDENT = '''"""Independent recomputation of the primary estimate for the fixture (no reference import)."""
import argparse, json, math
from pathlib import Path
import pandas as pd
p = argparse.ArgumentParser()
for name in ("features", "effects", "contract", "out"):
    p.add_argument("--" + name)
a = p.parse_args()
c = json.loads(Path(a.contract).read_text())
f = pd.read_csv(a.features, sep="\\t", dtype=str, keep_default_na=False)
e = pd.read_csv(a.effects, sep="\\t", dtype=str, keep_default_na=False)
d = e.merge(f, on=["species", "gene_id"])
d = d[(d.eligible == "1") & (d.include_primary == "1") & d.age_class.isin(["young", "ancient"])].copy()
for col in ("control_mean", "cds_length", "gc", "mappability", "log2fc", "padj"):
    d[col] = d[col].astype(float)
cov = {"control": (1 + d.control_mean).map(math.log10), "length": d.cds_length.map(math.log10),
       "gc": d.gc, "mappability": d.mappability}
for key, values in cov.items():
    cuts = c["matching_cuts"][key]
    d["b_" + key] = [max(0, min(len(cuts) - 2, sum(v >= x for x in cuts) - 1)) for v in values]
d["hit"] = (d.log2fc >= c["induction_log2fc"]) & (d.padj <= c["fdr"])
per_contrast = []
for (sp, contrast), g in d.groupby(["species", "contrast_id"]):
    ny = yi = ai = 0.0
    total = (g.age_class == "young").sum()
    for _, cell in g.groupby(["b_control", "b_length", "b_gc", "b_mappability"]):
        y, o = cell[cell.age_class == "young"], cell[cell.age_class == "ancient"]
        if len(y) and len(o):
            ny += len(y); yi += y.hit.sum(); ai += len(y) * o.hit.mean()
    if ny >= c["minimum_matched_young"] and ny / total >= c["minimum_young_coverage"]:
        per_contrast.append(dict(family=g.taxonomic_family.iloc[0], species=sp,
                                 cluster=g.experiment_cluster.iloc[0], rd=(yi - ai) / ny))
t = pd.DataFrame(per_contrast)
estimate = None
if len(t):
    by_species = t.groupby(["family", "species", "cluster"]).rd.mean().groupby(["family", "species"]).mean()
    estimate = float(by_species.groupby("family").mean().mean())
Path(a.out).write_text(json.dumps({"estimate": estimate}))
'''


def fixture_features():
    header = ["species", "gene_id", "age_class", "age_node", "age_evidence_id", "gene_origin", "annotation_status",
              "orthogroup", "cds_length", "gc", "mappability", "include_primary", "exclusion_reason"]
    lines = ["\t".join(header)]
    for species in SPECIES:
        for age in ("young", "ancient"):
            for n in range(8):
                gene = age[0] + str(n)
                lines.append("\t".join([species, gene, age, "n1", "e1", "unresolved", "ok", species + gene,
                                        "1000", "0.5", "0.98", "1", ""]))
    return "\n".join(lines) + "\n"


def cohort_manifest():
    header = (ROOT / "templates/cohort_manifest.template.tsv").read_text().strip().split("\t")
    lines, n = ["\t".join(header)], 0
    for k, species in enumerate(SPECIES):
        for cohort, study, series in (("discovery", "disc%d" % k, "GSE10000%d" % k),
                                      ("validation", "val%d" % k, "GSE90000%d" % k)):
            for unit in range(6):
                n += 1
                row = dict(run_accession="SRR%07d" % n, study_id=study, study_accessions=series + ";PRJNA55%d%d" % (k, cohort == "validation"),
                           experiment_cluster=study + "e", biological_unit="%s_u%d" % (study, unit),
                           control_group=study + "_c", cohort=cohort, species=species, tissue="leaf", genotype="wt",
                           time_hours="24", stress="cold", taxonomic_family="fam%d" % (k // 2), duplicate_of="")
                lines.append("\t".join(row[c] for c in header))
    return "\n".join(lines) + "\n"


def sha256(path):
    import hashlib
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


class FakeOpener:
    def __init__(self):
        self.urls = []

    def open(self, request, timeout=None):
        self.urls.append(request.full_url)
        return io.BytesIO(b"synthetic archive payload for " + request.full_url.encode())


class FakeLab:
    """One simulated laboratory: scenario switches, a call log and the executor replacement."""

    def __init__(self, **scenario):
        self.scenario = scenario
        self.calls, self.commands, self.jobs = [], [], 0
        self.flags = set()
        # refuse = dict(task=ID, after_calls=K, times=N): the provider refuses N calls of the task in
        # a row, charging nothing, once K calls of that task have gone through.
        self.refuse = dict(scenario.get("refuse") or {})
        self.served = {}
        self.usage_fraction = scenario.get("usage_fraction", 0.2)
        self.runner = None

    # ------------------------------------------------------------------ plumbing
    @staticmethod
    def mounts(command):
        found = {}
        for i, token in enumerate(command):
            if token == "--mount":
                spec = dict(part.split("=", 1) for part in command[i + 1].split(",") if "=" in part)
                found[spec["dst"]] = Path(spec["src"])
        return found

    def execute(self, command, timeout, log_prefix):
        prefix = Path(log_prefix)
        prefix.parent.mkdir(parents=True, exist_ok=True)
        self.commands.append(list(command))
        mounts = self.mounts(command)
        if command[-1] == "infrastructure-probe":
            prefix.with_suffix(".stdout").write_text("")
            prefix.with_suffix(".stderr").write_text(self.scenario.get("probe_stderr", ""))
            return 125 if self.scenario.get("probe_stderr") else 0
        if "--network" in command and "claude" in command:
            return self.probe(command, prefix)
        if "claude" in command and "--model" in command:
            return self.claude(command, prefix, mounts)
        return self.science(command, prefix, mounts)

    def probe(self, command, prefix):
        tools = self.scenario.get("probe_tools", FIVE_TOOLS)
        event = {"type": "system", "subtype": "init", "tools": tools, "permissionMode": "dontAsk",
                 "mcp_servers": [], "model": "claude-haiku-5-5", "claude_code_version": "0.0.0-fake"}
        prefix.with_suffix(".stdout").write_text(json.dumps(event) + "\n" + json.dumps(
            {"type": "result", "is_error": True, "subtype": "success", "total_cost_usd": 0}) + "\n")
        prefix.with_suffix(".stderr").write_text("")
        return 1

    def science(self, command, prefix, mounts):
        self.jobs += 1
        image = self.runner.config["images"]["science"]
        tail = command[len(command) - command[::-1].index(image):]
        interpreter, script, args = tail[0], tail[1], tail[2:]

        def host(value):
            for container in sorted(mounts, key=len, reverse=True):
                if value == container or value.startswith(container + "/"):
                    return str(mounts[container]) + value[len(container):]
            return value
        script_host = host(script)
        if Path(script_host).name == "selftest_environment.py":
            out = Path(host(args[args.index("--out") + 1]))
            status = self.scenario.get("selftest_status", "passed")
            out.write_text(json.dumps({"status": status, "python": {"numpy": "x"}, "estimator": {"status": "passed"},
                                       "r_adapter": {"status": status, "data_kind": "test"},
                                       "tools": {"salmon": {"available": True, "version": "fake"},
                                                 "genmap": {"available": False}}}))
            prefix.with_suffix(".stdout").write_text("")
            prefix.with_suffix(".stderr").write_text("")
            return 0
        env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
        proc = subprocess.run([sys.executable, script_host] + [host(a) for a in args], capture_output=True,
                              text=True, timeout=120, cwd=str(mounts["/work"]), env=env)
        prefix.with_suffix(".stdout").write_text(proc.stdout)
        prefix.with_suffix(".stderr").write_text(proc.stderr)
        return proc.returncode

    def claude(self, command, prefix, mounts):
        brief = json.loads(command[-1])
        task, feedback = brief["task"], brief["feedback"]
        model = command[command.index("--model") + 1]
        model_id = MODEL_IDS.get(model, model)
        role = self.runner.roles[task["role"]]
        outcome = self.role(task, mounts["/work"], mounts["/inputs"], feedback, brief)
        self.calls.append((task["id"], model_id, outcome))
        usage = {"input_tokens": int(role["reserve_input_tokens"] * self.usage_fraction),
                 "cache_read_input_tokens": int(role["reserve_input_tokens"] * self.usage_fraction * 4),
                 "output_tokens": int(role["reserve_output_tokens"] * self.usage_fraction)}
        models = {model_id: {}}
        if self.scenario.get("auxiliary_model") and "haiku" not in model_id:
            models["claude-haiku-5-5"] = {}
        result = {"type": "result", "is_error": outcome != "ok",
                  "subtype": {"ok": "success", "max_turns": "error_max_turns", "api": "success"}[outcome],
                  "total_cost_usd": role["max_usd"] * self.usage_fraction, "usage": usage, "num_turns": 5,
                  "modelUsage": models}
        if outcome == "api":
            result.update(total_cost_usd=0, usage={"input_tokens": 0, "output_tokens": 0}, modelUsage={},
                          result="API Error: overloaded", api_error="overloaded")
        prefix.with_suffix(".stdout").write_text(json.dumps(result))
        prefix.with_suffix(".stderr").write_text("")
        return 0 if outcome == "ok" else 1

    # ------------------------------------------------------------------ the simulated roles
    @staticmethod
    def put(work, name, content):
        path = Path(work) / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content if isinstance(content, str) else json.dumps(content, indent=1), encoding="utf-8")

    def report(self, work, task, status, **extra):
        checks = []
        if status == "complete":
            checks = [dict(name=c, passed=True, artifact="/work/" + task["outputs"][0]) for c in task["required_checks"]]
        body = dict(status=status, summary=extra.pop("summary", "simulated role"), checks=checks, code_files=[],
                    copy_files=[], evidence_requests=[], compute_jobs=[], revision_requests=[], blocker=None)
        body.update(extra)
        self.put(work, "report.json", body)

    def once(self, flag):
        if flag in self.flags:
            return False
        self.flags.add(flag)
        return True

    def role(self, task, work, inputs, feedback, brief):
        tid, s = task["id"], self.scenario
        first = feedback.get("note") == "First attempt"
        if tid == "smoke":
            token = (inputs / "smoke/token.txt").read_text().strip()
            self.put(work, "echo.txt", token if not s.get("smoke_wrong_token") else "wrong")
            self.put(work, "smoke_job.py", "import json\nopen('/dev/null').close()\n"
                     "import pathlib, sys\npathlib.Path(sys.argv[1]).write_text(json.dumps({'ok': True}))\n")
            self.report(work, task, "complete", code_files=["smoke_job.py"],
                        compute_jobs=[dict(runtime="python", script="smoke_job.py", args=["/work/job_ok.json"],
                                           outputs=["job_ok.json"])])
            return "ok"
        if s.get("api_error_once") == tid and self.once("api"):
            return "api"
        if (self.refuse.get("task") == tid and self.refuse.get("times", 0) > 0
                and self.served.get(tid, 0) >= self.refuse.get("after_calls", 0)):
            self.refuse["times"] -= 1
            return "api"
        self.served[tid] = self.served.get(tid, 0) + 1
        if s.get("audit_revision") and tid == "07_audit" and self.once("audit_revision"):
            self.put(work, "pre_audit.json", {"status": "revise"})
            self.report(work, task, "needs_work", revision_requests=[
                dict(task_id="05_bias_pilot", reason="power simulation too optimistic")])
            return "ok"
        if s.get("pilot_revision") and tid == "05_bias_pilot" and self.once("pilot_revision"):
            self.report(work, task, "needs_work", revision_requests=[
                dict(task_id="04_discovery_rna", reason="alignment ambiguity unresolved")])
            return "ok"
        if s.get("blocked_task") == tid:
            self.report(work, task, "blocked", blocker="verified author facts are missing")
            return "ok"
        if s.get("no_report_once") == tid and self.once("no_report"):
            return "max_turns"
        # Pure reading-and-writing tasks finish in one call.
        if tid in ("07_audit", "05b_hypotheses", "00b_search_protocol", "08b_freeze_audit"):
            for name in task["outputs"]:
                status = {"freeze_audit.json": "APPROVE"}.get(name, "ok")
                self.put(work, name, {"status": status} if name.endswith(".json") else "simulated\n")
            if tid == "08b_freeze_audit" and s.get("audit_rejects_freeze") and self.once("reject_freeze"):
                self.put(work, "freeze_audit.json", {"status": "REVISE"})
            self.report(work, task, "complete")
            return "ok"
        if first or feedback.get("error"):
            return self.first_call(task, work, inputs, feedback)
        return self.second_call(task, work, inputs)

    def first_call(self, task, work, inputs, feedback):
        tid, s = task["id"], self.scenario
        plan = {name: (json.dumps({"simulated": tid, "status": "PROCEED"}) if name.endswith(".json") else "simulated\n")
                for name in task["outputs"]}
        evidence, copies, code = [], [], ["make_outputs.py", "plan.json"]
        if tid == "02_cohorts":
            plan["cohort_manifest.tsv"] = cohort_manifest()
        if tid == "03_age":
            plan["features.tsv"] = fixture_features()
        if tid in ("00_novelty", "01_catalog"):
            evidence = [dict(kind="ncbi_search", db="gds", query="plants stress " + tid, retmax=5,
                             reason="missing_metadata", selection_rationale="Registered query")]
        if tid == "04_discovery_rna":
            evidence = [dict(kind="download", url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE10000%d_counts.txt.gz" % k,
                             asset_type="raw_counts", source_study_id="disc%d" % k, reason="replication_gap",
                             selection_rationale="Locked discovery study") for k in range(len(SPECIES))]
            self.put(work, "derive_effects.py", DERIVE.replace("__MODE__", "ok"))
            code += ["derive_effects.py"]
            jobs = [dict(runtime="python", script="/work/derive_effects.py",
                         args=["--group", "discovery", "--manifest", "/work/dataset_manifest.json",
                               "--features", "/inputs/03_age/features.tsv", "--out", "/work/discovery_effects.tsv"],
                         outputs=["/work/discovery_effects.tsv"])]
            plan.pop("discovery_effects.tsv")
        else:
            jobs = []
        if tid == "06_engineer":
            plan.pop("derive_effects.py"), plan.pop("independent_primary.py")
            self.put(work, "derive_effects.py", DERIVE.replace("__MODE__", s.get("derive_mode", "ok")))
            self.put(work, "independent_primary.py", INDEPENDENT if not s.get("independent_imports_reference")
                     else "import ygstress.analysis\n")
        if tid == "08_protocol":
            contract = json.loads((ROOT / "templates/contract.example.json").read_text())
            contract.update(young_definition="supported terminal lineage class", age_reference_panel=["panel-v1"],
                            minimum_matched_young=2, minimum_taxonomic_families=2, bootstrap_replicates=1000,
                            minimum_relevant_risk_difference=0.05,
                            expected_contrasts=[dict(species=sp, contrast_id="cold1") for sp in SPECIES])
            if s.get("contract_gap_once") and not feedback.get("error"):
                contract.pop("continuous_effect_clip")
            job = json.loads((ROOT / "templates/derivation_job.example.json").read_text())
            for key in ("args", "rehearsal_args"):
                job[key] = [a for i, a in enumerate(job[key]) if a != "--samples" and job[key][i - 1] != "--samples"]
            job["timeout_seconds"] = 120
            plan = {"sample_manifest.tsv": "sample_id\nx\n", "protocol.md": "# protocol\n",
                    "contract.proposed.json": json.dumps(contract), "derivation_job.json": json.dumps(job),
                    "validation_downloads.json": json.dumps([
                        dict(kind="download", url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE90000%d_counts.txt.gz" % k,
                             asset_type="raw_counts", source_study_id="val%d" % k, reason="replication_gap",
                             selection_rationale="Locked validation study") for k in range(len(SPECIES))])}
            copies = [dict(input="/inputs/03_age/features.tsv", output="/work/features.tsv")] + [
                dict(input="06_engineer/" + n, output=n)
                for n in ("derive_effects.py", "prespecified_secondary.py", "independent_primary.py")]
        if tid == "10_synthesis":
            source = inputs / "release/primary_result.json"
            result = json.loads(source.read_text())
            plan["analysis/claims.json"] = json.dumps([dict(
                claim_id="C1", source_path="release/primary_result.json", source_sha256=sha256(source),
                selector=["estimate"], estimate=result["estimate"], analysis_status="confirmatory",
                limitations="simulated")])
        if tid == "11_figures":
            plan = {"figures/source_manifest.tsv": "figure\tsource\n"}
            for suffix in (".pdf", ".svg", ".png", ".tsv", ".py"):
                plan["figures/f1" + suffix] = "simulated figure asset\n"
        if tid == "12_article":
            from ygstress.publication import REQUIRED_SECTIONS
            methods = "Simulated structural text." + (" One amendment of the derivation is disclosed here."
                                                      if s.get("disclose_amendment", True) else "")
            body = {name: "Simulated structural text." for name in REQUIRED_SECTIONS}
            body["Summary"] = "- Rationale of the structural test.\n- Simulated methods.\n- Simulated key results.\n- Structural conclusion."
            body["Key words"] = "ageing; expression; genes; plants; stress"
            body["Materials and Methods"] = methods
            body["Acknowledgements"] = "Claude (an AI tool) was used as described in the structural test."
            body["Results"] = "The primary estimate was simulated for this structural test."
            plan["manuscript/article.md"] = "\n\n".join("## %s\n\n%s" % (k, v) for k, v in body.items())
            plan["manuscript/claims_to_text.tsv"] = (
                "claim_id\tsection\tsentence\tsource_path\tselector\testimate\tanalysis_status\tlimitations\n"
                "C1\tResults\tThe primary estimate was simulated for this structural test.\t"
                "release/primary_result.json\testimate\t0\tconfirmatory\tsimulated\n")
        if tid == "13_review":
            plan["review/journal_fit.json"] = json.dumps(dict(journal="New Phytologist", publication_route="subscription",
                                                              status=s.get("review_status", "SUBMISSION_READY")))
            plan["reproducibility/replay.json"] = json.dumps(dict(status="passed", fresh_container=True,
                                                                   numeric_outputs_match=True))
        self.put(work, "make_outputs.py", GENERIC_JOB)
        self.put(work, "plan.json", plan)
        jobs = [dict(runtime="python", script="make_outputs.py", args=["/work/plan.json", "/work"],
                     outputs=list(plan), timeout_seconds=60)] + jobs
        self.report(work, task, "needs_work", code_files=code, copy_files=copies, evidence_requests=evidence,
                    compute_jobs=jobs, summary="scripts written; outputs are inspected in the next call")
        return "ok"

    def second_call(self, task, work, inputs):
        tid, s = task["id"], self.scenario
        code = ["make_outputs.py", "plan.json"]
        if tid == "04_discovery_rna":
            code += ["derive_effects.py"]
        if tid == "11_figures":
            figure = dict(data_kind="real", caption="simulated", n_definition="simulated", visually_reviewed=True, sha256={})
            for key, suffix in (("pdf", ".pdf"), ("svg", ".svg"), ("png", ".png"), ("source_data", ".tsv"), ("script", ".py")):
                figure[key] = "figures/f1" + suffix
                figure["sha256"][key] = sha256(work / figure[key])
            self.put(work, "figures/manifest.json", [figure])
            code += ["figures/f1" + x for x in (".pdf", ".svg", ".png", ".tsv", ".py")]
        if tid == "12_article":
            code += ["manuscript/article.md"]
        self.report(work, task, "complete", code_files=code)
        if s.get("max_turns_with_report") == tid and self.once("max_turns_with_report"):
            return "max_turns"
        return "ok"


def build(tmp, lab, *, shipped_limits=True, ready=True, approval=True, **autonomy):
    """A Runner in ``tmp`` wired to ``lab``; preflight and smoke are pre-marked unless ready=False."""
    from ygstress.common import read_json, write_json
    from ygstress.runner import Runner, load_config
    tmp = Path(tmp)
    config = read_json(ROOT / "project.example.json")
    for key, name in (("work_dir", "work"), ("control_dir", "control"), ("data_dir", "data"),
                      ("user_supplied_dir", "user_supplied")):
        config[key] = str(tmp / name)
    config["author_info"] = str(tmp / "authors.json")
    config["budget"]["total_usd"] = 1000
    if not shipped_limits:
        config["budget"].update(input_tokens=10 ** 12, output_tokens=10 ** 12, max_calls=10 ** 6, max_opus_calls=10 ** 6)
    config["autonomy"]["require_freeze_approval"] = approval
    config["autonomy"]["provider_retry_seconds"] = 0
    config["autonomy"].update(autonomy)
    write_json(tmp / "authors.json", dict(author_facts_confirmed=True, authors=[dict(name="TEST", affiliation="TEST")]))
    write_json(tmp / "project.local.json", config)
    runner = Runner(load_config(tmp / "project.local.json"))
    runner.broker.opener = FakeOpener()
    runner.broker.sleep = lambda _: None
    lab.runner = runner
    if ready:
        write_json(runner.control / "preflight.json", {"status": "passed", "images": runner.config["images"]})
        runner.state["smoke"] = {"status": "passed", "images": runner.config["images"]}
        runner.save()
    return runner
