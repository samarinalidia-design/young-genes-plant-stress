"""The controller from the first task to the submission archive, with stand-ins for Docker and Claude.

These tests cost nothing and reach no network. They cover the control flow that unit tests
cannot: calls and feedback, budget admission, revisions, the pre-freeze rehearsal, the human
release of the freeze, structural validation before the one-shot reservation, amendments,
the preflight and the smoke test. All data are synthetic fixtures (data_kind=test).
"""
from __future__ import annotations
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from ygstress import preflight as preflight_module
from ygstress.common import read_json, write_json
from ygstress.runner import BudgetExceeded, Runner, load_config
from ygstress.cohorts import DerivationDefect
import fake_runtime
from fake_runtime import FakeLab, build, DERIVE


class PipelineTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.tmp = Path(self.temp.name)
        # The controller refuses to start without a docker executable and an API key. Both are
        # replaced by stand-ins here, so the tests must not depend on what this computer has.
        for patcher in (patch.dict(os.environ, {"ANTHROPIC_API_KEY": "not-a-real-key-for-tests"}),
                        patch("shutil.which", lambda name, *args, **kwargs: "/usr/bin/" + str(name))):
            patcher.start()
            self.addCleanup(patcher.stop)

    def tearDown(self):
        self.temp.cleanup()

    def lab(self, **scenario):
        options = {k: scenario.pop(k) for k in ("shipped_limits", "ready", "approval") if k in scenario}
        autonomy = scenario.pop("autonomy", {})
        lab = FakeLab(**scenario)
        runner = build(self.tmp, lab, **options, **autonomy)
        return lab, runner

    def run_mode(self, lab, mode="all", runner=None):
        runner = runner or lab.runner
        with patch("ygstress.runner.execute", lab.execute), patch("ygstress.preflight.execute", lab.execute):
            runner.run(mode)
        return read_json(runner.control / "state.json")

    def reopen(self, lab):
        """A new controller process on the same folders, as after a restart."""
        runner = Runner(load_config(self.tmp / "project.local.json"))
        runner.broker.opener, runner.broker.sleep = fake_runtime.FakeOpener(), (lambda _: None)
        lab.runner = runner
        return runner

    def calls(self, lab):
        counts = {}
        for task_id, _, _ in lab.calls:
            counts[task_id] = counts.get(task_id, 0) + 1
        return counts


class FullRunTests(PipelineTest):
    def test_complete_run_with_shipped_limits_and_human_release_of_the_freeze(self):
        lab, runner = self.lab(approval=True)
        state = self.run_mode(lab)
        self.assertEqual(state["status"], "AWAITING_FREEZE_APPROVAL")
        self.assertIn("approve-freeze", state["next_action"])
        self.assertFalse((runner.control / "freeze.json").exists())
        self.assertFalse((runner.data / "validation/objects").exists())
        rehearsal = read_json(Path(state["tasks"]["08_protocol"]["directory"]) / "rehearsal.json")
        self.assertEqual(rehearsal["independent"]["status"], "passed")
        self.assertAlmostEqual(rehearsal["reference_estimate"], 0.5)
        # The rehearsal sees what the confirmation will see: the package itself, not the task's dependencies.
        rehearsed = [lab.mounts(c) for c in lab.commands if str(lab.mounts(c).get("/work", "")).endswith("_rehearsal")]
        self.assertEqual(len(rehearsed), 2)
        for mounts in rehearsed:
            self.assertTrue(str(mounts["/inputs"]).endswith("_rehearsal_package"))
            self.assertTrue((mounts["/inputs"] / "contract.json").is_file())
            self.assertFalse((mounts["/inputs"] / "03_age").exists())

        runner = self.reopen(lab)
        runner.approve_freeze("reviewed contract and rehearsal")
        state = self.run_mode(lab)
        self.assertEqual(state["status"], "SUBMISSION_READY_FOR_AUTHOR_CHECK")
        control = runner.control
        receipt = read_json(control / "confirmation/receipt.json")
        self.assertEqual((receipt["status"], receipt["decision_category"], receipt["amendments"]),
                         ("complete", "positive_and_relevant", []))
        self.assertEqual(read_json(control / "confirmation/independent_replay.json")["status"], "passed")
        self.assertTrue((control / "New_Phytologist_submission.zip").exists())
        totals = runner.ledger.totals()
        self.assertEqual(set(self.calls(lab)), {t["id"] for t in runner.tasks})
        self.assertLess(totals["calls"], runner.config["budget"]["max_calls"])
        self.assertLessEqual(totals["opus_calls"], runner.config["budget"]["max_opus_calls"])

    def test_approval_is_void_when_the_protocol_changes_afterwards(self):
        lab, runner = self.lab(approval=True)
        self.run_mode(lab)
        runner = self.reopen(lab)
        runner.approve_freeze("first look")
        record = runner.state["tasks"]["08_protocol"]
        record["sha256"] = dict(record["sha256"], **{"protocol.md": "0" * 64})
        with self.assertRaises(Exception):
            runner.check_freeze_approval()

    def test_validation_objects_are_invisible_to_jobs_before_the_freeze(self):
        lab, runner = self.lab(approval=False)
        self.run_mode(lab, "pre")
        for command in lab.commands:
            if runner.config["images"]["science"] in command:
                self.assertNotIn("/datasets/validation", " ".join(command))
        self.assertEqual(read_json(runner.control / "state.json")["status"], "PROTOCOL_READY_FOR_FREEZE")
        self.assertFalse((runner.control / "freeze.json").exists())

    def test_agents_never_get_a_shell_or_the_bare_tool_set(self):
        lab, runner = self.lab(approval=False)
        self.run_mode(lab, "pilot")
        launches = [c for c in lab.commands if "claude" in c and "--model" in c]
        self.assertTrue(launches)
        for command in launches:
            self.assertNotIn("--bare", command)
            self.assertEqual(command[command.index("--tools") + 1], "Read,Write,Edit,Glob,Grep")
            brief = json.loads(command[-1])
            self.assertTrue(all(p.startswith("/reference/docs/spec/S") for p in brief["spec_sections"]))


class CallHandlingTests(PipelineTest):
    def test_pilot_stops_after_the_bias_pilot_and_only_when_it_is_complete(self):
        lab, runner = self.lab(pilot_revision=True, approval=False)
        state = self.run_mode(lab, "pilot")
        self.assertEqual(state["status"], "PILOT_COMPLETE")
        self.assertEqual(state["tasks"]["05_bias_pilot"]["status"], "complete")
        self.assertEqual(state["tasks"]["04_discovery_rna"]["version"], 2)
        self.assertNotIn("05b_hypotheses", self.calls(lab))
        relaunch = [c for c in lab.commands if "claude" in c and "--model" in c
                    and json.loads(c[-1])["task"]["id"] == "04_discovery_rna"][-1]
        self.assertTrue(any(t.endswith("dst=/previous,readonly") for t in relaunch))
        self.assertIn("previous_version", json.loads(relaunch[-1])["feedback"])

    def test_turn_limit_with_a_finished_report_does_not_waste_the_call(self):
        lab, runner = self.lab(max_turns_with_report="01_catalog", approval=False)
        state = self.run_mode(lab, "pilot")
        self.assertEqual(self.calls(lab)["01_catalog"], 2)
        self.assertEqual(state["tasks"]["01_catalog"]["status"], "complete")

    def test_turn_limit_without_report_gets_a_precise_continuation_message(self):
        lab, runner = self.lab(no_report_once="00_novelty", approval=False)
        self.run_mode(lab, "pilot")
        second = [c for c in lab.commands if "claude" in c and "--model" in c][1]
        feedback = json.loads(second[-1])["feedback"]
        self.assertIn("report.json", feedback["error"])
        self.assertIn("kept", feedback["error"])

    def test_refused_unbilled_call_is_repeated_and_uses_neither_quota_nor_a_call_of_the_task(self):
        lab, runner = self.lab(api_error_once="07_audit", approval=False)
        state = self.run_mode(lab, "pre")
        totals = runner.ledger.totals()
        self.assertEqual(totals["void_calls"], 1)
        self.assertEqual(totals["opus_calls"], 2)
        self.assertEqual(state["tasks"]["07_audit"]["calls"], 1)
        self.assertEqual(self.calls(lab)["07_audit"], 2)

    def test_repeated_refusal_stops_the_run_and_the_task_continues_in_place(self):
        """A usage limit of a subscription or an exhausted credit: stop cleanly, resume the same call."""
        lab, runner = self.lab(refuse=dict(task="04_discovery_rna", after_calls=1, times=2), approval=False)
        with self.assertRaises(RuntimeError) as stopped:
            self.run_mode(lab, "pilot")
        self.assertIn("overloaded", str(stopped.exception))
        state = read_json(runner.control / "state.json")
        self.assertEqual(state["status"], "PROVIDER_STOP")
        self.assertIn("charged nothing", state["next_action"])
        paused = state["tasks"]["04_discovery_rna"]
        self.assertEqual((paused["status"], paused["version"], paused["round"]), ("paused", 1, 2))
        self.assertEqual(runner.ledger.totals()["void_calls"], 2)
        spent = runner.ledger.totals()["calls"]
        state = self.run_mode(lab, "pilot")
        self.assertEqual(state["status"], "PILOT_COMPLETE")
        self.assertEqual(state["tasks"]["04_discovery_rna"]["version"], 1)
        self.assertNotIn("next_action", state)
        briefs = [json.loads(c[-1]) for c in lab.commands if "claude" in c and "--model" in c]
        numbers = [b["call"]["number"] for b in briefs if b["task"]["id"] == "04_discovery_rna"]
        # call 1 served, call 2 refused twice, then call 2 again after the pause, then the rest
        self.assertEqual(numbers[:4], [1, 2, 2, 2])
        resumed = [b for b in briefs if b["task"]["id"] == "04_discovery_rna"][3]
        self.assertIn("your_previous_summary", resumed["feedback"])
        self.assertGreater(self.reopen(lab).ledger.totals()["calls"], spent)

    def test_budget_stop_resumes_the_task_in_place_after_the_limit_is_raised(self):
        lab, runner = self.lab(approval=False)
        path = self.tmp / "project.local.json"
        config = read_json(path)
        config["budget"]["total_usd"] = 9
        write_json(path, config)
        runner = self.reopen(lab)
        with self.assertRaises(BudgetExceeded):
            self.run_mode(lab, "pilot")
        state = read_json(runner.control / "state.json")
        self.assertEqual(state["status"], "BUDGET_STOP")
        self.assertIn("configure.py --budget-usd", state["next_action"])
        paused = [name for name, record in state["tasks"].items() if record["status"] == "paused"]
        self.assertEqual(len(paused), 1)
        before = state["tasks"][paused[0]]
        config["budget"]["total_usd"] = 1000
        write_json(path, config)
        self.reopen(lab)
        state = self.run_mode(lab, "pilot")
        self.assertEqual(state["status"], "PILOT_COMPLETE")
        self.assertEqual(state["tasks"][paused[0]]["version"], before["version"])
        self.assertTrue(all(record["version"] == 1 for record in state["tasks"].values()))

    def test_auxiliary_model_is_recorded_not_fatal(self):
        lab, runner = self.lab(auxiliary_model=True, approval=False)
        state = self.run_mode(lab, "pilot")
        self.assertEqual(state["status"], "PILOT_COMPLETE")
        self.assertEqual(state["auxiliary_models"], ["claude-haiku-5-5"])
        self.assertEqual(read_json(runner.control / "resolved_models.json")["sonnet"], "claude-sonnet-5-5")

    def test_blocker_reported_by_a_role_ends_the_task_at_once(self):
        lab, runner = self.lab(blocked_task="02_cohorts", approval=False)
        with self.assertRaises(RuntimeError):
            self.run_mode(lab, "pilot")
        self.assertEqual(self.calls(lab)["02_cohorts"], 1)
        state = read_json(runner.control / "state.json")
        self.assertEqual(state["status"], "BLOCKED")
        self.assertIn("author facts", state["tasks"]["02_cohorts"]["error"])

    def test_audit_revision_fits_the_shipped_opus_quota(self):
        lab, runner = self.lab(audit_revision=True, approval=False)
        state = self.run_mode(lab, "all")
        self.assertEqual(state["status"], "SUBMISSION_READY_FOR_AUTHOR_CHECK")
        self.assertEqual(state["repair_cycles"], 1)
        self.assertEqual(state["tasks"]["06_engineer"]["version"], 2)

    def test_operator_instruction_reaches_the_reopened_task(self):
        lab, runner = self.lab(approval=False)
        self.run_mode(lab, "pilot")
        runner = self.reopen(lab)
        record = runner.reopen_task("03_age", "use the wider outgroup panel for the age classes", operator="pi")
        self.assertEqual(record["reopened"], ["03_age", "04_discovery_rna", "05_bias_pilot"])
        state = self.run_mode(lab, "pilot")
        self.assertEqual(state["status"], "PILOT_COMPLETE")
        self.assertEqual((state["tasks"]["02_cohorts"]["version"], state["tasks"]["03_age"]["version"]), (1, 2))
        self.assertEqual(state["repair_cycles"], 0)
        briefs = [json.loads(c[-1]) for c in lab.commands if "claude" in c and "--model" in c]
        redone = [b for b in briefs if b["task"]["id"] == "03_age" and b["feedback"].get("revision_request")]
        self.assertEqual(redone[0]["feedback"]["revision_request"]["requested_by"], "operator:pi")
        self.assertIn("wider outgroup", redone[0]["feedback"]["revision_request"]["requests"][0]["reason"])
        self.assertIn("previous_version", redone[0]["feedback"])

    def test_zero_budget_makes_no_call(self):
        lab, runner = self.lab(approval=False)
        runner.config["budget"]["total_usd"] = 0
        with self.assertRaises(BudgetExceeded):
            self.run_mode(lab, "pilot")
        self.assertEqual(lab.calls, [])


class FreezeSafetyTests(PipelineTest):
    def test_contract_defect_is_returned_to_the_statistician_before_any_freeze(self):
        lab, runner = self.lab(contract_gap_once=True, approval=False)
        state = self.run_mode(lab, "pre")
        self.assertEqual(state["status"], "PROTOCOL_READY_FOR_FREEZE")
        self.assertEqual(self.calls(lab)["08_protocol"], 4)
        feedback = [json.loads(c[-1])["feedback"] for c in lab.commands if "claude" in c and "--model" in c
                    and json.loads(c[-1])["task"]["id"] == "08_protocol"]
        self.assertTrue(any("continuous_effect_clip" in str(f.get("error", "")) for f in feedback))

    def test_freeze_audit_must_approve(self):
        lab, runner = self.lab(audit_rejects_freeze=True, approval=False)
        state = self.run_mode(lab, "pre")
        self.assertEqual(self.calls(lab)["08b_freeze_audit"], 2)
        self.assertEqual(state["status"], "PROTOCOL_READY_FOR_FREEZE")

    def test_independent_estimator_may_not_wrap_the_reference(self):
        lab, runner = self.lab(independent_imports_reference=True, approval=False,
                               autonomy={"max_rounds_per_task": 2})
        for task in runner.tasks:
            task["max_rounds"] = 2
        with self.assertRaises(RuntimeError):
            self.run_mode(lab, "pre")
        self.assertIn("independent", read_json(runner.control / "state.json")["tasks"]["06_engineer"]["error"])

    def test_derivation_failure_on_validation_is_repaired_by_a_logged_amendment(self):
        lab, runner = self.lab(derive_mode="fail_on_validation", approval=False)
        with self.assertRaises(DerivationDefect):
            self.run_mode(lab, "all")
        control = runner.control
        state = read_json(control / "state.json")
        self.assertEqual(state["status"], "DERIVATION_DEFECT")
        self.assertTrue((control / "freeze.json").exists())
        self.assertFalse((control / "confirmation/one_shot.lock").exists())
        self.assertIn("amend", read_json(control / "derivation_defect.json")["next_action"])

        fixed = self.tmp / "fixed_derive_effects.py"
        fixed.write_text(DERIVE.replace("__MODE__", "ok"))
        runner = self.reopen(lab)
        with self.assertRaises(ValueError):
            runner.amend("The validation matrices name the gene column differently", {"contract.json": fixed})
        runner.amend("The validation matrices name the gene column differently", {"derive_effects.py": fixed})
        state = self.run_mode(lab, "all")
        self.assertEqual(state["status"], "SUBMISSION_READY_FOR_AUTHOR_CHECK")
        receipt = read_json(control / "confirmation/receipt.json")
        self.assertEqual([a["number"] for a in receipt["amendments"]], [1])
        self.assertTrue((control / "amendments/001/original/derive_effects.py").exists())
        with self.assertRaises(ValueError):
            self.reopen(lab).amend("A second change after the analysis has run is refused", {"derive_effects.py": fixed})

    def test_malformed_validation_table_never_consumes_the_single_analysis(self):
        lab, runner = self.lab(derive_mode="nan_on_validation", approval=False)
        with self.assertRaises(DerivationDefect):
            self.run_mode(lab, "all")
        control = runner.control
        self.assertEqual(read_json(control / "state.json")["status"], "DERIVATION_DEFECT")
        self.assertFalse((control / "confirmation/one_shot.lock").exists())
        self.assertFalse((control / "confirmation/primary_result.json").exists())
        with self.assertRaises(DerivationDefect):
            self.run_mode(lab, "confirm", self.reopen(lab))
        self.assertFalse((control / "confirmation/one_shot.lock").exists())

    def test_amendment_must_be_disclosed_in_methods(self):
        lab, runner = self.lab(derive_mode="fail_on_validation", approval=False, disclose_amendment=False,
                               autonomy={"max_rounds_per_task": 2})
        with self.assertRaises(DerivationDefect):
            self.run_mode(lab, "all")
        fixed = self.tmp / "fixed_derive_effects.py"
        fixed.write_text(DERIVE.replace("__MODE__", "ok"))
        runner = self.reopen(lab)
        for task in runner.tasks:
            task["max_rounds"] = 2
        runner.amend("The validation matrices name the gene column differently", {"derive_effects.py": fixed})
        with self.assertRaises(RuntimeError):
            self.run_mode(lab, "all", runner)
        self.assertIn("amend", read_json(runner.control / "state.json")["tasks"]["12_article"]["error"].lower())

    def test_below_target_review_is_a_recorded_outcome(self):
        lab, runner = self.lab(review_status="BELOW_TARGET_EVIDENCE", approval=False)
        state = self.run_mode(lab, "all")
        self.assertEqual(state["status"], "BELOW_TARGET_EVIDENCE")
        self.assertFalse((runner.control / "New_Phytologist_submission.zip").exists())


class ReadinessTests(PipelineTest):
    def test_no_paid_call_before_preflight_and_smoke(self):
        lab, runner = self.lab(ready=False, approval=False)
        with self.assertRaises(RuntimeError) as caught:
            self.run_mode(lab, "pilot")
        self.assertIn("doctor", str(caught.exception))
        self.assertEqual(lab.calls, [])

    def test_preflight_then_smoke_then_run(self):
        lab, runner = self.lab(ready=False, approval=False)
        with patch("ygstress.runner.execute", lab.execute), patch("ygstress.preflight.execute", lab.execute), \
                patch("ygstress.preflight._image_check", lambda config: {"passed": True, "images": {}}), \
                patch("ygstress.preflight.shutil.which", lambda name: "/usr/bin/" + name):
            record = preflight_module.preflight(runner)
            self.assertEqual(record["status"], "passed", record)
            self.assertEqual(record["checks"]["claude_cli"]["session"]["tools"], fake_runtime.FIVE_TOOLS)
            self.assertEqual(record["checks"]["science_image"]["missing_tools"], ["genmap"])
            self.assertTrue((runner.reference / "runtime/tools.json").exists())
            with self.assertRaises(RuntimeError) as caught:
                runner.run("pilot")
            self.assertIn("smoke", str(caught.exception))
            smoke = preflight_module.smoke(runner)
            self.assertEqual(smoke["status"], "passed", smoke)
            self.assertTrue(all(smoke["checks"].values()))
            self.assertEqual(runner.ledger.totals()["calls"], 1)
            runner.run("pilot")
        self.assertEqual(read_json(runner.control / "state.json")["status"], "PILOT_COMPLETE")

    def test_preflight_rejects_a_session_without_the_planner_tools(self):
        lab, runner = self.lab(ready=False, approval=False, probe_tools=["Edit", "Read"])
        with patch("ygstress.runner.execute", lab.execute), patch("ygstress.preflight.execute", lab.execute), \
                patch("ygstress.preflight._image_check", lambda config: {"passed": True, "images": {}}), \
                patch("ygstress.preflight.shutil.which", lambda name: "/usr/bin/" + name):
            record = preflight_module.preflight(runner)
        self.assertEqual(record["status"], "failed")
        self.assertIn("Write", " ".join(record["checks"]["claude_cli"]["reasons"]))
        self.assertEqual(read_json(runner.control / "preflight.json")["status"], "failed")

    def test_preflight_fails_when_the_r_adapter_selftest_fails(self):
        lab, runner = self.lab(ready=False, approval=False, selftest_status="failed")
        with patch("ygstress.runner.execute", lab.execute), patch("ygstress.preflight.execute", lab.execute), \
                patch("ygstress.preflight._image_check", lambda config: {"passed": True, "images": {}}), \
                patch("ygstress.preflight.shutil.which", lambda name: "/usr/bin/" + name):
            record = preflight_module.preflight(runner)
        self.assertEqual(record["status"], "failed")
        self.assertFalse(record["checks"]["science_image"]["passed"])

    def test_smoke_fails_when_files_outside_the_working_directory_are_unreadable(self):
        lab, runner = self.lab(ready=False, approval=False, smoke_wrong_token=True)
        write_json(runner.control / "preflight.json", {"status": "passed", "images": runner.config["images"]})
        with patch("ygstress.runner.execute", lab.execute), patch("ygstress.preflight.execute", lab.execute), \
                patch("ygstress.preflight.shutil.which", lambda name: "/usr/bin/" + name):
            smoke = preflight_module.smoke(runner)
        self.assertEqual(smoke["status"], "failed")
        self.assertFalse(smoke["checks"]["read_outside_working_directory"])

    def test_another_way_of_authentication_requires_its_own_smoke_test(self):
        lab, runner = self.lab(approval=False)
        runner.config["claude_cli"]["auth"] = "subscription"
        with patch.dict(os.environ, {"CLAUDE_CODE_OAUTH_TOKEN": "not-a-real-token-for-tests"}):
            with self.assertRaisesRegex(RuntimeError, "smoke"):
                self.run_mode(lab, "pilot")
            self.assertEqual(lab.calls, [])
            with patch("ygstress.runner.execute", lab.execute), patch("ygstress.preflight.execute", lab.execute):
                smoke = preflight_module.smoke(runner)
            self.assertEqual((smoke["status"], smoke["auth"]), ("passed", "subscription"))
            launch = [c for c in lab.commands if "claude" in c and "--model" in c][-1]
            passed = [launch[i + 1] for i, token in enumerate(launch) if token == "--env"]
            self.assertIn("CLAUDE_CODE_OAUTH_TOKEN", passed)
            self.assertNotIn("ANTHROPIC_API_KEY", passed)
            state = self.run_mode(lab, "pilot")
        self.assertEqual(state["status"], "PILOT_COMPLETE")

    def test_rebuilt_images_require_a_new_preflight(self):
        lab, runner = self.lab(approval=False)
        runner.config["images"] = {"claude": "sha256:new", "science": "sha256:new"}
        with self.assertRaises(RuntimeError):
            self.run_mode(lab, "pilot")
        self.assertEqual(lab.calls, [])


if __name__ == "__main__":
    unittest.main()
