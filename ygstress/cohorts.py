"""Freeze all confirmatory inputs before executing the reference analysis once."""
from __future__ import annotations
import json
from pathlib import Path
import shutil
from .common import read_json, write_json, inventory, verify_inventory, now, sha256, safe_path
from .analysis import run_reference_stream, validate_contract, validate_effects_stream


COHORTS = {"discovery", "validation", "reserve"}
MANIFEST_COLUMNS = ("run_accession", "study_id", "experiment_cluster", "biological_unit",
                    "control_group", "cohort")
# Only the technical derivation may be amended after the freeze. Statistical choices,
# gene ages and the list of validation data can never be changed by an amendment.
AMENDABLE_SUFFIXES = (".py", ".R", ".r", ".smk")
AMENDABLE_NAMES = {"derivation_job.json", "sample_manifest.tsv"}
# Registered statistics are not derivation code: the independent estimator and the
# prespecified secondary analyses stay exactly as frozen.
NEVER_AMENDABLE = {"independent_primary.py", "prespecified_secondary.py"}


class DerivationDefect(RuntimeError):
    """A structural defect of derived inputs, found before the one-shot reservation."""


def validate_splits(rows, *, require_accessions=False):
    rows = list(rows)
    if not rows:
        raise ValueError("Cohort manifest is empty")
    missing = [column for column in MANIFEST_COLUMNS if column not in rows[0]]
    if require_accessions and "study_accessions" not in rows[0]:
        missing.append("study_accessions")
    if missing:
        raise ValueError("cohort_manifest.tsv lacks columns: " + ", ".join(missing) +
                         "; copy the header of templates/cohort_manifest.template.tsv")
    seen_runs, cluster_roles, study_roles, control_roles = {}, {}, {}, {}
    for row in rows:
        role = row["cohort"]
        if role not in COHORTS:
            raise ValueError("Unknown cohort role: use discovery, validation or reserve")
        if row.get("duplicate_of"):
            raise ValueError("Duplicate samples must be resolved before locking the cohort")
        run = row["run_accession"]
        if not run:
            raise ValueError("Every manifest row needs a run accession")
        if run in seen_runs:
            raise ValueError("A run appears more than once in the source manifest")
        seen_runs[run] = role
        if not row.get("biological_unit") or not row.get("control_group"):
            raise ValueError("Biological units and matched controls must be explicit")
        if not row.get("study_id") or not row.get("experiment_cluster"):
            raise ValueError("Study and experiment-cluster identifiers must be explicit")
        if require_accessions and not str(row.get("study_accessions", "")).strip():
            raise ValueError("study_accessions must list the archive accessions of every study "
                             "(GEO series, BioProject, SRA study), separated by semicolons")
        for key, groups in (("experiment_cluster", cluster_roles), ("study_id", study_roles),
                            ("control_group", control_roles)):
            ident = row[key]
            if ident in groups and groups[ident] != role:
                raise ValueError("An experiment, study or shared-control group crosses cohort boundaries: " + key)
            groups[ident] = role
    return {"runs": len(seen_runs), "studies": dict(study_roles)}


def sealed_identifiers(rows, cohorts=("validation", "reserve")):
    """Archive identifiers whose expression data must stay sealed before the freeze."""
    found = set()
    for row in rows:
        if row.get("cohort") not in cohorts:
            continue
        values = [row.get("run_accession", ""), row.get("study_id", "")]
        values += str(row.get("study_accessions", "")).replace(",", ";").split(";")
        for value in values:
            value = str(value).strip()
            if len(value) >= 6:
                found.add(value.lower())
    return found


def freeze(inputs, contract_path, destination, *, allow_test=False):
    inputs, destination = Path(inputs).resolve(), Path(destination).resolve()
    contract = read_json(contract_path)
    if contract.get("status") != "LOCKED":
        raise ValueError("Only a locked prespecification can be frozen")
    if contract.get("data_kind") != "real" and not allow_test:
        raise ValueError("Test inputs are forbidden in the production freeze")
    validate_contract(contract, production=not allow_test)
    names = list(dict.fromkeys(contract["files"] + [contract["features"]]))
    if not contract.get("derive_effects_after_freeze", False):
        names.append(contract["effects"])
    elif contract["effects"] in names:
        raise ValueError("The effect table is derived after the freeze and cannot be a frozen input")
    result = {"contract": contract, "inputs_sha256": inventory(inputs, names), "frozen_utc": now()}
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("x", encoding="utf-8") as handle:
        json.dump(result, handle, ensure_ascii=False, indent=2, allow_nan=False)
    return result


# --------------------------------------------------------------------------- amendments

def load_amendments(path):
    path = Path(path)
    return read_json(path) if path.exists() else []


def expected_inventory(envelope, amendments=None):
    expected = dict(envelope["inputs_sha256"])
    for entry in amendments or []:
        for name, change in entry["files"].items():
            expected[name] = change["new_sha256"]
    return expected


def verify_frozen(inputs, envelope, amendments=None):
    verify_inventory(inputs, expected_inventory(envelope, amendments))


def amendable(name):
    if Path(name).name in NEVER_AMENDABLE:
        return False
    return name in AMENDABLE_NAMES or name.endswith(AMENDABLE_SUFFIXES)


def record_amendment(inputs, frozen, ledger_path, archive_dir, reason, replacements, *, lock_path, operator=""):
    """Replace frozen derivation files transparently; the original and the reason are kept.

    Allowed only while the one-shot reservation has not been taken. The freeze itself is
    never rewritten: the amendment ledger overrides the expected hash of each replaced file.
    """
    inputs, frozen, ledger_path = Path(inputs), Path(frozen), Path(ledger_path)
    if not frozen.exists():
        raise ValueError("Nothing is frozen yet; revise the protocol through the normal tasks")
    if Path(lock_path).exists():
        raise ValueError("The one-shot analysis is already reserved; an amendment can no longer change its inputs")
    if not str(reason).strip() or len(str(reason).strip()) < 20:
        raise ValueError("Give a specific technical reason of at least 20 characters")
    if not replacements:
        raise ValueError("Name at least one frozen file to replace")
    envelope = read_json(frozen)
    amendments = load_amendments(ledger_path)
    expected = expected_inventory(envelope, amendments)
    verify_inventory(inputs, expected)
    number = len(amendments) + 1
    archive = Path(archive_dir) / ("%03d" % number)
    files = {}
    for name, source in replacements.items():
        source = Path(source)
        if name not in expected:
            raise ValueError("Not a frozen input: " + name)
        if not amendable(name):
            raise ValueError("Only derivation code, derivation_job.json and sample_manifest.tsv can be amended "
                             "(never the contract, gene ages, the validation list, independent_primary.py or "
                             "prespecified_secondary.py): " + name)
        if not source.is_file() or source.stat().st_size == 0:
            raise ValueError("Replacement file is missing or empty: " + str(source))
        if sha256(source) == expected[name]:
            raise ValueError("Replacement is identical to the frozen file: " + name)
        files[name] = {"old_sha256": expected[name], "new_sha256": sha256(source)}
    for name, source in replacements.items():
        target = safe_path(inputs, name, must_exist=True)
        for folder, origin in (("original", target), ("replacement", Path(source))):
            copy = safe_path(archive / folder, name)
            copy.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(origin, copy)
        shutil.copy2(source, target)
    amendments.append({"number": number, "utc": now(), "reason": str(reason).strip(),
                       "operator": operator, "freeze_sha256": sha256(frozen), "files": files})
    write_json(ledger_path, amendments)
    return amendments[-1]


# --------------------------------------------------------------------------- confirmation

def prevalidate(inputs, envelope):
    """Structural validation of the derived effect table. Never touches the age contrast."""
    contract = envelope["contract"]
    try:
        return validate_effects_stream(Path(inputs) / contract["features"],
                                       Path(inputs) / contract["effects"], contract)
    except (ValueError, KeyError, OSError) as exc:
        raise DerivationDefect("Derived effect table is not analysable: " + str(exc)) from None


def confirm(inputs, frozen, destination, *, allow_test=False, amendments=None):
    inputs, frozen, destination = map(Path, (inputs, frozen, destination))
    envelope = read_json(frozen)
    contract = envelope["contract"]
    if contract["data_kind"] != "real" and not allow_test:
        raise ValueError("Synthetic results cannot enter the production analysis")
    verify_frozen(inputs, envelope, amendments)
    if contract.get("derive_effects_after_freeze", False):
        derivation = read_json(inputs / "derivation_receipt.json")
        if (derivation.get("freeze_sha256") != sha256(frozen) or
                derivation.get("effects_sha256") != sha256(inputs / contract["effects"]) or
                not derivation.get("raw_download_ledger_sha256")):
            raise ValueError("Unverified post-freeze effect derivation")
    # Anything that can be wrong with the table's structure is found here, before the
    # reservation: a formatting defect must not consume the single confirmatory analysis.
    structure = prevalidate(inputs, envelope)
    destination.mkdir(parents=True, exist_ok=True)
    # Exclusive reservation survives errors; no automated reanalysis with changed inputs.
    with (destination / "one_shot.lock").open("x") as handle:
        handle.write(sha256(frozen) + "\n")
    try:
        result = run_reference_stream(inputs / contract["features"], inputs / contract["effects"],
                                      contract, destination)
        receipt = {"status": "complete", "data_kind": contract["data_kind"],
                   "freeze_sha256": sha256(frozen), "result_sha256": sha256(destination / "primary_result.json"),
                   "completed_utc": now(), "scientific_status": result["status"],
                   "decision_category": (result.get("decision") or {}).get("category"),
                   "structure": structure,
                   "amendments": [{"number": a["number"], "utc": a["utc"], "reason": a["reason"],
                                   "files": sorted(a["files"])} for a in (amendments or [])]}
        write_json(destination / "receipt.json", receipt)
        return receipt
    except Exception as exc:
        write_json(destination / "incident.json", {"status": "failed_after_reservation",
                   "error": str(exc), "next_action": "Preserve the lock and review the incident without changing the hypothesis"})
        raise
