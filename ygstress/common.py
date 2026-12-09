from __future__ import annotations
import csv
import hashlib
import json
import math
import os
from pathlib import Path
from datetime import datetime, timezone


def now():
    return datetime.now(timezone.utc).isoformat()


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n",
                         encoding="utf-8")
    os.replace(temporary, path)


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def within(path, root):
    p, r = Path(path).resolve(), Path(root).resolve()
    return p == r or r in p.parents


def safe_path(root, relative, *, must_exist=False):
    root = Path(root).resolve()
    rel = Path(relative)
    if rel.is_absolute() or not rel.parts or any(p in ("..", "") for p in rel.parts):
        raise ValueError("Expected a nonempty relative path without parent traversal: " + str(relative))
    candidate = root / rel
    current = root
    for part in rel.parts:
        current = current / part
        if current.is_symlink():
            raise ValueError("Symlinks are not accepted as scientific artifacts")
    if not within(candidate, root):
        raise ValueError("Artifact escapes its assigned directory")
    if must_exist and (not candidate.is_file() or candidate.stat().st_size == 0):
        raise ValueError("Required nonempty artifact is missing: " + str(relative))
    return candidate


def strip_container_prefix(value, prefix):
    """Agents see files as /work/x; the controller stores them as x. Accept both spellings."""
    value = str(value)
    prefix = prefix.rstrip("/") + "/"
    return value[len(prefix):] if value.startswith(prefix) else value


def inventory(root, names):
    return {name: sha256(safe_path(root, name, must_exist=True)) for name in names}


def verify_inventory(root, entries):
    for name, expected in entries.items():
        if sha256(safe_path(root, name, must_exist=True)) != expected:
            raise ValueError("Immutable input changed: " + name)


def load_tsv(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def save_tsv(path, rows, fields=None):
    rows = list(rows)
    if fields is None:
        fields = list(dict.fromkeys(k for row in rows for k in row))
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def finite_number(value, label, minimum=None):
    x = float(value)
    if not math.isfinite(x) or (minimum is not None and x < minimum):
        raise ValueError("Invalid " + label)
    return x
