"""Split docs/TECHNICAL_SPEC_RU.md into one file per numbered section (docs/spec/S01.md ...).

Roles read only the sections named in their task instead of the whole specification, which keeps
every call's context small. Run after each edit of the specification; ``--check`` verifies that
the split files are current (used by the test suite).
"""
from pathlib import Path
import argparse
import re
import sys

root = Path(__file__).resolve().parents[1]
SOURCE = root / "docs/TECHNICAL_SPEC_RU.md"
TARGET = root / "docs/spec"


def sections(text):
    parts, current, title = {}, [], "Преамбула"
    key = "S00"
    titles = {key: title}
    for line in text.splitlines():
        match = re.match(r"^## (\d+)\. (.+?)\s*$", line)
        if match:
            parts[key] = "\n".join(current).strip() + "\n"
            key, current = "S%02d" % int(match.group(1)), []
            titles[key] = match.group(2)
        current.append(line)
    parts[key] = "\n".join(current).strip() + "\n"
    return parts, titles


def expected():
    parts, titles = sections(SOURCE.read_text(encoding="utf-8"))
    files = {name + ".md": body for name, body in parts.items()}
    index = ["# Разделы технического задания", "",
             "Полный текст: /reference/docs/TECHNICAL_SPEC_RU.md. Читайте только разделы, названные в задаче.", ""]
    index += ["- %s.md — %s" % (name, titles[name]) for name in sorted(titles)]
    files["INDEX.md"] = "\n".join(index) + "\n"
    return files


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    files = expected()
    if args.check:
        stale = [name for name, body in files.items()
                 if not (TARGET / name).is_file() or (TARGET / name).read_text(encoding="utf-8") != body]
        extra = [p.name for p in TARGET.glob("*.md") if p.name not in files] if TARGET.is_dir() else []
        if stale or extra:
            sys.exit("docs/spec is out of date; run python scripts/split_spec.py (%s)" % ", ".join(stale + extra))
        return
    TARGET.mkdir(parents=True, exist_ok=True)
    for path in TARGET.glob("*.md"):
        if path.name not in files:
            path.unlink()
    for name, body in files.items():
        (TARGET / name).write_text(body, encoding="utf-8")
    print("wrote %d section files to docs/spec" % len(files))


if __name__ == "__main__":
    main()
