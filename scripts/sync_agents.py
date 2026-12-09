"""Regenerate .claude/agents/yg-*.md from prompts/ and config/roles.json.

The autonomous controller never reads these files: it supplies prompts/COMMON.md and the role
prompt itself and runs every job in a separate container. The agent files exist only so that a
person can open one role interactively (``claude --agent yg-auditor``) with the same instructions
and limits. ``--check`` verifies that they are current (used by setup.sh and the test suite).
"""
from pathlib import Path
import argparse
import json
import sys

root = Path(__file__).resolve().parents[1]
DESCRIPTIONS = {
    "auditor": "Аудит до раскрытия", "bibliographer": "Проверка приоритета",
    "curator": "Экспериментальные когорты", "engineer": "Воспроизводимый код",
    "evolution": "Возраст и происхождение генов", "figures": "Рисунки и исходные таблицы",
    "metadata": "Извлечение метаданных", "reviewer": "Независимое рецензирование",
    "rnaseq": "Обработка RNA seq", "statistician": "Статистический анализ",
    "theorist": "Конкурирующие объяснения", "writer": "Английская рукопись",
}
NOTE = ("These interactive definitions are conveniences. The autonomous controller supplies COMMON.md "
        "explicitly, validates every report (docs/AGENT_INTERFACE.md) and runs scientific jobs separately.")


def expected():
    roles = json.loads((root / "config/roles.json").read_text())
    files = {}
    for name, role in sorted(roles.items()):
        body = (root / "prompts" / (name + ".md")).read_text(encoding="utf-8").strip()
        files["yg-%s.md" % name] = "\n".join([
            "---", "name: yg-" + name, "description: " + DESCRIPTIONS[name], "model: " + role["model"],
            "tools: Read, Write, Edit, Glob, Grep", "permissionMode: dontAsk",
            "maxTurns: " + str(role["max_turns"]), "---", body, "", NOTE, ""])
    return files


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    target = root / ".claude/agents"
    files = expected()
    if args.check:
        stale = [n for n, body in files.items()
                 if not (target / n).is_file() or (target / n).read_text(encoding="utf-8") != body]
        extra = [p.name for p in target.glob("yg-*.md") if p.name not in files]
        if stale or extra:
            sys.exit(".claude/agents is out of date; run python scripts/sync_agents.py (%s)" % ", ".join(stale + extra))
        return
    target.mkdir(parents=True, exist_ok=True)
    for path in target.glob("yg-*.md"):
        if path.name not in files:
            path.unlink()
    for name, body in files.items():
        (target / name).write_text(body, encoding="utf-8")
    print("wrote %d agent definitions" % len(files))


if __name__ == "__main__":
    main()
