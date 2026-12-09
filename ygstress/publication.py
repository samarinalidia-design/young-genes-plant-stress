"""Submission-package checks; semantic review and human accountability remain required.

Each check is a separate function so the controller can run it when the corresponding task
is accepted (while the role can still repair its work), and again on the assembled package.
"""
from __future__ import annotations
import csv
import math
from pathlib import Path
import re
from .common import read_json, safe_path, sha256


# Target journal: New Phytologist (owner's decision of 2026-12-09; traditional subscription route, no APC).
# Full Paper rules from the journal's author guidelines supplied by the owner on 2026-12-09: headings Summary,
# Introduction, Materials and Methods, Results, Discussion, Acknowledgements, Competing interests, Author
# contributions, Data availability, References, Supporting Information (brief legends), then figure legends;
# Summary <=200 words in four bullet points without citations; 5-8 key words in alphabetical order; title ~130
# characters; usually 6500-7500 words with 6-8 display items; Discussion <=30% of the main text; AI use
# described in Materials and Methods or Acknowledgements; Harvard (Author, Year) references.
JOURNAL = "New Phytologist"
ARCHIVE_NAME = "New_Phytologist_submission.zip"
REQUIRED_SECTIONS = [
    "Title and author information", "Summary", "Key words", "Introduction", "Materials and Methods",
    "Results", "Discussion", "Acknowledgements", "Competing interests", "Author contributions",
    "Data availability", "References", "Supporting Information", "Figure legends"
]
REQUIRED_FILES = [
    "manuscript/article.docx", "manuscript/article.pdf", "manuscript/supplement.md",
    "manuscript/supplement.pdf", "manuscript/cover_letter.md", "manuscript/submission_checklist.md",
    "manuscript/claims_to_text.tsv"
]
CLAIM_STATUSES = ("confirmatory", "exploratory", "descriptive")
CLAIM_KEYS = ("claim_id", "source_path", "source_sha256", "estimate", "analysis_status", "limitations")
REVIEW_STATUSES = ("SUBMISSION_READY", "REVISION_REQUIRED", "BELOW_TARGET_EVIDENCE")
FIGURE_ASSETS = ("pdf", "svg", "png", "source_data", "script")
SUMMARY_WORDS, SUMMARY_BULLETS, MAIN_WORDS, MAX_DISPLAY_ITEMS = 200, 4, 7500, 8
KEY_WORDS = (5, 8)
TITLE_CHARACTERS = 140
DISCUSSION_SHARE = 0.30
MAIN_SECTIONS = ("Introduction", "Materials and Methods", "Results", "Discussion")
AI_DISCLOSURE = re.compile(r"\b(AI|Claude|large language model|artificial intelligence)\b", re.I)
CITATION = re.compile(r"\bet al\.|\([^()]*\b(1[89]|20)\d\d[a-z]?\)")


class PathMap:
    """Resolve submission-relative paths, also while the package is spread over task folders."""

    def __init__(self, mapping):
        self.mapping = sorted(((prefix, Path(base)) for prefix, base in mapping.items()),
                              key=lambda item: -len(item[0]))

    @classmethod
    def single(cls, root):
        return cls({"": root})

    def resolve(self, relative, *, must_exist=True):
        relative = str(relative)
        for prefix, base in self.mapping:
            if prefix == "" or relative.startswith(prefix):
                return safe_path(base, relative[len(prefix):], must_exist=must_exist)
        raise ValueError("Path is outside the submission package: %s (allowed prefixes: %s)" % (
            relative, ", ".join(p for p, _ in self.mapping)))


def sections(text):
    matches = list(re.finditer(r"^## (.+?)\s*$", text, re.M))
    return {m.group(1): text[m.end(): matches[i + 1].start() if i + 1 < len(matches) else len(text)].strip()
            for i, m in enumerate(matches)}


def words(text):
    return len(re.findall(r"\b[\w'-]+\b", text))


def key_words(text):
    items = [w.strip().rstrip(".") for w in re.split(r"[;,\n]", text) if w.strip().rstrip(".")]
    return items


def manuscript_title(text):
    """The title is the first non-empty line of the title page, without Markdown or a 'Title:' label."""
    for line in text.splitlines():
        line = re.sub(r"^\s*(#+|\*\*)?\s*(Title\s*:)?\s*", "", line).strip().strip("*").strip()
        if line:
            return line
    return ""


def check_manuscript(text):
    parts = sections(text)
    missing = [key for key in REQUIRED_SECTIONS if not parts.get(key)]
    if missing:
        raise ValueError("Missing manuscript sections (exact '## ' headings required): " + ", ".join(missing))
    order = [h for h in re.findall(r"^## (.+?)\s*$", text, re.M) if h in REQUIRED_SECTIONS]
    if order != REQUIRED_SECTIONS:
        raise ValueError("Sections must appear once each in the %s order: %s" % (JOURNAL, ", ".join(REQUIRED_SECTIONS)))
    if re.search(r"\b(TODO|TBD|PLACEHOLDER)\b|\{\{|\[INSERT", text, re.I):
        raise ValueError("Unresolved manuscript fields")
    title = manuscript_title(parts["Title and author information"])
    if not title or len(title) > TITLE_CHARACTERS:
        raise ValueError("The title (first line of the title page) must be about 130 characters; at most %d"
                         % TITLE_CHARACTERS)
    summary = parts["Summary"]
    if words(summary) > SUMMARY_WORDS:
        raise ValueError("%s Summary must not exceed %d words" % (JOURNAL, SUMMARY_WORDS))
    bullets = re.findall(r"^\s*[-*\u2022] +\S", summary, re.M)
    if len(bullets) != SUMMARY_BULLETS:
        raise ValueError("%s Summary must be exactly %d bullet points (rationale, methods, key results, "
                         "conclusion)" % (JOURNAL, SUMMARY_BULLETS))
    if CITATION.search(summary):
        raise ValueError("The Summary must not cite other papers")
    keys = key_words(parts["Key words"])
    if not KEY_WORDS[0] <= len(keys) <= KEY_WORDS[1]:
        raise ValueError("%s needs %d-%d key words" % (JOURNAL, KEY_WORDS[0], KEY_WORDS[1]))
    if [k.lower() for k in keys] != sorted(k.lower() for k in keys):
        raise ValueError("Key words must be in alphabetical order")
    counts = {key: words(parts[key]) for key in MAIN_SECTIONS}
    main_words = sum(counts.values())
    if main_words > MAIN_WORDS:
        raise ValueError("%s main text (Introduction, Materials and Methods, Results, Discussion) exceeds %d words"
                         % (JOURNAL, MAIN_WORDS))
    if counts["Discussion"] > DISCUSSION_SHARE * main_words:
        raise ValueError("The Discussion must not exceed 30%% of the main text (%d of %d words)"
                         % (counts["Discussion"], main_words))
    if not AI_DISCLOSURE.search(parts["Materials and Methods"] + "\n" + parts["Acknowledgements"]):
        raise ValueError("AI use must be described in Materials and Methods or Acknowledgements")
    return {"main_text_words": main_words, "section_words": counts, "summary_words": words(summary),
            "title_characters": len(title), "sections": parts}


def claim_value(paths, claim):
    source = paths.resolve(claim["source_path"])
    if sha256(source) != claim["source_sha256"]:
        raise ValueError("Changed claim source: " + str(claim["claim_id"]))
    if source.suffix == ".json":
        if not isinstance(claim.get("selector"), list) or not claim["selector"]:
            raise ValueError("A JSON claim needs 'selector': the list of keys leading to the value (" +
                             str(claim["claim_id"]) + ")")
        value = read_json(source)
        try:
            for key in claim["selector"]:
                value = value[key]
        except (KeyError, IndexError, TypeError):
            raise ValueError("Selector does not exist in the claim source: " + str(claim["claim_id"])) from None
    elif source.suffix in (".tsv", ".csv"):
        if not isinstance(claim.get("row_selector"), dict) or not claim.get("field"):
            raise ValueError("A table claim needs 'row_selector' (column: value) and 'field' (" +
                             str(claim["claim_id"]) + ")")
        with source.open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t" if source.suffix == ".tsv" else ","))
        selected = [row for row in rows if all(str(row.get(k)) == str(v) for k, v in claim["row_selector"].items())]
        if len(selected) != 1:
            raise ValueError("A numeric claim must select exactly one source row: " + str(claim["claim_id"]))
        if claim["field"] not in selected[0]:
            raise ValueError("Claim field is not a column of its source: " + str(claim["claim_id"]))
        value = selected[0][claim["field"]]
    else:
        raise ValueError("Numeric claims require a machine-readable source")
    try:
        actual, expected = float(value), float(claim["estimate"])
    except (TypeError, ValueError):
        raise ValueError("Numeric claims must be numbers: " + str(claim["claim_id"])) from None
    if not math.isfinite(actual) or not math.isfinite(expected):
        raise ValueError("Numeric claims must be finite")
    if abs(actual - expected) > float(claim.get("rounding_tolerance", 1e-8)):
        raise ValueError("Numeric claim does not match its source: " + str(claim["claim_id"]))
    return source


def check_claims(paths, claims):
    if not isinstance(claims, list) or not claims:
        raise ValueError("A nonempty empirical claim ledger is required")
    seen = set()
    for claim in claims:
        if not isinstance(claim, dict):
            raise ValueError("Every claim is a JSON object")
        absent = [key for key in CLAIM_KEYS if key not in claim]
        if absent:
            raise ValueError("Incomplete claim record; missing keys: " + ", ".join(absent))
        if claim["analysis_status"] not in CLAIM_STATUSES:
            raise ValueError("Unknown scientific analysis status; use: " + ", ".join(CLAIM_STATUSES))
        if claim["claim_id"] in seen:
            raise ValueError("Duplicate claim identifier: " + str(claim["claim_id"]))
        seen.add(claim["claim_id"])
        claim_value(paths, claim)
    return len(claims)


def read_claims_to_text(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = set(reader.fieldnames or [])
        if not {"claim_id", "section", "sentence"}.issubset(columns):
            raise ValueError("claims_to_text.tsv needs the columns claim_id, section and sentence")
        return list(reader)


def _flat(text):
    return re.sub(r"\s+", " ", text).strip()


def check_claims_to_text(claims, rows, article_text):
    """Every confirmatory number is tied to a sentence that really stands in the article."""
    known = {claim["claim_id"]: claim for claim in claims}
    article = _flat(article_text)
    linked = set()
    for row in rows:
        ident = row.get("claim_id")
        if ident not in known:
            raise ValueError("claims_to_text.tsv cites an unknown claim: " + str(ident))
        sentence = _flat(row.get("sentence") or "")
        if len(sentence) < 10 or sentence not in article:
            raise ValueError("Sentence of claim %s is not found verbatim in article.md" % ident)
        linked.add(ident)
    orphans = sorted(str(i) for i, c in known.items() if c["analysis_status"] == "confirmatory" and i not in linked)
    if orphans:
        raise ValueError("Confirmatory claims without a manuscript sentence: " + ", ".join(orphans))
    return len(rows)


def check_figures(paths, figures):
    if not isinstance(figures, list) or not 1 <= len(figures) <= MAX_DISPLAY_ITEMS:
        raise ValueError("Primary display items must total one to six, including tables")
    for figure in figures:
        if not isinstance(figure, dict):
            raise ValueError("figures/manifest.json is a list of objects, one per display item")
        if figure.get("data_kind") != "real" or not figure.get("caption") or not figure.get("n_definition"):
            raise ValueError("Figure lacks provenance or a sample-size definition "
                             "(data_kind must be 'real'; caption and n_definition are required)")
        for key in FIGURE_ASSETS:
            if not figure.get(key):
                raise ValueError("Figure entry lacks the path of its " + key)
            asset = paths.resolve(figure[key])
            if (figure.get("sha256") or {}).get(key) != sha256(asset):
                raise ValueError("Every display file requires a matching recorded SHA256: " + str(figure[key]))
        if not figure.get("visually_reviewed"):
            raise ValueError("Every figure requires recorded visual review (visually_reviewed: true)")
    return len(figures)


def check_replay(replay, *, require_pass=True):
    if not isinstance(replay, dict) or replay.get("status") not in ("passed", "failed"):
        raise ValueError("replay.json needs status 'passed' or 'failed'")
    for key in ("fresh_container", "numeric_outputs_match"):
        if not isinstance(replay.get(key), bool):
            raise ValueError("replay.json needs the boolean " + key)
    if require_pass and not (replay["status"] == "passed" and replay["fresh_container"] and replay["numeric_outputs_match"]):
        raise ValueError("A fresh-container reproducibility replay has not passed")


def check_review(review, *, require_ready=True):
    if not isinstance(review, dict) or review.get("journal") != JOURNAL:
        raise ValueError("journal_fit.json must name the journal '%s'" % JOURNAL)
    if review.get("status") not in REVIEW_STATUSES:
        raise ValueError("journal_fit.json status must be one of: " + ", ".join(REVIEW_STATUSES))
    if review.get("publication_route") != "subscription":
        raise ValueError("The authorized journal route is subscription without an APC")
    if require_ready and review["status"] != "SUBMISSION_READY":
        raise ValueError("Scientific review did not declare readiness for " + JOURNAL)


def check_authors(author_info):
    authors = read_json(author_info) if author_info and Path(author_info).exists() else {}
    if not authors.get("author_facts_confirmed") or not authors.get("authors"):
        raise ValueError("Author identities, contributions and declarations need verified human facts")
    if not all(x.get("name") and x.get("affiliation") for x in authors["authors"]):
        raise ValueError("Incomplete author identity")
    return len(authors["authors"])


def validate(root, *, author_info=None):
    root = Path(root).resolve()
    paths = PathMap.single(root)
    receipt = read_json(root / "release/receipt.json")
    if receipt.get("status") != "complete" or receipt.get("data_kind") != "real":
        raise ValueError("A completed real-data confirmation receipt is required")
    text = safe_path(root, "manuscript/article.md", must_exist=True).read_text(encoding="utf-8")
    counts = check_manuscript(text)
    if receipt.get("amendments") and "amendment" not in counts["sections"]["Materials and Methods"].lower():
        raise ValueError("The protocol was amended after the freeze; Materials and Methods must disclose every amendment")
    claims = read_json(safe_path(root, "analysis/claims.json", must_exist=True))
    check_claims(paths, claims)
    figures = read_json(safe_path(root, "figures/manifest.json", must_exist=True))
    check_figures(paths, figures)
    for name in REQUIRED_FILES + ["reproducibility/replay.json"]:
        safe_path(root, name, must_exist=True)
    check_claims_to_text(claims, read_claims_to_text(root / "manuscript/claims_to_text.tsv"), text)
    check_replay(read_json(root / "reproducibility/replay.json"))
    independent = root / "release/independent_replay.json"
    if not independent.exists() or read_json(independent).get("status") != "passed":
        raise ValueError("The controller's independent recomputation of the primary estimate has not passed")
    check_review(read_json(root / "review/journal_fit.json"))
    check_authors(author_info)
    # This validates traceability and package structure, not the truth of the interpretation.
    return {"status": "SUBMISSION_READY_FOR_AUTHOR_CHECK", "journal": JOURNAL,
            "publication_route": "subscription", "main_text_words": counts["main_text_words"],
            "summary_words": counts["summary_words"], "primary_display_items": len(figures),
            "human_final_author_review_required": True, "automatic_submission": False}
