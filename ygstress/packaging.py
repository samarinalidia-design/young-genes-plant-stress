from pathlib import Path
import zipfile
from .common import safe_path, sha256, write_json


def archive_submission(root, destination):
    root, destination = Path(root).resolve(), Path(destination).resolve()
    required = ["manuscript/article.docx", "manuscript/article.pdf",
                "manuscript/submission_checklist.md", "readiness.json"]
    for name in required:
        safe_path(root, name, must_exist=True)
    files = []
    for path in sorted(root.rglob("*")):
        if not path.is_file():
            continue
        if path == destination or path.name == "file_manifest.json":
            continue
        if path.is_symlink() or path.name in {".env", "auth.json", "project.local.json"}:
            raise ValueError("Secrets and symlinks cannot enter a publication archive")
        files.append(path)
    write_json(root / "file_manifest.json", {
        "files": {p.relative_to(root).as_posix(): sha256(p) for p in files}
    })
    files.append(root / "file_manifest.json")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(destination, "w", zipfile.ZIP_DEFLATED) as archive:
        for path in files:
            archive.write(path, path.relative_to(root))
    with zipfile.ZipFile(destination) as archive:
        if archive.testzip():
            raise ValueError("Submission archive validation failed")
    return destination
