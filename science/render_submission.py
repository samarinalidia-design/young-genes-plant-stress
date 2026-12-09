"""Render an assembled Markdown manuscript inside the offline scientific worker.

This script does not mark numerical claims or author declarations as verified.

Usage (as a compute job; copy this file into /work with copy_files first):
    python render_submission.py manuscript/article.md --output-dir manuscript --journal-style
``--journal-style`` renders a copy for New Phytologist: the "Title and author information" heading is
dropped (the title page has no heading) and the "Key words" section is printed as "Key words:" under the
Summary; article.md itself keeps its machine-checked headings. The DOCX then gets the journal's manuscript
layout: Times New Roman 12 pt, 1.5-line spacing, wide (2.5 cm) margins, continuous line numbers and page
numbers in the footer; the PDF is converted from that DOCX.
"""
from pathlib import Path
import argparse
import re
import subprocess
import tempfile
import zipfile

W = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
FOOTER = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
          '<w:ftr xmlns:w="%s"><w:p><w:pPr><w:suppressLineNumbers/><w:jc w:val="center"/></w:pPr>'
          '<w:r><w:fldChar w:fldCharType="begin"/></w:r><w:r><w:instrText xml:space="preserve"> PAGE </w:instrText></w:r>'
          '<w:r><w:fldChar w:fldCharType="separate"/></w:r><w:r><w:t>1</w:t></w:r>'
          '<w:r><w:fldChar w:fldCharType="end"/></w:r></w:p></w:ftr>' % W)
SECTION = ('<w:sectPr><w:footerReference w:type="default" r:id="rIdYgFooter"/>'
           '<w:pgSz w:w="11906" w:h="16838"/>'
           '<w:pgMar w:top="1418" w:right="1418" w:bottom="1418" w:left="1418" w:header="709" w:footer="709" w:gutter="0"/>'
           '<w:lnNumType w:countBy="1" w:distance="283" w:restart="continuous"/></w:sectPr>')


def journal_style(text):
    """The rendering copy: no title-page heading; key words as a labelled line under the Summary."""
    text = re.sub(r"^## Title and author information[ \t]*\n+", "", text, count=1, flags=re.M)
    return re.sub(r"^## Key words[ \t]*\n+", "**Key words:** ", text, count=1, flags=re.M)


def journal_layout(docx):
    """Times New Roman 12 pt, 1.5 spacing, A4 with 2.5 cm margins, continuous line numbers, page numbers."""
    with zipfile.ZipFile(docx) as archive:
        parts = {name: archive.read(name) for name in archive.namelist()}
    document = parts["word/document.xml"].decode("utf-8")
    if 'xmlns:r="' not in document[:2000]:
        raise RuntimeError("Unexpected DOCX without the relationships namespace")
    document = re.sub(r"<w:sectPr\b.*?</w:sectPr>|<w:sectPr\b[^>]*/>", "", document, flags=re.S)
    document = document.replace("</w:body>", SECTION + "</w:body>")
    parts["word/document.xml"] = document.encode("utf-8")
    styles = parts["word/styles.xml"].decode("utf-8")
    defaults = ('<w:docDefaults><w:rPrDefault><w:rPr><w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" '
                'w:eastAsia="Times New Roman" w:cs="Times New Roman"/><w:sz w:val="24"/><w:szCs w:val="24"/>'
                '<w:lang w:val="en-GB"/></w:rPr></w:rPrDefault><w:pPrDefault><w:pPr>'
                '<w:spacing w:after="120" w:line="360" w:lineRule="auto"/></w:pPr></w:pPrDefault></w:docDefaults>')
    styles = re.sub(r"<w:docDefaults>.*?</w:docDefaults>", defaults, styles, flags=re.S)
    # Pandoc styles carry their own fonts and spacing; make every style inherit the journal defaults.
    styles = re.sub(r"<w:rFonts\b[^>]*/>", "", styles)
    styles = re.sub(r"<w:color\b[^>]*/>", "", styles)
    styles = re.sub(r"(<w:style\b[^>]*>(?:(?!</w:style>).)*?)<w:spacing\b[^>]*/>", r"\1", styles, flags=re.S)
    parts["word/styles.xml"] = styles.encode("utf-8")
    rels = parts["word/_rels/document.xml.rels"].decode("utf-8")
    if "rIdYgFooter" not in rels:
        rels = rels.replace("</Relationships>", '<Relationship Id="rIdYgFooter" Type="http://schemas.openxmlformats.org/'
                            'officeDocument/2006/relationships/footer" Target="footer_yg.xml"/></Relationships>')
    parts["word/_rels/document.xml.rels"] = rels.encode("utf-8")
    parts["word/footer_yg.xml"] = FOOTER.encode("utf-8")
    types = parts["[Content_Types].xml"].decode("utf-8")
    if "/word/footer_yg.xml" not in types:
        types = types.replace("</Types>", '<Override PartName="/word/footer_yg.xml" ContentType="application/'
                              'vnd.openxmlformats-officedocument.wordprocessingml.footer+xml"/></Types>')
    parts["[Content_Types].xml"] = types.encode("utf-8")
    temporary = docx.with_suffix(".tmp.docx")
    with zipfile.ZipFile(temporary, "w", zipfile.ZIP_DEFLATED) as archive:
        for name, data in parts.items():
            archive.writestr(name, data)
    temporary.replace(docx)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("markdown")
    parser.add_argument("--output-dir", default="manuscript")
    parser.add_argument("--journal-style", action="store_true")
    args = parser.parse_args()
    source, out = Path(args.markdown).resolve(), Path(args.output_dir).resolve()
    out.mkdir(parents=True, exist_ok=True)
    docx = out / (source.stem + ".docx")
    pdf = out / (source.stem + ".pdf")
    with tempfile.TemporaryDirectory(prefix="yg-render-") as scratch:
        rendered = source
        if args.journal_style:
            rendered = Path(scratch) / source.name
            rendered.write_text(journal_style(source.read_text(encoding="utf-8")), encoding="utf-8")
        subprocess.run(["pandoc", str(rendered), "--from", "markdown", "--to", "docx",
                        "--resource-path", str(source.parent), "--output", str(docx)], check=True)
    if args.journal_style:
        journal_layout(docx)
    with tempfile.TemporaryDirectory(prefix="yg-office-") as profile:
        subprocess.run(["soffice", "-env:UserInstallation=" + Path(profile).as_uri(),
                        "--headless", "--convert-to", "pdf", "--outdir", str(out), str(docx)],
                       check=True, timeout=180)
    if not docx.is_file() or not pdf.is_file() or pdf.stat().st_size == 0:
        raise RuntimeError("Document conversion did not create both required files")
    print("Rendered DOCX and PDF; inspect every page before accepting the manuscript.")


if __name__ == "__main__":
    main()
