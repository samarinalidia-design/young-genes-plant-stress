"""Rebuild docs/TECHNICAL_SPEC_RU.docx from docs/TECHNICAL_SPEC_RU.md.

The Markdown file is the source of the specification. The Word file is the same text laid out
for reading and printing; its styles, page setup, header and footer are taken from the existing
Word file, only the body is regenerated. Standard library only.

    python scripts/build_spec_docx.py            rebuild the Word file in place
    python scripts/build_spec_docx.py --check    verify that its text equals the Markdown text
    python scripts/build_spec_docx.py --output /path/copy.docx

Supported Markdown: "# title", "## subtitle", "## N. section", paragraphs (one per line),
"**bold**", bare http(s) links, pipe tables and ~~~ code blocks. Anything else is an error.
"""
from pathlib import Path
from xml.sax.saxutils import escape, unescape
import argparse
import io
import os
import re
import sys
import zipfile

root = Path(__file__).resolve().parents[1]
SOURCE = root / "docs/TECHNICAL_SPEC_RU.md"
TARGET = root / "docs/TECHNICAL_SPEC_RU.docx"

TEXT_WIDTH = 9936          # twentieths of a point between the page margins of the template
ZWSP, NBSP = "​", " "
LINK_COLOUR = "245677"
HYPERLINK = "http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink"
THUMBNAIL = "docProps/thumbnail.jpeg"
MONTHS = {name: number + 1 for number, name in enumerate(
    "января февраля марта апреля мая июня июля августа сентября октября ноября декабря".split())}
# Column widths of the tables whose proportions were set by hand, keyed by their header row.
WIDTHS = {
    ("Ближайшая работа", "Что уже сделано", "Что проверить до заявления новизны"): (2160, 3888, 3888),
    ("Наблюдение", "Допустимый вывод", "Недопустимый вывод"): (2160, 3888, 3888),
    ("Категория", "Условие", "Допустимый вывод"): (2736, 3168, 4032),
    ("Компонент", "Доступ", "Назначение"): (1944, 3744, 4248),
    ("Роль", "Семейство модели", "Ответственность", "Основной проверяемый выход"): (1613, 1382, 3456, 3485),
    ("Этап", "Результат, после которого можно двигаться дальше"): (3168, 6768),
    ("Параметр общего бюджета", "Значение по умолчанию", "Смысл"): (2880, 2160, 4896),
    ("Режим роли", "Максимум ходов за вызов", "Максимум выходных токенов на ответ",
     "Резерв входа / выхода на вызов", "USD-допуск на вызов"): (3024, 1368, 1728, 2088, 1728),
    ("Файл", "Минимальный смысл и ключи", "Критическая проверка"): (2304, 3816, 3816),
    ("Рисунок", "Научный вопрос и панели", "Данные и обязательная оговорка"): (2160, 3888, 3888),
    ("Раздел", "Содержание и условие готовности"): (2376, 7560),
    ("Что было в версии 1.0", "Что сделано в версии 1.1"): (4968, 4968),
    ("Что было в версии 1.1", "Что сделано в версии 1.2"): (4968, 4968),
}
PLAIN = '<w:rPr><w:b w:val="0"/></w:rPr>'
BOLD = "<w:rPr><w:b/></w:rPr>"
CELL_PLAIN = '<w:rPr><w:b w:val="0"/><w:sz w:val="20"/></w:rPr>'
CELL_BOLD = '<w:rPr><w:b/><w:sz w:val="20"/></w:rPr>'
MONO = '<w:rPr><w:rFonts w:ascii="DejaVu Sans Mono" w:hAnsi="DejaVu Sans Mono"/><w:sz w:val="18"/></w:rPr>'
BORDERS = "".join('<w:%s w:val="single" w:sz="4" w:color="D3D8DD"/>' % side
                  for side in ("top", "left", "bottom", "right"))
MARGINS = "".join('<w:%s w:w="100" w:type="dxa"/>' % side for side in ("top", "bottom", "left", "right"))


class SpecError(ValueError):
    pass


# --------------------------------------------------------------------------- Markdown

def parse(text):
    """Blocks of the specification in order: (kind, payload)."""
    blocks, lines, i = [], text.splitlines(), 0
    while i < len(lines):
        line = lines[i]
        if not line.strip():
            i += 1
        elif line.startswith("~~~"):
            end = next((j for j in range(i + 1, len(lines)) if lines[j].startswith("~~~")), None)
            if end is None:
                raise SpecError("Code block opened on line %d is not closed" % (i + 1))
            blocks.append(("code", lines[i + 1:end]))
            i = end + 1
        elif line.startswith("|"):
            end = i
            while end < len(lines) and lines[end].startswith("|"):
                end += 1
            rows = [[cell.strip() for cell in row.strip().strip("|").split("|")] for row in lines[i:end]]
            if len(rows) < 3 or not all(re.fullmatch(r":?-{3,}:?", cell) for cell in rows[1]):
                raise SpecError("Table on line %d needs a header row, a --- row and at least one body row" % (i + 1))
            if len({len(row) for row in rows}) != 1:
                raise SpecError("Rows of the table on line %d have different numbers of cells" % (i + 1))
            blocks.append(("table", [rows[0]] + rows[2:]))
            i = end
        elif line.startswith("# "):
            blocks.append(("title", line[2:].strip()))
            i += 1
        elif line.startswith("## "):
            match = re.fullmatch(r"## (\d+)\. (.+?)\s*", line)
            blocks.append(("heading", "%s %s" % match.groups()) if match else ("subtitle", line[3:].strip()))
            i += 1
        elif line.startswith(("#", "```", "- ", "* ", "> ", "    ", "\t")) or "`" in line:
            raise SpecError("Unsupported Markdown on line %d: %s" % (i + 1, line[:60]))
        else:
            blocks.append(("paragraph", line.strip()))
            i += 1
    return blocks


def typography(text):
    """Keep digit groups such as 80 000 000 on one line."""
    return re.sub(r"(?<=\d) (?=\d{3}(?!\d))", NBSP, text)


def breakable(text):
    """Let long identifiers, paths and DOIs wrap inside narrow table cells."""
    return re.sub(r"([/_.])(?=\S)", r"\1" + ZWSP, text)


def inline(text):
    """Split a line into (text, bold, link target) pieces."""
    pieces = []
    for index, chunk in enumerate(text.split("**")):
        bold, position = index % 2 == 1, 0
        for match in re.finditer(r"https?://[^\s<>|]+", chunk):
            url = match.group(0).rstrip(".,;:)")
            if chunk[position:match.start()]:
                pieces.append((chunk[position:match.start()], bold, None))
            pieces.append((url, bold, url))
            position = match.start() + len(url)
            # "https://example.org/x . Next sentence" keeps the link unambiguous in Markdown;
            # in the laid-out document the full stop follows the link directly.
            if re.match(r" [.,;]", chunk[position:]):
                position += 1
        if chunk[position:]:
            pieces.append((chunk[position:], bold, None))
    if text.count("**") % 2:
        raise SpecError("Unbalanced ** in: " + text[:60])
    return pieces


# --------------------------------------------------------------------------- WordprocessingML

def run(text, properties):
    if not text:
        return ""
    space = ' xml:space="preserve"' if text != text.strip() else ""
    return "<w:r>%s<w:t%s>%s</w:t></w:r>" % (properties, space, escape(text))


class Document:
    def __init__(self):
        self.links = []

    def link_id(self, url):
        if url not in self.links:
            self.links.append(url)
        return "rId%d" % (11 + self.links.index(url))

    def runs(self, text, plain, bold, cell=False):
        out = []
        for piece, is_bold, url in inline(typography(text)):
            if url:
                shown = re.sub(r"^https?://", "", piece)
                shown = breakable(shown) if cell else shown.replace("/", "/" + ZWSP)
                size = '<w:sz w:val="20"/>' if cell else ""
                out.append('<w:hyperlink r:id="%s"><w:r><w:rPr><w:color w:val="%s"/>%s</w:rPr><w:t>%s</w:t></w:r>'
                           '</w:hyperlink>' % (self.link_id(url), LINK_COLOUR, size, escape(shown)))
            else:
                out.append(run(breakable(piece) if cell else piece, bold if is_bold else plain))
        return "".join(out)

    def paragraph(self, text, keep_next=False):
        properties = "<w:pPr><w:keepNext/></w:pPr>" if keep_next else ""
        return "<w:p>%s%s</w:p>" % (properties, self.runs(text, PLAIN, BOLD))

    def styled(self, style, text):
        return '<w:p><w:pPr><w:pStyle w:val="%s"/></w:pPr><w:r><w:t>%s</w:t></w:r></w:p>' % (style, escape(text))

    def code(self, line, last=False):
        # Lines of one block stay on one page; the last line carries the distance to the next paragraph.
        return ('<w:p><w:pPr>%s<w:spacing w:after="%d" w:line="240" w:lineRule="auto"/></w:pPr>%s</w:p>'
                % ("" if last else "<w:keepNext/>", 120 if last else 20,
                   run(line, MONO).replace("<w:t>", '<w:t xml:space="preserve">')))

    def table(self, rows):
        widths = WIDTHS.get(tuple(rows[0])) or automatic_widths(rows)
        if len(widths) != len(rows[0]) or sum(widths) != TEXT_WIDTH:
            raise SpecError("Column widths of the table '%s' must be %d values with the sum %d"
                            % (rows[0][0], len(rows[0]), TEXT_WIDTH))
        out = ['<w:tbl><w:tblPr><w:tblW w:type="auto" w:w="0"/><w:jc w:val="center"/><w:tblLayout w:type="fixed"/>'
               '<w:tblLook w:firstColumn="1" w:firstRow="1" w:lastColumn="0" w:lastRow="0" w:noHBand="0" '
               'w:noVBand="1" w:val="04A0"/></w:tblPr><w:tblGrid>%s</w:tblGrid>'
               % "".join('<w:gridCol w:w="%d"/>' % width for width in widths)]
        for number, row in enumerate(rows):
            header = number == 0
            out.append("<w:tr><w:trPr><w:cantSplit/>%s</w:trPr>" % ("<w:tblHeader/>" if header else ""))
            for width, cell in zip(widths, row):
                content = self.runs(cell, CELL_BOLD if header else CELL_PLAIN, CELL_BOLD, cell=True)
                out.append(
                    '<w:tc><w:tcPr><w:tcW w:type="dxa" w:w="%d"/><w:vAlign w:val="center"/>'
                    '<w:tcBorders>%s</w:tcBorders><w:tcMar>%s</w:tcMar>%s</w:tcPr>'
                    '<w:p><w:pPr><w:spacing w:after="0" w:line="252" w:lineRule="auto"/></w:pPr>%s</w:p></w:tc>'
                    % (width, BORDERS, MARGINS, '<w:shd w:fill="E4EDF4"/>' if header else "", content))
            out.append("</w:tr>")
        out.append("</w:tbl>")
        # Word needs a paragraph after a table; this one takes no visible space of its own.
        out.append('<w:p><w:pPr><w:spacing w:after="0"/></w:pPr></w:p>')
        return "".join(out)

    def body(self, blocks):
        out = []
        for index, (kind, payload) in enumerate(blocks):
            following = blocks[index + 1] if index + 1 < len(blocks) else ("end", "")
            if kind == "title":
                out.append(self.styled("Title", payload))
            elif kind == "subtitle":
                out.append(self.styled("Subtitle", payload))
            elif kind == "heading":
                out.append(self.styled("Heading1", payload))
            elif kind == "code":
                out.extend(self.code(line, last=number == len(payload) - 1) for number, line in enumerate(payload))
            elif kind == "table":
                out.append(self.table(payload))
            else:
                introduces = payload.endswith(":") and (
                    following[0] == "code" or
                    (following[0] == "paragraph" and re.match(r"\d+\. ", following[1]) is not None))
                out.append(self.paragraph(payload, keep_next=introduces))
        return "\n".join(out)


def automatic_widths(rows):
    """Proportional to the amount of text per column, never narrower than 0.9 inch."""
    columns = list(zip(*rows))
    weights = [max(len(column[0]) * 1.5, sum(len(cell) for cell in column[1:]) / max(1, len(column) - 1)) ** 0.6
               for column in columns]
    minimum = 1296
    widths = [max(minimum, int(TEXT_WIDTH * weight / sum(weights) / 72) * 72) for weight in weights]
    widths[-1] += TEXT_WIDTH - sum(widths)
    if widths[-1] < minimum:
        widths = [TEXT_WIDTH // len(columns) // 72 * 72] * len(columns)
        widths[-1] += TEXT_WIDTH - sum(widths)
    return tuple(widths)


# --------------------------------------------------------------------------- package parts

def build_parts(markdown, template):
    """The regenerated members of the Word package, as {name: bytes}."""
    blocks = parse(markdown)
    kinds = [kind for kind, _ in blocks]
    if kinds[:2] != ["title", "subtitle"] or kinds.count("title") != 1 or kinds.count("subtitle") != 1:
        raise SpecError("The specification must start with one '# title' and one '## subtitle'")
    stamp = re.search(r"^Версия ([0-9.]+) • (\d{1,2} \S+ \d{4})", markdown, flags=re.M)
    if not stamp:
        raise SpecError("The line 'Версия N • date ...' is missing")
    document = Document()
    body = document.body(blocks)
    old = template["word/document.xml"].decode("utf-8")
    head = old[:old.index("<w:body>") + len("<w:body>")]
    tail = old[old.rindex("<w:sectPr"):]
    parts = {"word/document.xml": (head + "\n" + body + "\n" + tail).encode("utf-8")}

    relations = template["word/_rels/document.xml.rels"].decode("utf-8")
    relations = re.sub(r'<Relationship [^>]*Type="%s"[^>]*/>' % re.escape(HYPERLINK), "", relations)
    ids = [int(n) for n in re.findall(r'Id="rId(\d+)"', relations)]
    if ids and max(ids) > 10:
        raise SpecError("Unexpected relationships in the Word template")
    added = "".join('<Relationship Id="rId%d" Type="%s" Target="%s" TargetMode="External"/>'
                    % (11 + i, HYPERLINK, escape(url, {'"': "&quot;"})) for i, url in enumerate(document.links))
    parts["word/_rels/document.xml.rels"] = relations.replace("</Relationships>", added + "</Relationships>").encode("utf-8")

    header = template["word/header1.xml"].decode("utf-8")
    label = "New Phytologist  |  Техническое задание, версия %s  |  %s" % stamp.groups()
    header, count = re.subn(r"(<w:t(?: [^>]*)?>)[^<]*(</w:t>)", lambda m: m.group(1) + escape(label) + m.group(2),
                            header, count=1)
    if count != 1:
        raise SpecError("The header of the Word template has no text run")
    parts["word/header1.xml"] = header.encode("utf-8")

    day, month, year = stamp.group(2).split()
    if month in MONTHS:
        moment = "%04d-%02d-%02dT00:00:00Z" % (int(year), MONTHS[month], int(day))
        core = template["docProps/core.xml"].decode("utf-8")
        core = re.sub(r"(<dcterms:(created|modified)[^>]*>)[^<]*(</dcterms:\2>)",
                      lambda m: m.group(1) + moment + m.group(3), core)
        core = re.sub(r"<dc:description>[^<]*</dc:description>",
                      "<dc:description>%s</dc:description>" % escape(
                          "Версия %s; собрано из docs/TECHNICAL_SPEC_RU.md" % stamp.group(1)), core)
        parts["docProps/core.xml"] = core.encode("utf-8")

    # The preview picture of the template shows an older first page; a file without one is valid.
    package = template["_rels/.rels"].decode("utf-8")
    parts["_rels/.rels"] = re.sub(r'<Relationship [^>]*Target="%s"[^>]*/>' % re.escape(THUMBNAIL), "", package).encode("utf-8")
    return parts


def read_package(path):
    with zipfile.ZipFile(path) as archive:
        return {info.filename: archive.read(info.filename) for info in archive.infolist() if not info.is_dir()}


def write_package(path, members):
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        for name, data in members.items():
            info = zipfile.ZipInfo(name, date_time=(2026, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            archive.writestr(info, data)
    temporary = Path(str(path) + ".tmp")
    temporary.write_bytes(buffer.getvalue())
    os.replace(temporary, path)


def paragraphs(document_xml):
    """Visible text of every paragraph, in order; independent of how a word processor split the runs."""
    body = document_xml[document_xml.index("<w:body>"):]
    texts = []
    for paragraph in re.findall(r"<w:p[ >].*?</w:p>", body, flags=re.S):
        text = "".join(unescape(t) for t in re.findall(r"<w:t(?: [^>]*)?>([^<]*)</w:t>", paragraph))
        if text.strip():
            texts.append(text)
    return texts


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--output", default=None)
    args = parser.parse_args()
    if not TARGET.is_file():
        sys.exit("docs/TECHNICAL_SPEC_RU.docx is needed as the layout template and is missing")
    template = read_package(TARGET)
    try:
        parts = build_parts(SOURCE.read_text(encoding="utf-8"), template)
    except SpecError as exc:
        sys.exit("Cannot lay out the specification: %s" % exc)
    if args.check:
        current = paragraphs(template["word/document.xml"].decode("utf-8"))
        expected = paragraphs(parts["word/document.xml"].decode("utf-8"))
        if current != expected:
            first = next((i for i, (a, b) in enumerate(zip(current, expected)) if a != b), min(len(current), len(expected)))
            sys.exit("docs/TECHNICAL_SPEC_RU.docx differs from the Markdown specification (paragraph %d); "
                     "run python scripts/build_spec_docx.py" % (first + 1))
        return
    members = {name: parts.get(name, data) for name, data in template.items() if name != THUMBNAIL}
    destination = Path(args.output).resolve() if args.output else TARGET
    write_package(destination, members)
    print("wrote %s (%d paragraphs, %d links)" % (destination, len(paragraphs(parts["word/document.xml"].decode("utf-8"))),
                                                  len(re.findall(HYPERLINK, parts["word/_rels/document.xml.rels"].decode("utf-8")))))


if __name__ == "__main__":
    main()
