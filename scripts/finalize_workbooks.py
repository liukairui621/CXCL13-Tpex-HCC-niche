"""Preserve translated spreadsheet values while adding readable plain formatting."""
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import xml.etree.ElementTree as ET
import zipfile

from openpyxl import load_workbook


OUT = Path(__file__).resolve().parents[1]
NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
X = "{" + NS + "}"
SOURCE = json.loads((OUT / "Internal/workbooks.json").read_text(encoding="utf-8"))


def cell_col(index):
    result = ""
    while index:
        index, remainder = divmod(index - 1, 26)
        result = chr(65 + remainder) + result
    return result


def save_tsv(file, data):
    with file.open("w", encoding="utf-8", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=list(data[0]), delimiter="\t")
        w.writeheader()
        w.writerows(data)


def restyle(filename):
    wb = load_workbook(filename, read_only=True, data_only=False)
    data = {sheet.title: list(sheet.values) for sheet in wb}
    wb.close()
    with zipfile.ZipFile(filename) as handle:
        blobs = {name: handle.read(name) for name in handle.namelist()}
    styles = ET.fromstring(blobs["xl/styles.xml"])
    for old in list(styles.findall(X + "numFmts")):
        styles.remove(old)
    formats = ET.Element(X + "numFmts", count="2")
    ET.SubElement(formats, X + "numFmt", numFmtId="164", formatCode="0.0000")
    ET.SubElement(formats, X + "numFmt", numFmtId="165", formatCode="0.000E+00")
    styles.insert(0, formats)
    xfs = styles.find(X + "cellXfs")
    xfs.clear()
    for i in range(6):
        numeric = i // 2
        item = ET.SubElement(xfs, X + "xf", numFmtId=str([0, 164, 165][numeric]),
                             fontId=str(i % 2), fillId="0", borderId="0", xfId="0",
                             applyFont="1", applyAlignment="1")
        if numeric:
            item.set("applyNumberFormat", "1")
        ET.SubElement(item, X + "alignment", vertical="center", wrapText="1")
    xfs.set("count", "6")
    blobs["xl/styles.xml"] = ET.tostring(styles, xml_declaration=True, encoding="utf-8")
    for i, (name, rows) in enumerate(data.items(), 1):
        loc = f"xl/worksheets/sheet{i}.xml"
        doc = ET.fromstring(blobs[loc])
        for tag in ("sheetViews", "cols", "autoFilter"):
            for old in list(doc.findall(X + tag)):
                doc.remove(old)
        sheet_data = doc.find(X + "sheetData")
        views = ET.Element(X + "sheetViews")
        view = ET.SubElement(views, X + "sheetView", workbookViewId="0", showGridLines="0")
        ET.SubElement(view, X + "pane", ySplit="1", topLeftCell="A2", activePane="bottomLeft", state="frozen")
        doc.insert(0, views)
        widths = []
        for c, label in enumerate(rows[0], 1):
            label = str(label or "")
            width = 28
            if name == "Data_Dictionary":
                width = [33, 46, 86][c - 1]
            elif re.search(r"genes|comparison|membership|model|population|treatment|source|reference", label, re.I):
                width = 52
            elif re.search(r"sample|cohort|gene$|section|group$|status", label, re.I):
                width = 24
            widths.append(width)
        cols = ET.Element(X + "cols")
        for c, width in enumerate(widths, 1):
            ET.SubElement(cols, X + "col", min=str(c), max=str(c), width=str(width), customWidth="1")
        doc.insert(list(doc).index(sheet_data), cols)
        for row in sheet_data:
            r = int(row.attrib["r"])
            values = rows[r - 1]
            lines = max([1] + [math.ceil(len(str(v)) / max(widths[c] - 3, 1))
                               for c, v in enumerate(values) if isinstance(v, str)])
            row.set("ht", str(60 if r == 1 else max(18, lines * 14 + 4)))
            row.set("customHeight", "1")
            for cell in row:
                ref = cell.attrib["r"]
                letters = re.match(r"[A-Z]+", ref).group()
                c = 0
                for letter in letters:
                    c = c * 26 + ord(letter) - 64
                val = values[c - 1]
                bold = r == 1 or c == 1
                numeric_style = 0
                if r > 1 and isinstance(val, (int, float)) and not isinstance(val, bool):
                    numeric_style = 4 if re.search(r"(?:\bP\b|\bq\b)", str(rows[0][c - 1])) else (0 if float(val).is_integer() else 2)
                cell.set("s", str(numeric_style + int(bold)))
        ET.SubElement(doc, X + "autoFilter", ref=f"A1:{cell_col(len(rows[0]))}{len(rows)}")
        blobs[loc] = ET.tostring(doc, xml_declaration=True, encoding="utf-8")
    temp = filename.with_suffix(".formatting.xlsx")
    with zipfile.ZipFile(temp, "w", zipfile.ZIP_DEFLATED) as handle:
        for name, content in blobs.items():
            handle.writestr(name, content)
    temp.replace(filename)


def validate():
    inventory = []
    numeric = []
    checked = 0
    for filename, expected_sheets in SOURCE.items():
        path = OUT / "Tables" / filename
        restyle(path)
        wb = load_workbook(path, read_only=False, data_only=False)
        expected_names = [s["name"] for s in expected_sheets if s["name"] != "Data_Dictionary"]
        if set(wb.sheetnames) != set(expected_names + ["Data_Dictionary"]):
            raise AssertionError((filename, wb.sheetnames, expected_names))
        raw = path.read_bytes()
        with zipfile.ZipFile(path) as z:
            if b"EXPORT_LEXICON_APPLIED" not in z.read("docProps/core.xml"):
                raise AssertionError("Missing translation receipt")
        for item in expected_sheets:
            if item["name"] == "Data_Dictionary":
                continue
            sheet = wb[item["name"]]
            got = list(sheet.values)
            expected = item["values"]
            if len(got) != len(expected) or sheet.max_column != len(expected[0]):
                raise AssertionError((filename, sheet.title, len(got), len(expected)))
            for r in range(1, len(got)):
                for c, val in enumerate(expected[r]):
                    actual = got[r][c]
                    if isinstance(val, (int, float)) and not isinstance(val, bool):
                        if not isinstance(actual, (int, float)) or not math.isclose(actual, val, rel_tol=1e-12, abs_tol=1e-14):
                            raise AssertionError((filename, sheet.title, r + 1, c + 1, val, actual))
                        numeric.append(dict(SourceFile=filename, Sheet=sheet.title, Row=r + 1,
                                            Column=c + 1, Metric=got[0][c], Value=actual))
                    elif actual != val:
                        raise AssertionError((filename, sheet.title, r + 1, c + 1, val, actual))
                    checked += 1
            inventory.append(dict(workbook=filename, sheet=sheet.title, data_rows=len(got) - 1,
                                  columns=sheet.max_column, sha256=hashlib.sha256(raw).hexdigest()))
        for sheet in wb:
            for row in sheet:
                for cell in row:
                    if isinstance(cell.value, str):
                        if re.search("[\u3400-\u9fff]", cell.value):
                            raise AssertionError((filename, sheet.title, cell.coordinate, "Chinese text"))
                        if re.search(r"^/|^[A-Z]:/|\bfrozen\b", cell.value, re.I):
                            raise AssertionError((filename, sheet.title, cell.coordinate, "Internal terminology"))
                    if cell.fill.patternType not in (None, "none"):
                        raise AssertionError((filename, sheet.title, cell.coordinate, "Nonempty fill"))
                    if cell.row == 1 or cell.column == 1:
                        if not cell.font.bold:
                            raise AssertionError((filename, sheet.title, cell.coordinate, "Header not bold"))
                    if cell.font.color and cell.font.color.type == "rgb" and cell.font.color.rgb[-6:] != "000000":
                        raise AssertionError((filename, sheet.title, cell.coordinate, "Nonblack font"))
        wb.close()
    save_tsv(OUT / "QA/final_workbook_inventory.tsv", inventory)
    save_tsv(OUT / "CELL_PROVENANCE_INDEX.tsv", numeric)
    report = dict(status="PASS", numeric_cells=len(numeric), checked_data_cells=checked,
                  data_sheets=len(inventory), workbooks=len(SOURCE),
                  counts_preserved=True, zero_counts_preserved=True,
                  missing_results_preserved=True, all_sheets_checked=True,
                  external_lexicon_applied=True, purpose="Source-to-table and formatting verification")
    (OUT / "QA/WORKBOOK_QA.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    validate()
