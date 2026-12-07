#!/usr/bin/env python3
"""Verify publisher snapshots using only the Python standard library."""
import csv
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "published"
manifest = json.loads((DATA / "manifest.json").read_text())
assert manifest["article_doi"] == "10.1016/j.exer.2026.111343"
assert len(manifest["files"]) == 7
for record in manifest["files"]:
    path = DATA / record["file"]
    content = path.read_bytes()
    assert len(content) == record["bytes"], f"Size mismatch: {path.name}"
    assert hashlib.sha256(content).hexdigest() == record["sha256"], f"Checksum mismatch: {path.name}"
    if path.suffix == ".csv":
        with path.open(newline="") as handle:
            rows = list(csv.DictReader(handle))
        assert len(rows) == record["rows"], f"Row-count mismatch: {path.name}"
    else:
        with ZipFile(path) as archive:
            assert archive.testzip() is None
            sheet = ET.fromstring(archive.read("xl/worksheets/sheet1.xml"))
            ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
            assert len(sheet.findall("s:sheetData/s:row", ns)) - 1 == record["rows"]
    print(f"Verified {path.name}: {record['rows']:,} rows")
print("All seven publisher files match their recorded SHA-256 checksums.")
