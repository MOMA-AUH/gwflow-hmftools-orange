"""Save the original report files, plots, and versions together."""

import json
import sys
from pathlib import Path
from zipfile import ZipFile


if __name__ == "__main__":
    tumor, normal, versions_json = sys.argv[1:]
    versions = json.loads(versions_json)
    record, = (Path(sys.prefix) / "conda-meta").glob("hmftools-orange-*.json")
    versions["hmftools-orange"] = json.loads(record.read_text())["version"]
    root = Path("report")
    pdf = root / f"{tumor}.orange.pdf"
    data = root / f"{tumor}.orange.json"
    with pdf.open("rb") as stream:
        if stream.read(5) != b"%PDF-":
            raise ValueError("Missing or invalid ORANGE PDF")
    report = json.loads(data.read_text())
    if (report["sampleId"], report["referenceId"]) != (tumor, normal):
        raise ValueError("ORANGE report identifies a different sample pair")
    if not report["plots"].get("qSeePlot"):
        raise ValueError("Missing QSEE plot in ORANGE report")
    with ZipFile(root / f"{tumor}.orange.zip", "x") as archive:
        for path in (pdf, data, *sorted((root / "plot").glob("*.png"))):
            if path.is_symlink() or not path.is_file():
                raise ValueError(f"Expected a regular report file at {path}")
            archive.write(path, path.relative_to(root))
        archive.write("pipeline_version.txt")
        archive.writestr("versions.json", json.dumps(versions, sort_keys=True, indent=2) + "\n")
