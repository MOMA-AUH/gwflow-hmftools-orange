"""Prepare the flat LINX PNG directory in the isolated report task."""

import shutil
import stat
import sys
from pathlib import Path
from zipfile import ZipFile


if __name__ == "__main__":
    Path("pipeline_version.txt").write_text(sys.argv[1] + "\n")
    directory = Path("plots")
    directory.mkdir()
    with ZipFile("linx.reportable.zip") as archive:
        seen = set()
        for entry in archive.infolist():
            name = entry.filename
            if (name != entry.orig_filename or Path(name).name != name or "\\" in name
                    or not name.endswith(".png") or name.casefold() in seen
                    or stat.S_ISLNK(entry.external_attr >> 16)):
                raise ValueError(f"Expected a unique flat LINX PNG name, got {name!r}")
            seen.add(name.casefold())
            with archive.open(entry) as source, (directory / name).open("xb") as target:
                header = source.read(8)
                if header != b"\x89PNG\r\n\x1a\n":
                    raise ValueError(f"Invalid LINX PNG {name!r}")
                target.write(header)
                shutil.copyfileobj(source, target)
