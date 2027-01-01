"""Exercise the same workflow a user runs, against a fresh Conda installation."""

import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time
from importlib.metadata import version
from importlib.resources import files
from pathlib import Path

from gwf.backends.local import get_socket_path

ROOT = Path(__file__).resolve().parents[2]
GWFLOW = Path(sys.prefix, "bin", "gwflow")
TASK = "orange__pair"


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    row, = json.loads(gwflow("status", TASK, "--json").stdout)["tasks"]
    return row


def check(work, *, with_plot=False):
    from zipfile import ZipFile

    folder = work / "results/orange"
    pdf = folder / "tumour.orange.pdf"
    data = folder / "tumour.orange.json"
    assert pdf.read_bytes().startswith(b"%PDF-")
    report = json.loads(data.read_text())
    assert (report["sampleId"], report["referenceId"]) == ("tumour", "normal")
    assert report["experimentType"] == "WHOLE_GENOME" and report["refGenomeVersion"] == "V38"
    assert report["purple"]["fit"]["qc"]["totalCopyNumberSegments"] == 2
    fusions = report["linx"]["fusions"]
    if with_plot:
        fusion, = fusions
        assert (fusion["geneUp"], fusion["geneDown"], fusion["reportedType"]) == ("TEST21", "TEST22", "KNOWN_PAIR")
    else:
        assert not fusions
    plots = report["plots"]
    assert plots["qSeePlot"] == "/plot/tumour.qsee.vis.report.png"
    assert plots["linxDriverPlots"] == (["/plot/tumour.cluster-1.003.png"] if with_plot else [])
    images = [path for path in plots.values() if isinstance(path, str)] + plots["linxDriverPlots"]
    assert report["virusInterpreter"]["reportableViruses"][0]["name"] == "Synthetic"
    assert report["configuredPrimaryTumor"][0]["doidTerm"] == "cancer"
    assert report["peach"]
    assert report["chord"]["hrStatus"] == "CANNOT_BE_DETERMINED"
    assert report["sigAllocations"] == []
    assert report["cuppa"]["mode"] == "WGS" and report["cuppa"]["predictions"]
    assert plots["cuppaSummaryPlot"] == "/plot/tumour.cuppa.vis.png"
    assert len(images) == 10 + int(with_plot)
    with ZipFile(folder / "tumour.orange.zip") as archive:
        assert archive.read(pdf.name) == pdf.read_bytes()
        assert archive.read(data.name) == data.read_bytes()
        assert archive.read("pipeline_version.txt").strip() == b"0.10.0"
        versions = json.loads(archive.read("versions.json"))
        assert versions["hmftools-orange"] == "5.0.3" and versions["pipeline_version"] == "0.10.0"
        assert versions["gwflow"] == version("gwflow")
        for path in images:
            assert archive.read(path.lstrip("/")).startswith(b"\x89PNG\r\n\x1a\n")
        if with_plot:
            assert archive.read("plot/tumour.cluster-1.003.png") == (ROOT / "example/positive/tumour.cluster-1.003.png").read_bytes()
    return versions


def exercise(work):
    from zipfile import ZipFile

    def run(*, with_plot=False):
        gwflow("run", TASK)
        gwflow("wait", TASK, "--interval", "1", "--timeout", "900")
        versions = check(work, with_plot=with_plot)
        assert versions["gwflow-hmftools-orange"] == version("gwflow-hmftools-orange")
        row = status()
        assert row["next_action"] == "reuse" and row["attempt_id"], row
        return row["attempt_id"]

    inputs = {p: hashlib.sha256(p.read_bytes()).digest()
              for p in (work / "data").rglob("*") if p.is_file()}
    first = run()
    gwflow("clean", TASK, "--delete")
    check(work)
    assert status()["next_action"] == "reuse"
    assert run() == first
    assert all(hashlib.sha256(p.read_bytes()).digest() == expected for p, expected in inputs.items())
    # Switch to the synthetic TEST21_TEST22 deletion and its LINX plot.
    for source in (ROOT / "example/positive").glob("*.tsv"):
        destination = work / "data/linx" / source.name
        shutil.copy(source, destination)
        inputs[destination] = hashlib.sha256(destination.read_bytes()).digest()
    plots = work / "data/tumour.linx.reportable.zip"
    with ZipFile(plots, "w") as archive:
        archive.write(ROOT / "example/positive/tumour.cluster-1.003.png", "tumour.cluster-1.003.png")
    inputs[plots] = hashlib.sha256(plots.read_bytes()).digest()
    assert status()["next_action"] == "run"
    second = run(with_plot=True)
    assert first != second
    assert all(hashlib.sha256(p.read_bytes()).digest() == expected for p, expected in inputs.items())
    return {"initial_attempt": first, "changed_attempt": second, "input_files": len(inputs)}


def setup(work, image):
    shutil.copytree(ROOT / "example/data", work / "data")
    for name in ("workflow.py", "profile.toml"):
        shutil.copy(ROOT / "example" / name, work)
    package = files("gwflow_hmftools_orange")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-hmftools-orange"),
        "sif_sha256": sha,
        "image_registry_ref": manifest.get("runtime", {}).get("registry_ref"),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--image", required=True, type=Path, help="Path to the cluster's Apptainer runtime SIF")
    parser.add_argument("--workdir", required=True, type=Path, help="Empty or new scratch directory")
    args = parser.parse_args()
    if not __debug__:
        parser.error("The fixture requires Python assertions enabled")
    if platform.system() != "Linux" or platform.machine() != "x86_64" or sys.version_info[:2] != (3, 12):
        parser.error("Use native x86-64 Linux with Python 3.12")
    image = args.image.resolve(strict=True)
    if not image.is_file():
        parser.error("--image must name a local SIF file")
    if not os.access(GWFLOW, os.X_OK) or not shutil.which("apptainer"):
        parser.error("Install gwflow in the active Python environment and put apptainer on PATH")
    work = args.workdir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        parser.error("--workdir must be empty")
    os.chdir(work)
    evidence = setup(work, image)
    if evidence["image_registry_ref"]:
        os.environ.pop("WORKFLOW_SIF", None)
        cache = work / "image-cache"
        os.environ["GWFLOW_IMAGE_CACHE"] = str(cache)
    else:
        os.environ["WORKFLOW_SIF"] = str(image)
    gwflow("config", "set", "backend", "local")
    with (work / "workers.log").open("w") as log:
        worker = subprocess.Popen([GWFLOW, "-b", "local", "workers", "-n", "2", "--max-memory", "4g"],
                                  stdout=log, stderr=subprocess.STDOUT)
        try:
            socket = get_socket_path(str(work))
            deadline = time.monotonic() + 30
            while not socket.is_socket():
                if worker.poll() is not None or time.monotonic() > deadline:
                    raise RuntimeError(f"Local worker startup failed. See {work / 'workers.log'}")
                time.sleep(0.1)
            evidence.update(exercise(work))
            if evidence["image_registry_ref"]:
                cached, = cache.glob("*.sif")
                with cached.open("rb") as stream:
                    evidence["cached_sif_sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()
                assert evidence["cached_sif_sha256"] == evidence["sif_sha256"], cached
        finally:
            worker.terminate()
            worker.wait(timeout=30)
    (work / "fixture-evidence.json").write_text(json.dumps(evidence, indent=2) + "\n")
    print(f"Fixture passed. Results and logs are in {work}")


if __name__ == "__main__":
    main()
