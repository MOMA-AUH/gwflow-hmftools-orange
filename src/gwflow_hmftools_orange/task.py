import json
import shlex
from collections.abc import Mapping
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .inputs import required, stage_inputs
from .parameters import validate_pair
from .resources import job_budget


def _image(path):
    if path is not None:
        path = Path(path)
        if not path.is_absolute() or not path.name:
            raise ValueError("image must be an absolute path to a staged SIF")
        return path
    manifest = json.loads(files(__package__).joinpath("image-manifest.json").read_text())
    if not manifest:
        raise ValueError("This build has no published image. Pass image= with an absolute SIF path.")
    return manifest["runtime"]["registry_ref"]


def _versions(pipeline_version):
    from importlib.metadata import PackageNotFoundError, version

    versions = {"pipeline_version": pipeline_version, "gwflow": version("gwflow")}
    try:
        versions["gwflow-hmftools-orange"] = version("gwflow-hmftools-orange")
    except PackageNotFoundError:
        versions["gwflow-hmftools-orange"] = "source"
    return json.dumps(versions, sort_keys=True)


@task_template
def orange(
    *,
    tumor: str,
    normal: str,
    pipeline_version: str,
    purple: Mapping,
    linx: Mapping,
    linx_germline: Mapping,
    linx_reportable_plots,
    qsee_report_png,
    resources: Mapping,
    chord_prediction=None,
    sig_allocation=None,
    cuppa: Mapping | None = None,
    image: str | Path | None = None,
) -> Task:
    """Create a paired GRCh38 WGS report from PURPLE, LINX, and QSEE."""
    validate_pair(tumor, normal, pipeline_version)
    options, heap = job_budget(resources)
    staged = stage_inputs(tumor, purple, linx, linx_germline, linx_reportable_plots, qsee_report_png)
    interpretation = []
    for group, value, suffix in (("chord", chord_prediction, "chord.prediction.tsv"),
                                 ("sigs", sig_allocation, "sig.allocation.tsv")):
        if value is not None:
            staged[f"{group}/{tumor}.{suffix}"] = required(group, value)
            interpretation.extend([f"-{group}_dir", group + "/"])
    if cuppa is not None:
        if not isinstance(cuppa, Mapping):
            raise TypeError("cuppa must be a mapping")
        for key, suffix in (("vis_data", "vis_data.tsv"), ("plot", "vis.png")):
            staged[f"cuppa/{tumor}.cuppa.{suffix}"] = required(f"cuppa.{key}", cuppa.get(key))
        interpretation.extend(["-cuppa_dir", "cuppa/"])
    outputs = {"pdf": f"{tumor}.orange.pdf", "json": f"{tumor}.orange.json",
               "bundle": f"{tumor}.orange.zip"}
    task = Task(inputs=list(staged.values()))
    target = task.target("process", inputs=task.inputs, stage_as=staged,
                         outputs=["report/" + name for name in outputs.values()], image=_image(image), **options)
    runtime = ["micromamba", "run", "-p", "/opt/conda/envs/runtime"]
    unpack = files(__package__).joinpath("unpack.py").read_text()
    bundle = files(__package__).joinpath("bundle.py").read_text()
    commands = [
        [*runtime, "python", "-Ic", unpack, pipeline_version],
        [*runtime, "orange", f"-Xmx{heap}m", "-add_disclaimer",
         "-tumor", tumor, "-reference", normal, "-experiment_type", "WGS",
         "-sequencing_type", "ILLUMINA", "-ref_genome_version", "38",
         "-pipeline_version_file", "pipeline_version.txt",
         "-purple_dir", "purple/", "-purple_plot_dir", "purple/plot/",
         "-linx_dir", "linx/", "-linx_germline_dir", "germline/", "-linx_plot_dir", "plots/",
         "-qsee_dir", "qsee/", *interpretation, "-output_dir", "report/"],
        [*runtime, "python", "-Ic", bundle, tumor, normal, _versions(pipeline_version)],
    ]
    target << " && ".join(shlex.join(command) for command in commands)
    for key, name in outputs.items():
        task.retain(key, source=target.output("report/" + name), path=name)
    return task
