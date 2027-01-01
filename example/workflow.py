import os
import tomllib
from pathlib import Path

from gwflow import Workflow
from gwflow_hmftools_orange import orange


profile = tomllib.loads(Path(__file__).with_name("profile.toml").read_text())
purple = {
    "purity": "data/purple/tumour.purple.purity.tsv",
    "purple_qc": "data/purple/tumour.purple.qc",
    "gene_copy_numbers": "data/purple/tumour.purple.cnv.gene.tsv",
    "somatic_drivers": "data/purple/tumour.purple.driver.catalog.somatic.tsv",
    "germline_drivers": "data/purple/tumour.purple.driver.catalog.germline.tsv",
    "chromosome_arm_copy_numbers": "data/purple/tumour.purple.chromosome_arm.tsv",
    "germline_amp_del": "data/purple/tumour.purple.germline_amp_del.tsv",
    "somatic_vcf": "data/purple/tumour.purple.somatic.vcf.gz",
    "germline_vcf": "data/purple/tumour.purple.germline.vcf.gz",
    "plot_circos": "data/purple/plot/tumour.circos.png",
    "plot_input": "data/purple/plot/tumour.input.png",
    "plot_copy_number": "data/purple/plot/tumour.copynumber.png",
    "plot_minor_allele": "data/purple/plot/tumour.map.png",
    "plot_purity_range": "data/purple/plot/tumour.purity.range.png",
    "plot_clonality": "data/purple/plot/tumour.somatic.clonality.png",
    "plot_rainfall": "data/purple/plot/tumour.somatic.rainfall.png",
    "plot_variant_copy_number": "data/purple/plot/tumour.somatic.png",
}
linx = {
    "svs": "data/linx/tumour.linx.svs.tsv",
    "breakends": "data/linx/tumour.linx.breakend.tsv",
    "fusions": "data/linx/tumour.linx.fusion.tsv",
    "drivers": "data/linx/tumour.linx.drivers.tsv",
    "driver_catalog": "data/linx/tumour.linx.driver.catalog.tsv",
}
germline = {
    "svs": "data/germline/tumour.linx.germline.svs.tsv",
    "breakends": "data/germline/tumour.linx.germline.breakend.tsv",
    "disruptions": "data/germline/tumour.linx.germline.disruption.tsv",
    "driver_catalog": "data/germline/tumour.linx.germline.driver.catalog.tsv",
}
gwf = Workflow()
report = gwf.task(
    orange(
        tumor="tumour",
        normal="normal",
        pipeline_version=profile["analysis"]["pipeline_version"],
        purple=purple,
        linx=linx,
        linx_germline=germline,
        linx_reportable_plots="data/tumour.linx.reportable.zip",
        qsee_report_png="data/qsee/tumour.qsee.vis.report.png",
        chord_prediction="data/tumour.chord.prediction.tsv",
        sig_allocation="data/tumour.sig.allocation.tsv",
        cuppa={"vis_data": "data/tumour.cuppa.vis_data.tsv", "plot": "data/tumour.cuppa.vis.png"},
        primary_tumor_location="cancer",
        peach_genotypes="data/normal.peach.haplotypes.best.tsv",
        virus_annotation="data/tumour.virus.annotated.tsv",
        resources=profile["resources"],
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    key="pair",
    result_dir="orange",
)
pdf = report.outputs["pdf"]
