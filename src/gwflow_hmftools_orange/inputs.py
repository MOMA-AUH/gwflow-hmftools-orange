"""Select only the HMF files used by the paired ORANGE report."""

from collections.abc import Mapping


_PURPLE = {
    "purity": "purity.tsv",
    "purple_qc": "qc",
    "gene_copy_numbers": "cnv.gene.tsv",
    "somatic_drivers": "driver.catalog.somatic.tsv",
    "germline_drivers": "driver.catalog.germline.tsv",
    "chromosome_arm_copy_numbers": "chromosome_arm.tsv",
    "germline_amp_del": "germline_amp_del.tsv",
    "somatic_vcf": "somatic.vcf.gz",
    "germline_vcf": "germline.vcf.gz",
}
_PLOTS = {
    "plot_circos": "circos", "plot_input": "input", "plot_copy_number": "copynumber",
    "plot_minor_allele": "map", "plot_purity_range": "purity.range",
    "plot_clonality": "somatic.clonality", "plot_rainfall": "somatic.rainfall",
    "plot_variant_copy_number": "somatic",
}
_SHARED = {"svs": "svs", "breakends": "breakend", "driver_catalog": "driver.catalog"}
_SOMATIC = _SHARED | {"fusions": "fusion", "drivers": "drivers"}
_GERMLINE = _SHARED | {"disruptions": "disruption"}


def required(name, value):
    if value is None or (isinstance(value, str) and not value.strip()):
        raise ValueError(f"Missing input {name}")
    return value


def stage_inputs(tumor, purple, linx, linx_germline, linx_reportable_plots, qsee_report_png):
    staged = {
        "linx.reportable.zip": required("linx_reportable_plots", linx_reportable_plots),
        f"qsee/{tumor}.qsee.vis.report.png": required("qsee_report_png", qsee_report_png),
    }
    for group, mapping, pattern, suffixes in (
        ("purple", purple, f"purple/{tumor}.purple.{{}}", _PURPLE),
        ("purple", purple, f"purple/plot/{tumor}.{{}}.png", _PLOTS),
        ("linx", linx, f"linx/{tumor}.linx.{{}}.tsv", _SOMATIC),
        ("linx_germline", linx_germline, f"germline/{tumor}.linx.germline.{{}}.tsv", _GERMLINE),
    ):
        if not isinstance(mapping, Mapping):
            raise TypeError(f"{group} must be a mapping of named outputs")
        for key, suffix in suffixes.items():
            staged[pattern.format(suffix)] = required(f"{group}.{key}", mapping.get(key))
    return staged
