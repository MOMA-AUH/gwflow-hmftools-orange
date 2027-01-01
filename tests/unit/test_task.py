import runpy
import shlex
import unittest
from pathlib import Path
from unittest.mock import patch

from gwflow_hmftools_orange import orange


BUDGET = {"cores": 2, "memory": "4GiB", "walltime": "00:30:00"}
PURPLE = ("purity", "purple_qc", "gene_copy_numbers", "somatic_drivers", "germline_drivers",
          "chromosome_arm_copy_numbers", "germline_amp_del", "somatic_vcf", "germline_vcf",
          "plot_input", "plot_circos", "plot_copy_number", "plot_minor_allele", "plot_purity_range",
          "plot_clonality", "plot_rainfall", "plot_variant_copy_number")
LINX = ("svs", "breakends", "driver_catalog", "fusions", "drivers")
GERMLINE = ("svs", "breakends", "driver_catalog", "disruptions")


def inputs():
    return dict(
        tumor="Case-T", normal="Case-N", pipeline_version="0.10.0",
        purple={k: "purple/" + k for k in PURPLE},
        linx={k: "linx/" + k for k in LINX},
        linx_germline={k: "germline/" + k for k in GERMLINE},
        linx_reportable_plots="plots.zip", qsee_report_png="quality.png",
        resources=BUDGET, image="/test.sif",
    )


class OrangeTests(unittest.TestCase):
    def test_dna_interpretation(self):
        target = orange(**inputs(), chord_prediction="hrd", sig_allocation="signatures",
                        cuppa={"vis_data": "data", "plot": "plot"}).targets["process"]
        for tool in ("sigs", "chord", "cuppa"):
            self.assertIn(f"-{tool}_dir {tool}/", target.spec)
        self.assertEqual(target.stage_as["cuppa/Case-T.cuppa.vis_data.tsv"], "data")
        with self.assertRaisesRegex(ValueError, "plot"):
            orange(**inputs(), cuppa={"vis_data": "data"})

    def test_extended_report(self):
        target = orange(**inputs(), virus_annotation="virus", peach_genotypes="best",
                        lilac={"alleles": "alleles", "qc": "qc"}, primary_tumor_location="cancer").targets["process"]
        self.assertEqual(target.stage_as["peach/Case-N.peach.haplotypes.best.tsv"], "best")
        self.assertEqual(target.stage_as["lilac/Case-T.lilac.qc.tsv"], "qc")
        self.assertEqual(target.stage_as["virus/Case-T.virus.annotated.tsv"], "virus")
        for flag in ("-primary_tumor_location cancer", "-lilac_dir", "-virus_dir", "-peach_dir"):
            self.assertIn(flag, target.spec)
        with self.assertRaisesRegex(ValueError, "qc"):
            orange(**inputs(), lilac={"alleles": "alleles"})
        with self.assertRaisesRegex(ValueError, "primary_tumor_location"):
            orange(**inputs(), primary_tumor_location=" ")

    def test_paired_wgs_report(self):
        args = inputs()
        args["linx"]["clusters"] = "unused"
        task = orange(**args)
        target = task.targets["process"]
        self.assertCountEqual(target.inputs, [
            *("purple/" + key for key in PURPLE),
            *("linx/" + key for key in LINX),
            *("germline/" + key for key in GERMLINE),
            "plots.zip", "quality.png",
        ])
        self.assertEqual(target.stage_as["purple/Case-T.purple.somatic.vcf.gz"], "purple/somatic_vcf")
        self.assertEqual(target.stage_as["germline/Case-T.linx.germline.svs.tsv"], "germline/svs")
        self.assertEqual(target.stage_as["linx/Case-T.linx.svs.tsv"], "linx/svs")
        self.assertEqual(target.stage_as["qsee/Case-T.qsee.vis.report.png"], "quality.png")
        self.assertEqual(set(task.retained), {"pdf", "json", "bundle"})
        self.assertCountEqual(target.outputs, [
            "report/Case-T.orange.pdf", "report/Case-T.orange.json", "report/Case-T.orange.zip",
        ])
        args = shlex.split(target.spec)
        self.assertIn("-add_disclaimer", args)
        self.assertIn("-Xmx3072m", args)
        for option, value in (("-tumor", "Case-T"), ("-reference", "Case-N"),
                              ("-ref_genome_version", "38"), ("-experiment_type", "WGS"),
                              ("-sequencing_type", "ILLUMINA")):
            self.assertEqual(args[args.index(option) + 1], value)

    def test_incomplete_report_is_rejected(self):
        for group, key in (("purple", "plot_input"), ("purple", "somatic_vcf"),
                           ("linx", "drivers"), ("linx_germline", "breakends")):
            args = inputs()
            del args[group][key]
            with self.subTest(group=group), self.assertRaisesRegex(ValueError, key):
                orange(**args)
        for key in ("linx_reportable_plots", "qsee_report_png"):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, key):
                orange(**(inputs() | {key: None}))

    def test_invalid_parameters_and_resources_are_rejected(self):
        for changes in (dict(tumor="Case-N"), dict(normal="../N"), dict(tumor=""),
                        dict(tumor="X" * 250), dict(image="relative"),
                        dict(pipeline_version="1.0.0\nother"), dict(pipeline_version=""),
                        dict(resources={}), dict(resources=BUDGET | {"memory": "1"})):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                orange(**(inputs() | changes))

    def test_example_provides_the_complete_report(self):
        with patch.dict("os.environ", WORKFLOW_SIF="/fixture.sif"):
            workflow = runpy.run_path(Path(__file__).resolve().parents[2] / "example/workflow.py")
        self.assertEqual(set(workflow["report"].outputs), {"pdf", "json", "bundle"})
