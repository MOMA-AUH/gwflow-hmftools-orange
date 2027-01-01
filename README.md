# gwflow-hmftools-orange

Include CHORD predictions, SIGS allocations, and CUPPA visualization data and plots in paired reports. These inputs are optional.

Use `orange` to render a research report with
[HMFtools ORANGE](https://github.com/hartwigmedical/hmftools/tree/master/orange)
5.0.3. This task supports matched tumor and normal Illumina whole genomes
on GRCh38. It enables the research-use disclaimer.

## Inputs

Pass `tumor` and `normal` sample IDs, the pipeline version as
`pipeline_version` (for example, `0.10.0`), and a job budget in `resources`.
Supply the named output mappings from the PURPLE and LINX tasks. The
[example](example/workflow.py) lists the exact filenames.

| Argument | Files used |
| --- | --- |
| `purple` | Purity, QC, gene copy numbers, somatic and germline driver catalogs, chromosome arms, germline amplifications and deletions, both small-variant VCFs, and eight plots |
| `linx` | Somatic structural variants, breakends, drivers, driver catalog, and fusions |
| `linx_germline` | Germline structural variants, breakends, driver catalog, and disruptions |
| `linx_reportable_plots` | LINX visualization ZIP with flat PNG entries. An empty ZIP is valid for a pair without reportable events. |
| `qsee_report_png` | QSEE quality report PNG |

Pass `chord_prediction`, `sig_allocation`, and the `cuppa` output mapping
to include the three DNA interpretations. CUPPA needs both `vis_data`
and `plot`. The example uses simulated results. RNA, LILAC, PEACH,
and virus interpretation are omitted. The workflow does not establish
scientific accuracy or clinical validity.

## Outputs

| Key | File | Contents |
| --- | --- | --- |
| `pdf` | `<tumor>.orange.pdf` | Rendered report |
| `json` | `<tumor>.orange.json` | Unmodified ORANGE data |
| `bundle` | `<tumor>.orange.zip` | PDF, JSON, `plot/`, `pipeline_version.txt`, and `versions.json` |

ORANGE 5.0.3 can write `OA_V3_0` to the JSON `pipelineVersion` field.
Use `versions.json` in the bundle for the supplied pipeline version and
the versions of ORANGE, gwflow, and this wrapper. Plot paths in the JSON
begin with `/plot/` and refer to the bundle's `plot/` directory.

## Run the example

Use the Conda command in the [release notes](https://github.com/MOMA-AUH/gwflow-hmftools-orange/releases).
The installed package selects a public Apptainer image by digest. Set
`GWFLOW_IMAGE_CACHE` to an absolute directory shared by the submission
host and workers. For a development build, set `WORKFLOW_SIF` to an
absolute path to the built image.

The [example data](example/data) come from a simulated chromosome 21
pair. They include a test QSEE report with low coverage warnings and an
empty LINX plot ZIP. From `example`, start
`gwflow -b local workers -n 2 --max-memory 4g` in another terminal.
Then run the following in the same directory.

```bash
gwflow -b local run
gwflow -b local wait
```

Open `results/orange/tumour.orange.pdf`. The two companion files are
in the same directory. The installed fixture also tests a simulated TEST21_TEST22 fusion and a nonempty
LINX archive using a stand-in PNG in a scratch copy of the input.

## Test a checkout

Use x86-64 Linux, Python 3.12, Conda, and native Apptainer. On HPC, run
the fixture inside a compute allocation. Choose scratch space that allows
unprivileged builds and is visible to the workers.

```bash
conda env create -f environment.yml
conda activate gwflow-hmftools-orange-dev
scratch=$(mktemp -d)
(cd images/runtime && apptainer build --fakeroot "$scratch/runtime.sif" Apptainer.def)
bash scripts/build-package.sh "$scratch/package"
bash scripts/validate-package.sh "$scratch"/package/*.conda \
  "$scratch/runtime.sif" "$scratch/test" 1.2.1
```

For fast checks in the development environment, run
`PYTHONPATH=src python -m unittest discover -s tests/unit -v`.
CI also checks a fresh Conda installation, cleanup, reuse, and recomputation
when a plot archive changes. See [the release guide](docs/releasing.md).

Pass the VirusInterpreter annotated TSV as `virus_annotation` to include viral findings.
Use the normal sample's PEACH best haplotypes for `peach_genotypes` and the tumor's alleles and QC mapping for `lilac`. Use `primary_tumor_location` for the display label. ORANGE 5.0.3 leaves the numeric DOID empty in this mode.
