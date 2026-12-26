"""Validate the report identifiers before creating the task."""

import re


def validate_pair(tumor, normal, pipeline_version):
    for role, name in (("tumor", tumor), ("normal", normal)):
        if not isinstance(name, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", name):
            raise ValueError(f"Invalid {role} name")
    if len(tumor + ".purple.driver.catalog.germline.tsv") > 255:
        raise ValueError("Tumor filename exceeds 255 bytes")
    if tumor == normal:
        raise ValueError("tumor and normal must have distinct sample names")
    if not isinstance(pipeline_version, str) or not re.fullmatch(
        r"[0-9]+\.[0-9]+\.[0-9]+(?:(?:a|b|rc)[0-9]+)?(?:\.dev[0-9]+)?", pipeline_version
    ):
        raise ValueError("Provide the pipeline_version as X.Y.Z with any prerelease suffix")
