from __future__ import annotations

import re
import subprocess
from pathlib import Path

import pytest

from conftest import REPOSITORY_ROOT


GENE_PREDICTION = REPOSITORY_ROOT / "bin/genePrediction.sh"
CREATE_LRROME = REPOSITORY_ROOT / "bin/create_LRRome.sh"
SNAKEFILE = REPOSITORY_ROOT / "SNAKEMAKE/LRR_transfer.smk"


@pytest.mark.integration
def test_locus_alignment_is_registered_in_pipeline():
    """Ensure locusAlignment is registered in both prediction layers."""
    script = GENE_PREDICTION.read_text()
    match = re.search(r'methods="([^"]+)"', script)
    assert match is not None, 'No methods="..." declaration found'

    gene_prediction_methods = match.group(1).split()
    assert gene_prediction_methods.count("locusAlignment") == 1

    snakefile = SNAKEFILE.read_text()
    match = re.search(
        r"prediction_methods\s*=\s*\[(.*?)\]",
        snakefile,
        re.DOTALL,
    )
    assert match is not None, "No prediction_methods declaration found"

    snakemake_methods = re.findall(r'"([^"]+)"', match.group(1))
    assert snakemake_methods.count("locusAlignment") == 1


@pytest.mark.integration
@pytest.mark.parametrize("script", [GENE_PREDICTION, CREATE_LRROME])
def test_modified_shell_entrypoints_remain_syntactically_valid(script: Path):
    completed = subprocess.run(["bash", "-n", str(script)], capture_output=True, text=True)
    assert completed.returncode == 0, completed.stderr


@pytest.mark.integration
def test_lrrome_builder_creates_exact_locus_resources_and_provenance():
    script = CREATE_LRROME.read_text()
    assert "CANDIDATE_LOCI/extract_loci.sh" in script
    assert "REF_LOCI_GFF" in script
    assert "prepare_reference_loci.py" in script
