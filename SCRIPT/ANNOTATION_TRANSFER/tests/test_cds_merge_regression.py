"""Regression test for CDS merging during annotation transfer."""

import shutil
import subprocess
from pathlib import Path

import pytest

from conftest import REPOSITORY_ROOT, TEST_DIR


DATA_DIR = TEST_DIR / "data" / "cds_merge_chr10g0295441"
REQUIRED_EXECUTABLES = ("blastn", "exonerate", "mafft", "gawk", "bc")


def read_expected_cds(path: Path) -> list[tuple[str, int, int, str]]:
    """Read expected CDS coordinates from a tab-separated fixture."""
    cds = []
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        seqid, start, end, strand = line.split("\t")
        cds.append((seqid, int(start), int(end), strand))
    return cds


def read_gff_cds(path: Path) -> list[tuple[str, int, int, str]]:
    """Read CDS coordinates from a GFF file."""
    cds = []
    for line in path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if fields[2] == "CDS":
            cds.append((fields[0], int(fields[3]), int(fields[4]), fields[6]))
    return cds


@pytest.mark.integration
@pytest.mark.external_tools
def test_cds_merge_chr10g0295441_preserves_reference_structure(tmp_path: Path) -> None:
    """Reject the CDS merge that introduces an additional internal stop codon."""
    for executable in REQUIRED_EXECUTABLES:
        assert shutil.which(executable), f"Required executable not found: {executable}"

    output_prefix = tmp_path / "annotate_one_00115"
    command = [
        str(REPOSITORY_ROOT / "bin" / "genePrediction.sh"),
        "--pair-file",
        str(DATA_DIR / "pair.tsv"),
        "--target-loci-dir",
        str(DATA_DIR / "target_loci"),
        "--lrrome",
        str(DATA_DIR / "lrrome"),
        "--ref-gff",
        str(DATA_DIR / "ref.gff"),
        "--output-prefix",
        str(output_prefix),
        "--mode",
        "best",
        "--script-dir",
        str(REPOSITORY_ROOT / "SCRIPT"),
        "--ignore-exonerate-errors",
        "false",
    ]

    result = subprocess.run(
        command,
        cwd=tmp_path,
        check=False,
        text=True,
        capture_output=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr

    observed_cds = read_gff_cds(Path(f"{output_prefix}_best.gff"))
    expected_cds = read_expected_cds(DATA_DIR / "expected_cds.tsv")

    assert observed_cds == expected_cds
