"""Regression test for candidate-locus length penalty scoring."""

from pathlib import Path

from CANDIDATE_LOCI.candidate_loci import ParametersCandidateLoci, find_candidate_loci


DATA_DIR = Path(__file__).parent / "data" / "length_penalty_chr11g0336261"
EXPECTED_QUERY = "gene:chr11g0336261"
EXPECTED_START = 51736720
EXPECTED_END = 51740130


def test_length_penalty_keeps_chr11g0336261_self_candidate() -> None:
    """Keep the perfect self candidate instead of the oversized paralog."""
    candidate_loci = find_candidate_loci(
        DATA_DIR / "ref.gff",
        DATA_DIR / "tblastn.tsv",
        params=ParametersCandidateLoci(expansion=None),
    )

    overlapping_candidates = [
        locus
        for locus in candidate_loci["chr11"]
        if locus.chr_bounds.start <= EXPECTED_END
        and locus.chr_bounds.end >= EXPECTED_START
    ]

    assert len(overlapping_candidates) == 1
    assert overlapping_candidates[0].prot_id == EXPECTED_QUERY
