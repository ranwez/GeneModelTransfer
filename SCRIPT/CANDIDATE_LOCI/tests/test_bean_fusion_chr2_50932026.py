"""Regression test for candidate locus selection in common bean."""

from pathlib import Path

from CANDIDATE_LOCI.candidate_loci import (
    ParametersCandidateLoci,
    ParametersExpansion,
    find_candidate_loci,
)


DATA_DIR = Path(__file__).parent / "data" / "bean_chr2_50932026"
EXPECTED_LOCI = (
    ("gene:chr2g0069241", 50932026, 50937228),
    ("gene:chr2g0069251", 50939631, 50944988),
)


def test_candidate_loci_recovers_two_distinct_genes() -> None:
    """Recover both self templates and their complete coding regions."""
    ref_gff = DATA_DIR / "ref.gff"
    candidates = find_candidate_loci(
        ref_gff,
        DATA_DIR / "tblastn.tsv",
        params=ParametersCandidateLoci(
            expansion=ParametersExpansion(template_gff=str(ref_gff)),
        ),
        blastn_file=DATA_DIR / "blastn.tsv",
    )

    loci = sorted(
        candidates.get("chr2", []),
        key=lambda locus: locus.chr_bounds.start,
    )
    observed = [
        (locus.prot_id, locus.chr_bounds.start, locus.chr_bounds.end)
        for locus in loci
    ]

    assert len(loci) == len(EXPECTED_LOCI), f"Observed loci: {observed}"

    for locus, (query, cds_start, cds_end) in zip(loci, EXPECTED_LOCI):
        assert locus.prot_id == query
        assert locus.strand == -1, query
        assert locus.chr_bounds.start <= cds_start, query
        assert locus.chr_bounds.end >= cds_end, query

    assert loci[0].chr_bounds.end < loci[1].chr_bounds.start
