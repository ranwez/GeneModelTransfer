"""Verify the intron limit on consecutive HSPs in a candidate path."""

import pytest

from CANDIDATE_LOCI.blast_utils import HSP
from CANDIDATE_LOCI.bounds import Bounds
from CANDIDATE_LOCI.candidate_loci import (
    ParametersCandidateLoci,
    ParametersHspClustering,
    ParametersLociScoring,
    find_candidate_loci,
    init_mergeagleHSPs,
)
from CANDIDATE_LOCI.gff_utils import GeneInfo


def make_hsp(start, prot_start, *, strand=1, length=20, nident=None):
    end = start + length * 3 - 1
    genomic_start, genomic_end = (start, end) if strand == 1 else (10000 - end, 10000 - start)
    if nident is None:
        nident = length
    return HSP(
        prot_id="query",
        chr_id="chr1",
        prot_len=100,
        length=length,
        prot_start=prot_start,
        prot_end=prot_start + length - 1,
        loc_start=genomic_start,
        loc_end=genomic_end,
        nident=nident,
        pident=100 * nident / length,
        strand=strand,
        loc_startS=start,
        loc_endS=end,
    )


def make_group(hsps, base_limit, prot_info=None):
    group = init_mergeagleHSPs(hsps[0], prot_info or {}, base_limit, ParametersCandidateLoci())
    for hsp in hsps[1:]:
        assert group.mergeHSP(hsp)
    return group


@pytest.mark.parametrize("strand", [1, -1])
@pytest.mark.parametrize("gap, joins", [(99, True), (100, True), (101, False)])
def test_path_skipping_cluster_bridge_obeys_inclusive_limit(strand, gap, joins):
    left = make_hsp(1000, 21, strand=strand)
    # This HSP keeps the cluster connected but shares a genomic start with
    # the left HSP and a protein start with the right HSP.
    bridge = make_hsp(1000, 41, strand=strand, length=30, nident=10)
    right = make_hsp(left.locS_bounds.end + gap, 41, strand=strand)
    group = make_group([left, bridge, right], 100)

    locus = group.compute_candidate_loci()
    expected = [left, right] if joins else [left]
    assert group.max_intron_len == 100
    assert locus.strand == strand
    assert locus.chr_path == [hsp.loc_bounds for hsp in expected]
    assert locus.prot_path == [hsp.prot_bounds for hsp in expected]
    assert locus.chr_bounds == Bounds(
        min(hsp.loc_bounds.start for hsp in expected),
        max(hsp.loc_bounds.end for hsp in expected),
    )


@pytest.mark.parametrize("strand", [1, -1])
def test_path_keeps_a_compatible_bridge_with_an_over_limit_outer_pair(strand):
    hsps = [
        make_hsp(1000, 1, strand=strand),
        make_hsp(1159, 21, strand=strand),
        make_hsp(1318, 41, strand=strand),
    ]

    locus = make_group(hsps, 100).compute_candidate_loci()

    assert locus.chr_path == [hsp.loc_bounds for hsp in hsps]
    assert locus.nident == 60


@pytest.mark.parametrize("prot_start, expected_nident", [(16, 35), (1, 20)])
def test_overlapping_hsps_still_use_overlap_compatibility_and_deductions(prot_start, expected_nident):
    first = make_hsp(1000, 1)
    second = make_hsp(1045, prot_start)

    locus = make_group([first, second], 0).compute_candidate_loci()

    assert locus.nident == expected_nident
    expected = [first, second] if prot_start == 16 else [first]
    assert locus.chr_path == [hsp.loc_bounds for hsp in expected]


def test_single_hsp_remains_a_candidate():
    hsp = make_hsp(1000, 1)

    locus = make_group([hsp], 100).compute_candidate_loci()

    assert locus.chr_path == [hsp.loc_bounds]
    assert locus.nident == hsp.nident


def test_template_adjusted_limit_reaches_recursive_subregion():
    strongest = make_hsp(1000, 1, length=80)
    second = make_hsp(2000, 1)
    third = make_hsp(3159, 21)
    template = GeneInfo("query", "chr1", Bounds(1, 1300), 1, longest_intron=1000)
    group = make_group([strongest, second, third], 400, {"query": template})

    loci = group.compute_candidate_loci_rec(ParametersLociScoring())

    assert group.max_intron_len == 1100
    assert [locus.chr_path for locus in loci] == [
        [strongest.loc_bounds],
        [second.loc_bounds, third.loc_bounds],
    ]


@pytest.mark.parametrize("use_quantile, expected_paths", [
    (False, [[Bounds(1000, 1059)], [Bounds(1500, 1559)]]),
    (True, [[Bounds(1000, 1059), Bounds(1500, 1559)]]),
])
def test_path_uses_configured_base_limit_for_query_without_metadata(
    tmp_path, use_quantile, expected_paths,
):
    gff = tmp_path / "ref.gff"
    gff.write_text(
        "chr1\ttest\tgene\t1\t1120\t.\t+\t.\tID=ref\n"
        "chr1\ttest\tmRNA\t1\t1120\t.\t+\t.\tID=tx;Parent=ref\n"
        "chr1\ttest\tCDS\t1\t60\t.\t+\t0\tParent=tx\n"
        "chr1\ttest\tCDS\t1061\t1120\t.\t+\t0\tParent=tx\n"
    )
    tblastn = tmp_path / "tblastn.tsv"
    tblastn.write_text(
        "query\tchr1\t100\t20\t21\t40\t1000\t1059\t20\t100\t0\t0\t100\n"
        "query\tchr1\t100\t40\t41\t80\t1000\t1119\t10\t25\t0\t0\t100\n"
        "query\tchr1\t100\t20\t41\t60\t1500\t1559\t20\t100\t0\t0\t100\n"
    )
    params = ParametersCandidateLoci(
        expansion=None,
        hsp_clustering=ParametersHspClustering(maxIntronLength=400, useQuantile=use_quantile),
        loci_scoring=ParametersLociScoring(min_score=3, min_similarity=0),
    )

    loci = find_candidate_loci(gff, tblastn, params)["chr1"]

    observed_paths = [
        locus.chr_path for locus in sorted(loci, key=lambda locus: locus.chr_bounds.start)
    ]
    assert observed_paths == expected_paths
