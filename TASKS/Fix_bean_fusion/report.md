# Task Completion Report — Fix candidate gene locus fusion

**Completed** 2026-12-01

**Specification** [V2.md](V2.md)

## Summary

Candidate path search now skips a predecessor when the strand-oriented distance from its end to the next HSP start exceeds the group's effective intron limit. Equality remains eligible. The existing all-path overlap and scoring checks still evaluate eligible transitions.

The common bean fixture now recovers two non-overlapping reverse-strand loci with full CDS coverage. Both qualifying BLASTN hits expand the corresponding TBLASTN loci.

## Files Created

- [test_hsp_path_intron_limit.py](../../SCRIPT/CANDIDATE_LOCI/tests/test_hsp_path_intron_limit.py) adds 14 cases covering both strands, the inclusive boundary, compatible and skipped bridges, overlaps and identity deductions, singleton selection, effective limits in recursive subregions, and fixed and quantile-derived limits without template metadata.
- [report.md](report.md) records implementation and verification.

## Files Modified

- [candidate_loci.py](../../SCRIPT/CANDIDATE_LOCI/candidate_loci.py) applies the endpoint check before overlap lookup and reuses the predecessor end in coverage scoring.

## Verification

Tests ran in the existing GeneTransfert Linux VM's `pipeline` environment with Python 3.11.15, Polars 1.21.0, attrs 25.1.0, Biopython 1.81, NumPy 2.4.6 and pytest 9.1.1. The final pytest commands used `PYTEST_ADDOPTS="-o cache_dir=/tmp/gmt-bean-pytest-cache"` because the repository mount did not allow writes to the default pytest cache.

| Command or check | Result | Details |
|---|---|---|
| Baseline `PYTHONPATH=SCRIPT python -m pytest -q SCRIPT/CANDIDATE_LOCI/tests/test_bean_fusion_chr2_50932026.py` | 1 failed | Returned only `gene:chr2g0069401` at 50931726–50945300. BLASTN rejected both qualifying hits on overlap. |
| Baseline `PYTHONPATH=SCRIPT bash bin/run_tests.sh` | Bean failure reproduced | Annotation transfer passed. Candidate loci had 65 passes, one bean failure and one skip. |
| Patched bean command | 1 passed | Both required templates, reverse strand, full CDS spans and disjoint bounds passed the original assertions. |
| `PYTHONPATH=SCRIPT python -m pytest -q SCRIPT/CANDIDATE_LOCI/tests/test_hsp_path_intron_limit.py` | 14 passed | With the baseline path method loaded, the two over-limit strand cases and the fixed-limit API case failed as expected. |
| `PYTHONPATH=SCRIPT python -m pytest -q -rs SCRIPT/CANDIDATE_LOCI/tests` | 80 passed, 1 skipped | Includes protein-only, BLASTN, sorted-file and length-penalty regressions. |
| `PYTHONPATH=SCRIPT bash bin/run_tests.sh` | 137 passed, 1 skipped | 57 annotation-transfer tests, including HIPP, and 80 candidate-locus tests passed. The existing skip in `test_blast_utils.py` requires a BLAST table that is too large to include in the repository. |
| `PYTHONPATH=SCRIPT python SCRIPT/candidate_loci_VR.py -g <ref.gff> -t <tblastn.tsv> -o <temp.gff> -l <temp.tsv> --chr chr2 --blastn_table <blastn.tsv>` | Passed | GFF and association files matched the raw-table API byte for byte. All four combinations of BLASTN input and `--ignore_gff_for_expansion` passed the same comparison with `--chr chr2`. |
| `git diff --check` | Passed | No whitespace errors. |

With expansion and BLASTN disabled, the baseline TBLASTN winner spanned 50932026–50945000. Its consecutive reverse-strand endpoint distances were 407, 1,200 and 5,815 nt. The final transition ran from the predecessor's end at 50939655 to the next HSP's start at 50933840, exceeding the effective limit of 4,631 nt.

The patched CLI with BLASTN returned `gene:chr2g0069241` at 50931353–50938761 and `gene:chr2g0069251` at 50939051–50945288, in genomic order on strand `-1`. BLASTN reported two qualifying hits, two expansions and zero overlap discards.

## Benchmark Results

A temporary Python harness timed `find_candidate_loci` with `perf_counter`. It alternated the baseline method from Git revision `f7108dd` and the patched method in one process, used the regression inputs and options, and discarded the first run for each variant and fixture. Each median and range covers nine calls.

| Fixture | Baseline median (range) | Patched median (range) | Median change | Candidate count |
|---|---:|---:|---:|---:|
| Common bean chr2 with BLASTN | 1.6534 s (1.6153–1.6810 s) | 1.6433 s (1.6253–1.6974 s) | −0.61% | 1 → 2 |
| Chr7A_0752599XXX, 18,453 TBLASTN rows | 0.2705 s (0.2673–0.2763 s) | 0.2721 s (0.2683–0.2802 s) | +0.59% | 5 → 5 |

Both median changes were within the measured run-to-run ranges. The check uses one subtraction and comparison per considered transition and allocates no new pairwise storage.

## Deviations From Specification

The full suite ran in the existing Linux `pipeline` environment, which uses Python 3.11.15. The repository's container manifest pins Python 3.11.0. All required checks ran in the same Linux environment, and the original fixtures and assertions were retained.

## Risks And Follow-Up

- Zero-limit scoring with template metadata remains a pre-existing edge case. A synthetic intronless reference produced a zero quantile. The fixed integer zero raised `ZeroDivisionError`. The quantile zero emitted a NumPy runtime warning, retained the candidate at equal coding span and dropped it when the span was 3 nt longer. Baseline and patched results matched. The path tests also exercised overlapping HSPs at a zero limit without invoking locus scoring.
- The two benchmark fixtures bound this comparison. Performance on substantially denser HSP groups remains unmeasured.

## Implementation Self-Critique

The first synthetic bridge was still compatible with the right HSP. Checking both pairs' genomic and protein ordering on paper before the first run would have avoided a fixture correction. Locating the existing Linux VM first would also have avoided an unsuccessful host-side dependency install. The benchmark alternated variants to limit drift, but it measures the whole API call. A path-only benchmark would better isolate loop cost if a larger performance investigation becomes necessary.

## Tentative Git Message

- Enforce maximum intron length in candidate HSP paths
- Reject over-limit consecutive transitions before overlap scoring and cover skipped bridges, threshold boundaries and strand symmetry.

## Notes

The baseline suite emitted Polars `dtypes` deprecation warnings. The patched suite still emits them, including for the new raw-table test.
