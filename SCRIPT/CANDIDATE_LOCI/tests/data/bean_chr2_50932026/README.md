# Common bean chr2 candidate locus regression

The fixture reproduces candidate selection in the BAT93 self-transfer region
chr2:50931000-50945300. The raw BLAST tables retain all supplied hits, including
competing paralogous queries and hits extending outside the extraction window.

| Table | Original file | Rows | Unique queries |
|---|---|---:|---:|
| `tblastn.tsv` | `tblastn_chr2_50931000_50945300` | 2210 | 401 |
| `blastn.tsv` | `blastn_chr2_50931000_50945300` | 423 | 33 |

Expected loci (1-based inclusive coordinates):

| Reference gene ID | Strand | Gene start | Gene end | CDS start | CDS end |
|---|---|---:|---:|---:|---:|
| `gene:chr2g0069241` | - | 50931353 | 50938761 | 50932026 | 50937228 |
| `gene:chr2g0069251` | - | 50939051 | 50945034 | 50939631 | 50944988 |

Both models have full-length, 100% identical BLASTN self-alignments. The test
requires two non-overlapping candidate loci with the expected template IDs,
reverse strand, and complete CDS spans. Expanded candidate boundaries need not
match the exact annotated gene boundaries.

## Reference fixture

`ref.gff` is the supplied subset of the original reference annotation, containing
401 gene models and their associated features (4,748 GFF records). Its gene IDs
match the union of query IDs in both BLAST tables exactly. All 401 models have
one mRNA and a non-empty CDS with a total length divisible by three.

The fixture preserves the supplied genomic coordinates and all input BLAST rows.
The test uses the same BLASTN and GFF-based expansion defaults as the
`candidate_loci_VR.py` CLI. It is intentionally not marked xfail.

## Run the regression test

From the repository root:

```bash
PYTHONPATH=SCRIPT python3 -m pytest -v SCRIPT/CANDIDATE_LOCI/tests/test_bean_chr2_50932026_regression.py
```

The input files and Python syntax have been checked, but the test must still
be run in the GeneModelTransfer environment to confirm that the reduced GFF
reproduces the original failure.
