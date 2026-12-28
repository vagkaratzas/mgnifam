---
title: Extracting hits
description: Cut the hits of many families out of one FASTA, from hmmsearch domain tables.
---

`extract_hits` turns `hmmsearch` domain tables into one FASTA of members per family. It reads
only the proteins that were hit, through the index of the FASTA, so one run over the tables of
hundreds of families takes seconds where a run per family would read the whole FASTA each time.

```bash
uv run mgnifam extract_hits \
    --domtbl search/*.domtbl.gz \
    --fasta_file db.fa \
    --fasta_index db.fa.ssi \
    --output_dir hits
```

## Inputs

| flag | meaning |
|---|---|
| `--domtbl` | One or more tables of `hmmsearch --domtblout`, plain or gzipped. A table can hold one family or many. |
| `--fasta_file` | The FASTA that was searched, uncompressed, for the same Easel reason as in [Generating families](/mgnifam/guides/generate-families/). |
| `--fasta_index` | Its SSI index. Without it, the index is built in `--output_dir`. |
| `--min_model_coverage` | A domain is kept if its envelope is at least this fraction of the model length (default `0.9`). |
| `--evalue_threshold` | A domain is kept if its own independent E-value is at most this (default `0.001`). `hmmsearch -E` tests only the whole sequence, so a table also lists weaker domains. |

The family is the query name in the table, not the name of the table. All rows of a family must
be in one table: the same family in two tables stops the run, as one would overwrite the other.
Rows that are not domain rows are skipped.

## Output

`<family>.faa.gz` for each family with at least one kept domain. A family without any gets no
file. The records follow the order of the table, so the first one is the best hit.

- **A hit over the whole sequence** keeps the name of the sequence.
- **Any other hit** is `<protein>/<start>-<end>`, 1-based and inclusive.
- **If the sequence is itself a slice,** `<protein>/<start>-<end>`, the positions are those of the
  protein: residues 3 to 180 of `seq/10-200` are `seq/12-189`. The name alone decides this. The
  other commands also check that the range fits the length, and
  [refuse a name](/mgnifam/guides/generate-families/#sequence-names) that does not.
- **The same region twice** in one family, from repeated rows or from slices that overlap, is
  written once.

Residues are written as they are in the FASTA, so masked (lower-case) ones stay lower-case.

## When it stops

Exit status `2` means a wrong option or a missing file, and that `--output_dir` already holds
`*.faa.gz` files, which could pass for families of this run. Exit status `1` is any later
failure. In both cases no family file is written.

An index that does not fit the FASTA is such a failure, and so is a hit that ends after the end
of its sequence, as in a table of another version of the FASTA. A protein that is in the table, but in
neither the index nor the FASTA, is skipped with a warning on stderr.
