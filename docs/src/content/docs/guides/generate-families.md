---
title: Generating families
description: Build HMM families from a chunk of MMseqs2 clusters.
---

```bash
uv run mgnifam generate_families \
    --clusters_chunk clusters.tsv \
    --fasta_file mgnifams_input.fa
```

Only those two are required. Every other flag defaults to the value below, so the run
above is equivalent to spelling all of them out:

```bash
uv run mgnifam generate_families \
    --clusters_chunk clusters.tsv \
    --fasta_file mgnifams_input.fa \
    --output_dir output \
    --cpus 8 \
    --chunk_id 1 \
    --discard_min_rep_length 75 \
    --discard_max_rep_length 2000 \
    --discard_min_starting_membership 0.9 \
    --max_seq_identity 0.8 \
    --max_seed_seqs 2000 \
    --min_column_occupancy 0.5 \
    --recruit_evalue_cutoff 0.001 \
    --recruit_hit_length_percentage 0.9
```

`--clusters_chunk` is a headerless TSV of `representative<TAB>member`. A repeated row counts
once.
`--fasta_file` must be an **uncompressed** FASTA — Easel cannot seek within a gzip
stream — and its sequence names must be unique.

## Sequence names

A record that is a slice of a larger protein says so in its name:

| spelling | example | parent protein | region |
|---|---|---|---|
| `<base>/<start>-<end>` | `3387826881/356-472` | `3387826881` | 356–472 |

This is also the form this tool *emits*. The base keeps any slashes it carries:
`3387826881/v1/356-472` is region 356–472 of the protein `3387826881/v1`.

`<chunk>_reps.fasta.gz` cannot always be the next run's database as it is. Two families can
have the same representative, so a name can occur twice, and sequence names must be unique.
Unzip it and remove the repeated records first; the coordinates are then kept.

Bounds must start at 1 or later and span the record exactly. Every other spelling is
identity and is kept whole — `3387826881_356_472`, `3387826881/356_472`, `3387826881/356`, `3387826881/v1` and `3387826881/356-472-243` are five distinct protein
names, none of them carrying a region.

Three kinds of names are refused, because the output files would give them another meaning:

- a name that starts with `#`, a comment in Stockholm files;
- a name that starts with `//`, the end of a Stockholm alignment;
- a name that ends in `/<start>-<end>` but is not that region, such as `p12/1-3` for a
  protein of 120 residues, or `x/0-2`.

A name is checked when its sequence is first used, as a cluster member or as a recruited
sequence. That family is discarded, stderr and the log name the sequence, and the run
[exits with `3`](/mgnifam/reference/outputs/#exit-status). Rename the sequence in the FASTA
and in the clusters file, and run again.

Any other name is allowed, including one with further slashes. Names are never
split on their first slash, so two records sharing a prefix stay distinct.
`X` and a literal `X/1_10` remain distinct even when the same family recruits residues
1–10 of `X` alongside the complete `X/1_10` record. Literal percent sequences such as
`%2F` are preserved too, in both update modes and in all emitted identities.

The slice spelling is not inert. Whether a record is
independent of `3387826881` depends on which spelling it uses and on its own length:

| record, alongside `3387826881` | length | read as |
|---|---|---|
| `3387826881/356_472` | any | an unrelated protein — underscore is not the slice separator |
| `3387826881/356-472` | 117 | region 356–472 **of** `3387826881`, by its own declaration |
| `3387826881/356-472` | anything else | refused — the bounds do not span it |

The middle row is the round-trip working as intended: a record that says it is a region
of `3387826881` is reported at those parent coordinates, exactly as the corresponding
residues of `3387826881` itself would be. If a database contains both, the same residues
are the same protein region and get the same name — they are not two things. Include the
parent and its own slices in one database only if that is what you mean.

## Optional flags

Pass every threshold explicitly on a production run. The defaults exist for ad-hoc use;
relying on them means a forgotten flag produces a plausible-looking family set instead
of an error.

| flag | default | meaning |
|---|---|---|
| `--cpus` | `8` | Threads for FAMSA, `hmmsearch` and `hmmalign`. |
| `--chunk_id` | `1` | Namespace for this chunk: it prefixes every output file and directory, and every family is named `<chunk_id>_<rank>`. Any string matching `[A-Za-z0-9._-]+` — it need not be numeric. |
| `--discard_min_rep_length` | `75` | Discard a cluster whose representative is shorter than this. |
| `--discard_max_rep_length` | `2000` | Discard a cluster whose representative is longer than this. |
| `--discard_min_starting_membership` | `0.9` | Discard a family if fewer than this fraction of the original cluster members are still recruited by the final model. |
| `--max_seq_identity` | `0.8` | Redundancy cutoff when trimming a full MSA down to the next seed. |
| `--max_seed_seqs` | `2000` | Cap on sequences kept in a seed MSA. |
| `--min_column_occupancy` | `0.5` | Trim columns off both **ends** of the seed MSA until one has a residue in more than this share of the rows, in every round, the first alignment included. A column exactly at the limit is trimmed. When no column passes, the alignment is left whole. Interior columns are kept. |
| `--recruit_evalue_cutoff` | `0.001` | `hmmsearch` E-value threshold for recruiting new members. It applies to the whole sequence in every round, and to each single domain (i-Evalue) in the final membership. |
| `--recruit_hit_length_percentage` | `0.9` | Minimum hit length as a fraction of the model length, in every round. The final membership has no length limit, but the representative is chosen among the members that reach this length, when there are any. |
| `--fasta_index` | `<output_dir>/<fasta basename>.ssi` | Path to an Easel SSI index. Used exactly as given and never rebuilt; only the default path is built automatically. |
| `--output_dir` | `output` | Root directory for every generated file and folder. |
| `--batch_size` | `2 * cpus` | How many families are searched per `hmmsearch` wave. Keep it `>= cpus`. Memory grows with it: every sequence a batch recruits stays in RAM until the batch is written. |
| `--prefetch_targets` | off | Load the database into RAM once instead of streaming it per query. Faster, `O(database)` memory, **identical results**. |
| `--write_fasta` | off | Also write each family's alignments and members as gzipped FASTA. See [FASTA files](#fasta-files). |

Streaming re-reads and re-parses the database once per query. `--prefetch_targets`
parses it once and keeps it in RAM; the results are byte-identical either way, so the
flag is purely a memory-vs-time dial. Leave it off unless the database fits comfortably
in RAM.

**On a production run, build the index once and share it.** Every chunk task would
otherwise re-index the whole database:

```bash
# once, upstream -- either of these
uv run python -c "from mgnifam.generate_families import build_ssi_index; \
                  build_ssi_index('db.fa', 'db.fa.ssi')"
esl-sfetch --index db.fa                     # HMMER/Easel, e.g. the nf-core module
# then, per chunk
uv run mgnifam generate_families --fasta_index db.fa.ssi ...
```

A supplied index is used as given and never rebuilt, so parallel chunk tasks can share
one read-only index safely — including one staged as a symlink by a workflow manager.
It is an error for it to be missing rather than a request to build one there, and one
that does not match the FASTA fails at the first fetch instead of being silently
replaced. The FASTA's filename need not match the one it was indexed under.

An index from `esl-sfetch --index` is interchangeable with one from `build_ssi_index`
for whole-record fetches, which is all `generate_families` performs. The two are not
byte-identical: `esl-sfetch` also records each record's `data_offset` and
`record_length`, which enables `esl-sfetch -c <from>..<to>` subsequence fetches against
its own index but not against ours, and it sizes the index's filename field from the
path you typed, so its output is not reproducible across directories. Ours is.

## FASTA files

`--write_fasta` adds three files per family, with the same sequences in the same order as its
Stockholm files. All other outputs stay the same.

| file | content |
|---|---|
| `seed_msa_fasta/<chunk>_<n>.fas.gz` | seed alignment, 100 characters per line |
| `full_msa_fasta/<chunk>_<n>.fas.gz` | full alignment, 100 characters per line |
| `members/<chunk>_<n>.faa.gz` | the members: the rows of the full alignment without gaps, 60 characters per line |

All letters are upper case and every gap is `-`, so the FASTA files no longer show which
residues are insertions. The Stockholm files do, in lower case.

A rerun without the flag removes the FASTA files that an earlier run of the same chunk wrote.

## Indexing a very large database

Easel buffers up to 2 GB of keys in RAM before spilling to an external sort, which then
needs scratch space in `TMPDIR` plus room for the final index (roughly
`n_sequences x (name_length + 16)` bytes). Size `TMPDIR` accordingly before indexing a
billion-record FASTA.
