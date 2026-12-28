---
title: Outputs
description: Every file mgnifam writes, its exit status, and the MultiQC summary.
---

These are the outputs of `generate_families`. `update_families` writes its own set, described
in [Updating families](/mgnifam/guides/update-families/#update-outputs). The outputs of the
other commands are in their guides: [`compute_clans`](/mgnifam/guides/compute-clans/#outputs),
[`remove_redundant_families`](/mgnifam/guides/remove-redundant-families/) and
[`extract_hits`](/mgnifam/guides/extract-hits/).

Written under `--output_dir` (default: `output`), keyed by `--chunk_id`:

One file per family, so one directory each:

| path | contents |
|---|---|
| `seed_msa/<chunk>_<n>.sto.gz` | seed alignment |
| `full_msa/<chunk>_<n>.sto.gz` | full alignment |
| `hmm/<chunk>_<n>.hmm.gz` | the family model: the one whose search found the members |
| `rf/<chunk>_<n>.txt` | reference-annotation line of the seed alignment: `x` marks the model's match columns |
| `seed_msa_fasta/<chunk>_<n>.fas.gz`, `full_msa_fasta/<chunk>_<n>.fas.gz` | the two alignments as FASTA, only with `--write_fasta` |
| `members/<chunk>_<n>.faa.gz` | the members without gaps, only with `--write_fasta` |

One file per chunk, so flat in the output root:

| path | contents |
|---|---|
| `<chunk>_reps.fasta.gz` | one representative per family |
| `<chunk>_families.tsv` | `family_id<TAB>sequence`, one row per member |
| `<chunk>_metadata.csv` | one row per family |
| `<chunk>_successful.txt` | representatives that produced a family |
| `<chunk>_discarded.csv` | one row per discarded cluster |
| `<chunk>_converged.txt` | ids of successful families that converged naturally |
| `<chunk>_mgnifam_stats.json` | run summary for [MultiQC](#multiqc); present only after a completed run |
| `<chunk>.log` | run log: a line per batch and round, and a line per family per stage with its duration |

A family id is `<chunk>_<n>`, where `<n>` is the family's 1-based rank among *successful*
families, in cluster-file order. The per-family file names, `_families.tsv`,
`_metadata.csv`, `_converged.txt` and the header of each `_reps.fasta` record all use it,
so ids stay distinct when chunks with different `--chunk_id` values are read together.

Input files must not overlap output paths, including through symlinks or hard links: the run
stops before it writes or deletes anything. A rerun first removes the per-family files of its
own `--chunk_id`, and leaves those of other chunks in place.

Both CSVs carry a header row, so they load with `pandas.read_csv` as they are:

| file | columns |
|---|---|
| `<chunk>_metadata.csv` | `family_id,converged,seed_msa_size,full_msa_size,rep_protein,rep_region,rep_length,consensus_length,rep_sequence,consensus_sequence` |
| `<chunk>_discarded.csv` | `representative,reason,value` |

`seed_msa_size` and `full_msa_size` count the sequences in the family's two alignments.
Under `update_families --skip_refine`, `seed_msa_size` and `converged` are empty: that mode
builds no seed and runs no convergence test.
The `rep_` columns describe the representative. `consensus_length` is the model's length
in match states, one per `consensus_sequence` residue.

`rep_protein` is quoted, with embedded quotes doubled; a `rep_protein` or `representative`
containing a comma or a quote is escaped, so both files parse with a standard CSV reader.
Literal slashes stay in `rep_protein`, including punctuation after a slash: `protein/v1,variant`
is one protein field. Only a trailing coordinate range spanning the emitted sequence is
separated into `rep_region`.
`rep_region` is `<start>-<end>` on the parent protein, or `-` when the
representative spans a whole unsliced record. Those two columns together are the
`<base>/<start>-<end>` spelling from [Sequence names](/mgnifam/guides/generate-families/#sequence-names), which is also how `<chunk>_reps.fasta` names its
records. The representative is the first member, in HMMER's ranking order, whose length is
between `--recruit_hit_length_percentage` and 1.5 times the model length. When no member
fits, it is the highest-scoring domain of the top-ranked hit. The header is written before the run starts, so
a chunk that produces no families still yields a parseable file.

## Exit status

The status describes whether the output is safe to consume, not only whether the process
stopped:

| Code | Meaning |
|---|---|
| `0` | Chunk completed. Every family landed on exactly one side of the split (discarded or successful). Output is complete and safe to consume. |
| `1` | Fatal: the run died before finishing. **Output is incomplete and must not be consumed** — re-run the chunk. This is what a dead output sink (ENOSPC, EIO) produces, because the discard re-emit cannot record its own failure. |
| `2` | Usage error from `argparse`. Nothing ran. |
| `3` | Chunk completed, but one or more families died of an internal error, or used a [refused sequence name](/mgnifam/guides/generate-families/#sequence-names), and were recorded as discards. Output is complete and self-consistent, but those clusters produced no family — re-run the chunk once the cause is fixed, or accept the loss. |

The reason for exit `3`, and for corrupted output with exit `1`, is also printed to stderr.

## MultiQC

Every completed run (exit `0` or `3`) writes one `<chunk>_mgnifam_stats.json`: counts of
families in, successful, discarded, converged and crashed; cluster members not in the FASTA
(`missing_members`) and the families that have any (`with_missing_members`); discard reasons;
and `{value: count}` histograms of seed-MSA size, full-MSA size, model length and
representative length. Apart from the missing members, it is read back from
the chunk's own CSVs, so it never disagrees with them. One chunk is one MultiQC sample, and
MultiQC merges a pipeline's chunks into one report.

The file is written last and atomically, and a rerun removes the previous one before it
changes anything else. **Its presence therefore means the directory holds a completed,
consumable run**; exit `1` leaves none. It records only the flags that change results, so
it is byte-identical across `--cpus`, `--batch_size` and `--prefetch_targets` like the
other outputs. `"tool": "mgnifam"` is its first key, and `schema_version` changes only
when its shape does.

`update_families` writes the same summary as `<chunk>_updated_mgnifam_stats.json`, read
back from its delta and metadata CSVs. It adds `skip_refine` to the recorded flags and three
histograms: `model_length_change` (after minus before), `rounds_run` and `retention`.
Retention keys are the exact `delta.csv` values, and a family with no retention is left
out. In both files `converged` counts successful families only. Under `--skip_refine` it is
`null`, since nothing is tested for convergence, and `seed_msa_size` is empty.
