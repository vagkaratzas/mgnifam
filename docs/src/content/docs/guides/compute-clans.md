---
title: Computing clans
description: Family similarity and clans from residue-level overlap of family members.
---

`compute_clans` scores how much two families' members cover the same residues of the same
proteins, and groups families into clans. It reads only the member regions, so it works on
the output of either command and on any release, including one refreshed with
`update_families --skip_refine`, which never compares families.

```bash
uv run mgnifam compute_clans \
    --members output/1_families.tsv output/2_families.tsv \
    --fasta_file mgnifams_input.fa
```

## Inputs

`--members` takes one or more `family<TAB>member` files: `<chunk>_families.tsv`,
`<chunk>_updated_families.tsv`, or any file in that shape, plain or gzip. They are read as
one input, so a release made of updated chunks plus older families is just a list of
files. Every row is one member:

- `protein/start-end` is a region, 1-based and inclusive, split at the **last** slash, the
  same spelling the other commands write.
- A bare name with no trailing range is a whole protein.

`--fasta_file` is needed only when some member is a whole protein, for its length. The
FASTA may be gzipped. Whenever it is given, all of its names are checked by the rules in
[Sequence names](/mgnifam/guides/generate-families/#sequence-names), and a refused name stops
the run (exit `2`). The metadata
CSV is not enough: it has lengths for whole-protein *representatives* only, and other
members can be whole proteins too.

Family names must match `[A-Za-z0-9._-]+` and be neither `.` nor `..`, as in
[Updating families](/mgnifam/guides/update-families/#what-identity-means-here).

## What is measured

For family F, R(F) is the set of (protein, position) pairs its members cover. Each
protein's overlapping or adjacent regions are merged first, so repeat domains and
duplicate rows count once. For every pair of families sharing at least one protein:

| column | value |
|---|---|
| `shared_proteins` | proteins carrying both families |
| `protein_jaccard` | shared proteins over the union of the two families' proteins |
| `residue_jaccard` | \|R(A) ∩ R(B)\| / \|R(A) ∪ R(B)\| |
| `residue_containment` | \|R(A) ∩ R(B)\| / min(\|R(A)\|, \|R(B)\|) |

Positions are coordinates, not residue letters: `MGYP0000133100/10-98` covers positions 10
to 98 of that protein. Every pair that shares a protein is scored exactly. There is no HMM
search, no representative and no candidate filter.

The two Jaccards tell apart cases the protein-level measure cannot. Two families on
different domains of the same multi-domain proteins have a `protein_jaccard` of 1 and a
`residue_jaccard` of 0. A small family nested inside a large one has a low Jaccard but a
containment of 1.

## Clans

A clan is a connected component of the graph whose edges are the pairs with
`residue_jaccard >= --clan_jaccard` (default `0.5`). Only
components of two or more families are written. The representative is the family with the
largest sum of `residue_jaccard` over its clan edges, and ties go to the earlier name.
Clans are numbered by size, largest first, then by representative name. Clan ids are
`<chunk>_clan_<n>` and are not stable across releases.

| flag | default | meaning |
|---|---|---|
| `--min_edge_jaccard` | `0.1` | write a pair whose `residue_jaccard` reaches this |
| `--min_edge_containment` | `0.5` | or whose `residue_containment` reaches this |
| `--clan_jaccard` | `0.5` | clan edge threshold, applied to every pair, not only written ones |
| `-n`, `--chunk_id` | `1` | prefix for the output files |
| `-p`, `--cpus` | `8` | worker processes |
| `--worker_memory_mb` | `512` | memory budget per worker |
| `--tmp_dir` | `$TMPDIR` | where the run creates its scratch directory |

Thresholds take at most six decimal places and are compared exactly, so a pair at exactly
`0.5` is a clan edge.

## Outputs

Written under `--output_dir` (default `output`):

| path | contents |
|---|---|
| `<chunk>_clan_edges.csv` | `family_1,family_2,shared_proteins,protein_jaccard,residue_jaccard,residue_containment,shared_residues,residues_1,residues_2,key_1,key_2`, one row per pair passing either edge threshold, `family_1 < family_2`, sorted |
| `<chunk>_clans.csv` | `clan_id,family_id,is_representative` |
| `<chunk>_clans_summary.json` | parameters and counts: rows, families, proteins, pair emissions, pairs sharing a protein, edges, near-redundant pairs (`residue_jaccard >= 0.95`), clans, singletons, clan size histogram |
| `<chunk>_clans.log` | run log |

Ratios are printed to six decimal places. Families sort by name in byte order, so `14`
sorts before `3`. Near-redundant pairs are counted, not removed:
[`remove_redundant_families`](/mgnifam/guides/remove-redundant-families/) says which families
to drop.

The last five columns of the edges are for exact work on them. `shared_residues` is
\|R(A) ∩ R(B)\|, and `residues_1` and `residues_2` are \|R(A)\| and \|R(B)\|, so the ratios can
be computed without rounding. `key_1` and `key_2` are 64-bit hashes of R(A) and R(B), in
hexadecimal. A key does not depend on the family's name, so it orders families of equal size
in the same way whatever the chunks were. Families that cover the same residues have the
same key.

The summary is written last and atomically, and only after the run has finished reading
and checking every input. A run rejected for bad input (exit `2`) leaves the output
directory exactly as it was, including a previous run's summary. A run that fails (exit
`1`) leaves no summary, not even a previous run's, and keeps its log in the output
directory. A run that cannot set up its scratch directory has no log yet: the reason goes to
stderr, and an earlier run's log stays as it was. So **a summary file means the edges and clans next to it are complete**. Edges, clans and summary are byte-identical across `--cpus`,
`--worker_memory_mb`, `--tmp_dir`, input order, how the input is split into files,
compression and `PYTHONHASHSEED`. The log has timestamps and is not.

The summary deliberately has no `"tool"` key, so the MultiQC module for the family
commands does not pick it up.

## Scale

The work is the number of family pairs on each protein, Σ k(k−1)/2, plus the number of
overlapping region pairs. It is not the number of family pairs. The figures below use an
example input of 2.37 billion member rows in 34,419 families, with about 60 billion family
pairs over its proteins.

- **Memory** is `--worker_memory_mb` per worker, plus about 70 bytes per clan edge in the main
  process while it builds the clans.
- **Scratch disk** is 28 bytes per member row, plus the pairs of families that share a protein,
  plus 24 bytes per FASTA record when `--fasta_file` is given, plus about 10% headroom. A pair
  takes up to 36 bytes. Where more than about a tenth of the pairs share a protein, the run keeps
  a table of all pairs instead, at 16 bytes a pair, so the pairs never need much more than
  8 × families² bytes: 3.2 GB at 20,000 families, and far less when few families share proteins.
  For the example input all of this comes to at most about 84 GB. Point `--tmp_dir` at a disk with that much room.
  How many pairs share a protein is not known beforehand, so a disk that is too small can fail
  the run in the middle of the pair phase (exit `1`). The message names the scratch directory
  and the space that the pairs need. The run creates its own directory inside `--tmp_dir` and
  removes only that directory, whether it succeeds or fails.
- **Time**: on one core, parsing runs at about 0.5 million rows a second and the pair phase
  at about 8 million pair emissions a second. The example input extrapolates to about five
  CPU-hours.

No protein is skipped, however many families it carries. The one input the budget cannot
handle is a single protein whose own rows exceed `--worker_memory_mb`. That run exits `1`
and asks for a larger budget.

## Limitations

- Without `--fasta_file`, a whole unsliced protein literally named like a region, such as
  `X/1-5`, is read as positions 1–5 of `X`. The members file holds no length to tell them
  apart. With `--fasta_file`, such a name is refused.
- Proteins are grouped by a 128-bit hash of their names. A collision would merge two
  proteins, which is negligible (about 10⁻²² at 10⁸ proteins).

## Compared with HMM-hit clans

A common way to build clans searches each family's model against the other families'
representatives with `hmmsearch` and scores the hits with a Jaccard over member
*proteins*. This command differs in four ways:

- It measures regions, not whole proteins, so neighbouring domains do not join a clan.
- It scores every pair that shares a protein, not only pairs where one family's model hits
  the other's representative.
- It writes each pair once, not once per domain hit.
- Whole-protein members take part, over their full length from the FASTA.
