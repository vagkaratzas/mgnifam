---
title: Removing redundant families
description: Which families to drop as redundant, from the edges of compute_clans.
---

`remove_redundant_families` reads the edges that
[`compute_clans`](/mgnifam/guides/compute-clans/) wrote and lists the families to drop. It
computes no overlaps and changes no family files: removing the listed families is up to you.

```bash
uv run mgnifam compute_clans \
    --members output/*_families.tsv \
    --fasta_file mgnifams_input.fa \
    --output_dir clans
uv run mgnifam remove_redundant_families \
    --edges clans/1_clan_edges.csv \
    --summary clans/1_clans_summary.json
```

Give `compute_clans` all chunks at once, as only families of the same run are compared. Its
clans are no substitute for this step. They are connected components, so a chain of close
families is one clan even when its two ends are not redundant.

## The rule

Two families are redundant when their `residue_jaccard` reaches `--min_jaccard` or, only if
you give it, their `residue_containment` reaches `--min_containment`.

Families are visited from the largest to the smallest, by the number of residues they cover.
Each family that is not dropped yet is kept, and drops the redundant families that come after
it. So only a kept family removes another. If B is redundant with A, and C with B but not
with A, then B is dropped and C is kept.

Families of equal size are ordered by the keys in the edges file, which are made from their
regions. Family names hold the chunk, so an order by name would change with the chunk size.
The name decides only between families that cover exactly the same residues, where either
choice keeps the same regions.

| flag | default | meaning |
|---|---|---|
| `-e`, `--edges` | required | `<chunk>_clan_edges.csv` |
| `-s`, `--summary` | required | `<chunk>_clans_summary.json` of the same run |
| `--min_jaccard` | `0.95` | redundant from this `residue_jaccard` |
| `--min_containment` | off | also redundant from this `residue_containment` |
| `--protected` | none | file with the names of families that are never dropped, one per line |
| `-n`, `--chunk_id` | `1` | prefix for the output file |
| `--output_dir` | `output` | where the output file is written |

Thresholds take at most six decimal places. They are compared with the exact residue counts
in the edges file, not with its rounded ratios.

`compute_clans` leaves out pairs below both of its edge thresholds, so
`remove_redundant_families` cannot see them. It reads those thresholds from the summary and
refuses a `--min_jaccard` below `--min_edge_jaccard` (default `0.1`), or a
`--min_containment` below `--min_edge_containment` (default `0.5`). Run `compute_clans` again
with lower ones if you need that. Edges written by mgnifam 5.0.0 or earlier have no residue
counts and are refused too.

## Nested families

A small family that lies fully inside a large one has a low Jaccard, so by default it is
kept. `--min_containment 0.8` also drops a family when at least 80% of its residues lie in a
larger kept family.

:::caution
Containment is off by default because a contained family is not always a duplicate. When
members are whole proteins, a real family of a single domain can lie inside a larger family
of proteins that have that domain and others. `--min_containment` drops the single-domain
family then. Look at the list before you remove anything.
:::

## Protected families

`--protected` names families that must stay, such as the existing families of a release that
gets new ones. They are never dropped, not even when two of them are redundant with each
other.

A protected family is visited in its turn like any other, and it still drops the smaller
redundant families that are not protected. It does not drop a larger one. A new family that is
larger than the protected family it repeats is therefore kept as well, and the pair stays.

A line that cannot be a family name stops the run. A name that is not in the edges file is
ignored without a message, because a family without any edge is not in that file. Check the
spelling of the names yourself.

## Output

`<chunk>_redundant_families.csv` has one row per dropped family, sorted by name:

| column | value |
|---|---|
| `family_id` | the family to drop |
| `kept_family_id` | the family kept in its place: the largest kept family it is redundant with |
| `shared_proteins`, `protein_jaccard`, `residue_jaccard`, `residue_containment` | the scores of this pair, as in the edges file |

A family that is not listed is kept, including every family without an edge. If nothing is
redundant, the file holds only its header. The same input gives the same bytes.

A refused input exits with `2` and leaves an earlier output file as it was. The edges file must
have as many rows as the summary counts, so a cut file or the summary of another run is
usually noticed. A failure while writing exits with `1` and leaves no output file.
