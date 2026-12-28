# Changelog

All notable changes to this project are documented here.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this
project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

*Reproducibility*

Repeated runs are byte-identical — same inputs, same outputs — regardless of `--cpus`,
`--batch_size`, `--prefetch_targets` or `PYTHONHASHSEED`. The guarantee holds for the
dependency versions pinned in `uv.lock` (`uv sync --frozen`). Installing from PyPI resolves
pyhmmer, pyfamsa and pytrimal within their declared ranges instead, and a different
resolution may change results.

## [Unreleased]

### Added

- **`--write_fasta` for `generate_families` and `update_families`** also writes each family's
  seed and full alignment (`seed_msa_fasta/`, `full_msa_fasta/`) and its members without gaps
  (`members/`) as gzipped FASTA. It is off by default, and no other output changes. A rerun of
  a chunk clears its files in these three folders, also without the flag
  ([#45](https://github.com/vagkaratzas/mgnifam/issues/45)).
- **`remove_redundant_families` lists the families to drop as redundant**, from the edges and
  summary of `compute_clans`. Families are visited from largest to smallest, and only a kept
  family drops others. The minimum residue Jaccard is `0.95`. `--min_containment` also drops
  nested families; it is off by default, as a contained family can be a real single-domain
  family. `--protected` names families that are never dropped
  ([#29](https://github.com/vagkaratzas/mgnifam/issues/29)).
- **`extract_hits` cuts the hits of many families out of one FASTA.** It takes one or more
  `hmmsearch` domain tables and an indexed FASTA, and writes one `<family>.faa.gz` per family
  with the domains that pass `--min_model_coverage` and `--evalue_threshold`. Only the proteins
  that were hit are read, so hundreds of families take seconds
  ([#44](https://github.com/vagkaratzas/mgnifam/issues/44)).

### Changed

- **The reason of a failure is also printed to stderr:** one line per failed family (exit `3`),
  and one when the chunk's output is corrupted (exit `1`). The traceback stays in the log, and
  the exit codes are the same ([#65](https://github.com/vagkaratzas/mgnifam/issues/65)).
- **`update_families` also refuses an output folder that holds FASTA files of other families**
  in `seed_msa_fasta/`, `full_msa_fasta/` or `members/`, with or without `--write_fasta`
  ([#45](https://github.com/vagkaratzas/mgnifam/issues/45)).
- **`<chunk>_clan_edges.csv` has five new last columns:** `shared_residues`, `residues_1`,
  `residues_2`, `key_1` and `key_2`. They hold the exact residue counts, and a key per family
  made from its regions alone. The first six columns are unchanged. A script that expects
  exactly six columns must be adapted ([#29](https://github.com/vagkaratzas/mgnifam/issues/29)).
- **`compute_clans` stores only the pairs of families that share a protein.** It used to reserve
  12 bytes of scratch disk for every possible pair: 2.4 GB at 20,000 families, now a few MB when
  few of them share proteins. When more than about a tenth of the pairs share a protein, it
  needs up to 1.4 times the space for pairs, and the pair phase can take twice as long. A full scratch disk is now found during the
  pair phase instead of before it, and the message names the folder and the space needed. Clans
  with millions of edges take less memory. The results do not change
  ([#48](https://github.com/vagkaratzas/mgnifam/issues/48)).

## [5.0.0] - 2026/12/22

### Added

- **`generate_families` reports cluster members that are not in the FASTA.** They are still
  skipped, but the log now has one `WARNING` per affected family, with the count and the first
  three names, and `<chunk>_mgnifam_stats.json` gains `families.missing_members` and
  `families.with_missing_members`. Names in the wrong form used to discard families without any
  sign that the input was at fault. No family changes.

### Changed

- **Breaking: a family id is `<chunk>_<n>`, not `<n>`,** in `<chunk>_families.tsv`,
  `<chunk>_metadata.csv` and `<chunk>_converged.txt`, as in the names of the HMM and
  alignment files. Every chunk used to start at `1`, so `compute_clans` took family `1` of
  two chunks as one family and exited without an error
  ([#39](https://github.com/vagkaratzas/mgnifam/issues/39)).
  A script that reads these ids as numbers must treat them as strings, or take the number
  after the last `_`. A script that builds a file name as `<chunk>_<id>` must use the id
  alone. Outputs of earlier releases keep the plain numbers: prefix them with their chunk id
  before you pass them to `compute_clans` together with other chunks.
- **Breaking: only `<protein>/<start>-<end>` names a slice of a protein.**
  `<protein>_<start>_<end>` is now an ordinary protein name. It used to be read as a slice
  whenever its numbers matched the sequence length, which can happen by chance: `BU_61_180`,
  a protein of 120 residues, was reported as residues 61–180 of a protein `BU`.
  If your FASTA holds slices named with underscores, rename them before clustering, so that
  the cluster members match. Otherwise nothing fails, but coordinates are reported within the
  slice instead of the protein. Use this only if every name ending in `_<int>_<int>` is a
  slice:

  ```bash
  sed -E '/^>/ s/^>([^ ]+)_([0-9]+)_([0-9]+)( |$)/>\1\/\2-\3\4/' old.fasta > new.fasta
  ```
- **Breaking: sequence names that the output files would give another meaning are refused**
  ([#40](https://github.com/vagkaratzas/mgnifam/issues/40)). A name that starts with `#` or
  `//` made members disappear from the Stockholm files. A name that ends like a region but is
  not one, such as `p12/1-3` for a protein of 120 residues or `x/0-2`, was read by
  `compute_clans` as part of another protein. `generate_families` and `update_families` now
  discard a family that uses such a sequence, name it in the log and exit with `3`.
  `compute_clans` checks every name of `--fasta_file`, which it now reads whenever it is given,
  and exits with `2`. Rename such sequences in the FASTA and in the clusters file.
- **Breaking: `--max_gap_occupancy` is now `--min_column_occupancy`,** in `generate_families`
  and `update_families`, with no alias
  ([#43](https://github.com/vagkaratzas/mgnifam/issues/43)). The old name read as a maximum
  share of gaps, but the value is the share of rows with a residue that an outer column must
  exceed. Only the name changes: pass the same number as before. The default of `0.5` and the
  results stay the same. The stats file lists the value under the new name.
- **The first seed alignment is end-clipped like every later one** (`--min_column_occupancy`).
  A few members much longer than the rest used to stretch the first model, so almost no
  sequence covered `--recruit_hit_length_percentage` of it and the cluster was discarded.
  Such clusters now give a family. This can change which families any cluster gives, and
  their members.
- The documentation no longer says that `<chunk>_reps.fasta.gz` can be the next run's database
  as it is: two families can have the same representative, and repeated names are refused.

### Fixed

- **Some clusters gave another family from run to run, or with another `--batch_size` or
  `--cpus`.** pyfamsa 0.7.0 reads memory that it never set, so the first seed alignment could
  depend on what the process did before. New memory is now filled with zeros during that
  alignment ([#36](https://github.com/vagkaratzas/mgnifam/issues/36)). This works with glibc
  only, not on macOS or musl, and will be removed once pyfamsa ships
  [the fix](https://github.com/althonos/pyfamsa/issues/12).
- **The published HMM was not always the model that found the members.** It was built a second
  time for publishing, which could give slightly different numbers, so searching with it missed
  a few of the family's own members or moved their borders. The model of the last search is now
  published. The HMMs of some families change, and with them `consensus_sequence` in the
  metadata; members, seed and full alignments of `generate_families` do not
  ([#37](https://github.com/vagkaratzas/mgnifam/issues/37)). `update_families` without
  `--skip_refine` is fixed in the same way; an update that starts from the changed models can
  give other members.
- **Final members could be domains that are not significant.** `--recruit_evalue_cutoff` was
  applied to whole sequences only, so a sequence that passed also brought in its weak domains,
  some with an E-value in the thousands. Each domain in the final membership must now pass the
  cutoff by itself (i-Evalue); the rounds before are unchanged. Families lose such members, and
  a family can now be discarded because too few of its starting members remain. On the test
  data, 591 members become 569 and all 14 families stay. In `update_families --skip_refine`, a
  family can lose a sequence that it had just recruited, so `retention` can be below 1, and
  below `--discard_min_starting_membership` the family is discarded
  ([#38](https://github.com/vagkaratzas/mgnifam/issues/38)).
- A cluster with a member containing selenocysteine (`U`), pyrrolysine (`O`) or the
  ambiguity code `J` no longer fails with an internal error, which lost that family and made
  the chunk exit `3`. These letters are treated as `X` in the cluster's first alignment only;
  the written alignments and sequences keep the original letters. Other clusters are
  unaffected.
- **A family's representative could be a fragment, or many times longer than the model.** It
  was the best domain of the top-scoring sequence, and a sequence score sums over domains, so
  repeat proteins often came first. The representative is now the best-ranked member whose
  length is between `--recruit_hit_length_percentage` and 1.5 times the model length; when no
  member fits, it is chosen as before. It is the first row of the full alignment, so the order
  of the members changes with it; the members do not. Families that were discarded only for
  the length of such a representative can now be kept. In MGnifams 1.1, 6,800 of 34,419
  representatives would change
  ([#23](https://github.com/vagkaratzas/mgnifam/issues/23)).
- **End clipping of a large alignment no longer takes gigabytes of memory**
  ([#49](https://github.com/vagkaratzas/mgnifam/issues/49)).
- **`generate_families` could overwrite its own input, or delete another chunk's files.** Only
  the stats file was checked against the inputs, so a clusters file named like another output,
  such as `<chunk>_families.tsv`, was replaced. Every output is now checked, also through
  symlinks and hard links, and the run stops before it writes or deletes anything. A rerun of
  chunk `a` also removed files of a chunk named like `a_1.2`; it now removes only its own
  ([#41](https://github.com/vagkaratzas/mgnifam/issues/41)).
- A clusters file with the same row twice crashed that family (`duplicate names in alignment
  sequences`) and made the chunk exit `3`. A repeated member now counts once
  ([#50](https://github.com/vagkaratzas/mgnifam/issues/50)).
- `compute_clans` could choose a clan's representative by rounding: two families with equal
  sums of Jaccard values could get sums that differ in the last digit, and the later name
  could win. The sum no longer depends on the order of adding
  ([#42](https://github.com/vagkaratzas/mgnifam/issues/42)).
- A `compute_clans` run that failed while setting up its scratch directory left an earlier
  run's summary in place, which looks like a finished run. It now removes it
  ([#41](https://github.com/vagkaratzas/mgnifam/issues/41)).

## [4.1.0] - 2026/11/05

### Added

- **`mgnifam compute_clans`**: family similarity and clans from the residue-level overlap
  of family members, for any release, including one refreshed with
  `update_families --skip_refine`. It reads `<chunk>_families.tsv`-style member files (plain
  or gzip) and needs the database FASTA only when some member is a whole protein. For every
  pair of families sharing a protein it reports, exactly, shared proteins, protein Jaccard,
  residue Jaccard and residue containment. Clans are connected components at
  `residue_jaccard >= 0.5`. Because it measures residues rather than proteins, families on
  different domains of the same proteins stay apart. It needs no HMM search and no
  representative, and whole-protein members take part like any other.
  - Outputs: `<chunk>_clan_edges.csv`, `<chunk>_clans.csv`, `<chunk>_clans_summary.json` and
    `<chunk>_clans.log`. A summary file means the run completed. A rejected input (exit `2`)
    leaves the output directory unchanged.
  - Flags: `--min_edge_jaccard` (default `0.1`), `--min_edge_containment` (`0.5`),
    `--clan_jaccard` (`0.5`), `--cpus`, `--worker_memory_mb` (`512`) and `--tmp_dir`.
  - Memory is 12 bytes per family pair plus the per-worker budget, and scratch disk about
    30 bytes per member row plus the pair array, so inputs of billions of member rows fit on
    one machine. Results are byte-identical across `--cpus`, `--worker_memory_mb`, input
    order and `PYTHONHASHSEED`.

## [4.0.0] - 2026/09/28

A major version because two outputs change shape: the metadata CSV's columns are renamed
and reordered, and the MultiQC summary is renamed to `<chunk>_mgnifam_stats.json`.

### Added

- **Seed MSA size histogram** in the MultiQC summary, next to the full-MSA size one.
  `update_families --skip_refine` builds no seed, so it leaves the histogram empty.
- **Documentation site** at https://vagkaratzas.github.io/mgnifam/, with guides for both
  commands, the output reference, and an API reference generated from the docstrings. The
  README is now an overview that links into it.
- **Per-family progress in the run log.** Each family now logs one line per stage
  (initialisation, each round's model build and search, the exit branch, writing) with its
  state and how long the stage took. Previously a batch's exit branch could run for hours
  between two log lines.

### Changed

- **Each database sequence is read from the index once per batch** instead of once per
  pass over a family. Recruitment, the exit branch and alignment renaming each re-read every
  member, which dominated the exit branch on families of ~150k members. Outputs are
  byte-identical. The sequences are kept in memory until the batch is written, so peak
  memory now also grows with `--batch_size`.
- **Breaking:** `<chunk>_metadata.csv` (and `<chunk>_updated_metadata.csv`) gains
  `seed_msa_size` and `consensus_length`, prefixes the representative's columns with `rep_`
  (`protein`, `region`, `length`, `sequence` become `rep_protein`, `rep_region`,
  `rep_length`, `rep_sequence`), renames `consensus` to `consensus_sequence`, and reorders
  them: family values first, then the representative and model lengths, then the two
  sequences.

  ```
  family_id,converged,seed_msa_size,full_msa_size,rep_protein,rep_region,rep_length,consensus_length,rep_sequence,consensus_sequence
  ```
- **Breaking:** under `update_families --skip_refine`, `converged` is now empty instead of
  `False` in both the metadata and delta CSVs: that mode runs no convergence test.
  `seed_msa_size` is empty there too, as no seed is built. The stats file reports
  `converged` as `null` for such a run rather than `0`.
- **Breaking:** the MultiQC summary is renamed to `<chunk>_mgnifam_stats.json` (and
  `<chunk>_updated_mgnifam_stats.json`), so it can be found by file name alone. A rerun
  does not remove a summary left under the old name.

## [3.1.0] - 2026/09/21

### Added

- **MultiQC summary.** A completed `generate_families` run writes `<chunk>_stats.json`:
  family counts, discard reasons, and histograms of full-MSA size, model length and
  representative length. `update_families` writes `<chunk>_updated_stats.json` with the
  same fields plus model-length change, rounds run and retention. The file is present only
  after a completed run (exit `0` or `3`), and byte-reproducible like the other outputs.
- **Citation metadata.** `CITATION.cff` describes how to cite mgnifam. Releases are
  archived on Zenodo, and the README links the latest DOI.

### Changed

- `--recruit_evalue_cutoff` must now be finite as well as positive. `inf` and `nan` are
  rejected before any output is written.

## [3.0.0] - 2026/09/16

A major version because three documented behaviours change: `--chunk_num` is removed in
favour of `--chunk_id`, a chunk with internal family failures exits `3` instead of `0`, and
the representative is chosen differently, which changes output for some families. All three
are listed under *Changed* below.

### Added

- **`mgnifam update_families`** refreshes existing family HMMs against a new database by
  searching the stored models, so each family keeps its name across releases.
  - `--hmm_input` takes a directory of `.hmm`/`.hmm.gz` files or one multi-model library
    `.hmm.lib.gz`; both give identical output.
  - `--skip_refine` recruits once and aligns, leaving model, seed MSA and RF line unchanged.
    Without it, the full three-round refine loop runs.
  - Family names come from each model's `NAME` field, so `family_id` in
    `<chunk>_updated_metadata.csv` holds a name like `1_7`, not a rank. Chunks sharing an
    output directory must own disjoint family names.
  - `<chunk>_updated_delta.csv` reports, per family, model length before and after, round-1
    recruits, final size, retention, rounds run and outcome.
  - Use a separate `--output_dir` per run. Retrying the same models in place is allowed and
    clears that run's previous artifacts first; running a smaller model set over a directory
    holding a larger one is refused. Inputs that overlap an output path, including through
    symlinks or hard links, are refused before anything is written.
- A database record that is a slice of a larger protein may now be named
  `<base>/<start>-<end>` as well as `<protein>_<start>_<end>`. The new spelling is the one
  this tool emits, so `<chunk>_reps.fasta` from one release can be used directly as the
  database for the next and keeps its coordinates instead of every record being read as a
  whole protein. The base retains its slashes: `3387826881/v1/356-472` is region 356–472
  of the protein `3387826881/v1`. Both spellings are read identically and the existing one
  is unchanged, so no database or fixture needs regenerating. As before, bounds count as
  coordinates only if they span the record exactly. See *Sequence names* in the README.

### Changed

- **Breaking:** `generate_families -n, --chunk_num` is renamed `-n, --chunk_id`, since the
  value is any string matching `[A-Za-z0-9._-]+`. `--chunk_num` is no longer accepted:
  replace it with `--chunk_id` or `-n`. The new `update_families` takes the same
  `-n, --chunk_id`.
- **Breaking:** a chunk in which one or more families failed with an internal error now
  exits `3` instead of `0`. The chunk still finishes and its output is complete and
  consistent; the failed clusters are listed in `<chunk>_discarded.csv`, and the final
  `DONE.` log line reports how many there were. Re-run the chunk or accept the loss. See
  *Exit status* in the README.
- **Breaking:** the representative is now the highest-scoring domain of the top hit, not
  its leftmost domain. Previously a short leading fragment could become the representative,
  giving wrong metadata or discarding a healthy family. Output changes for families whose
  top hit has several domains, and diverges from `reference/legacy_generate_families.py`.

### Fixed

- A slash in a database sequence name is no longer treated as a separator. Names were
  split at their first slash, so any identifier containing one was truncated to a name the
  index does not hold: the lookup raised `KeyError` at artifact-writing time, which was
  reported as an internal family crash and exited `3` — after the entire database search
  had already been paid for. Two records sharing a prefix, such as `X/v1` and `X/v2`, also
  collapsed into one another in the membership and convergence sets, so a family could
  report full membership on half its proteins. Slashes are now identity: only a trailing
  `/<start>-<end>` that spans the record is read as coordinates, and no sequence name is
  reserved — a database may hold `3387826881` and `3387826881/356_472` as two unrelated
  proteins. A record named `3387826881/356-472` *is* read as a region of `3387826881`
  when its length matches those bounds, which is the round trip above, not a collision.
  A clipped parent and a literal envelope-shaped name remain distinct when recruited
  together or in different rounds. Literal percent sequences such as `%2F` are preserved
  in every emitted identity.
- Sequence names carrying a comma or a double quote no longer corrupt the two per-chunk
  CSVs. A representative such as `protein,version` put a fourth field in a three-column
  `<chunk>_discarded.csv` row, and a protein such as `protein"quote` was written to
  `<chunk>_metadata.csv` as `"protein"quote"`, which any CSV reader recovers as a
  different name. Both are now quoted and escaped properly, including punctuation after
  a literal slash. Metadata preserves the complete protein name and separates only a
  coordinate range spanning the representative. Ordinary names without slashes, commas
  or quotes retain their previous bytes.
- A failed output write could leave a family in both the generated and discarded outputs,
  leave a partial plus a duplicate `<chunk>_discarded.csv` row, or leave its HMM and
  alignments on disk beside a discard row. A failed family's partial files are now removed;
  if a shared per-chunk file cannot be written, or cleanup itself fails, the run exits `1`.
  Runs that write successfully are unaffected.
- Discarded families no longer hold their alignments in memory for the rest of the batch,
  lowering peak memory at large `--batch_size` and letting a run recover from one oversized
  family's `MemoryError`.

### Dependencies

| Tool    | Previous version | New version |
| ------- | ---------------- | ----------- |
| numpy   | 2.5.1            | 2.5.3       |
| pyhmmer | 0.12.1           | 0.12.3      |

## [2.0.0] - 2026/07/29

A major version because two documented behaviours change: the two per-chunk CSVs gain a
header row, and an explicitly supplied `--fasta_index` is no longer built when it is
missing. Both are listed under *Changed* below. Scientific outputs are unaffected for
databases whose accessions carry no underscores beyond their slice bounds, which is every
MGnifams accession — see *Fixed*.

### Changed

- **Breaking:** `<chunk>_metadata.csv` and `<chunk>_discarded.csv` now start with a header
  row, so both load with `pandas.read_csv` without `header=None` and a hand-maintained
  `names=`. Any reader that does not skip it will treat the header as data.

  ```
  family_id,full_msa_size,protein,region,length,sequence,consensus,converged
  representative,reason,value
  ```

  Column order is unchanged — only the row is new. Headers are written by `main` before
  the first batch rather than by `emit_family`, so a chunk that produces no families and
  a chunk that discards nothing both still yield a parseable file instead of an empty one.

- **Breaking:** an explicit `--fasta_index` is now used exactly as given and never
  rebuilt, which makes a single index safely shareable across parallel chunk tasks — the
  case the flag exists for. Pointing the flag at a path that does not yet exist used to
  build an index there, as the README documented; it is now rejected as a typo.
  `resolve_index` previously rebuilt any index whose mtime predated its FASTA's,
  treating a caller-supplied path as a cache it owned. An mtime comparison is not a
  staleness signal for a path this process did not create, and two consequences followed:

  - Copying, restoring from a backup or archive, or rebuilding the FASTA from identical
    bytes all reorder the two timestamps without invalidating anything. `Path.stat()`
    also follows symlinks, so a linked index reports its *target's* timestamp rather than
    the link's, and the FASTA and the index may be linked from unrelated places whose
    relative order says nothing about whether one describes the other. Every concurrent
    chunk sharing the index then re-indexed the whole database at once — precisely the
    cost `--fasta_index` is meant to avoid. The shared index itself was never corrupted
    (`os.replace` hits the link, not its target), only the work wasted.
  - An index kept somewhere the process cannot write — a shared reference directory, a
    read-only mount — could not be rebuilt at all: `build_ssi_index` creates its scratch
    directory beside the destination, so the run died with a `PermissionError` from
    `mkdtemp` after the chunk had already started.

  A missing `--fasta_index` is now rejected by `validate_inputs` as a typo instead of
  being absorbed as a build at the misspelled path, and an index that does not match its
  FASTA still surfaces at the first fetch as `IndexMismatchError`. The default path under
  `--output_dir` is unchanged: nothing else owns it, so it is still built and refreshed
  automatically. Guard: `test_supplied_fasta_index_is_used_as_given_and_never_rebuilt`.

  Verified interoperable with `esl-sfetch --index` in both directions. The two indexes
  are not byte-identical — `esl-sfetch` also fills `data_offset` and `record_length`, and
  sizes the filename field from the path it was given — but `generate_families` performs
  only whole-record fetches, for which they are interchangeable.

### Fixed

- Protein names containing underscores are no longer misread as slice bounds. A database
  record named `<protein>_<start>_<end>` is a slice of a parent protein, and
  `parse_protein_name` recovered the parent by requiring `split("_")` to yield exactly
  three fields. Three name shapes broke on that test, all reported by users running the
  tool on databases whose accessions are not bare MGnifams integers:
  - `contig_1_gene_2_88_140` — a genuine slice of a protein whose own name contains
    underscores. Four fields failed the length test, so the row was treated as a whole
    protein and renamed to `contig`, silently discarding everything after the first field.
  - `contig_1_gene_x` — three fields, but not numeric ones. `int()` raised, `family_guard`
    caught it, and the entire family was recorded as an internal-error discard.
  - `scaffold_12_34` — three numeric fields that are part of the name, not bounds. The row
    was reported at invented parent coordinates.

  Name splitting now happens from the right, via the new `split_slice_name()`, and the
  trailing two fields are accepted as bounds only when they are integers *and* span
  exactly as many residues as the record holds. That span test is the disambiguator: it
  holds for every real slice by construction, and rejects a coincidental `_12_34`. A name
  that fails it is treated as a whole protein, which is the safe reading — no crash, no
  truncation. Cost is one `len()` on a string already fetched: measured at +194 ns against
  the 11 µs `parse_protein_name` spends per row, 82% of which is its SSI fetch.

  This diverges from `reference/legacy_generate_families.py`, which has the same defect.
  Guard: `test_underscores_in_protein_names_are_not_mistaken_for_slice_bounds`.

## [1.0.0] - 2026/07/22

First release of `mgnifam` as a standalone package. The algorithm is a port of
`generate_families.py` from the [mgnifams](https://github.com/vagkaratzas/mgnifams)
Nextflow pipeline, preserved at `reference/legacy_generate_families.py`.

Outputs are **not** byte-compatible with the legacy script. The differences are
enumerated under *Changed* and *Fixed*, and every one of them is intentional.

### Added

- `mgnifam` console script with subcommand dispatch — `mgnifam generate_families ...`.
  Room reserved for `remove_redundant` and `merge_families`. `python -m mgnifam` works
  identically.
- `clip_env_ends()`: trims the leading and trailing `#=GC RF` `.` columns — the N- and
  C-terminal envelope overhangs — from every seed-path alignment. Interior `.` columns
  are inserts between match states and are kept. Not applied to the final full MSA.
- Discard rule: a family with `<= 2` sequences after redundancy trimming is dropped. A
  separate `< 2` guard before the initial build converts `hmmbuild`'s `eslEMEM (status
  code 5)` crash into a clean discard. The final hand build needs no such guard: round 1
  can never converge, so every seed reaching it has already passed the `<= 2` rule.
- `--fasta_index`: reuse a pre-built Easel SSI index. Production runs should build one
  index upstream and share it, or every chunk task re-indexes the whole database.
- `--output_dir`: place every generated file and directory under one root. Defaults to
  `output`.
- `--prefetch_targets`: load the database into RAM instead of streaming it per query.
  Faster, `O(database)` memory, and measured byte-identical to streaming.
- `--batch_size`: how many families are searched per `hmmsearch` wave. Defaults to
  `2 * cpus` and must stay `>= cpus`, since `hmmsearch` uses `min(cpus, n_queries)`
  workers.
- Gzip compression for the bulk outputs: `seed_msa/*.sto.gz`, `full_msa/*.sto.gz`,
  `hmm/*.hmm.gz`, `<chunk>_reps.fasta.gz`.
- Input validation before any index or output directory is created: `chunk_num` must
  match `[A-Za-z0-9._-]+` (it is interpolated into output paths), the FASTA must be
  uncompressed, percentages must lie in `[0, 1]`, length bounds must be ordered, and
  every cluster TSV row must hold exactly two non-empty fields.
- A time-throttled heartbeat, logged every 300 s during a database pass.

### Changed

- **Flatter output layout.** Only the per-family artifacts keep a directory
  (`seed_msa/`, `full_msa/`, `hmm/`, `rf/`; the two MSA directories lose their `_sto`
  suffix, the extension already says it). The seven one-file-per-chunk outputs sit flat
  in the output root as `<chunk>_families.tsv`, `<chunk>_discarded.csv`,
  `<chunk>_successful.txt`, `<chunk>_converged.txt`, `<chunk>_metadata.csv`,
  `<chunk>_reps.fasta.gz` and `<chunk>.log` — a directory holding a single file was
  never carrying information.
- **Recruitment no longer depends on `--cpus`.** `hmmsearch` is always called with
  `parallel="queries"`. See *Fixed*.
- The FASTA is never loaded into memory. Targets stream from a `SequenceFile`, and
  individual sequences are fetched through an Easel SSI index built atomically inside a
  private temporary directory. Both the `DigitalSequenceBlock` and the Python
  `dict` of `DigitalSequence` objects are gone. `--prefetch_targets` restores the
  former on request.
- Families are processed in round-major waves rather than one at a time, so that
  streaming targets still use every core.
- HMM files omit the `DATE` and `COM` lines, which held a wall-clock timestamp
  (locale-formatted) and a dump of `sys.argv`. The family name survives as `NAME`.
  Gzip members carry neither an mtime nor a filename. Together these make the outputs
  byte-reproducible across runs, `PYTHONHASHSEED` values, `--cpus`, `--batch_size` and
  `--prefetch_targets`.
- `hmmalign` and `pyfamsa` now receive `--cpus`. Both previously used every physical
  core on the node, ignoring the task allocation. FAMSA's output is thread-count
  independent, so this changes resource use, not results.
- Output file handles are opened once on a `contextlib.ExitStack`; the shared
  `tmp/seed_msa.sto`, `tmp/full_msa.sto` and `execution.log` paths, which collided when
  chunks shared a working directory, are replaced by a per-invocation temporary
  directory and a logger writing straight to `<chunk>.log` in the output root.
- Stale `<chunk>_<n>` artifacts are cleared at start-up, so a rerun producing fewer
  families no longer leaves the surplus behind.
- Python `>= 3.13`. Dependencies updated to `pyhmmer>=0.12.1,<0.13`,
  `pyfamsa>=0.7.0,<0.8`, `pytrimal>=0.8.5,<0.9`, `numpy>=2.5.1,<3`. Upper bounds are
  deliberate; see the note at the top of this file.
- Dropped `pandas` (the cluster table is now an insertion-ordered `dict`; note that
  `itertools.groupby` would have been wrong, as it only groups *contiguous* rows while
  the legacy code gathered every row for a representative) and `biopython` (never
  imported).
- pyhmmer 0.12 exposes names, `MSA.reference` and `HMM.name` as `str` rather than
  `bytes`; every `encode`/`decode` around them is gone.

### Fixed

- **Sequences that failed `--recruit_evalue_cutoff` were being recruited.** The legacy
  code iterated the raw `TopHits`, which retains hits pyhmmer stored but did not report.
  Extraction now reads `top_hits.reported` and `hit.domains.reported`. On the small
  fixture, query `4497037939_1_144` stores 55 hits and reports 54; the 55th,
  `6320430079`, was previously recruited. Families shrink accordingly — on the fixture,
  from 32/19/65 members to 31/19/61.
- **Results depended on the CPU count.** pyhmmer selects `parallel="targets"` whenever
  the query count is below `--cpus`, which was every call in the old family-at-a-time
  loop. Its merge concatenates each worker's stored hits while re-thresholding only the
  reporting flags, so `len(TopHits)` grew with `--cpus` (measured `26/19/55` at
  `--cpus 1` versus `27/19/56` at `--cpus 4`, under the old pinned `pyhmmer==0.11.1`)
  while `.reported` stayed constant. Combined with the raw iteration above, recruitment
  varied with the machine. Both halves are fixed.
- **`run_initial_msa` was `O(database x members)` per family.** `map(str.encode, members)`
  was re-created inside a comprehension's condition, so a membership test became a full
  linear scan of the cluster for every sequence in the database — repeated for every
  cluster. It is now one indexed lookup per member. This was the dominant cost of the
  ~8-month full-database run.
- **Cluster selection was `O(N^2)`.** The cluster table was boolean-masked and dropped
  from once per family. It is now a single grouping pass.
- **The exit-branch `hmmsearch` was redundant.** It re-ran the search the preceding
  round had just performed with the identical HMM, differing only in a post-filter. Its
  hit records are cached and re-filtered, saving one full database pass per family.
- **The exported HMM did not match the model that built the family.** In the
  `family_iteration > 3` exit path the legacy loop ran round 3's redundancy trim and
  kept its result as the seed MSA, then left the loop without ever building a model
  from it. The family's hits and full MSA came from round 3's model (built from round
  2's seed), while the HMM, RF line and seed MSA written to disk came from that trim's
  output — an alignment nothing had ever searched with. The trim now runs only when a
  further `hmmbuild` will consume it, so on both exit paths the seed MSA, the HMM and
  the full MSA describe one round. This also removes round 3's `<= 2` and representative
  length checks, which no longer gate anything; `finish` re-checks the length on the full
  MSA. On the `mgnifams_v2` fixture: same 12 families, same 8 converged, same members and
  same full MSAs; the seed MSA, RF and HMM of the 4 families that exhausted three rounds
  change, and with them their consensus in `family_metadata`.
- **Discarded families were recorded as converged.** `converged_families` now contains
  only successful family ids, written after membership and length checks have passed.
- **`clip_ends()` discarded a column of every model.** It trims low-occupancy columns
  from both ends of an alignment, which it did correctly, but built an end-exclusive
  `range(start, end)` over *inclusive* bounds — so the last column that passed the
  occupancy threshold was thrown away with the failing ones. Every seed alignment, and
  therefore every HMM, was one match state short. Separately, when no column passed the
  threshold, `np.argmax` over an all-`False` array returned 0 for both scans, so the
  function reported the full span and silently trimmed nothing but the final column;
  `calculate_trim_positions` now returns `None` and the alignment is returned unchanged.

  On the small fixture the recovered column lengthens each family's model
  (representative lengths 104 → 105 and 112 → 113), and family `4497037939_1_144` now
  converges, having recruited nothing new once its model stopped losing a column. Family
  count, representatives and membership are unaffected.
- Output file handles were left unclosed, and `discard_value = 0.0` was re-initialised
  at four call sites.
- **Renumbering truncated coordinates and could drop rows.** `renumber_sto_msa` re-read
  the Stockholm file it had just written and rewrote each name by string replacement, so
  the new name had to fit the old name's column width; a name that grew was cut to
  length. On the `mgnifams_v2` fixture that shipped `4454641265/11-11` for a region that
  ends at 110, and `909822872` for a region that is `909822872/1-112` — the coordinates
  were eaten outright. The padding also leaked into `refined_families`, whose every row
  carried trailing spaces.

  Renaming now happens on the MSA object before it is written, so pyhmmer sizes the name
  column and no name is ever trimmed. `parse_protein_name` takes a row and its alignment
  instead of six positional integers, and `renumber_sto_msa` is gone along with the two
  temporary files per family.
- **Repeat domains collided and one was silently dropped.** A row's position in its
  record was recovered with `str.find` over the whole record, which returns the first
  match, so two identical repeat domains of one protein resolved to the same name and the
  second was skipped as a duplicate. The search is now bounded by the row's own envelope,
  which its name already carries, so the domains stay distinct and the duplicate skip has
  been removed. Residues that are not in their envelope raise instead of silently
  renumbering from `find`'s `-1`.
- **Stockholm output was anonymous and carried hmmalign's posteriors.** Every `#=GF`,
  `#=GS` and `#=GR` line was dropped, including the `#=GF ID`. Building the output from
  the MSA object restores `#=GF ID <family>` in both the seed and full alignments, and
  drops `#=GR PP`/`#=GC PP_cons` by construction rather than by line filtering.

  Across the `mgnifams_v2` fixture these change no membership: the same 12 families, the
  same 405 rows, and byte-identical `hmm`, `rf`, `family_metadata`, `family_reps`,
  `converged_families`, `successful_clusters` and `discarded_clusters`. The alignments
  gain their `#=GF ID`, lose the padded name column, and correct the two truncated names
  above.

## [0.1.0] - legacy

The original `mgnifams/bin/generate_families.py`, vendored unmodified at
`reference/legacy_generate_families.py` and kept as the behavioural reference for this
port.

- Iteratively builds an HMM per cluster, recruits members from the whole database with
  `hmmsearch`, re-aligns with `hmmalign`, removes redundancy with `pytrimal`, and either
  converges or is forced out after three rounds.
- Discards clusters on representative length, seed membership, or a low-complexity model.
- Emits seed and full Stockholm alignments, an HMM, an RF line, family metadata and a
  representative FASTA per chunk.
- Ran on `pyhmmer=0.11.1`, `numpy=2.3.2`, `pandas=2.3.2`, `python=3.13.5`, plus
  `biopython==1.85`, `pyfamsa==0.6.0`, `pytrimal==0.8.2`.
- Held the entire target FASTA in memory twice, as a `DigitalSequenceBlock` and as a
  Python `dict` of `DigitalSequence` objects.
