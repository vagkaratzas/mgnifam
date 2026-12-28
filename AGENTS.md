# AGENTS.md

Notes for coding agents working in this repository. The documentation site (`docs/`,
published at https://vagkaratzas.github.io/mgnifam/) explains what the tool does and how
to run it; this file covers what will bite you. Read both.

## Ground rules

- **`reference/` is immutable.** `reference/legacy_generate_families.py` is the
  behavioural oracle for the whole port, vendored byte-identically from the `mgnifams`
  pipeline. It is excluded from every `pre-commit` hook. Never format, lint, or "fix" it.
  When you need to know what the code *should* do, read it.
- **Never add a dependency.** The four scientific packages are upper-bounded on purpose:
  they decide hit retention, alignment, and serialised bytes, so the reproducibility
  contract holds only for the resolved set in `uv.lock`. Use `uv run ...` for everything.
- Use `uv lock --check && uv sync --frozen` before trusting a test result.
- Commits and pushes are the human's call.

## Before you change anything in `generate_families.py`

Five invariants are load-bearing. Each was a real bug at some point, each is guarded by
exactly one test, and each survives a passing end-to-end run if you break it.

1. **`hmmsearch` must be called with `parallel="queries"`, explicitly.** Left to choose,
   pyhmmer picks `parallel="targets"` whenever the query count is below `cpus` — which
   the last wave of a batch usually is. Target-parallelism merges each worker's stored
   hits while re-thresholding only the reporting flags, so results start depending on the
   machine's core count. All searching goes through `search()`; keep it that way.

2. **Extraction reads `top_hits.reported`, never `top_hits` directly.** The raw list
   holds hits that failed `--recruit_evalue_cutoff`. Iterating it is what the legacy code
   did, and it is the bug 1.0.0 fixed. Guard:
   `test_unreported_hit_is_not_recruited_and_prefetch_matches` — query `4497037939_1_144`
   stores 55 hits, reports 54, and the extra one is sequence `6320430079`.

3. **Hit records are plain tuples, copied out immediately.** A pyhmmer `Domain` holds a
   reference to its `Hit`, which holds the whole `TopHits`. Caching `Domain` objects pins
   every result graph for the batch. Guard:
   `test_extracted_records_do_not_retain_pyhmmer_results`.

4. **Reported domains are sorted by score within each hit.** HMMER reports domains in
   positional order, but `lead_with_representative` takes the first one that fits the model
   as row 0 of the full MSA, which supplies representative metadata and length. The
   top-ranked hit's highest-scoring domain must lead. Guard:
   `test_extract_records_puts_top_scoring_domain_first`.

5. **The SSI index guard is an `if ... raise`, not an `assert`.** `python -O` strips
   asserts, and the failure it prevents is a silent wrong-sequence read from a stale
   index. Guard: `test_index_mismatch_guard_and_optimized_python`.

`run_initial_msa()` wraps the pyfamsa call in `zeroed_new_memory()`, because the FAMSA inside
pyfamsa 0.7.0 reads memory it never set. Keep it around that call only: for the whole process
it would fill every large buffer. It works with glibc only. Remove it, with its tests and the
note in `reproducibility.md`, once the lowest allowed pyfamsa contains the fix. Guards:
`test_repeated_clusters_get_the_same_first_alignment` and
`test_memory_is_zeroed_only_during_the_pyfamsa_call`.

Also: `Family.advance()` and `Family.finish()` must stay side-effect free. Family ids are
`<chunk>_<n>`, with `n` the rank among *successful* families in cluster-file order, so
nothing may be written until a family's fate is known. All writing happens in `emit_family()`, called in cluster
order. A family that converges in round 1 must not record itself ahead of an earlier
family still running in round 3. Discarded families must never appear in
`converged_families`. Every family must leave `emit_family()` on exactly one side of the
generated/discarded split; an internal crash is recorded as a discard so the chunk can
finish, then also fails the completed run with exit 3. Exit 1 means containment could not
leave coherent output, so that output must not be consumed.

`validate_output_paths()` rejects any output that is an input, also through a link, before the
first delete or write. A new per-chunk file needs its ending in `CHUNK_SUFFIXES`, a new
per-family one in `ARTIFACT_SUFFIXES`. Folders in `FASTA_DIRECTORIES` are created only with
`--write_fasta`, but always cleared. `chunk_artifacts()` matches the exact endings, because a
chunk id may hold dots and digits. Guards: `test_outputs_cannot_replace_the_clusters_file`,
`test_empty_chunk_writes_an_all_zero_summary`,
`test_rerun_keeps_the_files_of_a_chunk_with_a_similar_name`.

`IndexedSequences.get` memoises every record it reads, for one batch. Both `main`s call
`clear()` right after the batch's emit loop; a missing or moved clear leaves outputs
byte-identical while memory grows across the chunk. The SSI guard still runs on each name's
first read, so keep misses and mismatches out of the memo. Guard:
`test_each_record_is_read_once_per_batch_and_the_memo_is_bounded` (one per command).

## The stats file

`<chunk>_mgnifam_stats.json` and `<chunk>_updated_mgnifam_stats.json` are parsed by a MultiQC module that lives in another repository, so
its shape is a contract: bump `STATS_SCHEMA_VERSION` on any breaking change. Four rules:

- **Derived, never counted.** It is built by reading the chunk's closed aggregate CSVs
  back, after the writer `ExitStack` exits. `crashed` and the two missing-member counts are
  the exceptions, taken in `main`'s loop. Do not thread counters through `emit_family`
  or `Family`; that would put new state across the containment boundaries above.
  `update_families` reads its delta CSV, and its stats path sits in
  `validate_output_paths` like every other aggregate.
- **Present means complete.** It is removed as the first mutation of the output tree and
  written last, through an exclusive temp file and `os.replace`. A failed commit raises
  `ChunkCorrupted`. Guard: `test_failed_stats_commit_exits_one_and_leaves_no_stats`.
- **Scientific flags only.** `STATS_PARAMETERS` excludes paths, `--cpus`, `--batch_size`
  and `--prefetch_targets`; adding one breaks the reproducibility tests.
- **`converged` counts successful families only.** `discard()` keeps `ever_converged`,
  so an update delta row can say `True` on a discard. Guard:
  `test_a_converged_then_discarded_family_is_not_counted_as_converged`. Under
  `--skip_refine` it is `null`: nothing was tested, and `0` would claim otherwise.

## Deliberate differences from the legacy script

The legacy oracle records the starting behaviour, not every current guarantee.
`CHANGELOG.md` documents the intentional fixes; the historical PLAN files describe
earlier decisions and must not be used to reverse them.

- On convergence and at `MAX_ROUNDS`, `Family.advance()` skips the re-align/trim tail.
  The seed remains the one that built the final search model. Legacy ran an unused
  final trim and exported a model built from a seed it had never searched with.
  Guard: `test_final_round_leaves_the_searched_seed_in_place`.
- `emit_family()` publishes `family.hmm`, the model of the last search. Legacy built it again
  with `architecture="hand"`, which can give other numbers for the same match columns, so the
  published model missed some of its own members. `run_hmmbuild()` also resets the model's RF
  line, which the builder copies from the previous round. Guard:
  `test_published_model_finds_the_published_members`.
- The exit branch keeps a domain only if its own i-Evalue is at most
  `--recruit_evalue_cutoff`. Legacy kept every reported domain, however weak, because the
  search applies the cutoff to whole sequences. The length rule stays waived there, and the
  rounds before look at length only, so `update_families --skip_refine` can lose a sequence
  that it just recruited. Guards: `test_published_model_finds_the_published_members` and
  `test_delta_reports_every_family_with_a_constant_column_count`.
- `renumber_msa()` names both output alignments, so seed and full Stockholm files
  contain `#=GF ID <family>`. HMMER posterior annotations are omitted, but the RF line
  remains. Legacy's `renumber_sto_msa` stripped the family ID along with those annotations.
  Guard: `test_declared_outputs_parse_and_long_fixture_runs`.

There are two distinct clipping functions. `clip_env_ends()` reads the `#=GC RF` line and
trims envelope overhangs from seed alignments. `clip_ends()` reads gap occupancy and runs
after redundancy trimming. They are not interchangeable. `clip_ends()` also runs on the first
alignment, which legacy left whole: without it a few long members stretch the first model past
what an ordinary member can cover. Guard:
`test_long_member_tails_do_not_stretch_the_first_model`.

Legacy `clip_ends()` dropped the last column that passed the
occupancy threshold, and reported a full span when no column passed. Both were fixed in
1.0.0, so it now diverges from `reference/legacy_generate_families.py` on purpose. If you
diff against the legacy baseline, expect every model to be one match state wider.

`split_slice_name()` is another deliberate divergence. Legacy recovered a slice's
parent protein with `split("_")` on exactly three fields, which truncated any protein
name that itself contains underscores, raised on non-numeric trailing fields, and
invented coordinates for a name like `scaffold_12_34`. Only `<base>/<start>-<end>` is a slice
now, and only if it spans the record exactly. Do not bring the underscore form back, not even
behind the span test: `BU_61_180` is also a normal protein ID and can fit by chance. A
database of `<protein>_<start>_<end>` slices, such as the test fixtures, therefore gets
coordinates within the slice. Guard:
`test_underscore_names_are_never_read_as_slices`.

`check_record_name()` refuses a database name that starts with `#` or `//`, or that ends like
a region without being one. `IndexedSequences.get` calls it on each first read, so every
published name has passed it, and `compute_clans` calls it on every record of `--fasta_file`,
also when no member is a bare name. Guards:
`test_names_with_another_meaning_in_the_outputs_are_refused`,
`test_fasta_names_are_checked_without_bare_members`.

Metadata uses that same span check on the emitted representative name. Never split at
the first slash: `protein/v1,variant` is a whole protein, and sending its suffix into
the unquoted region column corrupts the CSV. The protein field must retain and escape
all literal punctuation. Guard: `test_csv_rows_round_trip_comma_and_quote_bearing_names`.

Internal alignment names escape `%` and `/` in raw database names before appending
an envelope. Both `run_initial_msa()` and `filter_hits()` must encode, and lookup/output
boundaries must decode exactly once. Never use a set of masked names: masked `X` and
literal `X/1_10` can coexist in one family, and seed/full MSAs can come from different
rounds. Raw members and cached hit records remain unencoded. Guards:
`test_masked_and_literal_names_coexist_through_emission` and
`test_slash_identifiers_survive_search_and_all_emitted_fields`.

## Testing

`generate_families` writes every generated artifact under `--output_dir` (default:
`output/`), including an automatically built SSI index.

`uv run pytest` runs the suite against real 50,000- and
26,949-sequence fixtures rather than toy data, because the marginal hits that several
tests depend on only exist at that scale.

`tests/fixtures/*.fa.gz` are decompressed into `tmp_path` by `conftest.py`. Easel cannot
seek inside a gzip stream, so an SSI index cannot be built over a compressed FASTA and the
CLI rejects one.

### Trying `update_families` by hand

Two fixtures exist for this; the automated suite uses only the first:

- `mgnifams_v2.hmm.lib.gz` — the 14 families `generate_families` builds from
  `mgnifams_v2.tsv`, concatenated into one multi-model library. **Derived**, so regenerate
  it if `generate_families`' output ever changes:

  ```bash
  uv run mgnifam generate_families -c tests/fixtures/mgnifams_v2.tsv -f v2.fa -n v2 --output_dir gen
  for f in gen/hmm/*.hmm.gz; do zcat "$f"; done | gzip -9n > tests/fixtures/mgnifams_v2.hmm.lib.gz
  ```

- `mgnifams_v3_additions.fa` — five sequences to append to `mgnifams_v2.fa`, standing in for
  a new release. Four are real family members carrying 12–20% conservative substitutions,
  two aimed at `v2_10` and two at `v2_6`; the fifth is `v2_10`'s representative shuffled,
  which nothing should recruit. Each header says which. Kept as a separate file rather than
  a second full FASTA: it is 1 KB against 3.4 MB, and you can read it.

```bash
zcat tests/fixtures/mgnifams_v2.fa.gz > v3.fa
cat tests/fixtures/mgnifams_v3_additions.fa >> v3.fa
uv run mgnifam update_families -i tests/fixtures/mgnifams_v2.hmm.lib.gz -f v3.fa \
    -n demo --skip_refine --output_dir out
```

What to expect, and why these numbers are the point of the fixture:

| | `--skip_refine` | refine |
|---|---|---|
| `v2_10` | 4 → 6 members | 4 → 6, model 180 → 179, converges in 2 rounds |
| `v2_6` | 14 → 16 members | 14 → 16, model 125 → 124, converges in 2 rounds |
| the other 12 | unchanged | `v2_4` is **discarded** |
| decoy `9000000005` | recruited by nothing | recruited by nothing |

`v2_4` discarding under refine has nothing to do with the added sequences — none of them
are recruited by it, and it discards identically when refined against the **unchanged**
`mgnifams_v2.fa`. It is useful anyway, as the only easy way to see a discard row and the
nullable delta columns (`retention` and `full_msa_size` are empty, because it never reached
the stage that computes them).

**What it actually demonstrates: refine mode is not idempotent.** `generate_families` stops
at convergence or `MAX_ROUNDS` and deliberately skips `advance`'s re-align/trim tail on the
way out, so a finished family's seed is the one that built its final model. Refining that
model runs the tail again — it continues the iteration rather than repeating it, and the
family settles somewhere `generate_families` never took it.

That settling is a contraction, not a decay. Refining the 14 v2 families against their own
unchanged database repeatedly, every survivor reaches an exact fixed point within about ten
iterations and then does not move for at least another twenty-four. Models are not
monotonically shrinking either: `hmmalign` adds insert columns *before* the trims run, and
`hmmbuild`'s `architecture="fast"` promotes a column to a match state on occupancy, so a
model **grows** when the new recruits genuinely support it — measured at 180 → 193 for a
14-residue insertion carried by a diverse subfamily that outnumbers the original members.
`--max_seq_identity` is what keeps that honest: near-identical recruits collapse to one
representative in the seed, so a burst of duplicates cannot inflate a model, only real
diversity can.

The cost is paid once, while a family settles, and it falls on the marginal ones. Of the 14,
one died in the first two iterations:

- `v2_4` eroded — 78 → 64, representative 66, under the default `--discard_min_rep_length 75`.
  It had three residues of headroom to begin with.

The previous refine run also exposed issue #8 in `generate_families`: `v2_9`'s top-ranked
hit carried a 17-residue leftmost domain and a 99-residue higher-scoring domain. HMMER
reports those domains positionally, so the short fragment became row 0 and the healthy
family was discarded. `extract_records` now sorts each hit's reported domains by score,
keeping the 99-residue domain as the representative.

So `--skip_refine` is the right default for a release refresh: it recruits from the new
database and leaves the models exactly as they were. Reach for refine when you want the
models re-derived, and expect a one-off cull of marginal families as they settle.

When you change scientific behaviour, the honest check is a diff against the legacy
script, not a green test suite. Reproduce the baseline with a pinned environment:

```bash
uv venv -p 3.13 /tmp/legacy && VIRTUAL_ENV=/tmp/legacy uv pip install \
  "pyhmmer==0.11.1" "numpy==2.3.2" "pandas==2.3.2" "pyfamsa==0.6.0" "pytrimal==0.8.2"
/tmp/legacy/bin/python reference/legacy_generate_families.py -c ... -f ... -p 1 -n test ...
```

Run the legacy script at `-p 1`. At higher core counts its own output is not stable.

## Adding a subcommand

`mgnifam` dispatches through `src/mgnifam/cli.py`. Add a module exposing `main(argv)`, add
it to `COMMANDS`, and set its parser's `prog` to `"mgnifam <name>"`. Subcommands own their
parsers rather than registering with `add_subparsers`, so each stays directly callable and
testable without the dispatcher. `merge_families` is expected here.

`update_families` imports the algorithm out of `generate_families` and owns only its own
`main()` loop. **When a third command that shares the HMM family pipeline lands (such as
`merge_families`), extract the shared machinery into a `_pipeline.py`
and make the pipeline commands thin.** Not before: the shape they share is worth observing
rather than guessing, and the docs (`guides/generate-families.md` and
`reference/python-api.mdx`) document
`from mgnifam.generate_families import build_ssi_index` as a public entry point that a move
would break. `compute_clans`, `remove_redundant_families` and `extract_hits` do not count: they
use none of the pipeline, only a few small helpers (such as `write_stats`), which they import.

## Before you change anything in `update_families.py`

- **Reject input/output aliases before writing or retry cleanup.** Single-file libraries,
  model directories, FASTA and supplied SSI files must survive rejection unchanged.
  Check resolved paths and existing file identities, including output-folder symlinks.
  Guards: `test_input_models_cannot_be_overwritten`,
  `test_input_library_cannot_alias_an_aggregate`.

- **A family's identity is its model's `NAME`, and it must reach every output.** Filenames
  are the easy half. `<chunk>_updated_metadata.csv`, `<chunk>_updated_families.tsv`,
  `converged.txt` and the `reps.fasta.gz` annotation all carry it too, and the annotation is
  where a `f"{chunk}_{id}"` reconstruction hid until a review caught it: with `--chunk_id 9`
  and a preserved `1_7` it wrote `9_1_7`. Guard:
  `test_identity_is_preserved_in_every_field_not_only_in_filenames`, which deliberately runs
  a chunk number unrelated to the names.
- **Family names are untrusted input.** They come from a third-party HMM and are
  interpolated into artifact paths and unquoted CSV fields. `[A-Za-z0-9._-]+` plus rejecting
  `.`/`..` closes traversal and CSV-column corruption together. Guard:
  `test_unsafe_family_names_are_rejected_before_any_output_exists`.
- **Models are sorted by name, for a directory and a library alike.** Filename order and
  library order are different orders over the same models, and the aggregates would differ
  byte-for-byte. Guard:
  `test_library_and_directory_inputs_agree_despite_adversarial_ordering`.
- **Refuse foreign families, then clear accepted names before a retry.** An updated
  family keeps its model's name, so `--chunk_id` cannot establish artifact ownership.
  A smaller input set over a larger output set is refused before deleting anything.
  After collision validation, clear every path in `ARTIFACT_SUFFIXES` for each input name:
  discarded families must leave no old models, and recruit-only retries must leave no
  old seed/RF files. Cleanup errors abort before aggregate files are opened. Guards:
  `test_a_directory_holding_another_runs_families_is_refused`,
  `test_a_partial_run_can_be_rerun_in_place`, `test_retry_artifacts_match_the_new_outcome`,
  `test_failed_retry_cleanup_aborts_before_aggregate_truncation`.
- **Delta metrics are captured where they are computed.** `discard()` clears the records,
  model and alignments, and `finish()` holds the membership fraction in a local before it may
  discard on representative length. Reading them back off the `Family` afterwards silently
  yields empty columns.
- Round 1 cannot converge, which is why refine mode needs no stored seed MSA. If that ever
  changes, a converged-at-round-1 family would be published without its seed and RF files.

## Before you change anything in `compute_clans.py`

- **Integer-exact, so order-free.** Every sum (shared proteins, residue intersection,
  per-family residues and proteins) is an integer, added in any order, so outputs do not
  depend on `--cpus`, `--worker_memory_mb`, how units or batches are cut, input order, or
  `PYTHONHASHSEED` (protein keys are blake2b, never `hash()`). Thresholds are `Fraction`s
  compared as `num * q >= p * den`; never compare a float ratio.
  The one float sum, a family's weighted degree for choosing the representative, is
  `math.fsum`, so it does not depend on edge order. Guards:
  `test_equal_families_tie_whatever_order_their_edges_are_added_in`,
  `test_random_inputs_match_a_position_set_oracle` (brute-force position sets),
  `test_outputs_do_not_depend_on_execution_settings`,
  `test_outputs_do_not_depend_on_the_hash_seed`.
- **Widen before subtracting.** Coordinates are stored uint32 and must be promoted to
  int64 before `end + 1` or `min(e) - max(s) + 1`. The overflow bound is checked with
  `if ... raise` on member rows before Phase B, and on the largest family's `|R(F)|` after
  it (still before Phase C). Never bound residues by an input-wide total: summed over
  families, or with the FASTA's longest record, it rejects valid inputs. Guards:
  `test_largest_coordinate_is_accepted`, `test_overflow_guard_is_explicit` (also under
  `python -O`), `test_overflow_guard_bounds_each_family_not_the_whole_input`.
- **Every pair is canonicalised to `a < b` before `pair_index`.** The overlap sweep runs in
  start order, not family order. Guard: `test_pair_orientation_does_not_follow_sweep_order`.
- **The overlap sweep relies on merged intervals.** One family's merged intervals on a
  protein are disjoint and non-adjacent, so the sweep never pairs a family with itself and
  emits only intervals that actually overlap. Do not feed it unmerged rows.
- **Every allocation is bounded by the budget except one protein's own rows.** Units are
  sized by member *and* FASTA-length counts and split by hash sub-range. Both emission
  streams are virtual arrays cut at any element, so a hub protein cannot exceed a batch.
  A protein whose own rows exceed the budget exits 1. Guard:
  `test_work_is_bounded_and_split_anywhere`.
- **Nothing touches the output tree before Phase C.** Scratch is a fresh `mkdtemp` child of
  `--tmp_dir`, and only that child is ever removed. The log runs in scratch until Phase C.
  Validation errors exit 2 and leave a previous summary in place. Phase C removes the
  summary first and writes it last. The one exception is an exit-1 failure before Phase C:
  it removes a previous summary and copies the log out, so a stale result cannot pass for
  this run's and the traceback survives scratch cleanup. A failure to set up scratch removes
  the summary too, but has no log to copy. Guards:
  `test_failure_to_set_up_scratch_removes_the_summary`,
  `test_invalid_input_leaves_the_output_tree_alone`, `test_output_aliases_are_rejected`,
  `test_failure_while_writing_leaves_no_summary`,
  `test_failure_before_writing_removes_the_summary_and_keeps_the_log`.
- **No name set is held in memory.** Whole-protein lengths come from bucketed FASTA-length
  runs joined per unit on the full 128-bit key. A missing name is recovered only on the
  error path, by rescanning the inputs.
- **The summary is not the MultiQC stats file.** `<chunk>_clans_summary.json` deliberately
  has no `"tool"` key, so the external MultiQC module never parses it. Adding one is a
  coordinated change with that module.
- **Pools are `ProcessPoolExecutor`, never `multiprocessing.Pool`.** A worker killed by a
  signal (OOM, SIGBUS) loses its task in a `Pool` and the parent waits forever; the executor
  raises `BrokenProcessPool`, which exits 1. Guard:
  `test_a_killed_worker_fails_the_run_instead_of_hanging`.
- **Pair sums live in 64 stripes of the pair index, each a stack of sorted runs or one table.**
  A run stays at least twice as large as all later ones together, which bounds the disk by the
  distinct pairs. A stripe changes to a table when its runs reach a quarter of one, as merging
  large runs again and again is slow. The table is written with
  zeros first, never left sparse: a full disk would kill a worker with SIGBUS at a mapped hole.
  `write_run` removes a file it could not finish, so other workers never read half of one.
  Guards: `test_scratch_follows_the_pairs_that_share_a_protein`,
  `test_a_full_scratch_disk_is_named_with_the_space_needed`.
- **Run keys are searched with `bisect`, not `np.searchsorted`.** `run["h1"]` is a strided
  view of a memmap, which `searchsorted` copies whole on every call.
- **Runs are mapped per lookup, never cached.** Each `np.memmap` holds a file descriptor,
  and runs number in the thousands at release scale, past a common `ulimit -n` of 1024 in
  every worker. Guard: `test_runs_are_not_all_held_open`.
- Workers are started with `forkserver`, so a monkeypatched module constant does not reach
  them. Tests change work sizes through `sizes_for`, which the parent computes and passes
  down, or run with `-p 1`.

## Before you change anything in `remove_redundant_families.py`

- **Decide on the counts, never on the printed ratios.** Guard:
  `test_thresholds_are_compared_with_the_exact_counts`.
- **Size means residues, not members.** Containment is measured against the family with fewer
  residues, so another order could drop the larger family.
- **Equal sizes are ordered by the region key, not the name.** Names hold the chunk. Guards:
  `test_equal_families_do_not_tie_by_name`, `test_family_keys_come_from_the_regions_alone`.

## Before you change anything in `extract_hits.py`

- **It does not call `check_record_name`,** unlike the other commands: it must accept the
  names that the scripts of nf-core/proteinfamilies accept.

## Docs that must move together

The pages under `docs/src/content/docs/`, `README.md`, `CHANGELOG.md`, `AGENTS.md` and the
docstrings all describe the same guarantees. The docs site holds the user guide; `README.md`
is only the pitch, install and quick start, and links into the site rather than restating it.
The API reference pages are generated from the docstrings, so a docstring is user-visible
documentation. `CHANGELOG.md` states them for users, with contributor-facing differences in an optional
last `Internal` section: changes since the last release only, no function or test names, no
within-version fix history. `PLAN.md` and `PLAN-REVIEW-LOG.md` are a historical record of how the port was
designed and reviewed — read them for *why*, do not update them to reflect new work.

Preview and build the site with Node >= 22.12 and `uv` on `PATH` (griffe runs through `uvx`):

```bash
cd docs
npm ci
npm run dev      # http://localhost:4321/mgnifam/
npm run build    # what CI runs; fails on broken MDX or config
```

Links between pages carry the `/mgnifam/` base, e.g. `/mgnifam/guides/installation/`.
Pull requests into `main` build the site; pushes to `main` deploy it to GitHub Pages.
