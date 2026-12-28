#!/usr/bin/env python3
"""Iterative HMM-based protein family generation over very large sequence databases.

Each cluster becomes a candidate family: build an HMM from its seed alignment, search
the whole database for new members, re-align, repeat. A family converges when a round
recruits nothing new, or is forced out after three rounds; either way the model of its
last search is the one published. Clusters that fail a length, membership or
sequence-count check are discarded.

Four invariants shape the design, and breaking any of them reintroduces a bug:

1. The database never enters memory. Targets stream from a `SequenceFile`; individual
   sequences are fetched through an Easel SSI index and held only until their batch is
   written (`IndexedSequences`). `--prefetch_targets` opts back into an in-RAM block,
   which is a pure speed/memory trade with identical results.

2. `hmmsearch` is always called with `parallel="queries"`. Left to choose, pyhmmer
   selects `parallel="targets"` whenever the query count is below `--cpus`, and its
   merge step retains hits that no single pipeline would have reported. Results would
   then depend on the core count of the machine.

3. Families are searched in round-major waves rather than one at a time. This is what
   makes (1) affordable: `hmmsearch` uses `min(cpus, n_queries)` workers, so a single
   query per call would leave every core but one idle.

4. A family's seed MSA, its HMM and its full MSA always describe the same round. The
   redundancy trim that produces the next seed exists only to feed the next
   `hmmbuild`, so on either exit -- convergence or `MAX_ROUNDS` -- it does not run.
   See `Family.advance`.

Family ids are `<chunk>_<n>`, with `n` the 1-based rank among *successful* families in
cluster-file order, so nothing may be written until a family's fate is known. See `emit_family`.
"""

import argparse
import contextlib
import csv
import ctypes
import gzip
import io
import itertools
import json
import logging
import math
import os
import re
import secrets
import shutil
import sys
import tempfile
import threading
import time
from collections import Counter
from collections.abc import Generator, Iterable, Iterator, Mapping
from collections.abc import Sequence as SequenceCollection
from dataclasses import dataclass, field
from enum import Enum, auto
from pathlib import Path
from typing import IO, Any, NamedTuple, cast

import numpy as np
import pyfamsa
import pyhmmer
import pytrimal

from mgnifam import __version__

ALPHABET = pyhmmer.easel.Alphabet.amino()
MAX_ROUNDS = 3
# A longer envelope is usually a repeat region that HMMER did not split.
MAX_REPRESENTATIVE_MODEL_LENGTHS = 1.5
INTERNAL_ERROR_PREFIX = "internal error during "
EXIT_CRASHED_FAMILIES = 3
CHUNK_PATTERN = re.compile(r"[A-Za-z0-9._-]+")
# Per-family artifacts: one file per family, so they get a directory each. Everything
# else is a single file per chunk and lives flat in the output root as `<chunk>_*`.
ARTIFACT_SUFFIXES = {
    "seed_msa": ".sto.gz",
    "full_msa": ".sto.gz",
    "hmm": ".hmm.gz",
    "rf": ".txt",
    "seed_msa_fasta": ".fas.gz",
    "full_msa_fasta": ".fas.gz",
    "members": ".faa.gz",
}
# Created only with --write_fasta, but always cleared: an earlier run may have written them.
FASTA_DIRECTORIES = ("seed_msa_fasta", "full_msa_fasta", "members")
FAMILY_DIRECTORIES = tuple(d for d in ARTIFACT_SUFFIXES if d not in FASTA_DIRECTORIES)
CHUNK_SUFFIXES = (
    "_families.tsv",
    "_metadata.csv",
    "_discarded.csv",
    "_successful.txt",
    "_converged.txt",
    "_reps.fasta.gz",
    "_mgnifam_stats.json",
    ".log",
)
# External slice names use dashes. Internal alignment names escape literal slashes
# before adding an envelope suffix; see `encode_record_name`.
SLICE_SUFFIX = re.compile(r"(.+)/(\d+)-(\d+)")
# Header rows for the two per-chunk CSVs, written by `main` before any result. Column
# order is the order `emit_family` writes, and must be changed with it.
# Family scalars first, then the representative, the two lengths, and the two long strings
# last, so a row stays readable in a terminal. `seed_msa_size` is empty when no seed was
# built and `converged` when nothing was tested for convergence: both mean a recruit-only
# update.
METADATA_HEADER = (
    "family_id,converged,seed_msa_size,full_msa_size,"
    "rep_protein,rep_region,rep_length,consensus_length,rep_sequence,consensus_sequence\n"
)
DISCARDED_HEADER = "representative,reason,value\n"
# The per-run summary a MultiQC module parses from another repository, so a breaking change
# to its shape must bump this. Only flags that change results are recorded: paths, --cpus,
# --batch_size and --prefetch_targets do not, and leaving them out keeps the file inside the
# byte-reproducibility contract.
STATS_SCHEMA_VERSION = 1
STATS_PARAMETERS = (
    "discard_min_rep_length",
    "discard_max_rep_length",
    "discard_min_starting_membership",
    "max_seq_identity",
    "max_seed_seqs",
    "min_column_occupancy",
    "recruit_evalue_cutoff",
    "recruit_hit_length_percentage",
)
# Gives every `configure_logger` call its own name in the `logging` cache. See its docstring.
_logger_serial = itertools.count()


class DuplicateSequenceName(ValueError):
    """Raised when an SSI index cannot be built because FASTA names repeat."""


class IndexMismatchError(RuntimeError):
    """Raised when an SSI index returns a record under the wrong key."""


class ChunkCorrupted(Exception):
    """A failure that has left output no discard row can reconcile.

    `family_guard` contains a per-family failure by recording a discard, which is only
    honest while the family has written nothing a discard contradicts. Past the first
    shared append, or after a rollback that could not remove what it wrote, that is no
    longer true and the chunk is not salvageable -- so this bypasses containment and
    the run exits 1 rather than claiming a coherent exit 3.
    """


class Sequence(NamedTuple):
    id: str
    seq: str


Record = tuple[str, int, int, int, float]


class SizedIterator:
    def __init__(self, iterator: Iterable[str], length: int) -> None:
        self.iterator = iter(iterator)
        self.length = length

    def __len__(self) -> int:
        return self.length

    def __iter__(self) -> "SizedIterator":
        return self

    def __next__(self) -> str:
        item = next(self.iterator)
        self.length -= 1
        return item


def pyfamsa_to_pyhmmer(alignment: pyfamsa.Alignment) -> pyhmmer.easel.DigitalMSA:
    return pyhmmer.easel.TextMSA(
        sequences=[
            pyhmmer.easel.TextSequence(name=seq.id.decode(), sequence=seq.sequence.decode())
            for seq in alignment
        ]
    ).digitize(ALPHABET)


def pytrimal_to_pyhmmer(alignment: pytrimal.Alignment) -> pyhmmer.easel.TextMSA:
    return pyhmmer.easel.TextMSA(
        sequences=[
            pyhmmer.easel.TextSequence(
                name=name.decode() if isinstance(name, bytes) else name,
                sequence=sequence,
            )
            for name, sequence in zip(alignment.names, alignment.sequences, strict=True)
        ]
    )


def build_ssi_index(fasta: str | os.PathLike[str], ssi_path: str | os.PathLike[str]) -> None:
    """Build an Easel SSI index for `fasta`, replacing `ssi_path` atomically.

    `fasta` must be uncompressed: Easel cannot seek within a gzip stream. Its sequence
    names must be unique, or `DuplicateSequenceName` is raised, and non-empty, or
    `ValueError` is -- a bare `>` line otherwise reached `split()[0]` as an `IndexError`,
    which is the one malformed input that produced a traceback instead of a message.

    The index is built inside a private directory on the destination filesystem and
    moved into place only on success, so a concurrent reader never observes a partial
    index and a crashed build leaves nothing behind. That directory is not merely
    tidiness: `SSIWriter.close()` raises *before* Easel closes its own writer, so on a
    duplicate key the native handle and any external-sort scratch files are still open
    and cannot be cleaned up by unlinking a known path.

    Safe against PID collisions and cooperating concurrent writers. Not a defence
    against an actor with write access to the destination directory.
    """
    fasta_path = Path(fasta)
    destination = Path(ssi_path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary_directory = Path(tempfile.mkdtemp(dir=destination.parent))
    temporary_index = temporary_directory / "index.ssi"

    try:
        writer = pyhmmer.easel.SSIWriter(temporary_index)
        # add_file wants an integer format code, not the format name.
        file_number = writer.add_file(fasta_path.name, pyhmmer.easel.SequenceFile._FORMATS["fasta"])
        # Easel positions by record_offset alone, so data_offset and record_length are
        # left at 0. That is sufficient for whole-record fetches and rules out
        # subsequence fetches, which this module never performs.
        #
        # Duplicate detection is left to SSIWriter: a Python set of every key would be
        # database-sized state, which is precisely what this module exists to avoid.
        with fasta_path.open("rb") as fasta_handle:
            while True:
                record_offset = fasta_handle.tell()
                line = fasta_handle.readline()
                if not line:
                    break
                if line.startswith(b">"):
                    fields = line[1:].split(maxsplit=1)
                    if not fields:
                        raise ValueError(
                            f"FASTA header at byte offset {record_offset} has no sequence name"
                        )
                    writer.add_key(fields[0].decode(), file_number, record_offset)
        try:
            writer.close()
        except ValueError as error:
            if "duplicate" in str(error).lower():
                raise DuplicateSequenceName(
                    "FASTA sequence names must be unique to build an SSI index"
                ) from error
            raise
        os.replace(temporary_index, destination)
    finally:
        shutil.rmtree(temporary_directory, ignore_errors=True)


def fetch_indexed_sequence(
    indexed: Mapping[str, pyhmmer.easel.TextSequence], name: str
) -> pyhmmer.easel.TextSequence:
    """Fetch `name` from an SSI-indexed file, proving the index belongs to the file.

    Raises KeyError if absent, IndexMismatchError if the index returns a record under
    the wrong key -- which is how a stale index built against a different FASTA of the
    same basename shows up. Deliberately not an `assert`: `python -O` strips those, and
    the failure it guards against is a silent wrong-sequence read.
    """
    fetched = indexed[name]
    if fetched.name != name:
        raise IndexMismatchError(
            f"SSI index mismatch: requested {name!r}, fetched {fetched.name!r}"
        )
    return fetched


class IndexedSequences:
    """Database records by name, read through the SSI index and memoised for one batch.

    A record is needed several times per family: every round's `filter_hits`, the exit
    branch's `filter_hits`, and `renumber_msa` for each alignment row -- and once per
    reported domain within each of those. Every read is a random seek, in single-threaded
    Python, so on families of ~150k members the re-reads alone took hours. Both `main`s
    call `clear` after each batch's emit loop, so memory is bounded by one batch's
    recruits and scales with `--batch_size`.
    """

    def __init__(self, sequence_file: pyhmmer.easel.SequenceFile) -> None:
        self.indexed = sequence_file.indexed
        # ponytail: unbounded within a batch; an LRU only if one batch outgrows memory.
        self.cache: dict[str, str] = {}

    def get(self, name: str, *, missing_ok: bool = False) -> Sequence | None:
        """Fetch a database record, upper-cased.

        Soft-masked (lower-case) input would otherwise reach `parse_protein_name`, whose
        `str.find` compares against an alignment row that is upper-cased -- because in a
        HMMER alignment lower case marks an insert-state residue, not a masked one. The
        search failed and took the whole chunk down at emit time.

        Normalising here rather than at that comparison keeps one form in circulation:
        every consumer of a database sequence goes through this method. Nothing is lost,
        because both alignment paths digitize before writing and Easel's digital
        alphabet has no case.

        The memo holds plain strings, never pyhmmer objects. A name is verified against
        the index, and by `check_record_name`, on its first read; a missing name is not
        memoised.
        """
        sequence = self.cache.get(name)
        if sequence is None:  # a memoised empty record is "", which is not None
            try:
                fetched = fetch_indexed_sequence(self.indexed, name)
            except KeyError:
                if missing_ok:
                    return None
                raise
            check_record_name(name, len(fetched.sequence))
            sequence = self.cache[name] = fetched.sequence.upper()
        return Sequence(name, sequence)

    def clear(self) -> None:
        """Drop the memo; called once per batch, after its families are written."""
        self.cache.clear()


def missing_members(members: Iterable[str], indexed_sequences: IndexedSequences) -> list[str]:
    """Return the cluster members that are not in the FASTA."""
    return [name for name in members if indexed_sequences.get(name, missing_ok=True) is None]


@contextlib.contextmanager
def zeroed_new_memory() -> Generator[None]:
    """Fill newly allocated memory with zeros, as pyfamsa reads some of it before setting it.

    shortcut: glibc only, a no-op elsewhere; remove once pyfamsa bundles a fixed FAMSA.
    """
    mallopt = getattr(ctypes.CDLL(None), "mallopt", None)
    if mallopt is None:
        yield
        return
    mallopt(-6, 255)  # M_PERTURB; glibc writes the complement of the value, so zeros
    try:
        yield
    finally:
        mallopt(-6, 0)


def run_initial_msa(
    members: Iterable[str], indexed_sequences: IndexedSequences, cpus: int
) -> pyhmmer.easel.DigitalMSA | None:
    """Align a cluster's members into its first seed MSA, or None if none were found.

    Members absent from the FASTA are skipped rather than raising, matching legacy; `main`
    warns about them.
    Everywhere else a missing name is an error, because it can only come from a hit
    the database itself produced.
    """
    sequences = []
    for member in members:
        sequence = indexed_sequences.get(member, missing_ok=True)
        if sequence is not None:
            sequences.append(
                pyfamsa.Sequence(
                    id=encode_record_name(member).encode(),
                    # pyfamsa rejects U, O and J. Later rounds realign the original residues.
                    sequence=re.sub("[UOJ]", "X", sequence.seq).encode(),
                )
            )
    if not sequences:
        return None
    # FAMSA's output is independent of the thread count, so honouring `cpus` costs
    # nothing in reproducibility. Legacy used every core regardless of the allocation.
    # Zeroed only here: for the whole process it would fill every large buffer.
    with zeroed_new_memory():
        alignment = pyfamsa.Aligner(threads=cpus).align(sequences)
    return pyfamsa_to_pyhmmer(alignment)


def run_hmmbuild(seed_msa: pyhmmer.easel.DigitalMSA, name: str) -> pyhmmer.plan7.HMM:
    """Build an HMM from a seed alignment, naming it `name`.

    The build also writes the model's match columns into the RF line of `seed_msa`.

    `Builder` requires a named MSA. The name does not affect the model, so callers pass a
    placeholder; `emit_family` sets the published name.
    """
    seed_msa.name = name
    builder = pyhmmer.plan7.Builder(ALPHABET, architecture="fast", seed=42)
    background = pyhmmer.plan7.Background(ALPHABET)
    hmm, _, _ = builder.build_msa(seed_msa, background)
    # The builder copies the seed's incoming RF line, which marks the previous round's columns.
    hmm.reference = "x" * hmm.M
    return hmm


@contextlib.contextmanager
def search(
    hmms: SequenceCollection[pyhmmer.plan7.HMM],
    targets: Any,
    *,
    cpus: int,
    evalue: float,
    logger: logging.Logger,
    batch_number: int,
    round_number: int,
) -> Generator[Iterator[Any]]:
    """Search `hmms` against `targets`, yielding TopHits in query order.

    `targets` may be a streaming SequenceFile or a prefetched DigitalSequenceBlock; the
    results are identical either way. Must be used as a context manager, and the
    iterator must be consumed inside the `with` block.

    `parallel="queries"` is passed explicitly and must never be removed: pyhmmer would
    otherwise switch to target-parallelism whenever a wave holds fewer families than
    `cpus` -- which the final wave of a batch usually does -- and target-parallelism
    reports hits that a single pipeline would not.

    A heartbeat thread logs progress every 300s. It cannot be driven by the pyhmmer
    callback alone, which fires only once a whole query has finished; on a large
    database that is silence for hours. The iterator is closed on the way out because
    abandoning it part-way would otherwise leak the dispatcher's worker threads.
    """
    completed = 0
    lock = threading.Lock()
    stop_event = threading.Event()
    started = time.monotonic()

    def callback(_query: pyhmmer.plan7.HMM, _index: int) -> None:
        nonlocal completed
        with lock:
            completed += 1

    def heartbeat() -> None:
        while not stop_event.wait(300):
            with lock:
                current = completed
            logger.info(
                "heartbeat batch=%d round=%d families=%d completed=%d/%d elapsed=%.1fs",
                batch_number,
                round_number,
                len(hmms),
                current,
                len(hmms),
                time.monotonic() - started,
            )

    timer = threading.Thread(target=heartbeat, daemon=True)
    timer.start()
    try:
        iterator = pyhmmer.hmmer.hmmsearch(
            hmms,
            targets,
            cpus=cpus,
            callback=callback,
            parallel="queries",
            E=evalue,
            seed=42,
        )
        with contextlib.closing(iterator) as searched:
            yield searched
    finally:
        stop_event.set()
        timer.join()


def extract_records(top_hits: Any) -> list[Record]:
    """Flatten a TopHits into (name, target_length, env_from, env_to, i_evalue) tuples.

    Only hits and domains that cleared the pipeline's reporting thresholds are
    returned. Hits retain HMMER's ranking order, while each hit's domains are
    ordered from highest to lowest score.

    Two constraints drive this:

    Iterating `top_hits` directly would also yield entries HMMER stored but did
    not report, i.e. sequences that failed `--recruit_evalue_cutoff`. The legacy
    script did exactly that and recruited them (see CHANGELOG 1.0.0). Worse, the
    number of such entries depends on the parallelisation strategy, which made
    recruitment vary with `--cpus`.

    The tuples must be plain values, not pyhmmer objects: a Domain holds a
    reference to its Hit, which holds the entire TopHits. Caching Domain objects
    across a batch would pin every result graph in memory.
    """
    return [
        (hit.name, hit.length, domain.env_from, domain.env_to, domain.i_evalue)
        for hit in top_hits.reported
        for domain in sorted(hit.domains.reported, key=lambda domain: domain.score, reverse=True)
    ]


def encode_record_name(name: str) -> str:
    """Escape a raw database name for use in an internal alignment row.

    Escape percent first so literal `%2F` and `/` remain distinct. Both initial seeds
    and recruits use this encoding, including whole records. A literal slash can then
    only introduce an envelope, even across rounds; ordinary accession names keep
    their original bytes. Decode only at database lookups and output boundaries.
    """
    return name.replace("%", "%25").replace("/", "%2F")


def mask_sequence(sequence: Sequence, env_from: int, env_to: int) -> Sequence:
    """Clip an internally named sequence to its 1-based inclusive hit envelope."""
    return Sequence(f"{sequence.id}/{env_from}_{env_to}", sequence.seq[env_from - 1 : env_to])


def filter_hits(
    records: Iterable[Record],
    qlen: int,
    exit_flag: bool,
    recruit_hit_length_percentage: float,
    recruit_evalue_cutoff: float,
    indexed_sequences: IndexedSequences,
) -> list[Sequence]:
    """Resolve hit records to sequences, keeping long envelopes or, at the end, significant domains.

    All returned names are encoded for internal alignment use. Partial targets are
    clipped and gain `/<env_from>_<env_to>` after that encoding, so masking `X` cannot
    collide with a literal database record named `X/<env_from>_<env_to>`.

    `exit_flag` replaces the length requirement by one on the domain's own i-Evalue: the
    search applies `recruit_evalue_cutoff` to whole sequences only, so a good sequence also
    reports its weak domains. The exit branch calls this a second time over the same
    records, which is why the records are cached rather than re-searched.
    """
    filtered_sequences = []
    for name, target_length, env_from, env_to, i_evalue in records:
        envelope_length = env_to - env_from + 1
        if exit_flag:
            keep = i_evalue <= recruit_evalue_cutoff
        else:
            keep = envelope_length >= recruit_hit_length_percentage * qlen
        if keep:
            sequence = cast(Sequence, indexed_sequences.get(name))
            sequence = Sequence(encode_record_name(name), sequence.seq)
            if envelope_length < target_length:
                sequence = mask_sequence(sequence, env_from, env_to)
            filtered_sequences.append(sequence)
    return filtered_sequences


def lead_with_representative(
    sequences: list[Sequence], qlen: int, min_model_lengths: float
) -> list[Sequence]:
    """Move the best-ranked sequence whose length fits the model to row 0.

    A sequence score sums over domains, so a repeat protein can rank first with only
    fragments of the model, or with one envelope many times its length. The order stays as
    it is when no sequence fits.
    """
    low, high = min_model_lengths * qlen, MAX_REPRESENTATIVE_MODEL_LENGTHS * qlen
    lead = next((i for i, s in enumerate(sequences) if low <= len(s.seq) <= high), 0)
    return [*sequences[lead : lead + 1], *sequences[:lead], *sequences[lead + 1 :]]


def run_hmmalign(
    hmm: pyhmmer.plan7.HMM, family_sequences: Iterable[Sequence], cpus: int
) -> pyhmmer.easel.TextMSA:
    sequences = pyhmmer.easel.TextSequenceBlock(
        pyhmmer.easel.TextSequence(name=sequence.id, sequence=sequence.seq)
        for sequence in family_sequences
    ).digitize(ALPHABET)
    return cast(
        pyhmmer.easel.TextMSA,
        pyhmmer.hmmer.hmmalign(hmm, sequences, cpus=cpus, trim=False),
    )


def msa_stats(msa: pyhmmer.easel.TextMSA) -> tuple[int, int]:
    """Return (sequence count, ungapped length of the first row).

    Hits retain HMMER's ranking order and their domains are ordered by score. In the full
    alignment, row 0 is the family representative (see `lead_with_representative`).
    """
    number_of_sequences = len(msa.names)
    non_gap_representative_length = (
        len(re.sub(r"[.\-~]", "", msa.alignment[0])) if number_of_sequences else 0
    )
    return number_of_sequences, non_gap_representative_length


def clip_env_ends(msa: pyhmmer.easel.TextMSA) -> pyhmmer.easel.TextMSA:
    """Trim the envelope overhangs from a seed alignment.

    Drops the leading and trailing runs of columns where the `#=GC RF` line holds "."
    -- the N- and C-terminal residues that fell outside the model's match states.
    Interior "." columns are inserts between match states and are kept.

    Applied to every seed-path alignment, never to the final full MSA: the full MSA is
    the record of what each member sequence contributed, overhangs included.
    """
    if msa.reference is None:
        raise ValueError("hmmalign result has no RF reference annotation")
    matching_columns = [index for index, value in enumerate(msa.reference) if value != "."]
    if not matching_columns:
        return msa
    return msa.select(columns=range(matching_columns[0], matching_columns[-1] + 1))


def run_pytrimal_reps(
    full_msa: pyhmmer.easel.TextMSA, threshold: float, max_seed_seqs: int
) -> pyhmmer.easel.TextMSA:
    if full_msa.reference is None:
        raise ValueError("alignment has no RF reference annotation")
    reference = np.array(list(full_msa.reference))
    sequences = SizedIterator(
        (sequence.upper().replace(".", "-").replace("~", "-") for sequence in full_msa.alignment),
        len(full_msa.alignment),
    )
    alignment = pytrimal.Alignment([name.encode() for name in full_msa.names], sequences)
    alignment = pytrimal.RepresentativeTrimmer(identity_threshold=threshold).trim(alignment)
    reference = reference[alignment.residues_mask]

    if len(list(alignment.names)) > max_seed_seqs:
        alignment = pytrimal.RepresentativeTrimmer(clusters=max_seed_seqs).trim(alignment)
        reference = reference[alignment.residues_mask]

    result = pytrimal_to_pyhmmer(alignment)
    result.reference = "".join(reference)
    return result


def calculate_trim_positions(
    rows: SequenceCollection[str], occupancy_threshold: float
) -> tuple[int, int] | None:
    """Return the first and last column indices whose non-gap occupancy exceeds the threshold.

    Both bounds are inclusive. Returns None when no column qualifies, which callers must
    distinguish from a span: an `np.argmax` over an all-False array silently yields 0, and
    the legacy script reported the full alignment in that case.
    """
    residues = np.zeros(len(rows[0]), dtype=np.int64)
    for row in rows:  # one row at a time: a matrix of the first seed can take gigabytes
        residues += np.frombuffer(row.encode(), dtype=np.uint8) != ord("-")
    column_percentages = residues / len(rows)
    passing_columns = np.flatnonzero(column_percentages > occupancy_threshold)
    if passing_columns.size == 0:
        return None
    return int(passing_columns[0]), int(passing_columns[-1])


def clip_ends(msa: pyhmmer.easel.TextMSA, occupancy_threshold: float) -> pyhmmer.easel.TextMSA:
    """Trim the low-occupancy columns from both ends of an alignment.

    A column clears the threshold when its share of residues is above it: a column exactly
    at the limit does not. Every column that clears it is kept, including the outermost
    ones. When no column clears it the alignment is returned unchanged, because there is no
    meaningful span to keep and an empty alignment would crash the next `hmmbuild`.

    Distinct from `clip_env_ends`, which reads the RF line rather than gap counts, and
    runs earlier in the round.
    """
    positions = calculate_trim_positions(msa.alignment, occupancy_threshold)
    if positions is None:
        return msa
    start_position, end_position = positions
    # end_position is inclusive; range() excludes its stop value.
    return msa.select(columns=range(start_position, end_position + 1))


def strip_envelope(sequence_name: str) -> str:
    """Recover a raw database name from an encoded internal alignment row.

    Strip the envelope before decoding and decode percent last, so a literal `%2F`
    cannot be mistaken for an escaped slash.
    """
    return sequence_name.partition("/")[0].replace("%2F", "/").replace("%25", "%")


def unmask_sequence_names(sequences: Iterable[Sequence]) -> list[str]:
    return [strip_envelope(name) for name, _ in sequences]


def check_seed_membership(
    original_sequence_names: Iterable[str], filtered_sequence_names: Iterable[str]
) -> float:
    """Return the fraction of the cluster's distinct proteins still recruited.

    Both sides are counted as sets, so the ratio cannot exceed 1. Dividing by the raw row
    count instead would let a cluster TSV that repeats a member report less than full
    membership for a family that kept every one of them. Callers pass names already
    reduced to their database records by `unmask_sequence_names`; cluster members arrive
    unmasked and need no reduction.
    """
    original_records = set(original_sequence_names)
    filtered_records = set(filtered_sequence_names)
    return len(original_records & filtered_records) / len(original_records)


def check_record_name(name: str, length: int) -> None:
    """Refuse a database name that the output files would give another meaning.

    In Stockholm files `#` starts a comment and `//` ends the alignment. A name that ends
    like a region is read as one by `compute_clans`, so it has to be one.
    """
    if name.startswith(("#", "//")):
        raise ValueError(
            f"sequence name {name!r} starts with '#' or '//', which Stockholm files reserve"
        )
    if SLICE_SUFFIX.fullmatch(name) and split_slice_name(name, length) is None:
        raise ValueError(
            f"sequence name {name!r} ends like a region, but is not one: a region starts at 1 "
            f"or later and spans the whole record, here {length} residues"
        )


def split_slice_name(record_name: str, record_length: int) -> tuple[str, int] | None:
    """Split a `<base>/<start>-<end>` name into its parent protein and 1-based start.

    This is the form this module emits. `<base>` keeps its slashes, so
    `3387826881/v1/356-472` is residue 356 of `3387826881/v1`.

    Returns None when `record_name` is not a slice, so the caller reads it as the name of
    a whole protein. That includes a suffix that starts below 1 or does not span exactly as
    many residues as the record holds; `check_record_name` refuses such a database record.

    `<protein>_<start>_<end>` is never a slice: `BU_61_180` is also an ordinary protein ID,
    and its length can match by chance, so nothing in the input tells the two apart.
    """
    slice_match = SLICE_SUFFIX.fullmatch(record_name)
    if not slice_match:
        return None
    protein, start, end = slice_match.groups()
    if int(start) < 1 or int(end) - int(start) + 1 != record_length:
        return None
    return protein, int(start)


def parse_protein_name(
    row_name: str,
    aligned_row: str,
    indexed_sequences: IndexedSequences,
) -> str:
    """Rename one encoded alignment row to external parent-protein coordinates.

    A database record may itself be a slice of a protein, named `<base>/<start>-<end>` with
    1-based inclusive bounds -- see `split_slice_name`. `mask_sequence` clips a record
    further to a hit envelope and appends `/<env_from>_<env_to>`, relative to the record.
    Column trimming (`clip_env_ends`, `clip_ends`, `run_pytrimal_reps`) then drops residues
    from either end of the row, by a different amount per row, so the row's offset within its record
    can only be recovered by locating its residues.

    The envelope bounds the search. Locating the residues in the whole record -- what the
    legacy script did -- returns the first match, so two identical repeat domains of one
    protein resolved to the same name and one of them was dropped as a duplicate.

    Literal slashes in database names are escaped in every internal row, so an envelope
    is unambiguous even when the database contains both `X` and `X/356_472`.
    """
    record_name = strip_envelope(row_name)
    _, _, envelope = row_name.partition("/")
    record = cast(Sequence, indexed_sequences.get(record_name)).seq
    residues = re.sub(r"[.\-~]", "", aligned_row).upper()
    if envelope:
        env_from, env_to = (int(bound) for bound in envelope.split("_"))
    else:
        env_from, env_to = 1, len(record)
    offset = record.find(residues, env_from - 1, env_to)
    if offset < 0:
        raise ValueError(f"{row_name}: aligned residues are not in its envelope of {record_name}")

    slice_bounds = split_slice_name(record_name, len(record))
    if slice_bounds is None:
        # A name without slice bounds is a whole protein. When the row spans all of it the
        # legacy script emitted the bare accession, which `family_metadata` records as
        # region "-"; that convention is downstream-visible, so it is kept.
        if len(residues) == len(record):
            return record_name
        protein, start = record_name, 1
    else:
        protein, start = slice_bounds
    absolute = offset + start
    return f"{protein}/{absolute}-{absolute + len(residues) - 1}"


def renumber_msa(
    msa: pyhmmer.easel.TextMSA,
    family_name: str,
    indexed_sequences: IndexedSequences,
) -> pyhmmer.easel.TextMSA:
    """Return a copy of `msa` whose rows are named in parent-protein coordinates.

    Rebuilt rather than renamed in place: `MSA.names` is read-only and `.sequences` hands
    back copies, so assigning to a row's name is silently discarded. Rebuilding also drops
    hmmalign's `#=GR PP` and `#=GC PP_cons` annotation, which would otherwise double the
    size of every stored full MSA.
    """
    renumbered = pyhmmer.easel.TextMSA(
        name=family_name.encode(),
        sequences=[
            pyhmmer.easel.TextSequence(
                name=parse_protein_name(name, row, indexed_sequences), sequence=row
            )
            for name, row in zip(msa.names, msa.alignment, strict=True)
        ],
    )
    renumbered.reference = msa.reference
    return renumbered


class FamilyState(Enum):
    RUNNING = auto()
    CONVERGED = auto()
    DISCARDED = auto()
    SUCCESSFUL = auto()


@dataclass
class Family:
    representative: str
    members: list[str]
    state: FamilyState = FamilyState.RUNNING
    seed_msa: pyhmmer.easel.DigitalMSA | None = None
    hmm: pyhmmer.plan7.HMM | None = None
    records: list[Record] = field(default_factory=list)
    qlen: int = 0
    total_checked_sequences: set[str] = field(default_factory=set)
    full_msa: pyhmmer.easel.TextMSA | None = None
    full_msa_num_seqs: int = 0
    discard_reason: str = ""
    discard_value: int | float = 0.0
    # `None` for a recruit-only update, which runs no convergence test; written as empty.
    ever_converged: bool | None = False
    # Set only by `update_families`, whose families start with no cluster to be scored
    # against: the first round's own recruits become that yardstick. `advance` clears it
    # after using it, so only round 1 adopts. `generate_families` never sets it -- its
    # members come from the cluster TSV and must not be overwritten by a round's hits.
    adopt_recruits_as_members: bool = False
    # `finish` computes the membership fraction into a local and may then discard on
    # representative length two statements later, destroying the only record of it. Kept
    # here so a caller reporting on the run can read it afterwards; `discard` does not
    # clear it, because it is a scalar and not what pins memory.
    membership: float | None = None

    def discard(self, reason: str, value: int | float) -> None:
        self.state = FamilyState.DISCARDED
        self.discard_reason = reason
        self.discard_value = value
        self.seed_msa = None
        self.full_msa = None
        self.hmm = None
        self.records = []
        self.total_checked_sequences = set()

    def initialise(
        self, indexed_sequences: IndexedSequences, cpus: int, occupancy_threshold: float
    ) -> None:
        """Build the first seed MSA from the cluster's own members.

        Discards on fewer than two sequences, which `hmmbuild` cannot model and which
        surfaces as `eslEMEM (status code 5)`. The bound is `< 2`, not `<= 2`: raising
        it here would newly discard every two-member cluster, a change to the science
        that the `<= 2` rule after redundancy trimming does not imply.
        """
        self.seed_msa = run_initial_msa(self.members, indexed_sequences, cpus)
        sequence_count = len(self.seed_msa.names) if self.seed_msa is not None else 0
        if sequence_count < 2:
            self.discard("too few sequences before initial hmmbuild", sequence_count)
            return
        # As in later rounds: otherwise a few long members' tails end up in the first model.
        clipped = clip_ends(self.seed_msa.textize(), occupancy_threshold)
        self.seed_msa = clipped.digitize(ALPHABET)

    def advance(
        self, options: argparse.Namespace, indexed_sequences: IndexedSequences, round_number: int
    ) -> None:
        """Consume this round's hits and move the family to its next state.

        Writes nothing. Every side effect is deferred to `emit_family`, because a family
        that converges in round 1 must not record itself before an earlier family that
        is still running in round 3 -- family ids depend on cluster order, not on the
        order in which families finish.

        The seed MSA the family carries out of this method is always the one that built
        the model `finish` and `emit_family` will use. Two branches keep that true:

        * On convergence the seed MSA is left untouched, so it stays the alignment that
          produced the converged model.
        * On `MAX_ROUNDS` the whole re-align/trim tail is skipped. Its only consumer is
          the next round's `hmmbuild`, and there is no next round. Running it anyway --
          as the legacy script did -- left the family carrying a seed one generation
          ahead of its own model, so the exported HMM described an alignment that was
          never searched with, while the full MSA beside it came from the older model.
        """
        filtered_sequences = filter_hits(
            self.records,
            self.qlen,
            False,
            options.recruit_hit_length_percentage,
            options.recruit_evalue_cutoff,
            indexed_sequences,
        )
        if not filtered_sequences:
            self.discard("low complexity model - confounding cluster", 0.0)
            return

        if self.adopt_recruits_as_members:
            # Cleared here, in the block that reads it, so only the first round a family
            # reaches adopts. A later round must be scored against round 1's recruitment,
            # not against its own -- otherwise the membership check compares a model to
            # itself and can never fail.
            self.members = unmask_sequence_names(filtered_sequences)
            self.adopt_recruits_as_members = False

        recruited_names = set(unmask_sequence_names(filtered_sequences))
        new_recruited_sequences = recruited_names - self.total_checked_sequences
        self.total_checked_sequences.update(new_recruited_sequences)
        if not new_recruited_sequences:
            self.state = FamilyState.CONVERGED
            self.ever_converged = True
            return
        if round_number == MAX_ROUNDS:
            return

        aligned = clip_env_ends(
            run_hmmalign(cast(pyhmmer.plan7.HMM, self.hmm), filtered_sequences, options.cpus)
        )
        _, representative_length = msa_stats(aligned)
        reason = check_rep_length(representative_length, options)
        if reason is not None:
            self.discard(*reason)
            return

        trimmed = run_pytrimal_reps(aligned, options.max_seq_identity, options.max_seed_seqs)
        sequence_count = len(trimmed.names)
        if sequence_count <= 2:
            self.discard("too few sequences after redundancy filtering", sequence_count)
            return
        trimmed = clip_ends(trimmed, options.min_column_occupancy)
        self.seed_msa = trimmed.digitize(ALPHABET)

    def finish(self, options: argparse.Namespace, indexed_sequences: IndexedSequences) -> None:
        """Run the exit branch: keep every significant domain, then build the full MSA.

        No new search is performed. The exit branch's model is always the one the last
        round already searched with -- on convergence because that is the round that
        converged, and after `MAX_ROUNDS` because the loop stops before another build --
        so this re-filters the cached records with `exit_flag` instead, at the cost of a
        whole database pass saved per family.
        """
        if self.state not in (FamilyState.RUNNING, FamilyState.CONVERGED):
            return

        filtered_sequences = filter_hits(
            self.records,
            self.qlen,
            True,
            options.recruit_hit_length_percentage,
            options.recruit_evalue_cutoff,
            indexed_sequences,
        )
        if not filtered_sequences:
            self.discard("low complexity model - confounding cluster", 0.0)
            return

        membership = check_seed_membership(self.members, unmask_sequence_names(filtered_sequences))
        self.membership = membership
        if membership < options.discard_min_starting_membership:
            self.discard("few seed sequences remained", membership)
            return

        filtered_sequences = lead_with_representative(
            filtered_sequences, self.qlen, options.recruit_hit_length_percentage
        )
        self.full_msa = run_hmmalign(
            cast(pyhmmer.plan7.HMM, self.hmm), filtered_sequences, options.cpus
        )
        self.full_msa_num_seqs, representative_length = msa_stats(self.full_msa)
        reason = check_rep_length(representative_length, options)
        if reason is not None:
            self.discard(*reason)
            return
        self.state = FamilyState.SUCCESSFUL


def check_rep_length(
    representative_length: int, options: argparse.Namespace
) -> tuple[str, int] | None:
    if representative_length < options.discard_min_rep_length:
        return "family representative length too small", representative_length
    if representative_length > options.discard_max_rep_length:
        return "family representative length too large", representative_length
    return None


@dataclass
class Writers:
    root: Path
    indexed: IndexedSequences
    refined_families: IO[str]
    discarded_clusters: IO[str]
    successful_clusters: IO[str]
    converged_families: IO[str]
    family_metadata: IO[str]
    family_representatives: IO[str]
    # `update_families` only. Its per-family delta row is the point of an update run, so it
    # commits alongside the other shared appends rather than in a pass of its own.
    family_delta: IO[str] | None = None
    write_fasta: bool = False


@contextlib.contextmanager
def deterministic_gzip_text(path: Path) -> Generator[IO[str]]:
    with (
        path.open("wb") as raw,
        gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0) as compressed,
        io.TextIOWrapper(compressed, encoding="utf-8", newline="") as text,
    ):
        yield text


@contextlib.contextmanager
def deterministic_gzip_binary(path: Path) -> Generator[IO[bytes]]:
    with (
        path.open("wb") as raw,
        gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0) as compressed,
    ):
        yield compressed


def write_fasta(path: Path, records: Iterable[tuple[str, str]], width: int) -> None:
    """Write `(name, row)` records as gzipped FASTA, `width` characters per line."""
    with deterministic_gzip_text(path) as handle:
        for name, row in records:
            handle.write(f">{name}\n")
            for start in range(0, len(row), width):
                handle.write(f"{row[start : start + width]}\n")


@contextlib.contextmanager
def family_guard(family: Family, logger: logging.Logger, stage: str) -> Generator[None]:
    """Contain a per-family failure as a discard instead of losing the chunk.

    A chunk is thousands of families and hours of searching, and nothing is written until
    a wave finishes, so an exception raised by one family used to destroy the work of
    every family beside it. A discard is a result the run already knows how to record.

    Only `Exception` is caught: KeyboardInterrupt and SystemExit must still stop the run.
    The traceback goes to the chunk log, because a discard line is a summary and the
    reason a family blew up is a bug report. One line with the reason goes to stderr, which
    is what a workflow manager shows.

    Every stage also logs one progress line with its duration, on every exit path. The
    batch-level lines alone left hours of per-family work between them silent.
    """
    started = time.monotonic()
    try:
        yield
    except ChunkCorrupted:
        raise
    except Exception as error:
        logger.exception("family %s failed during %s", family.representative, stage)
        # The type, as some errors have no text, and in one line.
        reason = " ".join(f"{type(error).__name__}: {error}".split())
        print(f"family {family.representative} failed during {stage}: {reason}", file=sys.stderr)
        # Commas would split the discarded-clusters CSV; `stage` is caller-supplied text.
        family.discard(f"{INTERNAL_ERROR_PREFIX}{stage}".replace(",", " "), 0.0)
    finally:
        logger.info(
            "family=%s stage=%s state=%s took=%.1fs",
            family.representative,
            stage,
            family.state.name,
            time.monotonic() - started,
        )


def write_delta(writers: Writers, delta_row: str | None) -> None:
    """Append one `update_families` delta row, if this run is producing them."""
    if delta_row is not None and writers.family_delta is not None:
        writers.family_delta.write(delta_row)


def emit_family(
    family: Family,
    success_count: int,
    chunk: str,
    writers: Writers,
    *,
    family_name: str | None = None,
    delta_row: str | None = None,
) -> int:
    """Write a finished family's artifacts and return the new successful-family count.

    Must be called once per family, in cluster-file order: `provisional_id` is derived
    from how many families succeeded before this one.

    The model written is `family.hmm`, the one that found the members. A second build
    from the same seed could differ from it, even with the same match columns.

    The two keyword arguments exist for `update_families`, which refreshes families that
    already have names. Each defaults to exactly what this function did before
    they existed, so `generate_families` is unaffected:

    * `family_name` overrides the rank-derived `<chunk>_<n>`. An updated family keeps the
      name its model already carries.
    * `delta_row` is a preformatted line for `writers.family_delta`, committed on both
      exit paths beside the other shared appends.

    A family may arrive with no seed MSA at all -- a recruit-only update never builds one,
    because a seed cannot be recovered from an HMM. The `rf/` and `seed_msa/` artifacts
    are then simply not written, and the caller keeps the originals they still describe.

    With `writers.write_fasta` the rows of each alignment are also written as FASTA: aligned
    in `seed_msa_fasta/` and `full_msa_fasta/`, and those of the full MSA without gaps in
    `members/`. Letters are upper case and every gap is `-`.

    Only successful families are written to `converged_families`; discarded families
    never receive an id or appear in that file.

    Every family leaves here as exactly one of discarded or generated, never both and
    never neither, because `family_guard` in `main` turns a containable failure here into
    a discard and re-emits. Two things keep that true:

    * Write order. Everything that can raise -- the renumbering, the row-count check,
      and the per-family files, each its own `open`/`write`/`close` -- happens before
      the first append to a shared per-chunk handle. A failure after that boundary raises
      `ChunkCorrupted`, because a discard could put the representative on both sides.
    * Rollback. A failure part-way through the per-family files unlinks the ones already
      written. If an unlink fails, `ChunkCorrupted` prevents the orphaned artifacts from
      being labelled as coherent discarded output.

    Convergence is a property of a generated family, not a third outcome: `ever_converged`
    is read only on the success path, and a family that converged and then failed a check
    in `finish` is discarded like any other.

    Deliberately not buffered into row lists first. The row loop only formats strings
    onto already-open handles, so a buffer would guard nothing (a `writelines` can flush
    and fail mid-list just the same) while holding a per-member allocation for the
    largest family in the batch.
    """
    provisional_id = success_count + 1
    if family_name is None:
        family_name = f"{chunk}_{provisional_id}"

    if family.state is FamilyState.DISCARDED:
        # Under the same `ChunkCorrupted` boundary as the success path below. This append
        # was left out of the hardening that gave the success path one, so a failure here
        # was contained by `family_guard` and re-emitted -- which calls this function
        # again and appends the row a second time. A partial first write followed by a
        # successful retry duplicated it.
        try:
            # Representatives come from the input FASTA, which reserves no alphabet, so a
            # comma or quote in a name has to be quoted rather than interpolated. With the
            # default `QUOTE_MINIMAL` a name needing neither is written exactly as before.
            csv.writer(writers.discarded_clusters, lineterminator="\n").writerow(
                (family.representative, family.discard_reason, family.discard_value)
            )
            write_delta(writers, delta_row)
        except Exception as error:
            raise ChunkCorrupted(
                f"discard commit failed for family {family.representative}"
            ) from error
        return success_count

    seed_msa = family.seed_msa
    full_msa = cast(pyhmmer.easel.TextMSA, family.full_msa)
    final_hmm = cast(pyhmmer.plan7.HMM, family.hmm)
    final_hmm.name = family_name
    # Builder stamps DATE from the wall clock and COM from sys.argv. Both are serialised
    # into the HMM, and DATE is formatted through the locale. Dropping them is what makes
    # the file byte-reproducible; the family name survives as NAME.
    final_hmm.creation_time = None
    final_hmm.command_line = None

    indexed = cast(IndexedSequences, writers.indexed)
    renumbered_seed = None
    if seed_msa is not None:
        if seed_msa.reference is None:
            raise ValueError("successful seed MSA has no RF reference annotation")
        renumbered_seed = renumber_msa(seed_msa.textize(), family_name, indexed)
    renumbered_full = renumber_msa(full_msa, family_name, indexed)
    seed_msa_size = "" if renumbered_seed is None else len(renumbered_seed.names)
    # Checked here rather than left to the row loop's `zip(strict=True)`: that loop runs
    # after the shared handles have been appended to, so a raise there would put this
    # representative in `successful` and then, through the re-emit, in `discarded` too.
    if len(renumbered_full.names) != len(renumbered_full.alignment):
        raise ValueError("renumbered full MSA has mismatched names and rows")

    # A part-written family is neither generated nor discarded: the discard row the
    # re-emit writes would be contradicted by the artifacts left on disk beside it. They
    # are usually overwritten, because a discard does not consume `provisional_id` and
    # the next successful family reuses the name -- but nothing overwrites them when no
    # later family in the chunk succeeds. Unlinking on the way out removes the case.
    written: list[Path] = []
    try:
        if seed_msa is not None:
            rf_path = writers.root / "rf" / f"{family_name}.txt"
            written.append(rf_path)
            rf_path.write_text(cast(str, seed_msa.reference), encoding="utf-8")

        hmm_path = writers.root / "hmm" / f"{family_name}.hmm.gz"
        written.append(hmm_path)
        with deterministic_gzip_binary(hmm_path) as handle:
            final_hmm.write(handle)

        alignments = [("full_msa", renumbered_full)]
        if renumbered_seed is not None:
            alignments.insert(0, ("seed_msa", renumbered_seed))
        for directory, msa in alignments:
            path = writers.root / directory / f"{family_name}.sto.gz"
            # Recorded before the write, so a file that failed half-created is removed.
            written.append(path)
            with deterministic_gzip_binary(path) as handle:
                msa.write(handle, format="pfam")
            if writers.write_fasta:
                path = writers.root / f"{directory}_fasta" / f"{family_name}.fas.gz"
                written.append(path)
                # Same line widths as HH-suite's reformat.pl and, below, SeqKit.
                rows = (re.sub(r"[.~]", "-", row).upper() for row in msa.alignment)
                write_fasta(path, zip(msa.names, rows, strict=True), 100)
        if writers.write_fasta:
            path = writers.root / "members" / f"{family_name}.faa.gz"
            written.append(path)
            rows = (re.sub(r"[.\-~]", "", row).upper() for row in renumbered_full.alignment)
            write_fasta(path, zip(renumbered_full.names, rows, strict=True), 60)
    except Exception as error:
        rollback_failures = []
        for path in written:
            try:
                path.unlink(missing_ok=True)
            except OSError:
                rollback_failures.append(path)
        if rollback_failures:
            failed = ", ".join(map(str, rollback_failures))
            raise ChunkCorrupted(f"failed to remove rolled-back artifacts: {failed}") from error
        raise

    try:
        if family.ever_converged:
            writers.converged_families.write(f"{family_name}\n")
        writers.successful_clusters.write(f"{family.representative}\n")
        # `names` are `str`: this MSA was built by `renumber_msa` out of `TextSequence`s. Only
        # pytrimal hands back `bytes`, and that is decoded in `pytrimal_to_pyhmmer`.
        for row_number, (sequence_name, row) in enumerate(
            zip(renumbered_full.names, renumbered_full.alignment, strict=True)
        ):
            writers.refined_families.write(f"{family_name}\t{sequence_name}\n")
            if row_number == 0:
                # Row 0 is the representative: `finish` put it there.
                residues = re.sub(r"[.\-~]", "", row).upper()
                # Literal slashes belong to the protein. Only a suffix spanning this
                # emitted row is a coordinate range; use the same rule as FASTA input.
                bounds = split_slice_name(sequence_name, len(residues))
                protein, region = sequence_name, "-"
                if bounds is not None:
                    protein, start = bounds
                    region = f"{start}-{start + len(residues) - 1}"
                # The column is quoted unconditionally, which already survives a comma; an
                # embedded quote still has to be doubled or it closes the field early and
                # `csv` silently hands back a different identity. Kept as an f-string rather
                # than a `csv.writer` row so the always-quoted convention holds: under
                # `QUOTE_MINIMAL` every ordinary name would lose its quotes.
                quoted_protein = protein.replace('"', '""')
                converged = "" if family.ever_converged is None else family.ever_converged
                writers.family_metadata.write(
                    f"{family_name},{converged},{seed_msa_size},{family.full_msa_num_seqs},"
                    f'"{quoted_protein}",{region},{len(residues)},{final_hmm.M},'
                    f"{residues},{final_hmm.consensus}\n"
                )
                writers.family_representatives.write(
                    f">{sequence_name}\t{family_name}\n{residues}\n"
                )
        write_delta(writers, delta_row)
    except Exception as error:
        raise ChunkCorrupted(
            f"shared output commit failed for family {family.representative}"
        ) from error
    return success_count + 1


def load_clusters(path: str | os.PathLike[str]) -> dict[str, list[str]]:
    clusters: dict[str, list[str]] = {}
    with Path(path).open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 2 or not all(fields):
                raise ValueError(
                    f"cluster TSV row {line_number} must contain exactly two non-empty fields"
                )
            representative, member = fields
            clusters.setdefault(representative, []).append(member)
    # A repeated row would give the first alignment the same name twice.
    return {name: list(dict.fromkeys(members)) for name, members in clusters.items()}


def parse_args(args: SequenceCollection[str] | None = None) -> argparse.Namespace:
    # prog is spelled out because this parser is reached through the `mgnifam`
    # dispatcher, which would otherwise leave argv[0] in the usage line.
    parser = argparse.ArgumentParser(
        prog="mgnifam generate_families",
        description="Build protein families from a chunk of sequence clusters.",
    )
    # Only the two inputs are required; every threshold defaults to the value the README
    # documents, so `--help` doubles as the reference for what a plain run does.
    parser.add_argument("-c", "--clusters_chunk", required=True)
    parser.add_argument("-f", "--fasta_file", required=True)
    parser.add_argument("-p", "--cpus", type=int, default=8)
    parser.add_argument("-n", "--chunk_id", default="1")
    parser.add_argument("--discard_min_rep_length", type=int, default=75)
    parser.add_argument("--discard_max_rep_length", type=int, default=2000)
    parser.add_argument("--discard_min_starting_membership", type=float, default=0.9)
    parser.add_argument("--max_seq_identity", type=float, default=0.8)
    parser.add_argument("--max_seed_seqs", type=int, default=2000)
    parser.add_argument("--min_column_occupancy", type=float, default=0.5)
    parser.add_argument("--recruit_evalue_cutoff", type=float, default=0.001)
    parser.add_argument("--recruit_hit_length_percentage", type=float, default=0.9)
    parser.add_argument("--fasta_index")
    parser.add_argument("--output_dir", type=Path, default=Path("output"))
    parser.add_argument("--batch_size", type=int, default=0)
    parser.add_argument("--prefetch_targets", action="store_true")
    parser.add_argument(
        "--write_fasta",
        action="store_true",
        help="also write each family's alignments and members as gzipped FASTA",
    )
    return parser.parse_args(args)


def is_gzipped(path: Path) -> bool:
    with path.open("rb") as handle:
        return handle.read(2) == b"\x1f\x8b"


def validate_inputs(options: argparse.Namespace) -> dict[str, list[str]]:
    if CHUNK_PATTERN.fullmatch(options.chunk_id) is None:
        raise ValueError("chunk_id must match [A-Za-z0-9._-]+")
    fasta = Path(options.fasta_file)
    if not fasta.is_file():
        raise ValueError("fasta_file must be an existing file")
    if is_gzipped(fasta):
        raise ValueError("fasta_file must be uncompressed; SSI cannot seek in gzip streams")
    if not Path(options.clusters_chunk).is_file():
        raise ValueError("clusters_chunk must be an existing file")
    # Checked here, not in `resolve_index`, because an explicit index is never built: a
    # typo used to be absorbed as a silent rebuild under whatever path was misspelled.
    if options.fasta_index and not Path(options.fasta_index).is_file():
        raise ValueError("fasta_index must be an existing file; a supplied index is never built")
    if options.cpus < 1:
        raise ValueError("cpus must be at least 1")
    if options.batch_size < 0:
        raise ValueError("batch_size must be non-negative (0 selects 2 * cpus)")
    if options.batch_size and options.batch_size < options.cpus:
        raise ValueError("batch_size must be at least cpus")
    for name in (
        "discard_min_starting_membership",
        "max_seq_identity",
        "min_column_occupancy",
        "recruit_hit_length_percentage",
    ):
        if not 0 <= getattr(options, name) <= 1:
            raise ValueError(f"{name} must be in [0, 1]")
    # Written as a comparison chain so NaN fails it too. Infinity would also reach the stats
    # file as a non-standard JSON token.
    if not 0 < options.recruit_evalue_cutoff < math.inf:
        raise ValueError("recruit_evalue_cutoff must be positive and finite")
    if options.max_seed_seqs < 1:
        raise ValueError("max_seed_seqs must be at least 1")
    if options.discard_min_rep_length < 1 or options.discard_max_rep_length < 1:
        raise ValueError("representative length bounds must be at least 1")
    if options.discard_min_rep_length > options.discard_max_rep_length:
        raise ValueError("minimum representative length cannot exceed maximum")
    return load_clusters(options.clusters_chunk)


def chunk_artifacts(root: Path, chunk: str) -> list[Path]:
    """Return the per-family files under `root` that belong to exactly this chunk."""
    # Number and ending are both exact: a looser pattern for chunk "a" would also match
    # "a_b_1.hmm.gz" of chunk "a_b", or "a_1.2_1.hmm.gz" of chunk "a_1.2".
    return [
        path
        for directory, suffix in ARTIFACT_SUFFIXES.items()
        for path in (root / directory).glob(f"*{suffix}")
        if path.is_file() and re.fullmatch(rf"{re.escape(chunk)}_\d+{re.escape(suffix)}", path.name)
    ]


def validate_output_paths(options: argparse.Namespace) -> None:
    """Reject destinations that alias an input, before anything is written or deleted."""
    root = options.output_dir
    # An artifact that aliases an input exists already, so listing the disk covers them all.
    destinations = [root / f"{options.chunk_id}{suffix}" for suffix in CHUNK_SUFFIXES]
    destinations.extend(chunk_artifacts(root, options.chunk_id))
    inputs = [Path(options.clusters_chunk), Path(options.fasta_file)]
    if options.fasta_index:
        inputs.append(Path(options.fasta_index))
    else:
        destinations.append(root / f"{Path(options.fasta_file).name}.ssi")
    reject_input_aliases(destinations, inputs)


def prepare_output_directories(root: Path, chunk: str, write_fasta: bool) -> None:
    """Create the output tree and clear this chunk's per-family artifacts.

    Without the clearing step, a rerun that produces fewer families leaves the surplus
    behind and the directory mixes two runs.

    The stats file goes first: it marks a completed run, and from here on the directory
    no longer holds one.
    """
    (root / f"{chunk}_mgnifam_stats.json").unlink(missing_ok=True)
    for directory in FAMILY_DIRECTORIES + (FASTA_DIRECTORIES if write_fasta else ()):
        (root / directory).mkdir(parents=True, exist_ok=True)
    for path in chunk_artifacts(root, chunk):
        path.unlink()


def reject_input_aliases(destinations: Iterable[Path], inputs: SequenceCollection[Path]) -> None:
    """Raise if a destination is one of the inputs, also through a symlink or hard link."""
    resolved_inputs = {p.resolve() for p in inputs}
    input_inodes = {(p.stat().st_dev, p.stat().st_ino) for p in inputs}
    for path in destinations:
        if path.resolve() in resolved_inputs or (
            path.exists() and (path.stat().st_dev, path.stat().st_ino) in input_inodes
        ):
            raise ValueError(f"output path {path} overlaps an input file")


def histogram(values: Iterable[str]) -> dict[str, int]:
    """Count CSV field values, keyed by the value exactly as written, in numeric order."""
    counts = Counter(values)
    return {value: counts[value] for value in sorted(counts, key=float)}


def metadata_histograms(path: Path) -> dict[str, dict[str, int]]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    return {
        # Empty for a recruit-only update, which builds no seed: left out, not counted as 0.
        "seed_msa_size": histogram(row["seed_msa_size"] for row in rows if row["seed_msa_size"]),
        "full_msa_size": histogram(row["full_msa_size"] for row in rows),
        "model_length": histogram(row["consensus_length"] for row in rows),
        "representative_length": histogram(row["rep_length"] for row in rows),
    }


def stats_header(
    command: str, options: argparse.Namespace, crashed: int, parameters: Iterable[str]
) -> dict[str, object]:
    # `tool` leads so a MultiQC search pattern can match it within the first lines.
    return {
        "tool": "mgnifam",
        "schema_version": STATS_SCHEMA_VERSION,
        "version": __version__,
        "command": command,
        "chunk_id": options.chunk_id,
        "exit_status": EXIT_CRASHED_FAMILIES if crashed else 0,
        "parameters": {name: getattr(options, name) for name in parameters},
    }


def generate_stats(
    root: Path,
    options: argparse.Namespace,
    crashed: int,
    missing_count: int,
    families_with_missing: int,
) -> dict[str, object]:
    """Summarise a completed chunk by reading its own aggregates back.

    Read back rather than counted in the loop, so the summary cannot disagree with the
    CSVs, and so nothing new crosses the containment boundaries in `emit_family`. The
    missing members are the exception: no CSV records them.
    """
    chunk = options.chunk_id
    with (root / f"{chunk}_metadata.csv").open(newline="", encoding="utf-8") as handle:
        converged = [row["converged"] == "True" for row in csv.DictReader(handle)]
    with (root / f"{chunk}_discarded.csv").open(newline="", encoding="utf-8") as handle:
        reasons = Counter(row["reason"] for row in csv.DictReader(handle))
    discarded = sum(reasons.values())
    payload = stats_header("generate_families", options, crashed, STATS_PARAMETERS)
    payload["families"] = {
        "input": len(converged) + discarded,
        "successful": len(converged),
        "discarded": discarded,
        "converged": sum(converged),
        "crashed": crashed,
        "missing_members": missing_count,
        "with_missing_members": families_with_missing,
    }
    payload["discard_reasons"] = dict(sorted(reasons.items()))
    payload["histograms"] = metadata_histograms(root / f"{chunk}_metadata.csv")
    return payload


def write_stats(path: Path, payload: Mapping[str, object]) -> None:
    """Commit the stats file atomically, or leave none at all.

    Its presence is the signal that the directory holds a completed run, so a partial file
    must never appear under the final name. The temporary file is opened exclusively (`"x"`)
    under a random name, so it cannot alias an input. It is created through the umask like
    every other output; `mkstemp` would force mode 0600 onto the final file.
    """
    temporary = path.with_name(f"{path.name}.{secrets.token_hex(8)}.tmp")
    created = False
    try:
        with temporary.open("x", encoding="utf-8") as handle:
            created = True
            handle.write(json.dumps(payload, indent=2, allow_nan=False) + "\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    except Exception as error:
        # Best effort, and never allowed to replace the error that matters.
        if created:
            with contextlib.suppress(OSError):
                temporary.unlink(missing_ok=True)
        raise ChunkCorrupted(f"stats commit failed for {path.name}") from error


def configure_logger(path: Path) -> logging.Logger:
    """Return a private logger writing to `path`, distinct from every earlier one.

    The serial matters because `logging` caches by name and the tests call `main()` many
    times in one process. Previously that slot held `id(path)` -- of a temporary, whose
    address CPython is free to hand to the next `Path`, which would silently return an
    already-configured logger and append a second handler to it.
    """
    logger = logging.getLogger(f"mgnifam.generate_families.{path.stem}.{next(_logger_serial)}")
    logger.setLevel(logging.INFO)
    logger.propagate = False
    handler = logging.FileHandler(path, mode="w", encoding="utf-8")
    handler.setFormatter(logging.Formatter("%(asctime)s - %(levelname)s - %(message)s"))
    logger.addHandler(handler)
    return logger


def resolve_index(options: argparse.Namespace, root: Path) -> Path:
    """Return the SSI index path, building one under `root` only if none was supplied.

    An explicit `--fasta_index` is used exactly as given and never rebuilt. It belongs to
    whoever built it, and the flag exists so that many concurrent chunk processes can
    share one index instead of each building its own. Treating it as a cache this
    function owns has two failure modes, neither of them the caller's fault:

    - The mtime test is not a reliable staleness signal for a path this process did not
      create. `Path.stat()` follows symlinks, so for a linked index it reports the
      *target's* timestamp, and a caller is free to link the FASTA and the index from
      unrelated places whose relative order says nothing about whether one describes the
      other. Copying, restoring from a backup or archive, or rebuilding the FASTA from
      identical bytes all reorder the two. The index then looks stale, and every
      concurrent chunk re-indexes the whole database at once -- the exact cost
      `--fasta_index` exists to avoid.
    - An index kept somewhere the process cannot write -- a shared reference directory,
      a read-only mount -- cannot be rebuilt at all: `build_ssi_index` creates its
      scratch directory beside the destination, so the run dies with a `PermissionError`
      out of `mkdtemp` rather than a message.

    A supplied index that does not match the FASTA is not silently tolerated -- it
    surfaces at the first fetch as `IndexMismatchError` or `KeyError`, which is a better
    outcome than an unrequested multi-hour rebuild.

    The default path under `--output_dir` is still built and refreshed automatically:
    nothing else owns it, so this function can.
    """
    if options.fasta_index:
        return Path(options.fasta_index)
    fasta = Path(options.fasta_file)
    index = root / f"{fasta.name}.ssi"
    if not index.exists() or index.stat().st_mtime_ns < fasta.stat().st_mtime_ns:
        build_ssi_index(fasta, index)
    return index


def main(args: SequenceCollection[str] | None = None) -> None:
    options = parse_args(args)
    clusters = validate_inputs(options)
    if options.batch_size == 0:
        options.batch_size = 2 * options.cpus

    root = options.output_dir
    stats_path = root / f"{options.chunk_id}_mgnifam_stats.json"
    validate_output_paths(options)
    prepare_output_directories(root, options.chunk_id, options.write_fasta)
    index_path = resolve_index(options, root)
    logger = configure_logger(root / f"{options.chunk_id}.log")

    started = time.monotonic()
    total_batches = -(-len(clusters) // options.batch_size)
    logger.info(
        "start clusters=%d batches=%d batch_size=%d cpus=%d prefetch=%s index=%s",
        len(clusters),
        total_batches,
        options.batch_size,
        options.cpus,
        options.prefetch_targets,
        index_path,
    )

    try:
        with contextlib.ExitStack() as stack:
            index_reader = stack.enter_context(pyhmmer.easel.SSIReader(index_path))
            indexed_file = stack.enter_context(
                pyhmmer.easel.SequenceFile(options.fasta_file, digital=False, index=index_reader)
            )
            indexed_sequences = IndexedSequences(indexed_file)
            target_file = stack.enter_context(
                pyhmmer.easel.SequenceFile(options.fasta_file, digital=True, alphabet=ALPHABET)
            )
            targets = target_file.read_block() if options.prefetch_targets else target_file

            writers = Writers(
                root=root,
                indexed=indexed_sequences,
                refined_families=stack.enter_context(
                    (root / f"{options.chunk_id}_families.tsv").open("w")
                ),
                discarded_clusters=stack.enter_context(
                    (root / f"{options.chunk_id}_discarded.csv").open("w")
                ),
                successful_clusters=stack.enter_context(
                    (root / f"{options.chunk_id}_successful.txt").open("w")
                ),
                converged_families=stack.enter_context(
                    (root / f"{options.chunk_id}_converged.txt").open("w")
                ),
                family_metadata=stack.enter_context(
                    (root / f"{options.chunk_id}_metadata.csv").open("w")
                ),
                family_representatives=stack.enter_context(
                    deterministic_gzip_text(root / f"{options.chunk_id}_reps.fasta.gz")
                ),
                write_fasta=options.write_fasta,
            )
            # Written here rather than in `emit_family`, which runs per family: a chunk
            # that produces no families at all still gets a readable, parseable CSV.
            writers.family_metadata.write(METADATA_HEADER)
            writers.discarded_clusters.write(DISCARDED_HEADER)
            success_count = 0
            processed = 0
            crashed = 0
            missing_count = 0
            families_with_missing = 0
            for batch_number, batch in enumerate(
                # strict=False: the last wave is short whenever the cluster count is not a
                # multiple of the batch size, which is the normal case, not an error.
                itertools.batched(clusters.items(), options.batch_size, strict=False),
                1,
            ):
                active = [Family(representative, members) for representative, members in batch]
                for family in active:
                    with family_guard(family, logger, "initialisation"):
                        missing = missing_members(family.members, indexed_sequences)
                        if missing:
                            missing_count += len(missing)
                            families_with_missing += 1
                            logger.warning(
                                "family %s: %d of %d members not in the FASTA (%s%s)",
                                family.representative,
                                len(missing),
                                len(family.members),
                                ", ".join(missing[:3]),
                                ", ..." if len(missing) > 3 else "",
                            )
                        family.initialise(
                            indexed_sequences, options.cpus, options.min_column_occupancy
                        )

                for round_number in range(1, MAX_ROUNDS + 1):
                    running = [family for family in active if family.state is FamilyState.RUNNING]
                    if not running:
                        break
                    # Built one at a time rather than as a comprehension so a single bad
                    # seed becomes that family's discard instead of the batch's death. The
                    # placeholder name is not affected by a gap in the numbering: it is
                    # overwritten in `emit_family` and never reaches the model.
                    pending: list[tuple[Family, pyhmmer.plan7.HMM]] = []
                    for index, family in enumerate(running):
                        with family_guard(family, logger, f"round {round_number} model build"):
                            pending.append(
                                (
                                    family,
                                    run_hmmbuild(
                                        cast(pyhmmer.easel.DigitalMSA, family.seed_msa),
                                        f"pending_{batch_number}_{round_number}_{index}",
                                    ),
                                )
                            )
                    if not pending:
                        continue
                    searching = [family for family, _ in pending]
                    hmms = [hmm for _, hmm in pending]
                    with search(
                        hmms,
                        targets,
                        cpus=options.cpus,
                        evalue=options.recruit_evalue_cutoff,
                        logger=logger,
                        batch_number=batch_number,
                        round_number=round_number,
                    ) as searched:
                        for family, hmm, hits in zip(searching, hmms, searched, strict=True):
                            with family_guard(family, logger, f"round {round_number}"):
                                family.hmm = hmm
                                family.qlen = hits.query.M
                                family.records = extract_records(hits)
                                family.advance(options, indexed_sequences, round_number)
                    # One round is one pass over the whole database, so this is the line
                    # that tells a long run it is moving at all.
                    logger.info(
                        "batch=%d/%d round=%d searched=%d still_running=%d converged=%d "
                        "discarded=%d elapsed=%.1fs",
                        batch_number,
                        total_batches,
                        round_number,
                        len(searching),
                        sum(1 for f in active if f.state is FamilyState.RUNNING),
                        sum(1 for f in active if f.state is FamilyState.CONVERGED),
                        sum(1 for f in active if f.state is FamilyState.DISCARDED),
                        time.monotonic() - started,
                    )

                for family in active:
                    with family_guard(family, logger, "the exit branch"):
                        family.finish(options, indexed_sequences)
                for family in active:
                    emitted = False
                    with family_guard(family, logger, "artifact writing"):
                        success_count = emit_family(
                            family, success_count, options.chunk_id, writers
                        )
                        emitted = True
                    if not emitted:
                        # The guard made the failure a discard, and a discard is a result:
                        # emit it. This stays outside the guard because a dead output sink
                        # cannot record its own failure and must exit 1 rather than claim
                        # coherent output.
                        emit_family(family, success_count, options.chunk_id, writers)
                indexed_sequences.clear()
                processed += len(active)
                crashed += sum(
                    1
                    for family in active
                    if family.discard_reason.startswith(INTERNAL_ERROR_PREFIX)
                )
                # Logged after the emit loop, so everything it counts is already on disk.
                logger.info(
                    "batch=%d/%d written clusters=%d/%d successful=%d discarded=%d elapsed=%.1fs",
                    batch_number,
                    total_batches,
                    processed,
                    len(clusters),
                    success_count,
                    processed - success_count,
                    time.monotonic() - started,
                )
        logger.info(
            "DONE. clusters=%d successful=%d discarded=%d crashed=%d elapsed=%.1fs",
            processed,
            success_count,
            processed - success_count,
            crashed,
            time.monotonic() - started,
        )
        # Last, and only on the completed path: its presence means the output is consumable.
        write_stats(
            stats_path,
            generate_stats(root, options, crashed, missing_count, families_with_missing),
        )
        if crashed:
            raise SystemExit(EXIT_CRASHED_FAMILIES)
    except ChunkCorrupted as error:
        logger.exception("chunk output is corrupted and must not be consumed")
        print(
            f"chunk output is corrupted and must not be consumed: {error}: {error.__cause__}",
            file=sys.stderr,
        )
        raise SystemExit(1) from None
    finally:
        for handler in logger.handlers:
            handler.close()
        logger.handlers.clear()


if __name__ == "__main__":
    main()
