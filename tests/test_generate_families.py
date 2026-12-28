"""Verification suite for the family-generation port.

The end-to-end tests run against the real 50,000-sequence fixtures rather than toy
data, because several of the properties under test -- the reporting threshold, hit
ordering, envelope clipping -- only appear on a database large enough to produce
marginal hits.

Four tests exist precisely because an end-to-end run cannot observe what they check:
`test_unreported_hit_is_not_recruited_and_prefetch_matches`,
`test_index_mismatch_guard_and_optimized_python`, and
`test_extracted_records_do_not_retain_pyhmmer_results`, and
`test_extract_records_puts_top_scoring_domain_first`. Each guards an invariant whose
violation leaves the final artifacts looking correct. Read their docstrings before
deleting them as redundant.
"""

import argparse
import ast
import contextlib
import csv
import gc
import gzip
import io
import json
import logging
import os
import platform
import random
import re
import shutil
import subprocess
import sys
import tracemalloc
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

import pyfamsa
import pyhmmer
import pytest

from mgnifam import __version__, cli, compute_clans
from mgnifam import generate_families as gf


def cli_args(
    clusters: Path,
    fasta: Path,
    *,
    cpus: int = 1,
    chunk: str = "chunk",
    batch_size: int = 0,
    fasta_index: Path | None = None,
    prefetch: bool = False,
) -> list[str]:
    arguments = [
        "--clusters_chunk",
        str(clusters),
        "--fasta_file",
        str(fasta),
        "--cpus",
        str(cpus),
        "--chunk_id",
        chunk,
        "--discard_min_rep_length",
        "100",
        "--discard_max_rep_length",
        "2000",
        "--discard_min_starting_membership",
        "0.9",
        "--max_seq_identity",
        "0.8",
        "--max_seed_seqs",
        "2000",
        "--min_column_occupancy",
        "0.5",
        "--recruit_evalue_cutoff",
        "0.001",
        "--recruit_hit_length_percentage",
        "0.9",
        "--batch_size",
        str(batch_size),
    ]
    if fasta_index is not None:
        arguments.extend(["--fasta_index", str(fasta_index)])
    if prefetch:
        arguments.append("--prefetch_targets")
    return arguments


def run_pipeline(directory: Path, arguments: list[str]) -> Path:
    directory.mkdir(parents=True, exist_ok=True)
    with contextlib.chdir(directory):
        gf.main(arguments)
    return directory / "output"


def csv_rows(path: Path, header: str) -> list[str]:
    """Return a per-chunk CSV's data rows, asserting its header line first.

    Every reader of `_metadata.csv` and `_discarded.csv` goes through here, so the header
    is checked wherever those files are checked rather than in one test of its own.
    """
    lines = path.read_text().splitlines()
    assert lines[0] == header.rstrip("\n")
    return lines[1:]


def scientific_artifacts(directory: Path) -> dict[str, bytes]:
    artifacts = {}
    for path in sorted(directory.glob("**/*")):
        # Logs carry timestamps and the SSI index is an input cache: neither is a result.
        if not path.is_file() or path.suffix in (".log", ".ssi"):
            continue
        artifacts[str(path.relative_to(directory))] = path.read_bytes()
    return artifacts


@pytest.fixture(scope="session")
def shared_index(tmp_path_factory: pytest.TempPathFactory, small_fasta: Path) -> Path:
    index = tmp_path_factory.mktemp("ssi") / "small.ssi"
    gf.build_ssi_index(small_fasta, index)
    return index


@pytest.fixture(scope="session")
def baseline_output(
    tmp_path_factory: pytest.TempPathFactory,
    fixture_directory: Path,
    small_fasta: Path,
    shared_index: Path,
) -> Path:
    output = tmp_path_factory.mktemp("baseline")
    return run_pipeline(
        output,
        cli_args(
            fixture_directory / "clustering.tsv",
            small_fasta,
            fasta_index=shared_index,
        ),
    )


@pytest.fixture(scope="session")
def v2_output(
    tmp_path_factory: pytest.TempPathFactory,
    fixture_directory: Path,
    v2_fasta: Path,
) -> Path:
    return run_pipeline(
        tmp_path_factory.mktemp("v2-full-tsv"),
        cli_args(
            fixture_directory / "mgnifams_v2.tsv",
            v2_fasta,
            cpus=2,
            chunk="v2",
        ),
    )


@pytest.mark.filterwarnings(
    "ignore:Exception ignored in.*SSIWriter:pytest.PytestUnraisableExceptionWarning"
)
def test_build_ssi_index_round_trip_and_errors(tmp_path: Path, small_fasta: Path) -> None:
    assert isinstance(pyhmmer.easel.SequenceFile._FORMATS["fasta"], int)
    index = tmp_path / "small.ssi"
    gf.build_ssi_index(small_fasta, index)

    with pyhmmer.easel.SequenceFile(small_fasta, digital=False) as source:
        expected = {sequence.name: sequence.sequence for sequence in source}
    with (
        pyhmmer.easel.SSIReader(index) as reader,
        pyhmmer.easel.SequenceFile(small_fasta, digital=False, index=reader) as indexed,
    ):
        observed = {
            name: gf.fetch_indexed_sequence(indexed.indexed, name).sequence for name in expected
        }
        assert observed == expected
        with pytest.raises(KeyError):
            gf.fetch_indexed_sequence(indexed.indexed, "missing")

    duplicate_fasta = tmp_path / "duplicate.fa"
    duplicate_fasta.write_text(">same\nAAAA\n>same\nCCCC\n")
    before = set(tmp_path.iterdir())
    with pytest.raises(gf.DuplicateSequenceName, match="unique"):
        gf.build_ssi_index(duplicate_fasta, tmp_path / "duplicate.ssi")
    assert set(tmp_path.iterdir()) == before


def test_nameless_fasta_header_is_rejected_with_a_message(tmp_path: Path) -> None:
    """A bare `>` line must fail like every other malformed input, not with a traceback.

    `split(maxsplit=1)[0]` raised `IndexError` on the empty header, which is the one
    input shape that reached the user as a stack trace rather than a sentence. The byte
    offset is in the message because a nameless record has nothing else to identify it.
    """
    nameless = tmp_path / "nameless.fa"
    nameless.write_text(">first\nAAAA\n>\nCCCC\n")
    before = set(tmp_path.iterdir())
    with pytest.raises(ValueError, match=r"byte offset 12 has no sequence name"):
        gf.build_ssi_index(nameless, tmp_path / "nameless.ssi")
    assert set(tmp_path.iterdir()) == before

    # A header carrying a description still takes its name from the first field.
    described = tmp_path / "described.fa"
    described.write_text(">acc desc with spaces\nAAAA\n")
    gf.build_ssi_index(described, tmp_path / "described.ssi")
    with (
        pyhmmer.easel.SSIReader(tmp_path / "described.ssi") as reader,
        pyhmmer.easel.SequenceFile(described, digital=False, index=reader) as indexed,
    ):
        assert gf.fetch_indexed_sequence(indexed.indexed, "acc").sequence == "AAAA"


def test_index_mismatch_guard_and_optimized_python(tmp_path: Path) -> None:
    wrong = pyhmmer.easel.TextSequence(name="wrong", sequence="AAAA")
    with pytest.raises(gf.IndexMismatchError):
        gf.fetch_indexed_sequence({"wanted": wrong}, "wanted")

    code = """
from pyhmmer.easel import TextSequence
from mgnifam.generate_families import IndexMismatchError, fetch_indexed_sequence
try:
    fetch_indexed_sequence({'wanted': TextSequence(name='wrong', sequence='AAAA')}, 'wanted')
except IndexMismatchError:
    raise SystemExit(0)
raise SystemExit(1)
"""
    result = subprocess.run(
        [sys.executable, "-O", "-c", code],
        cwd=tmp_path,
        check=False,
    )
    assert result.returncode == 0


def test_supplied_fasta_index_is_used_as_given_and_never_rebuilt(
    tmp_path: Path, fixture_directory: Path, small_fasta: Path
) -> None:
    """`--fasta_index` belongs to whoever built it, and is not a cache this tool owns.

    `resolve_index` used to rebuild any index whose mtime predated its FASTA's. That is
    not a staleness signal for a path this process did not create: copying, restoring
    from an archive, or rebuilding the FASTA from identical bytes all reorder the two
    without invalidating anything, and `Path.stat()` follows symlinks, so a linked index
    reports its target's timestamp rather than the link's. Every concurrent chunk sharing
    the index then re-indexed the whole database at once -- the exact cost the flag
    exists to avoid. Where the index is not writable the same branch could not even do
    that, and `mkdtemp` raised `PermissionError` after the run had already started.
    """
    fasta = tmp_path / "db.fa"
    fasta.write_bytes(small_fasta.read_bytes())
    index = tmp_path / "db.ssi"
    gf.build_ssi_index(fasta, index)
    # A valid index whose mtime predates the FASTA it describes, which is all the old
    # staleness test looked at.
    os.utime(index, (0, 0))
    before = index.read_bytes()

    output = run_pipeline(
        tmp_path / "run",
        cli_args(fixture_directory / "clustering.tsv", fasta, fasta_index=index),
    )

    assert index.stat().st_mtime_ns == 0
    assert index.read_bytes() == before
    # Nor was a replacement built under the output directory as a side effect.
    assert list(output.glob("*.ssi")) == []
    assert len(csv_rows(output / "chunk_metadata.csv", gf.METADATA_HEADER)) == 3

    # A path that does not exist is a typo, not a request to build an index there. It has
    # to fail in `validate_inputs`, before any output directory is touched.
    with pytest.raises(ValueError, match="fasta_index must be an existing file"):
        gf.main(cli_args(fixture_directory / "clustering.tsv", fasta, fasta_index=tmp_path / "no"))


def test_soft_masked_fasta_is_normalised_at_the_fetch_boundary(tmp_path: Path) -> None:
    """A lower-case (soft-masked) database must not break residue location.

    Lower case in a HMMER alignment marks an insert-state residue, so every row is
    upper-cased before its residues are located in the parent record. A soft-masked
    FASTA therefore used to fail `parse_protein_name`'s `str.find` and take the whole
    chunk down at emit time -- after the searches had already been paid for.
    """
    masked = tmp_path / "masked.fa"
    masked.write_text(">prot/101-117\nmktaylaagivgqqqqq\n")
    index = tmp_path / "masked.ssi"
    gf.build_ssi_index(masked, index)

    with (
        pyhmmer.easel.SSIReader(index) as reader,
        pyhmmer.easel.SequenceFile(masked, digital=False, index=reader) as handle,
    ):
        sequences = gf.IndexedSequences(handle)
        assert sequences.get("prot/101-117") == gf.Sequence("prot/101-117", "MKTAYLAAGIVGQQQQQ")
        # The alignment row is upper case with an insert column; it must still resolve.
        assert gf.parse_protein_name("prot%2F101-117", "MKTAY-laa", sequences) == "prot/101-108"


def test_indexed_sequences_read_each_name_once_until_cleared() -> None:
    """The memo serves repeat lookups, including an empty record, until `clear`.

    A miss and an index mismatch must not be memoised: the first would turn a later
    lookup's `KeyError` into a stale answer, the second would bypass the SSI guard.
    """
    reads: Counter[str] = Counter()

    class CountingIndex(dict[str, pyhmmer.easel.TextSequence]):
        def __getitem__(self, name: str) -> pyhmmer.easel.TextSequence:
            reads[name] += 1
            return super().__getitem__(name)

    index = CountingIndex(
        wanted=pyhmmer.easel.TextSequence(name="wanted", sequence="mkt"),
        empty=pyhmmer.easel.TextSequence(name="empty", sequence=""),
        stale=pyhmmer.easel.TextSequence(name="other", sequence="AAAA"),
    )
    sequences = gf.IndexedSequences(SimpleNamespace(indexed=index))  # type: ignore[arg-type]

    for _ in range(2):
        assert sequences.get("wanted") == gf.Sequence("wanted", "MKT")
        assert sequences.get("empty") == gf.Sequence("empty", "")
        assert sequences.get("absent", missing_ok=True) is None
        with pytest.raises(gf.IndexMismatchError):
            sequences.get("stale")
    assert reads == {"wanted": 1, "empty": 1, "absent": 2, "stale": 2}

    sequences.clear()
    assert sequences.cache == {}
    sequences.get("wanted")
    assert reads["wanted"] == 2


def test_each_record_is_read_once_per_batch_and_the_memo_is_bounded(
    tmp_path: Path,
    fixture_directory: Path,
    small_fasta: Path,
    shared_index: Path,
    index_reads: SimpleNamespace,
) -> None:
    """Issue #17: every pass over a family used to re-read its records from the index.

    `index_reads` fails on the second read of a name within a batch. The clear must run
    once per batch after the emit loop: omitted, the memo spans the chunk; moved to the
    batch start, it outlives the last batch.
    """
    clusters = fixture_directory / "clustering.tsv"
    output = run_pipeline(
        tmp_path, cli_args(clusters, small_fasta, fasta_index=shared_index, batch_size=1)
    )

    assert len(index_reads.clears) == len(gf.load_clusters(clusters)) > 1
    [indexed] = index_reads.instances
    assert indexed.cache == {}
    assert index_reads.gets > index_reads.reads > 0
    assert "stage=the exit branch state=" in (output / "chunk.log").read_text()


def text_msa(names: list[str], sequences: list[str], reference: str) -> pyhmmer.easel.TextMSA:
    msa = pyhmmer.easel.TextMSA(
        sequences=[
            pyhmmer.easel.TextSequence(name=name, sequence=sequence)
            for name, sequence in zip(names, sequences, strict=True)
        ]
    )
    msa.reference = reference
    return msa


def tiny_hmm() -> pyhmmer.plan7.HMM:
    seed = text_msa(["a", "b"], ["AAAA", "AAAT"], "xxxx").digitize(gf.ALPHABET)
    return gf.run_hmmbuild(seed, "tiny")


def test_clip_env_ends_preserves_interior_insert_columns() -> None:
    msa = text_msa(["a", "b"], ["ABCDEFGHIJKL", "ABCDEFGHIJKL"], "...xx.xxx...")
    clipped = gf.clip_env_ends(msa)
    assert clipped.reference == "xx.xxx"
    assert list(clipped.alignment) == ["DEFGHI", "DEFGHI"]


class FakeSequences:
    def __init__(self, sequences: dict[str, str]) -> None:
        self.sequences = sequences

    def get(self, name: str, *, missing_ok: bool = False) -> gf.Sequence | None:
        if name not in self.sequences:
            if missing_ok:
                return None
            raise KeyError(name)
        return gf.Sequence(name, self.sequences[name])


def test_parse_protein_name_resolves_repeats_within_their_envelope() -> None:
    """Two identical repeat domains of one protein must renumber to different regions.

    The legacy script located a row's residues in the whole record, so `str.find` returned
    the first copy for both domains, they collided on one name and one was dropped as a
    duplicate. Searching within the row's own envelope keeps them apart.
    """
    repeat = "MKVLAAGIVG"
    # 101..130 is 30 residues, which is what the record holds: `split_slice_name` only
    # reads a name as a slice when its bounds span the record exactly.
    store = FakeSequences({"prot/101-130": f"{repeat}QQQQQ{repeat}QQQQQ"})

    first = gf.parse_protein_name("prot%2F101-130/1_10", repeat, store)
    second = gf.parse_protein_name("prot%2F101-130/16_25", repeat, store)

    assert (first, second) == ("prot/101-110", "prot/116-125")

    # Gap characters are stripped, and a row shorter than its record still gets coordinates
    # -- legacy truncated this name to the bare accession to fit the old name column.
    assert (
        gf.parse_protein_name("prot%2F101-130", f"-{repeat[1:]}...QQQQQ", store) == "prot/102-115"
    )

    # A row spanning the whole of an unsliced record keeps the bare accession, which
    # `family_metadata` records as region "-".
    whole = FakeSequences({"prot": repeat})
    assert gf.parse_protein_name("prot", repeat, whole) == "prot"

    with pytest.raises(ValueError, match="not in its envelope"):
        gf.parse_protein_name("prot%2F101-130/1_10", "WWWWWWWWWW", store)


def test_underscore_names_are_never_read_as_slices() -> None:
    """`<prefix>_<int>_<int>` is an ordinary protein ID, even when its length fits by chance."""
    repeat = "MKVLAAGIVG"

    # 180 - 61 + 1 and 120 - 1 + 1 are both the 120 residues held.
    residues = repeat * 12
    for name in ("BU_61_180", "BU_1_120", "contig_1_gene_2_61_180", "contig_1_gene_x"):
        store = FakeSequences({name: residues})
        assert gf.parse_protein_name(name, residues, store) == name
        assert gf.parse_protein_name(name, repeat, store) == f"{name}/1-10"
        assert gf.split_slice_name(name, len(residues)) is None

    # The same bounds after a slash do name a region.
    sliced = FakeSequences({"BU/61-180": residues})
    assert gf.parse_protein_name("BU%2F61-180", residues, sliced) == "BU/61-180"
    assert gf.parse_protein_name("BU%2F61-180", repeat, sliced) == "BU/61-70"


REAL_NAMES = ["sp|P12345|NAME", "MGYP000000000001", "WP_012345678.1", "x/3-122"]


def write_noisy_family(directory: Path, names: list[str]) -> tuple[Path, Path]:
    """Write one cluster of related 120-residue sequences, and its FASTA."""
    draw = random.Random(1)
    letters = "ACDEFGHIKLMNPQRSTVWY"
    core = draw.choices(letters, k=120)
    fasta, clusters = directory / "db.fa", directory / "clusters.tsv"
    with fasta.open("w") as handle:
        for name in names:
            row = "".join(draw.choice(letters) if draw.random() < 0.35 else c for c in core)
            handle.write(f">{name}\n{row}\n")
    clusters.write_text("".join(f"{names[0]}\t{name}\n" for name in names))
    return clusters, fasta


@pytest.mark.parametrize("name", ["#p12", "//p12", "p12/1-3", "p12/0-119"])
def test_names_with_another_meaning_in_the_outputs_are_refused(tmp_path: Path, name: str) -> None:
    """The outputs lost such members, or gave them the coordinates of another protein."""
    clusters, fasta = write_noisy_family(tmp_path, [*(f"p{i}" for i in range(1, 12)), name])
    with pytest.raises(SystemExit) as excinfo:
        run_pipeline(tmp_path, cli_args(clusters, fasta))
    assert excinfo.value.code == gf.EXIT_CRASHED_FAMILIES
    assert f"ValueError: sequence name {name!r}" in (tmp_path / "output/chunk.log").read_text()
    assert (tmp_path / "output/chunk_families.tsv").read_text() == ""


def test_real_names_pass_and_can_be_read_back(tmp_path: Path) -> None:
    names = [*(f"p{i}" for i in range(1, 9)), *REAL_NAMES]
    clusters, fasta = write_noisy_family(tmp_path, names)
    output = run_pipeline(tmp_path, cli_args(clusters, fasta))
    with pyhmmer.easel.MSAFile(output / "full_msa/chunk_1.sto.gz") as handle:
        rows = list(handle.read().names)
    table = (output / "chunk_families.tsv").read_text().splitlines()
    assert rows == [line.split("\t")[1] for line in table]
    # An aligned part of a protein gets its own coordinates, so compare the proteins.
    assert {re.sub(r"/\d+-\d+$", "", row) for row in rows} == {
        re.sub(r"/\d+-\d+$", "", name) for name in names
    }

    gf.check_record_name("x/3-50", 48)
    with pytest.raises(ValueError, match="x/3-50"):
        gf.check_record_name("x/3-50", 49)


def test_a_repeated_cluster_row_changes_nothing(tmp_path: Path) -> None:
    clusters, fasta = write_noisy_family(tmp_path, [f"p{i}" for i in range(1, 13)])
    repeated = tmp_path / "repeated.tsv"
    rows = clusters.read_text().splitlines(keepends=True)
    repeated.write_text("".join([*rows, rows[1], "p1\tabsent\n", "p1\tabsent\n"]))
    clusters.write_text("".join([*rows, "p1\tabsent\n"]))
    once, twice = (
        run_pipeline(tmp_path / path.stem, cli_args(path, fasta)) for path in (clusters, repeated)
    )
    assert (once / "chunk_families.tsv").read_text()
    assert scientific_artifacts(twice) == scientific_artifacts(once)


def test_slash_bearing_names_keep_their_identity_and_round_trip_their_coordinates() -> None:
    """A slash in a database name is identity, not a separator.

    Splitting at the first slash fetched a truncated name, so every ordinary identifier
    carrying one raised `KeyError` at emission -- after the whole database search had been
    paid for -- and `family_guard` reported it as an internal family crash rather than as
    its input. Distinct records sharing a prefix also collapsed into one another in the
    membership and convergence sets.

    The `<base>/<start>-<end>` slice form is what `parse_protein_name` itself emits, so an
    emitted record keeps its coordinates when it is read again.
    """
    repeat = "MKVLAAGIVG"
    record = f"{repeat}QQQQQ{repeat}QQQQQ"  # 30 residues, spanned by bounds 101..130

    slashed = FakeSequences({"3387826881/101-130": record})
    assert (
        gf.parse_protein_name("3387826881%2F101-130/1_10", repeat, slashed) == "3387826881/101-110"
    )

    # Output is a valid input: renaming the record to what the line above produced and
    # re-running gives that same name back.
    fed_back = FakeSequences({"3387826881/101-110": repeat})
    assert gf.parse_protein_name("3387826881%2F101-110", repeat, fed_back) == "3387826881/101-110"

    # The base keeps every slash it came with, so a version segment survives.
    versioned = FakeSequences({"3387826881/v1/101-130": record})
    assert (
        gf.parse_protein_name("3387826881%2Fv1%2F101-130/16_25", repeat, versioned)
        == "3387826881/v1/116-125"
    )

    # Names whose trailing segment is not `<digits>-<digits>` are whole identities. Each of
    # these raised `KeyError` on the truncated prefix before.
    for name in ("3387826881/101_130", "3387826881/101", "3387826881/v1", "3387826881/101-130-243"):
        store = FakeSequences({name: repeat})
        encoded = gf.encode_record_name(name)
        assert gf.parse_protein_name(encoded, repeat, store) == name
        assert gf.parse_protein_name(encoded, repeat[:5], store) == f"{name}/1-5"

    # Two records sharing a prefix are two proteins, not one.
    assert gf.strip_envelope("3387826881%2Fv1") == "3387826881/v1"
    assert gf.strip_envelope("3387826881%2Fv1/5_20") == "3387826881/v1"
    assert gf.check_seed_membership(["3387826881/v1", "3387826881/v2"], ["3387826881/v1"]) == 0.5

    # A literal envelope-shaped name is escaped before any envelope is appended.
    collide = FakeSequences({"3387826881": repeat * 2, "3387826881/1_10": repeat})
    assert gf.parse_protein_name("3387826881%2F1_10", repeat, collide) == "3387826881/1_10"
    assert gf.parse_protein_name("3387826881/1_10", repeat, collide) == "3387826881/1-10"
    assert gf.strip_envelope("3387826881%2F1_10") == "3387826881/1_10"
    assert gf.strip_envelope("3387826881/1_10") == "3387826881"


def test_seed_membership_counts_distinct_proteins_on_both_sides() -> None:
    """Membership is a ratio of distinct proteins, so it can never exceed 1.

    Dividing by the raw row count instead let a cluster TSV that repeats a member report
    less than full membership for a family that had in fact kept every one of them, and
    the family was discarded as "few seed sequences remained" at the 0.9 default.
    """
    assert gf.check_seed_membership(["a", "b", "c"], ["a", "b", "c"]) == 1.0
    assert gf.check_seed_membership(["a", "a", "b", "c"], ["a", "b", "c"]) == 1.0

    # Callers reduce masked rows to their records first; two envelopes of one protein
    # are one protein on the recruited side.
    masked = ["p/1_9", "p/20_30"]
    recruited = gf.unmask_sequence_names([gf.Sequence(name, "") for name in masked])
    assert gf.check_seed_membership(["p"], recruited) == 1.0

    # Genuine loss still measures as loss.
    assert gf.check_seed_membership(["a", "b", "c", "d"], ["a", "b"]) == 0.5


def test_filter_hits_exit_filter_and_native_order() -> None:
    records = [
        ("b", 10, 2, 4, 1e-3),
        ("a", 10, 1, 10, 1e-9),
        ("b", 10, 5, 10, 1e-5),
        ("c", 10, 1, 10, 2e-3),
    ]
    store = FakeSequences({"a": "A" * 10, "b": "B" * 10, "c": "C" * 10})
    regular = gf.filter_hits(records, 10, False, 0.9, 1e-3, store)
    exiting = gf.filter_hits(records, 10, True, 0.9, 1e-3, store)
    # Rounds look at length only, the exit at the domain i-Evalue only (inclusive).
    assert [sequence.id for sequence in regular] == ["a", "c"]
    assert [sequence.id for sequence in exiting] == ["b/2_4", "a", "b/5_10"]


def family_options(**changes: object) -> argparse.Namespace:
    options = dict(
        cpus=1,
        recruit_hit_length_percentage=0.9,
        recruit_evalue_cutoff=0.001,
        discard_min_rep_length=1,
        discard_max_rep_length=1000,
        max_seq_identity=0.8,
        max_seed_seqs=2000,
        min_column_occupancy=0.5,
        discard_min_starting_membership=0.9,
    )
    options.update(changes)
    return argparse.Namespace(**options)


@pytest.mark.parametrize("literal_first", [False, True])
def test_masked_and_literal_names_coexist_through_emission(
    tmp_path: Path, literal_first: bool
) -> None:
    """Keep a masked X distinct from literal X/1_10 in the same family and across MSAs.

    The seed holds whole records while the full MSA carries a clipped X. Percent-like
    raw names must also remain distinct from the internal escape spelling.
    """
    residues = "MKVLAAGIVG"
    names = ["X", "X/1_10", "X%2F1_10", "X%252F1_10"]
    if literal_first:
        names.reverse()
    fasta = tmp_path / "collisions.fa"
    fasta.write_text(
        "".join(f">{name}\n{residues + ('QQQQQ' if name == 'X' else '')}\n" for name in names)
    )
    index = tmp_path / "collisions.ssi"
    gf.build_ssi_index(fasta, index)
    for directory in gf.FAMILY_DIRECTORIES:
        (tmp_path / directory).mkdir()
    with (
        pyhmmer.easel.SSIReader(index) as reader,
        pyhmmer.easel.SequenceFile(fasta, digital=False, index=reader) as handle,
    ):
        indexed = gf.IndexedSequences(handle)
        family = gf.Family(names[0], names.copy())
        # 0.0 clips nothing, so the seed keeps the whole of X.
        family.initialise(indexed, 1, 0.0)
        family.hmm = gf.run_hmmbuild(family.seed_msa, "probe")
        family.qlen = 10
        family.records = [(name, 15 if name == "X" else 10, 1, 10, 0.0) for name in names]
        options = family_options()
        family.advance(options, indexed, gf.MAX_ROUNDS)
        assert family.total_checked_sequences == set(names)
        family.finish(options, indexed)
        assert family.state is gf.FamilyState.SUCCESSFUL
        assert family.membership == 1.0
        assert family.full_msa_num_seqs == len(names)

        writers = gf.Writers(
            root=tmp_path,
            indexed=indexed,
            refined_families=io.StringIO(),
            discarded_clusters=io.StringIO(),
            successful_clusters=io.StringIO(),
            converged_families=io.StringIO(),
            family_metadata=io.StringIO(),
            family_representatives=io.StringIO(),
        )
        # Initial FAMSA seeds have no RF line, which emission requires.
        family.seed_msa.reference = "x" * len(family.seed_msa.textize().alignment[0])
        assert gf.emit_family(family, 0, "probe", writers) == 1
        expected = {"X/1-10", *names} - {"X"}
        assert {
            row.split("\t")[1] for row in writers.refined_families.getvalue().splitlines()
        } == expected
        for directory, expected_names in (("seed_msa", set(names)), ("full_msa", expected)):
            with pyhmmer.easel.MSAFile(tmp_path / directory / "probe_1.sto.gz") as msa_file:
                assert set(msa_file.read().names) == expected_names

        # Keeping only the literal record is a real loss of X.
        family.state = gf.FamilyState.RUNNING
        family.records = [("X/1_10", 10, 1, 10, 0.0)]
        family.finish(options, indexed)
        assert family.state is gf.FamilyState.DISCARDED
        assert family.discard_reason == "few seed sequences remained"
        assert family.membership == 0.25


def test_small_msa_is_discarded_before_another_build(monkeypatch: pytest.MonkeyPatch) -> None:
    aligned = text_msa(["a", "b", "c"], ["AAAA", "AAAT", "AATT"], "xxxx")
    tiny = text_msa(["a", "b"], ["AAAA", "AAAT"], "xxxx")
    monkeypatch.setattr(gf, "run_hmmalign", lambda *_args, **_kwargs: aligned)
    monkeypatch.setattr(gf, "run_pytrimal_reps", lambda *_args, **_kwargs: tiny)
    monkeypatch.setattr(
        gf,
        "run_hmmbuild",
        lambda *_args, **_kwargs: pytest.fail("hmmbuild must not be called"),
    )
    family = gf.Family("a", ["a", "b", "c"], hmm=object(), records=[("a", 4, 1, 4, 0.0)])
    family.advance(family_options(), FakeSequences({"a": "AAAA"}), 1)
    assert family.state is gf.FamilyState.DISCARDED
    assert family.discard_reason == "too few sequences after redundancy filtering"
    assert family.discard_value == 2


def test_final_round_leaves_the_searched_seed_in_place(monkeypatch: pytest.MonkeyPatch) -> None:
    """The last round must not re-align and trim: its output would feed no build.

    Doing it anyway is what left the legacy exit path exporting a hand-built HMM one
    generation ahead of the model that produced the family's hits and full MSA.
    """
    seed = text_msa(["a", "b", "c"], ["AAAA", "AAAT", "AATT"], "xxxx").digitize(gf.ALPHABET)
    monkeypatch.setattr(
        gf,
        "run_hmmalign",
        lambda *_args, **_kwargs: pytest.fail("the final round must not re-align"),
    )
    family = gf.Family(
        "a", ["a", "b", "c"], seed_msa=seed, hmm=object(), records=[("a", 4, 1, 4, 0.0)], qlen=4
    )
    family.advance(family_options(), FakeSequences({"a": "AAAA"}), gf.MAX_ROUNDS)
    assert family.state is gf.FamilyState.RUNNING
    assert family.seed_msa is seed


def test_converged_discard_is_not_recorded(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    store = FakeSequences({"a": "AAAA", "b": "AAAT"})
    seed = text_msa(["a", "b"], ["AAAA", "AAAT"], "xxxx").digitize(gf.ALPHABET)
    family = gf.Family(
        "a",
        ["a", "b"],
        seed_msa=seed,
        hmm=object(),
        records=[("a", 4, 1, 4, 0.0)],
        qlen=4,
        total_checked_sequences={"a"},
    )
    options = family_options(discard_min_starting_membership=1.0)
    family.advance(options, store, 1)
    assert family.state is gf.FamilyState.CONVERGED
    family.finish(options, store)
    assert family.state is gf.FamilyState.DISCARDED
    assert family.ever_converged

    for directory in gf.FAMILY_DIRECTORIES:
        (tmp_path / directory).mkdir()
    writers = gf.Writers(
        root=tmp_path,
        indexed=store,
        refined_families=io.StringIO(),
        discarded_clusters=io.StringIO(),
        successful_clusters=io.StringIO(),
        converged_families=io.StringIO(),
        family_metadata=io.StringIO(),
        family_representatives=io.StringIO(),
    )
    success_count = gf.emit_family(family, 0, "chunk", writers)
    assert success_count == 0
    assert writers.converged_families.getvalue() == ""

    successful = gf.Family(
        "b",
        ["a", "b"],
        state=gf.FamilyState.SUCCESSFUL,
        seed_msa=seed,
        full_msa=text_msa(["a", "b"], ["AAAA", "AAAT"], "xxxx"),
        hmm=tiny_hmm(),
        full_msa_num_seqs=2,
        ever_converged=True,
    )
    success_count = gf.emit_family(successful, success_count, "chunk", writers)
    assert success_count == 1
    assert writers.converged_families.getvalue() == "chunk_1\n"


@pytest.mark.parametrize(
    ("name", "protein", "region"),
    [
        ('protein"quote', 'protein"quote', "-"),
        ("protein/v1", "protein/v1", "-"),
        ('protein/v1,"variant', 'protein/v1,"variant', "-"),
        ('protein/v1,"variant/101-104', 'protein/v1,"variant', "101-104"),
        ("protein/v1/101-130", "protein/v1/101-130", "-"),
        ("protein/v1/1_4", "protein/v1/1_4", "-"),
    ],
)
def test_csv_rows_round_trip_comma_and_quote_bearing_names(
    tmp_path: Path, name: str, protein: str, region: str
) -> None:
    """Both per-chunk CSVs must survive the punctuation a FASTA name is allowed to carry.

    Neither column is drawn from the validated family-name alphabet: they hold whatever
    the input database called the sequence. Interpolating that produced a fourth field
    in a three-column discard row, and a metadata protein whose embedded quote closed
    the field early -- `csv` then recovered a different identity with no error anywhere.
    """
    store = FakeSequences({name: "AAAA"})
    for directory in gf.FAMILY_DIRECTORIES:
        (tmp_path / directory).mkdir()
    writers = gf.Writers(
        root=tmp_path,
        indexed=store,
        refined_families=io.StringIO(),
        discarded_clusters=io.StringIO(gf.DISCARDED_HEADER),
        successful_clusters=io.StringIO(),
        converged_families=io.StringIO(),
        family_metadata=io.StringIO(gf.METADATA_HEADER),
        family_representatives=io.StringIO(),
    )
    for handle in (writers.discarded_clusters, writers.family_metadata):
        handle.seek(0, io.SEEK_END)

    discarded = gf.Family("protein,version", [], state=gf.FamilyState.DISCARDED)
    discarded.discard_reason = "too few sequences before initial hmmbuild"
    discarded.discard_value = 1
    assert gf.emit_family(discarded, 0, "chunk", writers) == 0

    successful = gf.Family(
        name,
        [name],
        state=gf.FamilyState.SUCCESSFUL,
        seed_msa=text_msa([gf.encode_record_name(name)], ["AAAA"], "xxxx").digitize(gf.ALPHABET),
        full_msa=text_msa([gf.encode_record_name(name)], ["AAAA"], "xxxx"),
        hmm=tiny_hmm(),
        full_msa_num_seqs=1,
    )
    assert gf.emit_family(successful, 0, "chunk", writers) == 1

    (discard_row,) = csv.DictReader(io.StringIO(writers.discarded_clusters.getvalue()))
    assert discard_row == {
        "representative": "protein,version",
        "reason": "too few sequences before initial hmmbuild",
        "value": "1",
    }
    (metadata_row,) = csv.DictReader(io.StringIO(writers.family_metadata.getvalue()))
    assert metadata_row["rep_protein"] == protein
    assert metadata_row["rep_region"] == region
    assert metadata_row["rep_length"] == "4"
    assert metadata_row["rep_sequence"] == "AAAA"
    assert None not in metadata_row
    assert len(metadata_row) == len(gf.METADATA_HEADER.strip().split(","))


@pytest.mark.parametrize("write_fasta", [False, True])
def test_failed_artifact_write_leaves_no_row_in_the_shared_files(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, write_fasta: bool
) -> None:
    """A family that dies mid-emit must not be recorded as successful *and* discarded.

    `family_guard` in `main` turns a failure here into a discard and re-emits, so any row
    already appended to a shared per-chunk handle becomes a contradiction: the same
    representative in `successful.txt` and in `discarded.csv`. The per-family files are
    the writes that can fail, so they must all be closed before the first shared append.
    The trap fires on the *last* of them, which is what makes this an ordering test
    rather than a "nothing was written before the first gzip" test.
    """
    store = FakeSequences({"a": "AAAA", "b": "AAAT"})
    for directory in gf.ARTIFACT_SUFFIXES:
        (tmp_path / directory).mkdir()
    writers = gf.Writers(
        root=tmp_path,
        indexed=store,
        refined_families=io.StringIO(),
        discarded_clusters=io.StringIO(),
        successful_clusters=io.StringIO(),
        converged_families=io.StringIO(),
        family_metadata=io.StringIO(),
        family_representatives=io.StringIO(),
        write_fasta=write_fasta,
    )
    family = gf.Family(
        "a",
        ["a", "b"],
        state=gf.FamilyState.SUCCESSFUL,
        seed_msa=text_msa(["a", "b"], ["AAAA", "AAAT"], "xxxx").digitize(gf.ALPHABET),
        full_msa=text_msa(["a", "b"], ["AAAA", "AAAT"], "xxxx"),
        hmm=tiny_hmm(),
        full_msa_num_seqs=2,
        ever_converged=True,
    )

    # rf is a write_text; the gzipped ones are hmm, seed_msa, full_msa, and as text the
    # three FASTA files, which come last.
    writer = "deterministic_gzip_text" if write_fasta else "deterministic_gzip_binary"
    original = getattr(gf, writer)
    remaining = 3

    def failing(path: Path):  # type: ignore[no-untyped-def]
        nonlocal remaining
        remaining -= 1
        if remaining == 0:
            raise OSError("no space left on device")
        return original(path)

    monkeypatch.setattr(gf, writer, failing)
    with pytest.raises(OSError, match="no space left"):
        gf.emit_family(family, 0, "chunk", writers)

    for handle in (
        writers.successful_clusters,
        writers.converged_families,
        writers.refined_families,
        writers.family_metadata,
        writers.family_representatives,
        writers.discarded_clusters,
    ):
        assert handle.getvalue() == ""

    # The per-family files the failed emit did manage to write are rolled back, so the
    # discard row below is not contradicted by a `chunk_1.*` artifact left on disk. That
    # matters when no later family in the chunk succeeds to overwrite the name.
    for directory in gf.ARTIFACT_SUFFIXES:
        assert list((tmp_path / directory).iterdir()) == []

    # What `main` does next: the guard discards, and the re-emit writes only that row.
    family.discard("internal error during artifact writing", 0.0)
    assert gf.emit_family(family, 0, "chunk", writers) == 0
    assert writers.successful_clusters.getvalue() == ""
    assert writers.discarded_clusters.getvalue() == "a,internal error during artifact writing,0.0\n"


def test_failed_artifact_rollback_attempts_every_unlink_and_preserves_cause(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A failed rollback makes the chunk corrupt without hiding the write failure.

    Stopping on the first unlink error strands every later artifact, while raising that
    unlink error loses the failure that triggered rollback and sends the operator after
    the wrong cause.
    """
    store = FakeSequences({"a": "AAAA", "b": "AAAT"})
    for directory in gf.FAMILY_DIRECTORIES:
        (tmp_path / directory).mkdir()
    writers = gf.Writers(
        root=tmp_path,
        indexed=store,
        refined_families=io.StringIO(),
        discarded_clusters=io.StringIO(),
        successful_clusters=io.StringIO(),
        converged_families=io.StringIO(),
        family_metadata=io.StringIO(),
        family_representatives=io.StringIO(),
    )
    family = gf.Family(
        "a",
        ["a", "b"],
        state=gf.FamilyState.SUCCESSFUL,
        seed_msa=text_msa(["a", "b"], ["AAAA", "AAAT"], "xxxx").digitize(gf.ALPHABET),
        full_msa=text_msa(["a", "b"], ["AAAA", "AAAT"], "xxxx"),
        hmm=tiny_hmm(),
        full_msa_num_seqs=2,
    )

    original_gzip = gf.deterministic_gzip_binary
    remaining = 2

    def failing_write(path: Path):  # type: ignore[no-untyped-def]
        nonlocal remaining
        remaining -= 1
        if remaining == 0:
            raise OSError("original artifact failure")
        return original_gzip(path)

    original_unlink = Path.unlink
    attempted: list[Path] = []

    def failing_unlink(path: Path, *, missing_ok: bool = False) -> None:
        attempted.append(path)
        if path.parent.name in {"rf", "hmm"}:
            raise OSError("rollback failure")
        original_unlink(path, missing_ok=missing_ok)

    monkeypatch.setattr(gf, "deterministic_gzip_binary", failing_write)
    monkeypatch.setattr(Path, "unlink", failing_unlink)
    with pytest.raises(gf.ChunkCorrupted) as excinfo:
        gf.emit_family(family, 0, "chunk", writers)

    assert [path.parent.name for path in attempted] == ["rf", "hmm", "seed_msa"]
    assert "rf/chunk_1.txt" in str(excinfo.value)
    assert "hmm/chunk_1.hmm.gz" in str(excinfo.value)
    assert isinstance(excinfo.value.__cause__, OSError)
    assert str(excinfo.value.__cause__) == "original artifact failure"


def test_mismatched_full_msa_is_rejected_before_the_shared_appends(tmp_path: Path) -> None:
    """The row loop's `zip(strict=True)` runs after the shared handles are appended to.

    Left to fire there, it would raise with the representative already in `successful`,
    and the re-emit would then add it to `discarded` as well -- the one raise inside the
    region `emit_family` needs to be uninterrupted.
    """
    store = FakeSequences({"a": "AAAA", "b": "AAAT"})
    for directory in gf.FAMILY_DIRECTORIES:
        (tmp_path / directory).mkdir()
    writers = gf.Writers(
        root=tmp_path,
        indexed=store,
        refined_families=io.StringIO(),
        discarded_clusters=io.StringIO(),
        successful_clusters=io.StringIO(),
        converged_families=io.StringIO(),
        family_metadata=io.StringIO(),
        family_representatives=io.StringIO(),
    )
    full_msa = text_msa(["a", "b"], ["AAAA", "AAAT"], "xxxx")
    family = gf.Family(
        "a",
        ["a", "b"],
        state=gf.FamilyState.SUCCESSFUL,
        seed_msa=text_msa(["a", "b"], ["AAAA", "AAAT"], "xxxx").digitize(gf.ALPHABET),
        full_msa=full_msa,
        hmm=tiny_hmm(),
        full_msa_num_seqs=2,
        ever_converged=True,
    )

    class Mismatched:
        """A renumbered MSA carrying one more name than it has rows.

        Writable, so that without the check the emit runs all the way to the shared
        appends and this test fails on the contradiction rather than on a stub.
        """

        def __init__(self, msa):  # type: ignore[no-untyped-def]
            self._msa = msa
            self.names = [*msa.names, "c"]
            self.alignment = list(msa.alignment)

        def write(self, handle, format):  # type: ignore[no-untyped-def]
            self._msa.write(handle, format=format)

    monkeypatch = pytest.MonkeyPatch()
    with monkeypatch.context() as patched:
        patched.setattr(gf, "renumber_msa", lambda msa, name, indexed: Mismatched(msa))
        with pytest.raises(ValueError, match="mismatched names and rows"):
            gf.emit_family(family, 0, "chunk", writers)

    for handle in (
        writers.successful_clusters,
        writers.converged_families,
        writers.refined_families,
        writers.family_metadata,
        writers.family_representatives,
        writers.discarded_clusters,
    ):
        assert handle.getvalue() == ""
    for directory in gf.FAMILY_DIRECTORIES:
        assert list((tmp_path / directory).iterdir()) == []


def test_cpus_and_sanity_anchors(
    tmp_path: Path,
    baseline_output: Path,
    fixture_directory: Path,
    small_fasta: Path,
    shared_index: Path,
) -> None:
    cpus_four = run_pipeline(
        tmp_path / "cpus-four",
        cli_args(
            fixture_directory / "clustering.tsv",
            small_fasta,
            cpus=4,
            fasta_index=shared_index,
        ),
    )
    assert scientific_artifacts(cpus_four) == scientific_artifacts(baseline_output)
    assert (baseline_output / "chunk_successful.txt").read_text().splitlines() == [
        "4706047775",
        "1622851798_832_939",
        "4497037939_1_144",
    ]
    metadata = csv_rows(baseline_output / "chunk_metadata.csv", gf.METADATA_HEADER)
    assert [line.split(",")[4].strip('"') for line in metadata] == [
        "782510898_278_395",
        "5761513631_863_970",
        "1446399400_1_131",
    ]
    # Families 2 and 3 recruit nothing new on their second pass. Family 3 only started
    # converging once clip_ends stopped discarding a column of its model (CHANGELOG 1.0.0).
    assert (baseline_output / "chunk_converged.txt").read_text() == "chunk_2\nchunk_3\n"
    # One representative per successful family, and ids are contiguous from 1.
    assert [line.split(",")[0] for line in metadata] == ["chunk_1", "chunk_2", "chunk_3"]


def test_batch_size_invariance(
    tmp_path: Path,
    fixture_directory: Path,
    small_fasta: Path,
    shared_index: Path,
) -> None:
    outputs = []
    for batch_size in (1, 64):
        output = run_pipeline(
            tmp_path / f"batch-{batch_size}",
            cli_args(
                fixture_directory / "clustering.tsv",
                small_fasta,
                batch_size=batch_size,
                fasta_index=shared_index,
            ),
        )
        outputs.append(output)
    assert scientific_artifacts(outputs[0]) == scientific_artifacts(outputs[1])
    for output in outputs:
        mapping = [
            (line.split(",")[4], line.split(",", 1)[0])
            for line in csv_rows(output / "chunk_metadata.csv", gf.METADATA_HEADER)
        ]
        assert mapping == [
            ('"782510898_278_395"', "chunk_1"),
            ('"5761513631_863_970"', "chunk_2"),
            ('"1446399400_1_131"', "chunk_3"),
        ]


def test_determinism_across_hash_seeds(
    tmp_path: Path,
    fixture_directory: Path,
    small_fasta: Path,
    shared_index: Path,
) -> None:
    outputs = []
    arguments = cli_args(
        fixture_directory / "clustering.tsv", small_fasta, fasta_index=shared_index
    )
    for hash_seed in ("1", "987654"):
        run_directory = tmp_path / f"hash-{hash_seed}"
        run_directory.mkdir()
        environment = os.environ.copy()
        environment["PYTHONHASHSEED"] = hash_seed
        subprocess.run(
            [sys.executable, "-m", "mgnifam.generate_families", *arguments],
            cwd=run_directory,
            env=environment,
            check=True,
        )
        outputs.append(run_directory / "output")
    assert scientific_artifacts(outputs[0]) == scientific_artifacts(outputs[1])
    for hmm_path in (outputs[0] / "hmm").glob("*.hmm.gz"):
        contents = gzip.decompress(hmm_path.read_bytes())
        assert not any(line.startswith(b"DATE ") for line in contents.splitlines())
        assert not any(line.startswith(b"COM ") for line in contents.splitlines())
    gzip_header = next((outputs[0] / "hmm").glob("*.hmm.gz")).read_bytes()
    assert not gzip_header[3] & 0x08


def test_rerun_removes_stale_family_artifacts(
    tmp_path: Path,
    fixture_directory: Path,
    small_fasta: Path,
    shared_index: Path,
) -> None:
    run_directory = tmp_path / "rerun"
    arguments = cli_args(
        fixture_directory / "clustering.tsv", small_fasta, fasta_index=shared_index
    )
    # The rerun has no --write_fasta and must still clear the FASTA files.
    output = run_pipeline(run_directory, [*arguments, "--write_fasta"])
    assert (output / "members" / "chunk_3.faa.gz").is_file()
    reduced_clusters = tmp_path / "reduced.tsv"
    reduced_clusters.write_text(
        "\n".join((fixture_directory / "clustering.tsv").read_text().splitlines()[:9]) + "\n"
    )
    run_pipeline(run_directory, cli_args(reduced_clusters, small_fasta, fasta_index=shared_index))
    for directory in gf.FASTA_DIRECTORIES:
        assert not list((output / directory).iterdir())
    for directory in gf.FAMILY_DIRECTORIES:
        assert all(
            "chunk_2." not in path.name and "chunk_3." not in path.name
            for path in (output / directory).iterdir()
        )


def test_one_failing_family_is_discarded_and_the_chunk_survives(
    tmp_path: Path,
    fixture_directory: Path,
    small_fasta: Path,
    shared_index: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A family that raises must cost its own result, not the whole chunk's.

    A chunk is hours of searching and nothing is written until a wave ends, so an
    exception from one family used to destroy every family beside it. `emit_family` is
    the stage under test because it is the one that writes: the failure has to leave no
    half-written trail, so the representative must reach `discarded` and never
    `successful`, and the ids of the families that follow must stay contiguous.
    """
    clean = run_pipeline(
        tmp_path / "clean",
        cli_args(fixture_directory / "clustering.tsv", small_fasta, fasta_index=shared_index),
    )
    survivors = (clean / "chunk_successful.txt").read_text().splitlines()
    assert len(survivors) > 1, "fixture must produce several families for this to mean anything"
    doomed = survivors[0]

    original = gf.renumber_msa
    failed_once = False

    def explode(msa, family_name, indexed):  # type: ignore[no-untyped-def]
        # Keyed on the first call, not on the name: a failed family releases its id, so
        # the next family to succeed is renamed into it and a name-keyed trap cascades.
        nonlocal failed_once
        if not failed_once:
            failed_once = True
            raise RuntimeError("synthetic failure, comma included")
        return original(msa, family_name, indexed)

    monkeypatch.setattr(gf, "renumber_msa", explode)
    guarded = tmp_path / "guarded"
    with pytest.raises(SystemExit) as excinfo:
        run_pipeline(
            guarded,
            cli_args(fixture_directory / "clustering.tsv", small_fasta, fasta_index=shared_index),
        )
    assert excinfo.value.code == gf.EXIT_CRASHED_FAMILIES
    output = guarded / "output"

    discarded = csv_rows(output / "chunk_discarded.csv", gf.DISCARDED_HEADER)
    failed_rows = [row for row in discarded if "internal error" in row]
    assert failed_rows == [f"{doomed},internal error during artifact writing,0.0"]
    # A comma in the stage text would have split the CSV.
    assert all(len(row.split(",")) == 3 for row in discarded)

    remaining = (output / "chunk_successful.txt").read_text().splitlines()
    assert doomed not in remaining
    assert remaining == survivors[1:]

    # The failure wrote nothing, so no artifact carries the id it would have taken, and
    # the families after it close the gap rather than inheriting it.
    ids = sorted(int(path.name.split("_")[1].split(".")[0]) for path in (output / "hmm").iterdir())
    assert ids == list(range(1, len(remaining) + 1))
    assert "synthetic failure" in (output / "chunk.log").read_text()


def test_clean_run_returns_and_discard_reasons_are_legitimate(
    tmp_path: Path,
    fixture_directory: Path,
    small_fasta: Path,
    shared_index: Path,
) -> None:
    output = run_pipeline(
        tmp_path / "clean-exit",
        cli_args(fixture_directory / "clustering.tsv", small_fasta, fasta_index=shared_index),
    )
    reasons = [
        row.split(",", 2)[1]
        for row in csv_rows(output / "chunk_discarded.csv", gf.DISCARDED_HEADER)
    ]
    assert all(not reason.startswith(gf.INTERNAL_ERROR_PREFIX) for reason in reasons)
    assert "crashed=0" in (output / "chunk.log").read_text()


@pytest.mark.parametrize("residue", ["U", "O", "J"])
def test_residues_pyfamsa_rejects_still_give_a_family(tmp_path: Path, residue: str) -> None:
    """Selenoproteins must cluster like any other protein and keep their residue on output."""
    sequences = {
        "p1": "MSFCSFFGGEVFQNHFEPGVYVCAKCGYELFSSRSKYAHSSPWPAFTETIHADSVAKRPEHNRSEALKVSCGKCGNGLG"
        "HEFLNDGPKPGQSRFUIFSSSLKFVPKGKETSASQGH",
        "p2": "MDFCSFDGGAVFKYLGGPGVMVCLKCGYETFSSRPGYAHSSPWPAFWETIHHDSVAKRPAHNRWEALKVHCGKCGQGLG"
        "HEFLYDGPHPGQSQEUIFSSSLKCGVMGKETSYSQGH",
        "p3": "MSFCSFFGGFVFQNHDEPGVYVCCKCGAELFWSGSEYAHSSPWPAMAETIHADMVAHRPEHNRHEDLRWSCGKCGNGLG"
        "HEFLNDGPKPGASRDUIANSSTKFVPFGKETTASHGC",
    }
    sequences = {name: seq.replace("U", residue) for name, seq in sequences.items()}
    fasta = tmp_path / "db.fa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in sequences.items()))
    clusters = tmp_path / "clusters.tsv"
    clusters.write_text("".join(f"p1\t{name}\n" for name in sequences))

    output = run_pipeline(tmp_path / "run", cli_args(clusters, fasta))

    assert csv_rows(output / "chunk_discarded.csv", gf.DISCARDED_HEADER) == []
    for kind in ("seed_msa", "full_msa"):
        (path,) = (output / kind).glob("*.sto.gz")
        with pyhmmer.easel.MSAFile(path) as msa_file:
            msa = msa_file.read()
        rows = zip(msa.names, msa.alignment, strict=True)
        assert {name: row.replace("-", "").replace(".", "").upper() for name, row in rows} == (
            sequences
        )


# Three real transporters whose first alignment depended on what the process did before.
UNSTABLE_CLUSTER = {
    "s0": "MYRRKGRGIKPWMGAGAAFAALVWLVFALGDTLTPFAVAAVLAYVLDPLVEWLQKKGLNRASASMSVMVFSLILLLALLL"
    "IIVPMLVGQFNNLASRLPQLIGFMQNTLLPWLKNTIGGYVEIDQASIIAWLQAHTGELSNALKAWFPVLMRQGGNIVSSI"
    "GNLLLLPLLLYYFLLDWQRWSCGIAKLVPRRFAGAYTRITGNLNEVLGEFLRGQLLVMLIMGLVYGLGLVLVGLDSGFAI"
    "GMLAGILVFVPYLGAFTGLLLATVAALLQFGSWNGILSVWAVFAVGQFLESFFITPKIVGDRIGLSPFWVIFSLMAFGQL"
    "MGFVGMLAGLPLAAVTLVLLREGVQKYFAGSFYRGR",
    "s1": "MVSRTGRTHLPLVDSLKEKLPYILCGLLALAGVLLVWSLGSTFLPVLLALILAYVLNPLVTWLEARRVPRVAAVLLVMAL"
    "IVVVTAGAVTFFAVSIQKEVARVEINLPAYATRLYDLIPGQAKAYLEIETPDKLYARIDSLVDELRGASFDLVKGALGVV"
    "QRAFSSTLGFLLTVAGYFITPVYLYYFLADLPRLRDGIMALVPGRARDRAAMLGSEIDGVLSGFVRGQLAVCAILAVLYS"
    "IGLVMIGIDLAIVIGSLSGFLFIIPYVGTVFGIVVSMIMAFLKFHDMLHPLLCLGWFAIVQAIEGALITPAVVGNTVGLH"
    "PVVAILALFIGGQWFGIFGMLLAVPVAAVIKVLLRHGVEWYRATPFFERP",
    "s2": "MILTPEAEIAQFLRRLKWAAVIVGVLWVVSLLSPILTPFVLALLLAWLGDPLVDRIERAGRSRNMAVTLVFILMVLLVVL"
    "ALMILVPMMERQIMTLIDALPQMRDWAIGTAIPWLQRRTGVELMGWLDPERLIEWIRSHWEQAGGVAKTFFGYVSRSGFA"
    "MVTWVINLALLPILAFYFLRDWDRMVERVAAVIPRAYIGTVSRLALESNDVLGGFIRGQFLVMLALGAIYATGLSIIGLN"
    "LGLLIGIIAGFISFIPYLGATTGIVLALLAAIVQAQGFDLKLLIGVGVVFTVGQLLESYVLTPRIVGDKIGLHPVAVIFA"
    "VMAGGQLFGFLGMLLALPVAAVANVLLRYAHERYTQSDLYAGERAGIVLQSGPERSVIIDASKDADRS",
}


@pytest.mark.skipif(platform.libc_ver()[0] != "glibc", reason="new memory is zeroed on glibc only")
def test_repeated_clusters_get_the_same_first_alignment(tmp_path: Path) -> None:
    """Without the zeroed memory this fails in most runs, not in all."""
    fasta = tmp_path / "db.fa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in UNSTABLE_CLUSTER.items()))
    clusters = tmp_path / "clusters.tsv"
    clusters.write_text("".join(f"r{i}\t{name}\n" for i in range(20) for name in UNSTABLE_CLUSTER))

    output = run_pipeline(tmp_path / "run", cli_args(clusters, fasta))

    seeds = Counter()
    for path in (output / "seed_msa").glob("*.sto.gz"):
        with pyhmmer.easel.MSAFile(path) as msa_file:
            seeds[tuple(msa_file.read().alignment)] += 1
    assert list(seeds.values()) == [20]


@pytest.mark.parametrize("fails", [False, True])
def test_memory_is_zeroed_only_during_the_pyfamsa_call(
    monkeypatch: pytest.MonkeyPatch, fails: bool
) -> None:
    calls: list[object] = []

    class Aligner(pyfamsa.Aligner):
        def align(self, sequences):
            calls.append("align")
            if fails:
                raise RuntimeError("alignment failed")
            return super().align(sequences)

    libc = SimpleNamespace(mallopt=lambda *args: calls.append(args))
    monkeypatch.setattr(gf.ctypes, "CDLL", lambda name: libc)
    monkeypatch.setattr(gf.pyfamsa, "Aligner", Aligner)
    indexed = SimpleNamespace(
        get=lambda name, missing_ok: gf.Sequence(name, UNSTABLE_CLUSTER[name])
    )

    with pytest.raises(RuntimeError) if fails else contextlib.nullcontext():
        gf.run_initial_msa(UNSTABLE_CLUSTER, indexed, 1)

    assert calls == [(-6, 255), "align", (-6, 0)]


def test_console_script_returns_three_after_a_contained_family_crash(
    tmp_path: Path,
    fixture_directory: Path,
    small_fasta: Path,
    shared_index: Path,
) -> None:
    """The degraded status must survive both dispatch and the installed wrapper."""
    injector = tmp_path / "injector"
    injector.mkdir()
    (injector / "sitecustomize.py").write_text(
        "from mgnifam import generate_families as gf\n"
        "original = gf.renumber_msa\n"
        "failed = False\n"
        "def explode(msa, family_name, indexed):\n"
        "    global failed\n"
        "    if not failed:\n"
        "        failed = True\n"
        "        raise RuntimeError('subprocess synthetic failure')\n"
        "    return original(msa, family_name, indexed)\n"
        "gf.renumber_msa = explode\n"
    )
    run_directory = tmp_path / "console-crash"
    run_directory.mkdir()
    environment = os.environ.copy()
    environment["PYTHONPATH"] = os.pathsep.join(
        value for value in (str(injector), environment.get("PYTHONPATH")) if value
    )
    result = subprocess.run(
        [
            "mgnifam",
            "generate_families",
            *cli_args(
                fixture_directory / "clustering.tsv",
                small_fasta,
                fasta_index=shared_index,
            ),
        ],
        cwd=run_directory,
        env=environment,
        check=False,
        stderr=subprocess.PIPE,
        text=True,
    )

    assert result.returncode == gf.EXIT_CRASHED_FAMILIES
    assert "subprocess synthetic failure" in result.stderr
    output = run_directory / "output"
    assert "crashed=1" in (output / "chunk.log").read_text()
    stats = json.loads((output / "chunk_mgnifam_stats.json").read_text())
    assert (stats["exit_status"], stats["families"]["crashed"]) == (gf.EXIT_CRASHED_FAMILIES, 1)
    successful = (output / "chunk_successful.txt").read_text().splitlines()
    discarded = csv_rows(output / "chunk_discarded.csv", gf.DISCARDED_HEADER)
    assert len(successful) + len(discarded) == len(
        gf.load_clusters(fixture_directory / "clustering.tsv")
    )
    ids = sorted(int(path.name.split("_")[1].split(".")[0]) for path in (output / "hmm").iterdir())
    assert ids == list(range(1, len(successful) + 1))


def test_legitimate_discard_reasons_do_not_collide_with_internal_errors() -> None:
    """A legitimate discard must never be mistaken for a contained family crash.

    Deriving literals from the module makes a future reason copy edit fail here; a
    hand-maintained list could stay green while silently changing a clean chunk's exit.
    """
    tree = ast.parse(Path(gf.__file__).read_text())
    prefix_definition = next(
        statement.value
        for statement in tree.body
        if isinstance(statement, ast.Assign)
        and any(
            isinstance(target, ast.Name) and target.id == "INTERNAL_ERROR_PREFIX"
            for target in statement.targets
        )
    )
    strings = (
        node.value
        for node in ast.walk(tree)
        if isinstance(node, ast.Constant)
        and isinstance(node.value, str)
        and node is not prefix_definition
    )
    assert all(not value.startswith(gf.INTERNAL_ERROR_PREFIX) for value in strings)


def test_shared_append_failure_is_fatal_not_a_contained_discard(
    tmp_path: Path,
    fixture_directory: Path,
    small_fasta: Path,
    shared_index: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Once shared output changes, a discard cannot make the chunk coherent again."""
    original = gf.emit_family
    trapped = False

    class FailedSuccessfulWrite:
        def write(self, _value: str) -> None:
            raise OSError("successful output failed")

    def fail_after_converged_append(family, success_count, chunk, writers):  # type: ignore[no-untyped-def]
        nonlocal trapped
        if family.ever_converged and not trapped:
            trapped = True
            writers.successful_clusters = FailedSuccessfulWrite()
        return original(family, success_count, chunk, writers)

    monkeypatch.setattr(gf, "emit_family", fail_after_converged_append)
    run_directory = tmp_path / "corrupt"
    # A previous run's summary must not outlive the output it described.
    (run_directory / "output").mkdir(parents=True)
    (run_directory / "output" / "chunk_mgnifam_stats.json").write_text("{}\n")
    with pytest.raises(SystemExit) as excinfo:
        run_pipeline(
            run_directory,
            cli_args(fixture_directory / "clustering.tsv", small_fasta, fasta_index=shared_index),
        )

    assert excinfo.value.code == 1
    output = run_directory / "output"
    assert (output / "chunk_converged.txt").read_text()
    discarded = csv_rows(output / "chunk_discarded.csv", gf.DISCARDED_HEADER)
    assert all(gf.INTERNAL_ERROR_PREFIX not in row for row in discarded)
    assert "chunk output is corrupted" in (output / "chunk.log").read_text()
    stderr = capsys.readouterr().err
    assert "chunk output is corrupted" in stderr
    assert "successful output failed" in stderr
    assert not (output / "chunk_mgnifam_stats.json").exists()


def test_family_guard_contains_only_exceptions(capsys: pytest.CaptureFixture[str]) -> None:
    """The guard converts a failure into a discard, but must not swallow an interrupt."""
    logger = logging.getLogger("mgnifam.test.guard")
    family = gf.Family("rep", ["a"])
    with gf.family_guard(family, logger, "round 2"):
        raise ValueError("boom\nbang")
    assert capsys.readouterr().err == "family rep failed during round 2: ValueError: boom bang\n"
    assert family.state is gf.FamilyState.DISCARDED
    assert family.discard_reason == "internal error during round 2"

    unaffected = gf.Family("rep2", ["a"])
    with pytest.raises(KeyboardInterrupt), gf.family_guard(unaffected, logger, "round 2"):
        raise KeyboardInterrupt
    assert unaffected.state is gf.FamilyState.RUNNING


def _raw_signature(top_hits: object) -> list[tuple[str, float, tuple[tuple[int, int], ...]]]:
    """Signature over the *stored* hit list, including entries below the report cutoff.

    Deliberately not `.reported`: comparing streaming against prefetched targets must
    prove they agree on every hit pyhmmer retained, not merely on the ones that survive
    filtering.
    """
    return [
        (
            hit.name,
            hit.score,
            tuple((domain.env_from, domain.env_to) for domain in hit.domains),
        )
        for hit in top_hits
    ]


def test_unreported_hit_is_not_recruited_and_prefetch_matches(
    small_fasta: Path, shared_index: Path
) -> None:
    """Sequences that fail --recruit_evalue_cutoff must never reach a family.

    Query 4497037939_1_144 is the pinned example: pyhmmer *stores* 55 hits for it but
    *reports* 54. The 55th, 6320430079, is below the reporting threshold. The legacy
    script iterated the stored list and recruited it; extract_records must not.

    An end-to-end test cannot see this. The stray hit is removed later anyway, by the
    envelope-length filter, so the final families look the same either way. Only a
    direct assertion on extraction can catch a regression here.

    The same TopHits also proves streaming and prefetched targets agree exactly, which
    is what makes --prefetch_targets a pure memory/speed trade.
    """
    logger = logging.getLogger("test-search")
    with (
        pyhmmer.easel.SSIReader(shared_index) as reader,
        pyhmmer.easel.SequenceFile(small_fasta, digital=False, index=reader) as indexed_file,
    ):
        indexed = gf.IndexedSequences(indexed_file)
        seed = gf.run_initial_msa(
            [
                "4497037939_1_144",
                "2536035451_1_130",
                "1500182320",
                "211586000_1_131",
                "1692326086_1_136",
            ],
            indexed,
            4,
        )
        hmm = gf.run_hmmbuild(seed, "raw-query")

    results = []
    for prefetch in (False, True):
        with pyhmmer.easel.SequenceFile(
            small_fasta, digital=True, alphabet=gf.ALPHABET
        ) as targets_file:
            targets = targets_file.read_block() if prefetch else targets_file
            with gf.search(
                [hmm],
                targets,
                cpus=4,
                evalue=0.001,
                logger=logger,
                batch_number=1,
                round_number=1,
            ) as searched:
                results.append(next(searched))
    streaming, prefetched = results

    # The stored list still holds the sub-threshold hit; the reported view does not.
    assert len(streaming) == len(prefetched) == 55
    assert len(streaming.reported) == len(prefetched.reported) == 54
    assert _raw_signature(streaming) == _raw_signature(prefetched)

    stored_names = [hit.name for hit in streaming]
    extracted_names = [record[0] for record in gf.extract_records(streaming)]
    assert "6320430079" in stored_names
    assert "6320430079" not in extracted_names
    assert len(extracted_names) == len(gf.extract_records(prefetched))

    with (
        pyhmmer.easel.SSIReader(shared_index) as reader,
        pyhmmer.easel.SequenceFile(small_fasta, digital=False, index=reader) as indexed_file,
    ):
        # exit_flag=True waives the envelope-length filter, and an infinite cutoff the domain
        # filter, so nothing but the reporting threshold can be keeping 6320430079 out.
        recruited = gf.filter_hits(
            gf.extract_records(streaming),
            streaming.query.M,
            True,
            0.9,
            float("inf"),
            gf.IndexedSequences(indexed_file),
        )
    assert "6320430079" not in gf.unmask_sequence_names(recruited)


def test_extract_records_puts_top_scoring_domain_first() -> None:
    """A multi-domain top hit must contribute its best domain as MSA row 0."""
    top_hit = SimpleNamespace(
        name="top",
        length=120,
        domains=SimpleNamespace(
            reported=[
                SimpleNamespace(score=10.0, env_from=1, env_to=17, i_evalue=0.5),
                SimpleNamespace(score=90.0, env_from=22, env_to=120, i_evalue=1e-20),
            ]
        ),
    )
    lower_hit = SimpleNamespace(
        name="lower",
        length=100,
        domains=SimpleNamespace(
            reported=[SimpleNamespace(score=50.0, env_from=1, env_to=100, i_evalue=1e-9)]
        ),
    )

    records = gf.extract_records(SimpleNamespace(reported=[top_hit, lower_hit]))

    assert records == [
        ("top", 120, 22, 120, 1e-20),
        ("top", 120, 1, 17, 0.5),
        ("lower", 100, 1, 100, 1e-9),
    ]


@pytest.mark.parametrize(
    ("lengths", "expected"),
    [
        ([40, 100, 95], [100, 40, 95]),  # a fragment ranks first
        ([400, 60, 100], [100, 400, 60]),  # an unsplit repeat region ranks first
        ([89, 90], [90, 89]),
        ([151, 150], [150, 151]),
        ([110, 100], [110, 100]),  # the first one fits: ranking decides, not length
        ([40, 400], [40, 400]),  # nothing fits
        ([40], [40]),
    ],
)
def test_representative_is_the_best_ranked_sequence_that_fits_the_model(
    lengths: list[int], expected: list[int]
) -> None:
    sequences = [gf.Sequence(f"s{length}", "A" * length) for length in lengths]
    ordered = gf.lead_with_representative(sequences, 100, 0.9)
    assert [len(sequence.seq) for sequence in ordered] == expected


def test_family_led_by_a_fragment_is_kept_with_a_full_length_representative() -> None:
    """The top hit's best domain is a fragment, too short for a representative."""
    residues = "MKVLAAGIVGLCAKAYLEHG"
    family = gf.Family(
        "repeat",
        ["repeat", "full"],
        hmm=gf.run_hmmbuild(
            text_msa(["a", "b"], [residues, residues], "x" * 20).digitize(gf.ALPHABET), "probe"
        ),
        records=[("repeat", 20, 1, 8, 0.0), ("full", 20, 1, 20, 0.0)],
        qlen=20,
    )
    family.finish(
        family_options(discard_min_rep_length=10, discard_min_starting_membership=0.0),
        FakeSequences({"repeat": residues, "full": residues}),
    )
    assert family.state is gf.FamilyState.SUCCESSFUL
    assert gf.unmask_sequence_names(gf.Sequence(name, "") for name in family.full_msa.names) == [
        "full",
        "repeat",
    ]


def test_prefetch_end_to_end_equivalence(
    tmp_path: Path,
    baseline_output: Path,
    fixture_directory: Path,
    small_fasta: Path,
    shared_index: Path,
) -> None:
    output = run_pipeline(
        tmp_path / "prefetch",
        cli_args(
            fixture_directory / "clustering.tsv",
            small_fasta,
            fasta_index=shared_index,
            prefetch=True,
        ),
    )
    assert scientific_artifacts(output) == scientific_artifacts(baseline_output)


def test_streaming_does_not_read_block(
    tmp_path: Path,
    fixture_directory: Path,
    small_fasta: Path,
    shared_index: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    original = pyhmmer.easel.SequenceFile.read_block

    def fail_read_block(self: object, *args: object, **kwargs: object) -> object:
        pytest.fail("streaming mode must not call SequenceFile.read_block")

    monkeypatch.setattr(pyhmmer.easel.SequenceFile, "read_block", fail_read_block)
    run_pipeline(
        tmp_path / "streaming",
        cli_args(
            fixture_directory / "clustering.tsv",
            small_fasta,
            fasta_index=shared_index,
        ),
    )
    monkeypatch.setattr(pyhmmer.easel.SequenceFile, "read_block", original)


def test_extracted_records_do_not_retain_pyhmmer_results(
    small_fasta: Path, shared_index: Path
) -> None:
    logger = logging.getLogger("test-records")
    with (
        pyhmmer.easel.SSIReader(shared_index) as reader,
        pyhmmer.easel.SequenceFile(small_fasta, digital=False, index=reader) as indexed_file,
        pyhmmer.easel.SequenceFile(small_fasta, digital=True, alphabet=gf.ALPHABET) as targets,
    ):
        seed = gf.run_initial_msa(
            ["4706047775", "3573189919_79_196", "2632373804_177_299"],
            gf.IndexedSequences(indexed_file),
            1,
        )
        hmm = gf.run_hmmbuild(seed, "records")
        with gf.search(
            [hmm],
            targets,
            cpus=1,
            evalue=0.001,
            logger=logger,
            batch_number=1,
            round_number=1,
        ) as searched:
            records = gf.extract_records(next(searched))
    assert records and all(type(record) is tuple for record in records)
    assert not any(type(item).__name__ == "TopHits" for item in gc.get_referents(records))


@pytest.mark.parametrize(
    ("change", "expected"),
    [
        ({"chunk_id": "../evil"}, "chunk_id"),
        ({"cpus": 0}, "cpus"),
        ({"min_column_occupancy": 1.1}, "min_column_occupancy"),
        ({"discard_min_rep_length": 3000}, "minimum"),
        ({"recruit_evalue_cutoff": float("inf")}, "finite"),
        ({"recruit_evalue_cutoff": float("nan")}, "finite"),
    ],
)
def test_validation_precedes_output_creation(
    tmp_path: Path,
    fixture_directory: Path,
    small_fasta: Path,
    change: dict[str, object],
    expected: str,
) -> None:
    arguments = gf.parse_args(cli_args(fixture_directory / "clustering.tsv", small_fasta))
    for name, value in change.items():
        setattr(arguments, name, value)
    with contextlib.chdir(tmp_path), pytest.raises(ValueError, match=expected):
        gf.validate_inputs(arguments)
    assert not (tmp_path / "output").exists()


def test_gzip_and_malformed_tsv_rejected_before_outputs(
    tmp_path: Path, fixture_directory: Path, small_fasta: Path
) -> None:
    gzip_options = gf.parse_args(
        cli_args(
            fixture_directory / "clustering.tsv",
            fixture_directory / "mgnifams_input_small.fa.gz",
        )
    )
    with contextlib.chdir(tmp_path), pytest.raises(ValueError, match="uncompressed"):
        gf.validate_inputs(gzip_options)

    malformed = tmp_path / "malformed.tsv"
    malformed.write_text("a\tb\textra\n")
    malformed_options = gf.parse_args(cli_args(malformed, small_fasta))
    with contextlib.chdir(tmp_path), pytest.raises(ValueError, match="exactly two"):
        gf.validate_inputs(malformed_options)
    assert not (tmp_path / "output").exists()


def test_hmmalign_forwards_cpus(monkeypatch: pytest.MonkeyPatch) -> None:
    observed = {}

    def fake_hmmalign(
        _hmm: object, _sequences: object, *, cpus: int, trim: bool
    ) -> pyhmmer.easel.TextMSA:
        observed.update(cpus=cpus, trim=trim)
        return text_msa(["a"], ["AAAA"], "xxxx")

    monkeypatch.setattr(pyhmmer.hmmer, "hmmalign", fake_hmmalign)
    gf.run_hmmalign(object(), [gf.Sequence("a", "AAAA")], 3)
    assert observed == {"cpus": 3, "trim": False}


def test_write_fasta_adds_the_stockholm_rows_and_changes_nothing_else(
    tmp_path: Path,
    baseline_output: Path,
    fixture_directory: Path,
    small_fasta: Path,
    shared_index: Path,
) -> None:
    arguments = cli_args(
        fixture_directory / "clustering.tsv", small_fasta, fasta_index=shared_index
    )
    output = run_pipeline(tmp_path, [*arguments, "--write_fasta"])

    expected = scientific_artifacts(baseline_output)
    assert not any((baseline_output / name).exists() for name in gf.FASTA_DIRECTORIES)
    for name, contents in list(expected.items()):
        directory, _, filename = name.partition("/")
        if directory not in ("seed_msa", "full_msa"):
            continue
        family = filename.removesuffix(".sto.gz")
        # Pfam format: one "name row" line per sequence.
        lines = gzip.decompress(contents).decode().splitlines()
        rows = [line.split() for line in lines if line and not line.startswith(("#", "//"))]
        aligned = [(name, row.replace(".", "-").upper()) for name, row in rows]
        expected[f"{directory}_fasta/{family}.fas.gz"] = fasta_text(aligned, 100)
        if directory == "full_msa":
            members = [(name, row.replace("-", "")) for name, row in aligned]
            expected[f"members/{family}.faa.gz"] = fasta_text(members, 60)

    actual = {
        name: gzip.decompress(contents) if name.startswith(gf.FASTA_DIRECTORIES) else contents
        for name, contents in scientific_artifacts(output).items()
    }
    assert actual == expected
    assert sum(name.startswith("members/") for name in actual) == 3


def fasta_text(records: list[tuple[str, str]], width: int) -> bytes:
    return "".join(
        f">{name}\n" + "".join(f"{line}\n" for line in re.findall(f".{{1,{width}}}", row))
        for name, row in records
    ).encode()


def test_declared_outputs_parse_and_long_fixture_runs(
    tmp_path: Path,
    baseline_output: Path,
    fixture_directory: Path,
    extra_fasta: Path,
) -> None:
    for directory in gf.FAMILY_DIRECTORIES:
        assert (baseline_output / directory).is_dir()
    for name in (
        "chunk.log",
        "chunk_families.tsv",
        "chunk_discarded.csv",
        "chunk_successful.txt",
        "chunk_converged.txt",
        "chunk_metadata.csv",
        "chunk_reps.fasta.gz",
    ):
        assert (baseline_output / name).is_file()
    for path in (baseline_output / "hmm").glob("*.hmm.gz"):
        with pyhmmer.plan7.HMMFile(path) as hmm_file:
            hmm = hmm_file.read()
        assert hmm is not None
        # The family name lives on the HMM, not in the Stockholm files.
        assert hmm.name == path.name.removesuffix(".hmm.gz")
    for directory in ("seed_msa", "full_msa"):
        for path in (baseline_output / directory).glob("*.sto.gz"):
            family_name = path.name.removesuffix(".sto.gz")
            contents = gzip.decompress(path.read_bytes())
            assert contents.startswith(b"# STOCKHOLM 1.0")
            # The family names itself, and carries no hmmalign posterior annotation.
            assert f"#=GF ID {family_name}".encode() in contents
            assert b"#=GR" not in contents
            assert b"PP_cons" not in contents
            with pyhmmer.easel.MSAFile(path, digital=False) as msa_file:
                msa = msa_file.read()
            assert msa is not None
            # Every row is renumbered onto its parent protein, with no padding left over.
            for name in msa.names:
                assert name == name.strip()
    assert len(csv_rows(baseline_output / "chunk_metadata.csv", gf.METADATA_HEADER)) == 3

    long_output = run_pipeline(
        tmp_path / "long",
        cli_args(fixture_directory / "cluster_long.tsv", extra_fasta, chunk="long"),
    )
    assert (long_output / "long_successful.txt").read_text().strip()
    assert (long_output / f"{extra_fasta.name}.ssi").is_file()


def test_v2_full_tsv_fixture_contains_only_clusters_with_four_or_more_members(
    fixture_directory: Path, v2_fasta: Path
) -> None:
    clusters = gf.load_clusters(fixture_directory / "mgnifams_v2.tsv")

    assert len(clusters) == 14
    assert sum(map(len, clusters.values())) == 84
    assert min(map(len, clusters.values())) >= 4
    with v2_fasta.open() as fasta:
        assert sum(line.startswith(">") for line in fasta) == 26_949


def test_v2_full_tsv_end_to_end(
    fixture_directory: Path,
    v2_fasta: Path,
    v2_output: Path,
) -> None:
    representatives = list(gf.load_clusters(fixture_directory / "mgnifams_v2.tsv"))
    discarded = csv_rows(v2_output / "v2_discarded.csv", gf.DISCARDED_HEADER)
    discarded_representatives = {line.split(",", 1)[0] for line in discarded}
    successful = (v2_output / "v2_successful.txt").read_text().splitlines()

    assert discarded == [
        "3466270235_168_276,family representative length too small,86",
        "825086527_135_242,family representative length too small,99",
    ]
    assert successful == [
        representative
        for representative in representatives
        if representative not in discarded_representatives
    ]
    assert (v2_output / "v2_converged.txt").read_text().splitlines() == [
        f"v2_{n}" for n in range(5, 13)
    ]

    metadata = csv_rows(v2_output / "v2_metadata.csv", gf.METADATA_HEADER)
    assert [line.split(",", 1)[0] for line in metadata] == [f"v2_{n}" for n in range(1, 13)]
    assert len((v2_output / "v2_families.tsv").read_text().splitlines()) == 392
    for directory in gf.FAMILY_DIRECTORIES:
        assert len(list((v2_output / directory).iterdir())) == 12
    assert (v2_output / f"{v2_fasta.name}.ssi").is_file()


def test_published_model_finds_the_published_members(
    tmp_path: Path, fixture_directory: Path, v2_fasta: Path
) -> None:
    """The HMM on disk must be the model that recruited the family, not a second build.

    Every member must also be a significant domain by itself, not only part of a sequence
    that is.

    HMM files hold rounded numbers, so a border can move by a residue in principle; on this
    data none does. Runs with the default length limits, which keep all 14 families:
    `v2_output` drops the one whose match columns moved in its last round.
    """
    clusters = fixture_directory / "mgnifams_v2.tsv"
    gf.main(["-c", str(clusters), "-f", str(v2_fasta), "-n", "v2", "--output_dir", str(tmp_path)])
    members: dict[str, set[str]] = {}
    for line in (tmp_path / "v2_families.tsv").read_text().splitlines():
        family_id, member = line.split("\t")
        members.setdefault(family_id, set()).add(member)
    assert len(members) == 14

    with pyhmmer.easel.SequenceFile(v2_fasta, digital=True, alphabet=gf.ALPHABET) as handle:
        targets = handle.read_block()
    lost = {}
    weak = {}
    for name, expected in members.items():
        hmm_path = tmp_path / "hmm" / f"{name}.hmm.gz"
        with pyhmmer.plan7.HMMFile(hmm_path) as handle:
            hmm = handle.read()
        (hits,) = pyhmmer.hmmer.hmmsearch([hmm], targets, cpus=1, E=0.001, seed=42)
        found = {}
        for hit in hits.reported:
            parent, start = gf.split_slice_name(hit.name, hit.length) or (hit.name, 1)
            for domain in hit.domains.reported:
                bounds = (domain.env_from, domain.env_to)
                whole = parent == hit.name and bounds == (1, hit.length)
                region = f"/{bounds[0] + start - 1}-{bounds[1] + start - 1}"
                found[hit.name if whole else parent + region] = domain.i_evalue
        if expected - found.keys():
            lost[name] = expected - found.keys()
        above = {member for member in expected & found.keys() if found[member] > 0.001}
        if above:
            weak[name] = above

        # The seed, the full alignment and the model must agree on the match columns.
        rows = [line.split() for line in gzip.decompress(hmm_path.read_bytes()).splitlines()]
        seed_columns = [int(row[21]) for row in rows if len(row) == 26 and row[0].isdigit()]
        with pyhmmer.easel.MSAFile(tmp_path / "seed_msa" / f"{name}.sto.gz") as handle:
            seed_rf = handle.read().reference
        with pyhmmer.easel.MSAFile(tmp_path / "full_msa" / f"{name}.sto.gz") as handle:
            full_rf = handle.read().reference
        assert (tmp_path / "rf" / f"{name}.txt").read_text() == seed_rf
        assert [i for i, mark in enumerate(seed_rf, 1) if mark == "x"] == seed_columns
        assert full_rf.count("x") == hmm.M
        assert hmm.reference == "x" * hmm.M
    assert lost == {}
    assert weak == {}


def test_two_chunks_never_share_a_family_id(
    tmp_path: Path, fixture_directory: Path, v2_fasta: Path
) -> None:
    """`compute_clans` reads the family files of many chunks as one input."""
    rows = (fixture_directory / "mgnifams_v2.tsv").read_text().splitlines(keepends=True)
    representatives = list(dict.fromkeys(row.split("\t")[0] for row in rows))
    members = []
    for chunk, wanted in (("a", representatives[:4]), ("b", representatives[4:8])):
        clusters = tmp_path / f"{chunk}.tsv"
        clusters.write_text("".join(row for row in rows if row.split("\t")[0] in wanted))
        output = tmp_path / "output"
        arguments = ["-c", str(clusters), "-f", str(v2_fasta), "-n", chunk]
        gf.main([*arguments, "--output_dir", str(output)])
        members.append(str(output / f"{chunk}_families.tsv"))
        ids = [f"{chunk}_{n}" for n in range(1, 5)]
        metadata = csv_rows(output / f"{chunk}_metadata.csv", gf.METADATA_HEADER)
        assert [line.split(",")[0] for line in metadata] == ids
        assert set((output / f"{chunk}_converged.txt").read_text().splitlines()) <= set(ids)

    compute_clans.main(
        ["--members", *members, "--fasta_file", str(v2_fasta), "--output_dir", str(tmp_path)]
    )
    (summary,) = tmp_path.glob("*_summary.json")
    assert json.loads(summary.read_text())["counts"]["families"] == 8


def test_output_dir_override(
    tmp_path: Path,
    fixture_directory: Path,
    small_fasta: Path,
    shared_index: Path,
) -> None:
    run_directory = tmp_path / "run"
    run_directory.mkdir()
    output = tmp_path / "results"
    arguments = cli_args(
        fixture_directory / "clustering.tsv", small_fasta, fasta_index=shared_index
    )
    with contextlib.chdir(run_directory):
        gf.main([*arguments, "--output_dir", str(output)])

    assert all((output / directory).is_dir() for directory in gf.FAMILY_DIRECTORIES)
    assert not (run_directory / "output").exists()


def test_cli_dispatches_to_generate_families(monkeypatch: pytest.MonkeyPatch) -> None:
    """`mgnifam generate_families ...` forwards its arguments untouched."""
    received: list[list[str]] = []
    monkeypatch.setitem(cli.COMMANDS, "generate_families", lambda argv: received.append(list(argv)))
    cli.main(["generate_families", "--cpus", "4", "--prefetch_targets"])
    assert received == [["--cpus", "4", "--prefetch_targets"]]


def test_cli_rejects_unknown_command() -> None:
    with pytest.raises(SystemExit) as excinfo:
        cli.main(["merge_families"])
    assert excinfo.value.code == 2


def test_cli_reports_version(capsys: pytest.CaptureFixture[str]) -> None:
    with pytest.raises(SystemExit) as excinfo:
        cli.main(["--version"])
    assert excinfo.value.code == 0
    assert capsys.readouterr().out.strip() == __version__


def test_console_script_and_module_entry_points_agree() -> None:
    """The `mgnifam` script and `python -m mgnifam` are the same program."""
    script = subprocess.run(["mgnifam", "--version"], capture_output=True, text=True, check=True)
    module = subprocess.run(
        [sys.executable, "-m", "mgnifam", "--version"], capture_output=True, text=True, check=True
    )
    assert script.stdout == module.stdout == f"{__version__}\n"


def test_clip_ends_keeps_every_column_above_the_occupancy_threshold() -> None:
    """Both gappy ends are trimmed, and the outermost passing columns survive.

    The legacy script built an end-exclusive `range(start, end)` over inclusive bounds and
    so discarded the last column that passed. Fixed in 1.0.0; this pins the fix.
    """
    # Columns 0-1 and 8-9 are 25% occupied, columns 2-7 are full.
    rows = ["--ABCDEF--", "--ABCDEF--", "--ABCDEF--", "XXABCDEFXX"]

    assert gf.calculate_trim_positions(rows, 0.5) == (2, 7)

    msa = pyhmmer.easel.TextMSA(
        name="t",
        sequences=[
            pyhmmer.easel.TextSequence(name=f"s{index}", sequence=row)
            for index, row in enumerate(rows)
        ],
    )
    clipped = list(gf.clip_ends(msa, 0.5).alignment)

    # Column 7 ("F") passed the threshold and is retained; the gappy flanks are gone.
    assert clipped == ["ABCDEF"] * 4


def test_clip_ends_returns_the_alignment_unchanged_when_no_column_passes() -> None:
    """No qualifying column means nothing to trim, not "trim everything but the last".

    `np.argmax` over an all-False array returns 0, which is how the legacy script silently
    reported the full span here and dropped the final column. `calculate_trim_positions`
    now returns None so the caller can tell the two cases apart.
    """
    rows = ["-A-", "---", "---", "---"]
    assert gf.calculate_trim_positions(rows, 0.5) is None

    msa = pyhmmer.easel.TextMSA(
        name="t",
        sequences=[
            pyhmmer.easel.TextSequence(name=f"s{index}", sequence=row)
            for index, row in enumerate(rows)
        ],
    )
    assert list(gf.clip_ends(msa, 0.5).alignment) == rows


def test_clip_ends_drops_a_column_exactly_at_the_limit() -> None:
    # Both outer columns are exactly half residues.
    rows = ["AAA", "AAA", "-A-", "-A-"]
    assert gf.calculate_trim_positions(rows, 0.5) == (1, 1)


def test_clip_ends_is_identity_when_every_column_passes() -> None:
    rows = ["ABC"] * 4
    assert gf.calculate_trim_positions(rows, 0.5) == (0, 2)

    msa = pyhmmer.easel.TextMSA(
        name="t",
        sequences=[
            pyhmmer.easel.TextSequence(name=f"s{index}", sequence=row)
            for index, row in enumerate(rows)
        ],
    )
    assert list(gf.clip_ends(msa, 0.5).alignment) == rows


def test_clip_ends_does_not_build_a_matrix_of_the_alignment() -> None:
    """Peak memory stays far below one byte per cell: the first seed holds a whole cluster."""
    msa = pyhmmer.easel.TextMSA(
        name="t",
        sequences=[
            pyhmmer.easel.TextSequence(name=f"s{index}", sequence="-" + "A" * 998 + "-")
            for index in range(1000)
        ],
    )
    tracemalloc.start()
    try:
        gf.clip_ends(msa, 0.5)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert peak < 500_000


def test_long_member_tails_do_not_stretch_the_first_model(tmp_path: Path) -> None:
    """One long member must not cost the others their family.

    `hmmbuild` ignores the end gaps of rows far shorter than the alignment, so unclipped
    tails become match states, and no ordinary member then covers enough of the model.
    """
    generator = random.Random(1)

    def residues(length: int) -> str:
        return "".join(generator.choices("ACDEFGHIKLMNPQRSTVWY", k=length))

    core = residues(120)
    members = {
        f"p{number}": "".join(
            residues(1) if generator.random() < 0.35 else residue for residue in core
        )
        for number in range(1, 11)
    }
    members["p10"] = residues(200) + members["p10"] + residues(200)
    fasta = tmp_path / "long_member.fa"
    fasta.write_text("".join(f">{name}\n{sequence}\n" for name, sequence in members.items()))
    clusters = tmp_path / "clusters.tsv"
    clusters.write_text("".join(f"p1\t{name}\n" for name in members))

    output = run_pipeline(tmp_path / "run", cli_args(clusters, fasta))

    assert csv_rows(output / "chunk_discarded.csv", gf.DISCARDED_HEADER) == []
    families = (output / "chunk_families.tsv").read_text().splitlines()
    assert {row.split("\t")[1].partition("/")[0] for row in families} == set(members)


def histogram_of(values: object) -> dict[str, int]:
    return {str(value): count for value, count in Counter(values).items()}  # type: ignore[call-overload]


def test_stats_file_matches_aggregates(v2_output: Path) -> None:
    """The MultiQC summary is a projection of the chunk's own CSVs, nothing more."""
    stats = json.loads((v2_output / "v2_mgnifam_stats.json").read_text())
    assert next(iter(stats)) == "tool"
    # Readable by whoever can read the CSVs beside it: the umask applies, not a forced 0600.
    mode = (v2_output / "v2_mgnifam_stats.json").stat().st_mode
    assert mode == (v2_output / "v2_metadata.csv").stat().st_mode
    assert {key: stats[key] for key in ("tool", "schema_version", "version", "command")} == {
        "tool": "mgnifam",
        "schema_version": gf.STATS_SCHEMA_VERSION,
        "version": __version__,
        "command": "generate_families",
    }
    assert (stats["chunk_id"], stats["exit_status"]) == ("v2", 0)
    # Only result-changing flags: cpus, batch size, prefetch and paths would break the
    # byte-reproducibility the other tests hold this file to.
    assert list(stats["parameters"]) == list(gf.STATS_PARAMETERS)
    assert stats["parameters"]["discard_min_rep_length"] == 100

    with (v2_output / "v2_metadata.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    with (v2_output / "v2_discarded.csv").open(newline="") as handle:
        reasons = [row["reason"] for row in csv.DictReader(handle)]
    assert stats["families"] == {
        "input": 14,
        "successful": 12,
        "discarded": 2,
        "converged": 8,
        "crashed": 0,
        "missing_members": 0,
        "with_missing_members": 0,
    }
    assert stats["discard_reasons"] == dict(Counter(reasons))
    assert stats["histograms"] == {
        "seed_msa_size": histogram_of(int(row["seed_msa_size"]) for row in rows),
        "full_msa_size": histogram_of(int(row["full_msa_size"]) for row in rows),
        "model_length": histogram_of(len(row["consensus_sequence"]) for row in rows),
        "representative_length": histogram_of(int(row["rep_length"]) for row in rows),
    }
    for counts in stats["histograms"].values():
        assert list(counts) == sorted(counts, key=int)
    for row in rows:
        assert int(row["consensus_length"]) == len(row["consensus_sequence"])
        with pyhmmer.easel.MSAFile(v2_output / "seed_msa" / f"{row['family_id']}.sto.gz") as msa:
            assert int(row["seed_msa_size"]) == len(msa.read().names)


def test_members_missing_from_the_fasta_are_reported(tmp_path: Path) -> None:
    """Names in the wrong form discard a family with an ordinary reason, so say it aloud."""
    fasta = tmp_path / "db.fa"
    fasta.write_text(">p1\nMKVLAAGIVG\n>p2\nMKVLAAGIVG\n")
    clusters = tmp_path / "clusters.tsv"
    absent = [f"p{number}/1-9" for number in range(2, 6)]
    clusters.write_text(
        "".join(f"p1\t{name}\n" for name in ("p1", *absent)) + "p2\tp2\np2\tp1/1-9\n"
    )

    output = run_pipeline(tmp_path / "run", cli_args(clusters, fasta))

    warnings = [
        line.partition(" - WARNING - ")[2]
        for line in (output / "chunk.log").read_text().splitlines()
        if " - WARNING - " in line
    ]
    assert warnings == [
        "family p1: 4 of 5 members not in the FASTA (p2/1-9, p3/1-9, p4/1-9, ...)",
        "family p2: 1 of 2 members not in the FASTA (p1/1-9)",
    ]
    families = json.loads((output / "chunk_mgnifam_stats.json").read_text())["families"]
    assert (families["missing_members"], families["with_missing_members"]) == (5, 2)
    assert families["discarded"] == 2


def test_empty_chunk_writes_an_all_zero_summary(
    tmp_path: Path, small_fasta: Path, shared_index: Path
) -> None:
    clusters = tmp_path / "empty.tsv"
    clusters.write_text("")
    output = run_pipeline(
        tmp_path / "run", cli_args(clusters, small_fasta, fasta_index=shared_index)
    )

    stats = json.loads((output / "chunk_mgnifam_stats.json").read_text())
    assert set(stats["families"].values()) == {0}
    assert stats["discard_reasons"] == {}
    assert all(counts == {} for counts in stats["histograms"].values())
    # `CHUNK_SUFFIXES` guards the inputs, so it must name every file a run writes.
    assert {path.name for path in output.iterdir() if path.is_file()} == {
        f"chunk{suffix}" for suffix in gf.CHUNK_SUFFIXES
    }


@pytest.mark.parametrize("alias", ["direct", "symlink", "hardlink"])
@pytest.mark.parametrize(
    "name",
    [
        *(f"a{suffix}" for suffix in gf.CHUNK_SUFFIXES),
        "db.fa.ssi",
        "rf/a_1.txt",
        "members/a_1.faa.gz",
    ],
)
def test_outputs_cannot_replace_the_clusters_file(
    tmp_path: Path, fixture_directory: Path, small_fasta: Path, name: str, alias: str
) -> None:
    fasta = tmp_path / "db.fa"
    fasta.symlink_to(small_fasta)
    output = tmp_path / "output"
    destination = output / name
    destination.parent.mkdir(parents=True)
    clusters = destination if alias == "direct" else tmp_path / "clusters.tsv"
    shutil.copyfile(fixture_directory / "clustering.tsv", clusters)
    if alias == "symlink":
        destination.symlink_to(clusters)
    elif alias == "hardlink":
        destination.hardlink_to(clusters)
    # A finished run's stats file is the first thing a run deletes, so it must survive too.
    if name != "a_mgnifam_stats.json":
        (output / "a_mgnifam_stats.json").write_text("{}")
    before = {p: p.read_bytes() for p in tmp_path.rglob("*") if p.is_file()}

    with contextlib.chdir(tmp_path), pytest.raises(ValueError, match="overlaps an input"):
        gf.main(cli_args(clusters, fasta, chunk="a"))
    assert {p: p.read_bytes() for p in tmp_path.rglob("*") if p.is_file()} == before


@pytest.mark.parametrize("source", ["fasta", "index"])
def test_outputs_cannot_replace_the_database_or_its_index(
    tmp_path: Path, fixture_directory: Path, small_fasta: Path, shared_index: Path, source: str
) -> None:
    destination = tmp_path / "output" / "a_metadata.csv"
    destination.parent.mkdir()
    shutil.copyfile(small_fasta if source == "fasta" else shared_index, destination)
    before = destination.read_bytes()
    fasta, index = (destination, shared_index) if source == "fasta" else (small_fasta, destination)

    with contextlib.chdir(tmp_path), pytest.raises(ValueError, match="overlaps an input"):
        gf.main(cli_args(fixture_directory / "clustering.tsv", fasta, chunk="a", fasta_index=index))
    assert destination.read_bytes() == before
    assert list(destination.parent.iterdir()) == [destination]


def test_rerun_keeps_the_files_of_a_chunk_with_a_similar_name(
    tmp_path: Path, small_fasta: Path, shared_index: Path
) -> None:
    clusters = tmp_path / "empty.tsv"
    clusters.write_text("")
    foreign, own = [], []
    for directory, suffix in gf.ARTIFACT_SUFFIXES.items():
        folder = tmp_path / "output" / directory
        folder.mkdir(parents=True)
        foreign += [folder / f"{chunk}_1{suffix}" for chunk in ("a_1.2", "a_b", "a_1", "xa")]
        own.append(folder / f"a_1{suffix}")
    for path in foreign + own:
        path.touch()

    run_pipeline(tmp_path, cli_args(clusters, small_fasta, chunk="a", fasta_index=shared_index))
    assert all(path.exists() for path in foreign)
    assert not any(path.exists() for path in own)


def test_failed_stats_commit_exits_one_and_leaves_no_stats(
    tmp_path: Path,
    fixture_directory: Path,
    small_fasta: Path,
    shared_index: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # An explicit index, so the SSI build's own `os.replace` is never what fails here.
    def refuse(*_: object) -> None:
        raise OSError("synthetic replace failure")

    monkeypatch.setattr(gf.os, "replace", refuse)
    run_directory = tmp_path / "stats-failure"
    with pytest.raises(SystemExit) as excinfo:
        run_pipeline(
            run_directory,
            cli_args(fixture_directory / "clustering.tsv", small_fasta, fasta_index=shared_index),
        )

    assert excinfo.value.code == 1
    output = run_directory / "output"
    assert not (output / "chunk_mgnifam_stats.json").exists()
    assert not list(output.glob("*.tmp"))
    assert "stats commit failed" in (output / "chunk.log").read_text()
