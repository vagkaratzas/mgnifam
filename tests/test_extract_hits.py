"""Tests for `mgnifam extract_hits`.

The expected records are those of the two nf-core/proteinfamilies scripts that this command
replaces, `filter_recruited.py` and `split_family_hits.py`, run on the same rows.
"""

import gzip
from pathlib import Path

import pytest

from mgnifam import cli
from mgnifam.generate_families import build_ssi_index

SEQUENCES = {
    "whole": "ACDEFGHIKL",
    "sp|P1|X_Y": "MKLVacdeWY",  # masked residues stay lower-case
    "par/11-20": "CCDDEEFFGG",  # two slices of one protein that overlap in 16-20
    "par/16-25": "EFFGGHHIIK",
    "odd/1-3": "ACDEFGHIKL",  # ends like a region that it is not
    "a/b": "ACDEFGHIKL",
}
MODEL_LENGTH = 5


def row(
    family: str,
    protein: str,
    start: int,
    end: int,
    evalue: str = "1e-9",
    *,
    sequence_evalue: str = "1e-9",
    description: str = "-",
) -> str:
    return (
        f"{protein} - 10 {family} - {MODEL_LENGTH} {sequence_evalue} 9 0 1 1 1e-9 {evalue} 9 0 "
        f"1 5 1 9 {start} {end} 0.9 {description}\n"
    )


# Family: its rows, then the records they give.
FAMILIES = {
    "coverage": (
        # 4 of 5 positions is 0.8, the envelope counts and not the alignment beside it
        [row("coverage", "whole", 2, 5), row("coverage", "a/b", 2, 6)],
        [("a/b/2-6", "CDEFG")],
    ),
    "evalue": (
        [
            row("evalue", "whole", 1, 5, "0.0011"),
            row("evalue", "whole", 6, 10, "0.001", sequence_evalue="5"),
        ],
        [("whole/6-10", "GHIKL")],
    ),
    "names": (
        [
            row("names", "whole", 1, 10),
            row("names", "sp|P1|X_Y", 3, 8),
            row("names", "par/11-20", 1, 10),
            row("names", "par/11-20", 2, 9),
            row("names", "odd/1-3", 2, 6),
        ],
        [
            ("whole", "ACDEFGHIKL"),
            ("sp|P1|X_Y/3-8", "LVacde"),
            ("par/11-20", "CCDDEEFFGG"),
            ("par/12-19", "CDDEEFFG"),
            ("odd/2-6", "CDEFG"),
        ],
    ),
    # The same row twice, and one region found in two slices. The order is that of the table.
    "duplicates": (
        [
            row("duplicates", "whole", 3, 9),
            row("duplicates", "par/16-25", 1, 5),
            row("duplicates", "whole", 3, 9),
            row("duplicates", "par/11-20", 6, 10),
            row("duplicates", "whole", 1, 5),
        ],
        [("whole/3-9", "DEFGHIK"), ("par/16-20", "EFFGG"), ("whole/1-5", "ACDEF")],
    ),
    "malformed": (
        [
            "\n",
            "whole - 10 malformed\n",
            row("malformed", "whole", 1, 5).replace(" 0.9", ""),
            row("malformed", "whole", 1, 5).replace(" 1 5 0.9", " x 5 0.9"),
        ],
        [("whole/1-5", "ACDEF")],
    ),
    "nohits": ([row("nohits", "whole", 1, 5, "1")], []),
}


def write_fasta(path: Path, sequences: dict[str, str]) -> Path:
    path.write_text("".join(f">{n} text\n{s[:6]}\n{s[6:]}\n" for n, s in sequences.items()))
    return path


def write_table(path: Path, rows: list[str]) -> Path:
    content = "".join(["# target name\n", *rows, "#\n# [ok]\n"]).encode()
    path.write_bytes(gzip.compress(content) if path.suffix == ".gz" else content)
    return path


@pytest.fixture
def fasta(tmp_path: Path) -> Path:
    return write_fasta(tmp_path / "db.fa", SEQUENCES)


def run(output: Path, fasta: Path, *tables: Path, extra: tuple[str, ...] = ()) -> dict[str, bytes]:
    cli.main(
        [
            *("extract_hits", "--domtbl", *map(str, tables)),
            *("-f", str(fasta), "--output_dir", str(output), *extra),
        ]
    )
    return {
        path.name.removesuffix(".faa.gz"): gzip.decompress(path.read_bytes())
        for path in output.glob("*.faa.gz")
    }


def failure(
    capsys: pytest.CaptureFixture[str], status: int, *args: object, **kwargs: object
) -> str:
    with pytest.raises(SystemExit) as error:
        run(*args, **kwargs)  # type: ignore[arg-type]
    assert error.value.code == status
    return capsys.readouterr().err


@pytest.mark.parametrize("suffix", [".domtbl", ".domtbl.gz"])
def test_records_of_many_tables_and_of_one(tmp_path: Path, fasta: Path, suffix: str) -> None:
    """A family without a kept domain gets no file."""
    expected = {
        family: "".join(f">{name}\n{residues}\n" for name, residues in records).encode()
        for family, (_, records) in FAMILIES.items()
        if records
    }
    tables = [write_table(tmp_path / f"{f}{suffix}", rows) for f, (rows, _) in FAMILIES.items()]
    assert run(tmp_path / "many", fasta, *tables) == expected

    # Rows of the families take turns, so grouping cannot rely on them being together.
    longest = max(len(rows) for rows, _ in FAMILIES.values())
    mixed = [rows[i] for i in range(longest) for rows, _ in FAMILIES.values() if i < len(rows)]
    assert run(tmp_path / "one", fasta, write_table(tmp_path / f"all{suffix}", mixed)) == expected


def test_thresholds_are_options(tmp_path: Path, fasta: Path) -> None:
    table = write_table(
        tmp_path / "t.domtbl", [row("f", "whole", 2, 5), row("f", "whole", 1, 5, "0.0011")]
    )
    assert run(tmp_path / "strict", fasta, table) == {}
    options = ("--min_model_coverage", "0.8", "--evalue_threshold", "0.01")
    records = run(tmp_path / "loose", fasta, table, extra=options)
    assert records == {"f": b">whole/2-5\nCDEF\n>whole/1-5\nACDEF\n"}


def test_a_family_in_two_tables_stops_the_run(
    tmp_path: Path, fasta: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """Also when one of the tables has no kept domain for it. Nothing is left behind."""
    first = write_table(tmp_path / "1.domtbl", [row("ok", "a/b", 1, 5), row("f", "whole", 1, 5)])
    second = write_table(tmp_path / "2.domtbl", [row("f", "whole", 1, 5, "1")])
    output = tmp_path / "out"
    message = failure(capsys, 1, output, fasta, first, second)
    assert "family 'f' is in" in message
    assert str(first) in message and str(second) in message
    assert [path.name for path in output.iterdir()] == ["db.fa.ssi"]


def test_files_of_an_earlier_run_are_refused(
    tmp_path: Path, fasta: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    table = write_table(tmp_path / "t.domtbl", [row("f", "whole", 1, 5)])
    run(tmp_path / "out", fasta, table)
    assert "already holds" in failure(capsys, 2, tmp_path / "out", fasta, table)


def test_a_family_name_cannot_leave_the_output_directory(
    tmp_path: Path, fasta: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    table = write_table(tmp_path / "t.domtbl", [row("../f", "whole", 1, 5)])
    assert "cannot name a file" in failure(capsys, 1, tmp_path / "out", fasta, table)


@pytest.mark.parametrize(
    "indexed",
    [
        {"another": "ACDEFG", **SEQUENCES},  # every offset is wrong
        {"a": "ACDEFGH", "whole": "ACDEFGHIKL"},  # an offset inside a record
        {"long": "A" * 500, "whole": "ACDEFGHIKL"},  # an offset after the end
        {"a/b": "ACDEFGHIKL"},  # no key for a protein of the FASTA
    ],
)
def test_an_index_of_another_fasta_stops_the_run(
    tmp_path: Path, fasta: Path, indexed: dict[str, str], capsys: pytest.CaptureFixture[str]
) -> None:
    index = tmp_path / "other.ssi"
    build_ssi_index(write_fasta(tmp_path / "other.fa", indexed), index)
    table = write_table(tmp_path / "t.domtbl", [row("f", "whole", 1, 5)])
    output = tmp_path / "out"
    message = failure(capsys, 1, output, fasta, table, extra=("--fasta_index", str(index)))
    assert "IndexMismatchError" in message
    assert list(output.iterdir()) == []


def test_a_hit_past_the_end_of_its_sequence_stops_the_run(
    tmp_path: Path, fasta: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    table = write_table(tmp_path / "t.domtbl", [row("f", "whole", 1, 5), row("g", "whole", 3, 11)])
    output = tmp_path / "out"
    assert "ends at 11 of 'whole', which has 10 residues" in failure(
        capsys, 1, output, fasta, table
    )
    assert not list(output.glob("*.faa.gz"))


def test_a_hit_that_the_fasta_lacks_is_skipped(
    tmp_path: Path, fasta: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    rows = [row("f", "gone", 1, 5), row("f", "whole", 1, 5), row("g", "gone", 1, 5)]
    table = write_table(tmp_path / "t.domtbl", rows)
    assert run(tmp_path / "out", fasta, table) == {"f": b">whole/1-5\nACDEF\n"}
    assert "1 proteins are not in the FASTA, their hits are skipped: gone" in (
        capsys.readouterr().err
    )


def test_descriptions_need_not_be_utf8(tmp_path: Path) -> None:
    fasta = tmp_path / "db.fa"
    fasta.write_bytes(b">whole caf\xe9\nACDEFGHIKL\n>next \xff\nMKLV\n")
    line = row("f", "whole", 1, 5, description="caf@ \r x").encode().replace(b"@", b"\xe9")
    table = tmp_path / "t.domtbl"
    table.write_bytes(line + row("f", "next", 1, 4).encode() + row("f", "whole", 2, 6).encode())
    assert run(tmp_path / "out", fasta, table) == {"f": b">whole/1-5\nACDEF\n>whole/2-6\nCDEFG\n"}


@pytest.mark.parametrize(
    ("extra", "message"),
    [
        (("--fasta_index", "typo.ssi"), "typo.ssi is not an existing file"),
        (("--min_model_coverage", "nan"), "min_model_coverage"),
        (("--evalue_threshold", "0"), "evalue_threshold"),
    ],
)
def test_wrong_options_are_refused(
    tmp_path: Path,
    fasta: Path,
    extra: tuple[str, ...],
    message: str,
    capsys: pytest.CaptureFixture[str],
) -> None:
    table = write_table(tmp_path / "t.domtbl", [row("f", "whole", 1, 5)])
    assert message in failure(capsys, 2, tmp_path / "out", fasta, table, extra=extra)
    assert not (tmp_path / "out").exists()


def test_a_gzipped_fasta_is_refused(
    tmp_path: Path, fasta: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    packed = tmp_path / "db.fa.gz"
    packed.write_bytes(gzip.compress(fasta.read_bytes()))
    table = write_table(tmp_path / "t.domtbl", [row("f", "whole", 1, 5)])
    assert "must be uncompressed" in failure(capsys, 2, tmp_path / "out", packed, table)
