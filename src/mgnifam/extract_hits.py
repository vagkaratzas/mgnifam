"""Cut the hits of many families out of one FASTA, from `hmmsearch` domain tables.

The FASTA is read through its SSI index, only at the proteins that were hit, so one run over
the tables of many families costs little more than their hits.

A domain is kept if its envelope covers enough of the model and its own i-Evalue is low
enough. Each family (query name) gets `<family>.faa.gz`, in table order, so the best hit
leads. Residues keep the case they have in the FASTA. A family without a kept domain gets no
file.
"""

import argparse
import gzip
import math
import os
import sys
import tempfile
from collections.abc import Iterable, Iterator, Mapping
from collections.abc import Sequence as SequenceCollection
from pathlib import Path

import pyhmmer

from mgnifam.generate_families import (
    SLICE_SUFFIX,
    IndexMismatchError,
    deterministic_gzip_text,
    fetch_indexed_sequence,
    is_gzipped,
    resolve_index,
)

SUFFIX = ".faa.gz"

Hit = tuple[str, int, int]


def read_hits(
    domtbl: Path, min_model_coverage: float, evalue_threshold: float
) -> dict[str, list[Hit]]:
    """Return the kept domains (protein, envelope start, envelope end) per family.

    A family whose domains all fail is there with an empty list. Rows that are not domain
    rows are skipped.
    """
    families: dict[str, list[Hit]] = {}
    # Bytes: the description in the last column can be in any encoding.
    with (gzip.open if is_gzipped(domtbl) else open)(domtbl, "rb") as table:
        for line in table:
            if line.startswith(b"#"):
                continue
            columns = line.split()
            try:
                model_length = float(columns[5])
                evalue = float(columns[12])
                start, end = int(columns[19]), int(columns[20])
            except (IndexError, ValueError):
                continue
            hits = families.setdefault(columns[3].decode(), [])
            covered = end - start + 1 >= min_model_coverage * model_length
            if covered and evalue <= evalue_threshold:
                hits.append((columns[0].decode(), start, end))
    return families


def region_name(record_name: str, start: int, end: int) -> str:
    """Name a region of a record, in the coordinates of the parent if the record is a slice.

    Residues 3-180 of `seq/10-200` are `seq/12-189`.
    """
    match = SLICE_SUFFIX.fullmatch(record_name)
    if match:
        offset = int(match[2]) - 1
        return f"{match[1]}/{start + offset}-{end + offset}"
    return f"{record_name}/{start}-{end}"


def cut_hits(
    hits: Iterable[Hit],
    indexed: Mapping[str, pyhmmer.easel.TextSequence],
    missing: set[str],
) -> Iterator[tuple[str, str]]:
    """Yield the name and residues of each hit, adding proteins the index lacks to `missing`.

    A hit over the whole record keeps the record's name. Overlapping slices of one protein
    can give the same region twice, which is yielded once.
    """
    written = set()
    for record_name, start, end in hits:
        try:
            # Not `IndexedSequences`, which upper-cases residues and refuses some names.
            sequence = fetch_indexed_sequence(indexed, record_name).sequence
        except KeyError:
            missing.add(record_name)
            continue
        except IndexMismatchError:
            raise
        except Exception as error:  # Easel fails in several ways on a wrong offset
            raise IndexMismatchError(
                f"cannot read {record_name!r}, the index may belong to another FASTA: {error}"
            ) from error
        if end > len(sequence):
            raise ValueError(
                f"a hit ends at {end} of {record_name!r}, which has {len(sequence)} residues: "
                "the table may belong to another FASTA"
            )
        residues = sequence[start - 1 : end]
        whole = len(residues) == len(sequence)
        name = record_name if whole else region_name(record_name, start, end)
        if name not in written:
            written.add(name)
            yield name, residues


def check_missing(missing: set[str], fasta: str | os.PathLike[str]) -> None:
    """Raise if the FASTA has a protein that its index lacks, else warn that it has none."""
    if not missing:
        return
    with Path(fasta).open("rb") as handle:
        for line in handle:
            if line.startswith(b">"):
                name = b"".join(line[1:].split(maxsplit=1)[:1]).decode(errors="replace")
                if name in missing:
                    raise IndexMismatchError(f"{name!r} is in the FASTA, but not in its index")
    names = sorted(missing)
    print(
        f"mgnifam extract_hits: warning: {len(names)} proteins are not in the FASTA, their hits "
        f"are skipped: {', '.join(names[:3])}{', ...' if len(names) > 3 else ''}",
        file=sys.stderr,
    )


def extract_hits(options: argparse.Namespace) -> None:
    """Write one FASTA per family, all of them or, on any error, none."""
    root = options.output_dir
    root.mkdir(parents=True, exist_ok=True)
    index = resolve_index(options, root)
    sources: dict[str, Path] = {}
    missing: set[str] = set()
    records = 0
    with (
        tempfile.TemporaryDirectory(dir=root) as scratch,
        pyhmmer.easel.SSIReader(index) as reader,
        pyhmmer.easel.SequenceFile(options.fasta_file, digital=False, index=reader) as fasta,
    ):
        indexed = fasta.indexed
        for domtbl in options.domtbl:
            families = read_hits(domtbl, options.min_model_coverage, options.evalue_threshold)
            for family, hits in families.items():
                if family in sources:
                    raise ValueError(f"family {family!r} is in {sources[family]} and in {domtbl}")
                if "/" in family:
                    raise ValueError(f"family {family!r} cannot name a file, it holds a '/'")
                sources[family] = domtbl
                cut = list(cut_hits(hits, indexed, missing))
                if cut:
                    records += len(cut)
                    with deterministic_gzip_text(Path(scratch) / f"{family}{SUFFIX}") as out:
                        out.writelines(f">{name}\n{residues}\n" for name, residues in cut)
        check_missing(missing, options.fasta_file)
        written = list(Path(scratch).iterdir())
        for path in written:
            path.replace(root / path.name)
    print(
        f"tables={len(options.domtbl)} families={len(sources)} "
        f"without_hits={len(sources) - len(written)} sequences={records}"
    )


def parse_args(args: SequenceCollection[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog="mgnifam extract_hits",
        description="Cut the hits of many families out of one FASTA.",
    )
    parser.add_argument(
        "--domtbl",
        nargs="+",
        type=Path,
        required=True,
        help="hmmsearch domain tables (--domtblout), plain or gzipped, of one or more families",
    )
    parser.add_argument("-f", "--fasta_file", required=True, help="the searched FASTA, unzipped")
    parser.add_argument("--fasta_index", help="its SSI index; built in --output_dir if not given")
    parser.add_argument(
        "--min_model_coverage",
        type=float,
        default=0.9,
        help="lowest fraction of the model length that a domain's envelope covers",
    )
    parser.add_argument(
        "--evalue_threshold",
        type=float,
        default=0.001,
        help="highest independent E-value of a domain",
    )
    parser.add_argument("--output_dir", type=Path, default=Path("output"))
    options = parser.parse_args(args)

    inputs = [*options.domtbl, Path(options.fasta_file)]
    if options.fasta_index:
        inputs.append(Path(options.fasta_index))
    for path in inputs:
        if not path.is_file():
            parser.error(f"{path} is not an existing file")
    if is_gzipped(Path(options.fasta_file)):
        parser.error("fasta_file must be uncompressed; SSI cannot seek in gzip streams")
    if not 0 <= options.min_model_coverage <= 1:
        parser.error("min_model_coverage must be in [0, 1]")
    if not 0 < options.evalue_threshold < math.inf:
        parser.error("evalue_threshold must be positive and finite")
    # Files of an earlier run would pass for families of this one.
    if any(options.output_dir.glob(f"*{SUFFIX}")):
        parser.error(f"output_dir {options.output_dir} already holds *{SUFFIX} files")
    return options


def main(args: SequenceCollection[str] | None = None) -> None:
    options = parse_args(args)
    try:
        extract_hits(options)
    except Exception as error:
        print(f"mgnifam extract_hits: {type(error).__name__}: {error}", file=sys.stderr)
        raise SystemExit(1) from None


if __name__ == "__main__":
    main()
