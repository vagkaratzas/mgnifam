#!/usr/bin/env python3
"""Which families to drop as redundant, from the edges of `compute_clans`.

Two families are redundant when their `residue_jaccard` reaches `--min_jaccard` or, only if
it is given, their `residue_containment` reaches `--min_containment`. Families are visited
from the largest to the smallest by the residues they cover. Each one not yet dropped is
kept and drops its redundant neighbours that come after it, so only a kept family removes
another: in a chain where B is redundant with A, and C with B but not with A, C is kept.

Families of equal size are ordered by the key that `compute_clans` makes from their regions.
Names hold the chunk, so an order by name would change with the chunk size. The name decides
only between families that cover exactly the same residues.

Thresholds are compared with the exact counts in the edges file, not with its rounded
ratios. Thresholds below those the edges were written with are refused, as such pairs are
missing from the file.
"""

import argparse
import contextlib
import json
import os
import sys
from collections import defaultdict
from collections.abc import Collection, Iterable, Iterator, Sequence
from fractions import Fraction
from pathlib import Path

from mgnifam.compute_clans import (
    EDGES_HEADER,
    NEAR_REDUNDANT,
    InputError,
    exact_at_least,
    parse_threshold,
)
from mgnifam.generate_families import CHUNK_PATTERN
from mgnifam.update_families import FAMILY_NAME_PATTERN

REDUNDANT_HEADER = (
    "family_id,kept_family_id,shared_proteins,protein_jaccard,residue_jaccard,residue_containment\n"
)

# (-residues, key, name): sorting these gives the order of the visit.
Family = tuple[int, str, str]


def parse_args(args: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog="mgnifam remove_redundant_families",
        description="List the families to drop as redundant, from the output of compute_clans.",
    )
    parser.add_argument("-e", "--edges", type=Path, required=True, help="<chunk>_clan_edges.csv")
    parser.add_argument(
        "-s",
        "--summary",
        type=Path,
        required=True,
        help="<chunk>_clans_summary.json of the same compute_clans run",
    )
    parser.add_argument(
        "--min_jaccard",
        type=parse_threshold,
        default=NEAR_REDUNDANT,
        help="redundant from this residue_jaccard (default: 0.95)",
    )
    parser.add_argument(
        "--min_containment",
        type=parse_threshold,
        help="also redundant from this residue_containment (default: off)",
    )
    parser.add_argument(
        "--protected", type=Path, help="names of families that are never dropped, one per line"
    )
    parser.add_argument("-n", "--chunk_id", default="1", help="prefix for the output file")
    parser.add_argument("--output_dir", type=Path, default=Path("output"))
    return parser.parse_args(args)


def check_summary(options: argparse.Namespace) -> int:
    """Refuse thresholds the edges cannot answer. Returns the number of edges to expect."""
    try:
        # Fractions of the written decimals, so equal thresholds compare as equal.
        summary = json.loads(options.summary.read_text(encoding="utf-8"), parse_float=Fraction)
        if summary["command"] != "compute_clans":
            raise ValueError
        written = summary["parameters"]
        limits = {
            "min_jaccard": Fraction(written["min_edge_jaccard"]),
            "min_containment": Fraction(written["min_edge_containment"]),
        }
        edges = int(summary["counts"]["edges"])
    except (KeyError, TypeError, ValueError):
        raise InputError(f"{options.summary} is not a compute_clans summary") from None
    for name, limit in limits.items():
        threshold = getattr(options, name)
        if threshold is not None and threshold < limit:
            raise InputError(
                f"--{name} {float(threshold)} is below the {float(limit)} the edges were written "
                f"with; run compute_clans with a lower --{name.replace('min_', 'min_edge_')}"
            )
    return edges


def read_protected(path: Path) -> set[str]:
    protected = set(filter(None, path.read_text(encoding="utf-8", errors="replace").splitlines()))
    for name in sorted(protected):
        # A line with anything else on it would match no family and protect nothing.
        if FAMILY_NAME_PATTERN.fullmatch(name) is None:
            raise InputError(f"{path}: {name!r} is not a family name")
    return protected


def redundant_pairs(
    path: Path, expected: int, min_jaccard: Fraction, min_containment: Fraction | None
) -> Iterator[tuple[Family, Family, str]]:
    """Yield `(family, family, scores)` for every redundant edge."""
    rows = 0
    with path.open(encoding="utf-8", errors="replace") as handle:
        if handle.readline() != EDGES_HEADER:
            raise InputError(
                f"{path} has no residue counts; compute_clans of mgnifam 5.1.0 or later writes them"
            )
        for line in handle:
            rows += 1
            try:
                a, b, *scores, i, r_a, r_b, key_a, key_b = line.rstrip("\n").split(",")
                shared, size_a, size_b = int(i), int(r_a), int(r_b)
                if len(scores) != 4:
                    raise ValueError
            except ValueError:
                raise InputError(f"{path} (line {rows + 1}): not an edge") from None
            if exact_at_least(shared, size_a + size_b - shared, min_jaccard) or (
                min_containment is not None
                and exact_at_least(shared, min(size_a, size_b), min_containment)
            ):
                yield (-size_a, key_a, a), (-size_b, key_b, b), ",".join(scores)
    if rows != expected:
        raise InputError(f"{path} has {rows} edges, but the summary counts {expected}")


def select_redundant(
    pairs: Iterable[tuple[Family, Family, str]], protected: Collection[str]
) -> dict[str, tuple[str, str]]:
    """Map each dropped family to the kept family that removes it and their scores."""
    neighbours: dict[Family, list[tuple[Family, str]]] = defaultdict(list)
    for first, second, scores in pairs:
        neighbours[first].append((second, scores))
        neighbours[second].append((first, scores))
    dropped: dict[str, tuple[str, str]] = {}
    for family in sorted(neighbours):
        name = family[2]
        if name in dropped:
            continue
        for other, scores in neighbours[family]:
            if other > family and other[2] not in protected:
                dropped.setdefault(other[2], (name, scores))
    return dropped


def temporary_path(path: Path) -> Path:
    return path.with_name(f"{path.name}.tmp")


def write_redundant(path: Path, dropped: dict[str, tuple[str, str]]) -> None:
    """Commit the list under its final name only when it is complete."""
    temporary = temporary_path(path)
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        with temporary.open("w", encoding="utf-8") as handle:
            handle.write(REDUNDANT_HEADER)
            for name, (kept, scores) in sorted(dropped.items()):
                handle.write(f"{name},{kept},{scores}\n")
        os.replace(temporary, path)
    except OSError:
        # An earlier run's list must not pass for this run's.
        for stale in (temporary, path):
            with contextlib.suppress(OSError):
                stale.unlink(missing_ok=True)
        raise


def main(args: Sequence[str] | None = None) -> None:
    options = parse_args(args)
    output = options.output_dir / f"{options.chunk_id}_redundant_families.csv"
    try:
        if CHUNK_PATTERN.fullmatch(options.chunk_id) is None:
            raise InputError("chunk_id must match [A-Za-z0-9._-]+")
        for path in filter(None, (options.edges, options.summary, options.protected)):
            if not path.is_file():
                raise InputError(f"{path} must be an existing file")
            for written in (output, temporary_path(output)):
                if written.exists() and written.samefile(path):
                    raise InputError(f"output path {written} overlaps an input file")
        expected = check_summary(options)
        protected = read_protected(options.protected) if options.protected else set()
        pairs = redundant_pairs(
            options.edges, expected, options.min_jaccard, options.min_containment
        )
        dropped = select_redundant(pairs, protected)
        write_redundant(output, dropped)
    except InputError as error:
        print(f"mgnifam remove_redundant_families: error: {error}", file=sys.stderr)
        raise SystemExit(2) from None
    except OSError as error:
        print(
            f"mgnifam remove_redundant_families: {type(error).__name__}: {error}", file=sys.stderr
        )
        raise SystemExit(1) from None
    print(f"{len(dropped)} redundant families, listed in {output}", file=sys.stderr)


if __name__ == "__main__":
    main()
