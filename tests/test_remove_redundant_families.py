import json
import random
from pathlib import Path

import pytest

from mgnifam import cli
from mgnifam import compute_clans as cc
from mgnifam import remove_redundant_families as rr

Regions = dict[str, list[str]]


def clans(root: Path, families: Regions, *extra: str) -> Path:
    root.mkdir(parents=True, exist_ok=True)
    members = root / "members.tsv"
    members.write_text("".join(f"{f}\t{m}\n" for f, rows in families.items() for m in rows))
    cc.main(["-i", str(members), "-n", "t", "--output_dir", str(root), "-p", "1", *extra])
    return root


def remove(root: Path, *extra: str) -> tuple[int, dict[str, str]]:
    """Exit status, and the dropped families with the family kept in their place."""
    edges, summary = root / "t_clan_edges.csv", root / "t_clans_summary.json"
    output = root / "t_redundant_families.csv"
    argv = ["-e", str(edges), "-s", str(summary), "-n", "t", "--output_dir", str(root)]
    try:
        rr.main([*argv, *extra])
    except SystemExit as stop:
        return int(stop.code or 0), {}
    lines = output.read_text().splitlines()
    assert lines[0] == rr.REDUNDANT_HEADER.strip()
    return 0, dict(line.split(",")[:2] for line in lines[1:])


def proteins(count: int, start: int = 1, region: str = "1-100") -> list[str]:
    return [f"p{n}/{region}" for n in range(start, start + count)]


NESTED: Regions = {
    "A": proteins(100),
    "B": proteins(97),
    "C": proteins(94),
    "D": proteins(40),
    "E": proteins(50, region="201-300"),
}


def test_only_a_kept_family_removes_another(tmp_path: Path) -> None:
    root = clans(tmp_path, NESTED)
    # B-C is 0.969 too, but B is dropped, and A-C is only 0.94.
    assert remove(root) == (0, {"B": "A"})
    assert (root / "t_redundant_families.csv").read_text() == (
        rr.REDUNDANT_HEADER + "B,A,97,0.970000,0.970000,1.000000\n"
    )
    assert remove(root, "--min_containment", "1") == (0, {"B": "A", "C": "A", "D": "A"})

    # The same for containment: B lies in A at 0.8, C in B at 0.8, C in A only at 0.6.
    chain = {"A": ["p/1-200"], "B": ["p/121-220"], "C": ["p/141-190", "p/211-240"]}
    root = clans(tmp_path / "chain", chain)
    assert remove(root, "--min_containment", "0.75") == (0, {"B": "A"})


def test_protected_families_are_never_dropped(tmp_path: Path) -> None:
    root = clans(tmp_path, NESTED)
    protected = tmp_path / "protected.txt"
    everything = ("--protected", str(protected), "--min_containment", "1")
    # B and C are redundant with A and with each other. E has no edge, F is unknown.
    protected.write_text("B\r\nC\n\nE\nF\n")
    assert remove(root, *everything) == (0, {"D": "A"})
    # B no longer drops out of the way, so at the default threshold it removes C.
    protected.write_text("B\n")
    assert remove(root, "--protected", str(protected)) == (0, {"C": "B"})
    protected.write_text("B,A\n")
    assert remove(root, *everything)[0] == 2


def test_thresholds_are_compared_with_the_exact_counts(tmp_path: Path) -> None:
    # 9,499,996 of 10,000,000 residues: printed as 0.950000, but below it.
    root = clans(tmp_path, {"A": ["p/1-10000000"], "B": ["p/1-9499996"]})
    assert ",0.950000," in (root / "t_clan_edges.csv").read_text()
    assert remove(root) == (0, {})
    root = clans(tmp_path, {"A": ["p/1-10000000"], "B": ["p/1-9500000"]})
    assert remove(root) == (0, {"B": "A"})


@pytest.mark.parametrize("seed", range(5))
def test_equal_families_do_not_tie_by_name(tmp_path: Path, seed: int) -> None:
    # A row of windows of one size, each redundant with the next ones only. Which of them
    # are kept depends on the order of the visit alone, so names must not change it.
    windows = [f"p/{1 + 2 * n}-{100 + 2 * n}" for n in range(12)]
    kept = []
    for names in (sorted, lambda x: random.Random(seed).sample(x, len(x))):
        order = names([f"{n % 3}_{n}" for n in range(12)])
        root = clans(tmp_path, {f: [w] for f, w in zip(order, windows, strict=True)})
        code, dropped = remove(root)
        assert code == 0 and dropped
        kept.append({w for f, w in zip(order, windows, strict=True) if f not in dropped})
    assert kept[0] == kept[1]


def test_thresholds_below_those_of_the_edges_are_refused(tmp_path: Path, capsys) -> None:
    root = clans(tmp_path, NESTED, "--min_edge_jaccard", "0.3", "--min_edge_containment", "0.7")
    assert remove(root, "--min_jaccard", "0.3", "--min_containment", "0.7")[0] == 0
    before = (root / "t_redundant_families.csv").read_bytes()
    for flag, value in (("--min_jaccard", "0.299999"), ("--min_containment", "0.699999")):
        assert remove(root, flag, value)[0] == 2
        assert flag in capsys.readouterr().err
    assert (root / "t_redundant_families.csv").read_bytes() == before


def test_files_that_do_not_belong_together_are_refused(tmp_path: Path) -> None:
    root = clans(tmp_path, NESTED)
    edges, summary = root / "t_clan_edges.csv", root / "t_clans_summary.json"
    good = edges.read_text()
    old = "".join(",".join(line.split(",")[:6]) + "\n" for line in good.splitlines())
    for bad in (old, good.replace(",10000,", ",x,", 1), "".join(good.splitlines(True)[:-1])):
        edges.write_text(bad)
        assert remove(root)[0] == 2
    edges.write_text(good)
    assert remove(root)[0] == 0
    summary.write_text(json.dumps({"command": "generate_families"}))
    assert remove(root)[0] == 2
    summary.unlink()
    assert remove(root)[0] == 2


@pytest.mark.parametrize("name", ["t_redundant_families.csv", "t_redundant_families.csv.tmp"])
def test_an_input_is_never_overwritten(tmp_path: Path, name: str) -> None:
    root = clans(tmp_path, NESTED)
    protected = root / name
    protected.write_text("B\n")
    assert remove(root, "--protected", str(protected))[0] == 2
    assert protected.read_text() == "B\n"


def test_dispatcher_reaches_the_subcommand(capsys) -> None:
    with pytest.raises(SystemExit) as stop:
        cli.main(["remove_redundant_families", "--help"])
    assert stop.value.code == 0
    assert "usage: mgnifam remove_redundant_families" in capsys.readouterr().out
