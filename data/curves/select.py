#!/usr/bin/env python3
"""Select a reproducible sample, or rebuild the historical validation subset."""

from __future__ import annotations

import argparse
import hashlib
import gzip
import heapq
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


BASE_DIR = Path(__file__).resolve().parents[2]
OUTPUT_DIR = Path(__file__).resolve().parent
G2_PREPARED = BASE_DIR / "artifacts/corpus/prepared/g2_nontrivial.tsv"
G2_RESULTS = BASE_DIR / "artifacts/corpus/results/g2_nontrivial.tsv"
G3_PREPARED = BASE_DIR / "artifacts/corpus/prepared/g3.tsv"
G3_RESULTS = (
    BASE_DIR / "_worktrees/g3-cells/artifacts/corpus/results/g3.escalating.tsv"
)
G2_OUTPUT = OUTPUT_DIR / "subset-g2.tsv"
G3_OUTPUT = OUTPUT_DIR / "subset-g3.tsv"
MANIFEST = OUTPUT_DIR / "manifest.md"

SEED = 20260922
NON_QXQ_ROWS = 199_627
QXQ_B100_SAMPLE_SIZE = 4_000
QXQ_TOP_CPUTIME_TAIL_SIZE = 1_000
QXQ_UNIFORM_SAMPLE_SIZE = 2_000
JOBS = 20


@dataclass(frozen=True)
class ResultRow:
    identifier: str
    rung: int
    expected: str
    got: str
    cputime: float
    status: str
    line_number: int


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def stable_rank(identifier: str, seed: int, label: str) -> int:
    payload = f"{seed}:{label}:{identifier}".encode("ascii")
    return int.from_bytes(hashlib.sha256(payload).digest(), "big")


def seeded_smallest(
    identifiers: Iterable[str], count: int, seed: int, label: str
) -> list[str]:
    """Select the count smallest independent SHA-256 ranks."""
    ranked = sorted((stable_rank(identifier, seed, label), identifier) for identifier in identifiers)
    return [identifier for _, identifier in ranked[:count]]


def keep_smallest(
    heap: list[tuple[int, str, ResultRow]], count: int, row: ResultRow, label: str
) -> None:
    """Keep the records having the smallest seeded rank using a bounded heap."""
    item = (-stable_rank(row.identifier, SEED, label), row.identifier, row)
    if len(heap) < count:
        heapq.heappush(heap, item)
    elif item > heap[0]:
        heapq.heapreplace(heap, item)


def selected_from_rank_heap(heap: list[tuple[int, str, ResultRow]]) -> dict[str, ResultRow]:
    return {row.identifier: row for _, _, row in heap}


def keep_largest_cputime(
    heap: list[tuple[float, int, str, ResultRow]], count: int, row: ResultRow
) -> None:
    """Keep the largest cputimes, breaking equal cputimes by earlier input row."""
    item = (row.cputime, -row.line_number, row.identifier, row)
    if len(heap) < count:
        heapq.heappush(heap, item)
    elif item > heap[0]:
        heapq.heapreplace(heap, item)


def parse_result(raw: str, line_number: int) -> ResultRow:
    fields = raw.rstrip("\n").split("\t")
    if len(fields) != 7:
        raise ValueError(f"results row {line_number} has {len(fields)} fields, not 7")
    identifier, _kind, rung, expected, got, cputime, status = fields
    return ResultRow(identifier, int(rung), expected, got, float(cputime), status, line_number)


def read_g2_results() -> tuple[
    Counter[int],
    float,
    dict[str, set[str]],
    dict[str, ResultRow],
    int,
    float,
    float,
]:
    """Select Q x Q records while aggregating the exhaustive non-Q x Q block."""
    non_qxq_rungs: Counter[int] = Counter()
    non_qxq_cpu = 0.0
    reason_ids: dict[str, set[str]] = {
        "all non-Q x Q": set(),
        "Q x Q B >= 200": set(),
        "Q x Q seeded B=100 sample": set(),
        "Q x Q cputime top tail": set(),
        "Q x Q seeded uniform sample": set(),
        "Q x Q old-cap mismatch": set(),
    }
    selected_qxq: dict[str, ResultRow] = {}
    b100_heap: list[tuple[int, str, ResultRow]] = []
    uniform_heap: list[tuple[int, str, ResultRow]] = []
    cputime_heap: list[tuple[float, int, str, ResultRow]] = []
    seen_ids: set[str] = set()
    qxq_count = 0
    qxq_cpu = 0.0
    qxq_high_rung_cpu = 0.0

    with G2_RESULTS.open("r", encoding="utf-8", newline="") as handle:
        header = handle.readline()
        if header != "id\tkind\tB\texpected\tgot\tcputime\tstatus\n":
            raise ValueError("unexpected genus-2 results header")
        for data_row, raw in enumerate(handle, start=1):
            row = parse_result(raw, data_row + 1)
            if row.identifier in seen_ids:
                raise ValueError(f"duplicate genus-2 result id: {row.identifier}")
            seen_ids.add(row.identifier)
            if data_row <= NON_QXQ_ROWS:
                non_qxq_rungs[row.rung] += 1
                non_qxq_cpu += row.cputime
                continue

            qxq_count += 1
            qxq_cpu += row.cputime
            if row.rung >= 100:
                qxq_high_rung_cpu += row.cputime
            if row.rung >= 200:
                reason_ids["Q x Q B >= 200"].add(row.identifier)
                selected_qxq[row.identifier] = row
            if row.expected != row.got:
                reason_ids["Q x Q old-cap mismatch"].add(row.identifier)
                selected_qxq[row.identifier] = row
            if row.rung == 100:
                keep_smallest(
                    b100_heap, QXQ_B100_SAMPLE_SIZE, row, "B100"
                )
            keep_smallest(uniform_heap, QXQ_UNIFORM_SAMPLE_SIZE, row, "uniform")
            keep_largest_cputime(cputime_heap, QXQ_TOP_CPUTIME_TAIL_SIZE, row)

    for identifier, row in selected_from_rank_heap(b100_heap).items():
        reason_ids["Q x Q seeded B=100 sample"].add(identifier)
        selected_qxq[identifier] = row
    for identifier, row in selected_from_rank_heap(uniform_heap).items():
        reason_ids["Q x Q seeded uniform sample"].add(identifier)
        selected_qxq[identifier] = row
    for _, _, identifier, row in cputime_heap:
        reason_ids["Q x Q cputime top tail"].add(identifier)
        selected_qxq[identifier] = row

    return (
        non_qxq_rungs,
        non_qxq_cpu,
        reason_ids,
        selected_qxq,
        qxq_count,
        qxq_cpu,
        qxq_high_rung_cpu,
    )


def write_g2(selected_qxq: dict[str, ResultRow]) -> tuple[Counter[str], set[str]]:
    strata: Counter[str] = Counter()
    selected_ids: set[str] = set()
    with G2_PREPARED.open("r", encoding="utf-8", newline="") as source, G2_OUTPUT.open(
        "w", encoding="utf-8", newline=""
    ) as output:
        header = source.readline()
        if header != "id\tkind\tdata\texpected\tmeta\n":
            raise ValueError("unexpected genus-2 prepared header")
        output.write(header)
        for data_row, raw in enumerate(source, start=1):
            fields = raw.rstrip("\n").split("\t")
            if len(fields) != 5:
                raise ValueError(f"prepared genus-2 row {data_row} has wrong field count")
            identifier, _kind, _data, _expected, stratum = fields
            selected = data_row <= NON_QXQ_ROWS or identifier in selected_qxq
            if not selected:
                continue
            if identifier in selected_ids:
                raise ValueError(f"duplicate selected genus-2 id: {identifier}")
            selected_ids.add(identifier)
            strata[stratum] += 1
            output.write(raw)

    expected_count = NON_QXQ_ROWS + len(selected_qxq)
    if len(selected_ids) != expected_count:
        missing = set(selected_qxq) - selected_ids
        raise ValueError(
            f"selected genus-2 count mismatch: got {len(selected_ids)}, "
            f"expected {expected_count}, missing Q x Q ids {len(missing)}"
        )
    return strata, selected_ids


def read_g3_results() -> tuple[dict[str, ResultRow], Counter[int], float]:
    rows: dict[str, ResultRow] = {}
    rungs: Counter[int] = Counter()
    total_cpu = 0.0
    with G3_RESULTS.open("r", encoding="utf-8", newline="") as handle:
        header = handle.readline()
        if header != "id\tkind\tB\texpected\tgot\tcputime\tstatus\n":
            raise ValueError("unexpected genus-3 results header")
        for data_row, raw in enumerate(handle, start=1):
            row = parse_result(raw, data_row + 1)
            if row.identifier in rows:
                raise ValueError(f"duplicate genus-3 result id: {row.identifier}")
            rows[row.identifier] = row
            rungs[row.rung] += 1
            total_cpu += row.cputime
    return rows, rungs, total_cpu


def write_g3(g3_results: dict[str, ResultRow]) -> set[str]:
    selected_ids: set[str] = set()
    with G3_PREPARED.open("r", encoding="utf-8", newline="") as source, G3_OUTPUT.open(
        "w", encoding="utf-8", newline=""
    ) as output:
        header = source.readline()
        if header != "id\tkind\tdata\texpected\tmeta\n":
            raise ValueError("unexpected genus-3 prepared header")
        output.write(header)
        for data_row, raw in enumerate(source, start=1):
            fields = raw.rstrip("\n").split("\t")
            if len(fields) != 5:
                raise ValueError(f"prepared genus-3 row {data_row} has wrong field count")
            identifier, _kind, _data, expected, _meta = fields
            result = g3_results.get(identifier)
            if result is None:
                raise ValueError(f"genus-3 prepared id missing from results: {identifier}")
            if result.expected != expected:
                raise ValueError(f"genus-3 expected value mismatch for {identifier}")
            if identifier in selected_ids:
                raise ValueError(f"duplicate selected genus-3 id: {identifier}")
            selected_ids.add(identifier)
            output.write(raw)
    if selected_ids != set(g3_results):
        raise ValueError("genus-3 prepared and result id sets differ")
    return selected_ids


def verify_verbatim_subset(source_path: Path, output_path: Path) -> int:
    """Verify each output data row is byte-for-byte present in its source."""
    with source_path.open("r", encoding="utf-8", newline="") as source:
        source_header = source.readline()
        source_rows = set(source)
    with output_path.open("r", encoding="utf-8", newline="") as output:
        if output.readline() != source_header:
            raise ValueError(f"header differs for {output_path.name}")
        output_ids: set[str] = set()
        count = 0
        for raw in output:
            if raw not in source_rows:
                raise ValueError(f"output row not found verbatim in {source_path}: {raw[:80]!r}")
            identifier = raw.split("\t", 1)[0]
            if identifier in output_ids:
                raise ValueError(f"duplicate output id in {output_path.name}: {identifier}")
            output_ids.add(identifier)
            count += 1
    return count


def format_table(headers: tuple[str, ...], rows: list[tuple[object, ...]]) -> str:
    divider = tuple("---" for _ in headers)
    lines = ["| " + " | ".join(headers) + " |", "| " + " | ".join(divider) + " |"]
    lines.extend("| " + " | ".join(str(value) for value in row) + " |" for row in rows)
    return "\n".join(lines)


def write_manifest(
    non_qxq_rungs: Counter[int],
    non_qxq_cpu: float,
    reason_ids: dict[str, set[str]],
    selected_qxq: dict[str, ResultRow],
    qxq_count: int,
    qxq_cpu: float,
    qxq_high_rung_cpu: float,
    strata: Counter[str],
    g2_ids: set[str],
    g3_rungs: Counter[int],
    g3_cpu: float,
    g3_ids: set[str],
    verified_g2_count: int,
    verified_g3_count: int,
) -> None:
    reason_ids["all non-Q x Q"] = {
        f"non-qxq-row-{index}" for index in range(1, NON_QXQ_ROWS + 1)
    }
    qxq_cpu_selected = sum(row.cputime for row in selected_qxq.values())
    g2_cpu_selected = non_qxq_cpu + qxq_cpu_selected
    total_cpu = g2_cpu_selected + g3_cpu
    runtime_seconds = total_cpu / JOBS
    runtime_minutes = runtime_seconds / 60.0
    full_default_cpu = non_qxq_cpu + qxq_high_rung_cpu + g3_cpu
    g2_rungs = Counter(non_qxq_rungs)
    for row in selected_qxq.values():
        g2_rungs[row.rung] += 1

    reason_rows = []
    for label in reason_ids:
        reason_rows.append((label, len(reason_ids[label])))
    stratum_rows = [(stratum or "(blank)", strata[stratum]) for stratum in sorted(strata)]
    g2_rung_rows = [(f"B={rung}", g2_rungs[rung]) for rung in sorted(g2_rungs)]
    g3_rung_rows = [(f"B={rung}", g3_rungs[rung]) for rung in sorted(g3_rungs)]

    overlap_rows = []
    qxq_labels = [label for label in reason_ids if label.startswith("Q x Q")]
    for left_index, left in enumerate(qxq_labels):
        for right in qxq_labels[left_index + 1 :]:
            overlap = len(reason_ids[left] & reason_ids[right])
            if overlap:
                overlap_rows.append((left, right, overlap))
    if not overlap_rows:
        overlap_rows.append(("none", "none", 0))

    input_hash_rows = [
        (str(path), sha256(path))
        for path in (G2_PREPARED, G2_RESULTS, G3_PREPARED, G3_RESULTS)
    ]
    output_hash_rows = [
        (path.name, sha256(path))
        for path in (G2_OUTPUT, G3_OUTPUT, Path(__file__))
    ]

    text = f"""# Validation subset manifest

## Design and budget exception

The default Q x Q rule, all recorded B >= 100 cases, would select every Q x Q B=100 and B=200 row. With the mandatory exhaustive non-Q x Q genus-2 and genus-3 sets, that would cost {full_default_cpu:.3f} recorded CPU seconds, or {full_default_cpu / JOBS / 60.0:.1f} minutes at -j {JOBS}. It cannot be a 90-minute development-loop subset.

This subset keeps every non-Q x Q genus-2 curve and every genus-3 curve. For Q x Q it keeps every B >= 200 curve, all three old-cap mismatches, a seeded 4,000-curve B=100 sample, the 1,000 largest recorded cputimes, and a seeded 2,000-curve uniform sample. This retains the rare high-rung population in full and gives the B=100 population a 1.05 percent deterministic sample, rather than thinly sampling every stratum.

The seed is `{SEED}`. Seeded samples use the smallest SHA-256 ranks of `seed:label:id`; this is independent of Python's random-number implementation. Cputime ties are broken by source row order.

## Summary

| File | Rows | Recorded CPU seconds |
| --- | --- | --- |
| subset-g2.tsv | {len(g2_ids)} | {g2_cpu_selected:.3f} |
| subset-g3.tsv | {len(g3_ids)} | {g3_cpu:.3f} |
| total | {len(g2_ids) + len(g3_ids)} | {total_cpu:.3f} |

Estimated wall-clock at -j {JOBS}: {runtime_seconds:.1f} seconds, or {runtime_minutes:.1f} minutes, computed as summed recorded cputime / {JOBS}.

The cputimes came from -j 28 on a hybrid i9-13900KS and include work placed on E-cores, so this is a rough ranking and budget estimate, not a calibrated -j 20 forecast. It is likely conservative for uniform P-core placement but can be distorted by scheduling and contention.

## Selection reason counts

Counts are memberships, not disjoint rows. The union is the summary count above.

{format_table(("reason", "rows"), reason_rows)}

## Q x Q reason overlaps

Only nonzero pairwise overlaps are shown. The exhaustive non-Q x Q and genus-3 selections are disjoint from all Q x Q reasons.

{format_table(("reason A", "reason B", "overlap rows"), overlap_rows)}

## Genus-2 strata

{format_table(("stratum", "selected rows"), stratum_rows)}

## Recorded rungs

Genus-2:

{format_table(("rung", "selected rows"), g2_rung_rows)}

Genus-3:

{format_table(("rung", "selected rows"), g3_rung_rows)}

## Verification

- `subset-g2.tsv`: {verified_g2_count} data rows were verified byte-for-byte against `g2_nontrivial.tsv`; no duplicate ids.
- `subset-g3.tsv`: {verified_g3_count} data rows were verified byte-for-byte against `g3.tsv`; no duplicate ids.
- Rebuild with `select.py --rebuild-subset SOURCE_ROOT --subset-output DIRECTORY`, using the original external artifacts tree. Compare the output SHA-256 values.
- All 4,341 genus-3 rows are selected, including `802816.1`, `802816.2`, and `3781323.1`.
- The three stated old-cap `RR,RR` to `CC,RR` cases are selected by the expected-versus-got mismatch rule.

## Input SHA-256

{format_table(("input", "sha256"), input_hash_rows)}

## Output SHA-256

{format_table(("output", "sha256"), output_hash_rows)}

`manifest.md` cannot contain its own final SHA-256 without changing that SHA-256. Its final file hash is reported by the outer verification command and in the task handback.
"""
    with MANIFEST.open("w", encoding="ascii", newline="\n") as output:
        output.write(text)


def rebuild_subset() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    (
        non_qxq_rungs,
        non_qxq_cpu,
        reason_ids,
        selected_qxq,
        qxq_count,
        qxq_cpu,
        qxq_high_rung_cpu,
    ) = read_g2_results()
    strata, g2_ids = write_g2(selected_qxq)
    g3_results, g3_rungs, g3_cpu = read_g3_results()
    g3_ids = write_g3(g3_results)
    verified_g2_count = verify_verbatim_subset(G2_PREPARED, G2_OUTPUT)
    verified_g3_count = verify_verbatim_subset(G3_PREPARED, G3_OUTPUT)
    if verified_g2_count != len(g2_ids) or verified_g3_count != len(g3_ids):
        raise ValueError("verbatim verification count differs from selected count")
    write_manifest(
        non_qxq_rungs,
        non_qxq_cpu,
        reason_ids,
        selected_qxq,
        qxq_count,
        qxq_cpu,
        qxq_high_rung_cpu,
        strata,
        g2_ids,
        g3_rungs,
        g3_cpu,
        g3_ids,
        verified_g2_count,
        verified_g3_count,
    )
    for path in (G2_OUTPUT, G3_OUTPUT, MANIFEST, Path(__file__)):
        print(f"{sha256(path)}  {path}")


# Freeze fixtures from tests/upperbounds/ on the branch of pull request 98:
# https://github.com/edgarcosta/endomorphisms/pull/98
G2_TEST_IDS = frozenset("""
1000377.e1 1000912.l1 1026.d1 10368.ba1 104544.hh1 11664.l1
121.a1 121680.el3 1331.a1 136500.bc4 142002.m1 1521.a1
153664.cq5 165888.f1 169.a1 16900.f1 177674.e1 196.a1
199969.b1 203056.bc1 20736.bm3 20736.ce1 2080.c1 245700.ee6
255.a1 256.a1 259840.bm3 28561.c1 290521.b1 294.a1
3125.a1 362624.c1 363.a1 3721.a1 378.a1 406112.o1
4096.g1 409600.bh1 422500.v1 448.a1 47334.m1 486717.d1
510.a1 529.a1 576.a1 6859.a1 7225.e1 729.a1
76832.bb1 8100.o1 8192.d1 8281.b1 840693.b1 841.a1
850950.n1 8788.g1
""".split())
G3_TEST_IDS = frozenset("""
1053696.1 111537.1 131072.1 139264.1 16000.1 16000.2
177147.1 1830125.1 19652.1 2519424.1 26325.1 27651.1
27702.1 27951.1 2834352.1 2940.1 3326427.1 3538944.3
35937.1 3781323.1 41600.1 45056.1 46080.1 480491.1
48778.1 492075.1 5835.1 5978.1 6050.1 655360.2
73728.1 771147.1 79488.1 802816.1 802816.2 823543.1
843750.1 90112.1
""".split())


def write_sample(output_path: Path) -> None:
    groups: dict[tuple[str, str], list[str]] = {}
    source_rows: list[tuple[str, str, str]] = []
    selected: set[tuple[str, str]] = set()
    header = "id\tkind\tdata\texpected\tmeta\n"
    for kind, required in (("g2", G2_TEST_IDS), ("g3", G3_TEST_IDS)):
        with gzip.open(Path(__file__).with_name(f"{kind}.tsv.gz"), "rt",
                       encoding="ascii", newline="") as source:
            if source.readline() != header:
                raise ValueError(f"unexpected {kind} header")
            for raw in source:
                identifier, row_kind, _data, expected, meta = raw.rstrip("\n").split("\t")
                if row_kind != kind:
                    raise ValueError(f"unexpected kind for {identifier}: {row_kind}")
                stratum = meta if kind == "g2" else expected
                groups.setdefault((kind, stratum), []).append(identifier)
                source_rows.append((kind, identifier, raw))
                if identifier in required:
                    selected.add((kind, identifier))
    for (kind, stratum), identifiers in groups.items():
        selected.update((kind, identifier) for identifier in
                        seeded_smallest(identifiers, 200, SEED, f"{kind}:{stratum}"))
    with output_path.open("w", encoding="ascii", newline="") as output:
        output.write(header)
        for kind, identifier, raw in source_rows:
            if (kind, identifier) in selected:
                output.write(raw)
    print(f"{sha256(output_path)}  {output_path}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path,
                        default=Path(__file__).with_name("sample.tsv"),
                        help="sample destination (default: beside this script)")
    parser.add_argument("--rebuild-subset", type=Path, metavar="SOURCE_ROOT",
                        help="rebuild from the original external artifacts tree")
    parser.add_argument("--subset-output", type=Path, metavar="DIRECTORY",
                        help="destination for the rebuilt TSVs and manifest")
    args = parser.parse_args()
    if args.rebuild_subset is None:
        if args.subset_output is not None:
            parser.error("--subset-output requires --rebuild-subset")
        write_sample(args.output)
        return
    if args.subset_output is None:
        parser.error("--rebuild-subset requires --subset-output")
    global BASE_DIR, OUTPUT_DIR, G2_PREPARED, G2_RESULTS, G3_PREPARED, G3_RESULTS
    global G2_OUTPUT, G3_OUTPUT, MANIFEST
    BASE_DIR = args.rebuild_subset.resolve()
    OUTPUT_DIR = args.subset_output.resolve()
    G2_PREPARED = BASE_DIR / "artifacts/corpus/prepared/g2_nontrivial.tsv"
    G2_RESULTS = BASE_DIR / "artifacts/corpus/results/g2_nontrivial.tsv"
    G3_PREPARED = BASE_DIR / "artifacts/corpus/prepared/g3.tsv"
    G3_RESULTS = BASE_DIR / "_worktrees/g3-cells/artifacts/corpus/results/g3.escalating.tsv"
    G2_OUTPUT = OUTPUT_DIR / "subset-g2.tsv"
    G3_OUTPUT = OUTPUT_DIR / "subset-g3.tsv"
    MANIFEST = OUTPUT_DIR / "manifest.md"
    rebuild_subset()


if __name__ == "__main__":
    main()
