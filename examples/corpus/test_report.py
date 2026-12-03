#!/usr/bin/env python3
"""Regression tests for corpus reporting, run as: python3 test_report.py

Silent on success, exit 0. On failure it prints each bad case and exits 1.
"""

import os
import sys
import tempfile
from contextlib import redirect_stdout
from io import StringIO

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import report

FLAT_CENTER = (
    "oneof{HH+HH+HH+HH|HH+HH+HH+M_2(RR)|"
    "HH+HH+M_2(RR)+M_2(RR)|HH+M_2(RR)+M_2(RR)+M_2(RR)|"
    "M_2(CC)|M_2(RR)+M_2(RR)+M_2(RR)+M_2(RR)}"
)

# (expected, got, status, verdict, unknown tokens).
CASES = [
    # The bug: 4 > 3, but C x R has no unital injective map into M_2(R). The
    # two central idempotents would be complementary and rank 1, so the C
    # summand would have to land in P M_2(R) P = R. Units (2, 1) cannot sum
    # to 2 with both c_i positive.
    ("CC,RR", "M_2(RR)", "ok", "mismatch", []),

    # The five non-sharp shapes present in the g2 corpus; all stay 'over'.
    ("CC,RR", "CC,CC", "ok", "over", []),       # C -> C, R -> C
    ("CC,RR", "RR,M_2(RR)", "ok", "over", []),  # R -> R, C -> M_2(R)
    ("RR,RR", "CC,CC", "ok", "over", []),       # one R into each C
    ("CC,RR", "CC,M_2(RR)", "ok", "over", []),  # C -> C, R^2 -> M_2(R)
    ("RR,RR", "M_2(RR)", "ok", "over", []),     # R x R diagonal in M_2(R)

    # sharp: the multisets are compared after sorting and stripping.
    ("CC,RR", "CC,RR", "ok", "sharp", []),
    ("RR, CC", "CC,RR", "ok", "sharp", []),
    ("M_2(CC)", "M_2(CC)", "ok", "sharp", []),
    ("M_4(RR)", "M_4(RR)", "ok", "sharp", []),
    ("M_2(HH)", "M_2(HH)", "ok", "sharp", []),
    ("M_3(HH)", "M_3(HH)", "ok", "sharp", []),
    ("M_5(RR)", "M_5(RR)", "ok", "sharp", []),
    ("CC,CC", "M_4(RR)", "ok", "over", []),

    # under: the documented limitation, quartic CM invisible to prime-field
    # Frobenius. Units are 2 and 2, the targets 1 and 1, so nothing embeds.
    ("CC,CC", "RR,RR", "ok", "under", []),

    ("CC,RR", "", "ok", "nobound", []),

    # error wins over the algebras, whatever they are.
    ("CC,RR", "CC,RR", "fail", "error", []),
    ("RR", "M_2(RR)", "magma error", "error", []),

    ("CC,CC", "M_2(RR),RR", "unsound", "unsound", []),

    # Malformed or unsupported division-algebra tokens remain unknown.
    ("RR", "M_0(RR)", "ok", "mismatch", ["M_0(RR)"]),
    ("QQ", "M_2(RR)", "ok", "mismatch", ["QQ"]),

    # u = 1, so c = 2 fills dim_R R^2 = 2.
    ("RR", "M_2(RR)", "ok", "over", []),
    # u = 1 max(2, 1) = 2 = dim_R R^2, c = 1.
    ("CC", "M_2(RR)", "ok", "over", []),
    # Three units of 1, each c_i positive, cannot sum to 2; dim 4 > 3.
    ("RR,RR,RR", "M_2(RR)", "ok", "mismatch", []),
    # u = 2 max(1, 2) = 4 = dim_R C^2, c = 1: M_2(R) -> M_2(C) by inclusion.
    ("M_2(RR)", "M_2(CC)", "ok", "over", []),
    # u = 1 max(4, 1) = 4 > 2: H needs M_4(R). Equal dimension, so not under.
    ("HH", "M_2(RR)", "ok", "mismatch", []),
    # Units 2 and 2, target dim_R C^2 = 4, c = (1, 1): the diagonal.
    ("CC,CC", "M_2(CC)", "ok", "over", []),

    # The genus-4 ambiguity is a regular possibility token.
    ("M_2(HH)", "oneof{M_4(RR)|M_2(HH)}", "ok", "over", []),

    # A centre possibility token may resolve to a list of several factors.
    ("CC", "oneof{CC|RR+RR+RR+RR}", "ok", "over", []),
    ("RR,RR,RR,RR", "oneof{CC|RR+RR+RR+RR}", "ok", "over", []),
    ("M_2(CC)", FLAT_CENTER, "ok", "over", []),
    # Even literal equality with an ambiguous bound is not evidence of sharpness.
    ("oneof{CC|RR+RR+RR+RR}", "oneof{CC|RR+RR+RR+RR}",
     "ok", "over", []),

    # Empty alternatives and factors are malformed, even when Split-like
    # parsers would discard the empty piece.
    ("CC", "oneof{CC||RR}", "ok", "mismatch", ["oneof{CC||RR}"]),
    ("CC", "oneof{|CC|RR}", "ok", "mismatch", ["oneof{|CC|RR}"]),
    ("CC", "oneof{CC|RR|}", "ok", "mismatch", ["oneof{CC|RR|}"]),
    ("CC", "oneof{CC+|RR}", "ok", "mismatch", ["oneof{CC+|RR}"]),
    ("CC", "oneof{CC++CC|RR}", "ok", "mismatch", ["oneof{CC++CC|RR}"]),
    ("CC", "oneof{CC|+RR}", "ok", "mismatch", ["oneof{CC|+RR}"]),
]


def main():
    failures = []
    for expected, got, status, verdict, unknown in CASES:
        result = report.classify(expected, got, status)
        if result != (verdict, unknown):
            failures.append("classify(%r, %r, %r) -> %r, want %r"
                            % (expected, got, status, result,
                               (verdict, unknown)))
    dim_result = report.total_dim(["oneof{CC|RR+RR+RR+RR}"])
    if dim_result != (4, []):
        failures.append("total_dim(disjunction) -> %r, want (4, [])"
                        % (dim_result,))
    dim_result = report.total_dim(["oneof{M_4(RR)|M_2(HH)}"])
    if dim_result != (16, []):
        failures.append("total_dim(genus-4 disjunction) -> %r, want (16, [])"
                        % (dim_result,))
    dim_result = report.total_dim([FLAT_CENTER])
    if dim_result != (16, []):
        failures.append("total_dim(flat centre) -> %r, want (16, [])"
                        % (dim_result,))
    unsound = dict(got="M_2(RR),RR", status="unsound", B="16")
    ok = dict(got="M_2(RR)", status="ok", B="8")
    if report.tightness(unsound) >= report.tightness(ok):
        failures.append("unsound B=16 row folded behind ok B=8 row")
    with tempfile.TemporaryDirectory() as tmpdir:
        results = os.path.join(tmpdir, "results.tsv")
        retry = os.path.join(tmpdir, "retry.txt")
        with open(results, "w") as fh:
            fh.write("10368.ba1\tg4\t8\tCC,CC\tM_2(RR),RR\t0.01\tunsound\n")
        with redirect_stdout(StringIO()):
            rc = report.main([results, "--list-nonsharp", retry])
        with open(retry) as fh:
            retry_ids = fh.read()
        if rc != 0 or retry_ids != "10368.ba1\n":
            failures.append("default retry ids -> %r, want '10368.ba1\\n'"
                            % (retry_ids,))
        later = os.path.join(tmpdir, "later.tsv")
        for label, rows, wanted_b, wanted_ids in [
            ("higher sharp retry", [(64, "M_2(RR),RR", "unsound"),
                                    (1024, "CC,CC", "ok")], 1024, ""),
            ("same-bound unsound", [(64, "CC,CC", "ok"),
                                    (64, "M_2(RR),RR", "unsound")],
             64, "10368.ba1\n"),
            ("higher unsound", [(64, "CC,CC", "ok"),
                                (1024, "M_2(RR),RR", "unsound")],
             1024, "10368.ba1\n"),
            ("earlier tight bound", [(32, "CC,CC", "ok"),
                                     (64, "M_2(RR),RR", "unsound"),
                                     (1024, "M_2(CC)", "ok")], 32, ""),
        ]:
            for reverse in (False, True):
                ordered = list(reversed(rows)) if reverse else rows
                with open(results, "w") as fh:
                    for bnd, got, status in ordered[:-1]:
                        fh.write("10368.ba1\tg2\t%d\tCC,CC\t%s\t0.01\t%s\n"
                                 % (bnd, got, status))
                with open(later, "w") as fh:
                    bnd, got, status = ordered[-1]
                    fh.write("10368.ba1\tg2\t%d\tCC,CC\t%s\t0.01\t%s\n"
                             % (bnd, got, status))
                output = StringIO()
                with redirect_stdout(output):
                    rc = report.main([results, later, "--list-nonsharp", retry])
                with open(retry) as fh:
                    retry_ids = fh.read()
                if (rc != 0 or retry_ids != wanted_ids
                        or "Bounds used: g2 B=%d: 1" % wanted_b not in output.getvalue()):
                    failures.append("%s (reverse=%s): retry=%r, report:\n%s"
                                    % (label, reverse, retry_ids, output.getvalue()))
        with open(results, "w") as fh:
            fh.write("twist210\tg2\t0\tRR\t\t0.01\tok\n")
        output = StringIO()
        with redirect_stdout(output):
            rc = report.main([results, "--by-id", "--list-nonsharp", retry])
        with open(retry) as fh:
            retry_ids = fh.read()
        if (rc != 0 or retry_ids != "twist210\n"
                or "g2  nobound" not in output.getvalue()):
            failures.append("empty-bound default retry: ids=%r, report:\n%s"
                            % (retry_ids, output.getvalue()))
    for line in failures:
        print(line)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
