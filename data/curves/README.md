# Curves with expected geometric endomorphism algebras

These genus-2 and genus-3 curves provide shared inputs for endomorphism tests,
including lower-bound computations. Thanks for keeping new tests on the same
curve records.
The expected answers describe `End(Jac(C) over Qbar) tensor R` only.
They do not give `End` over Q or the integral endomorphism ring.

## Files and format

`g2.tsv.gz` and `g3.tsv.gz` preserve the full validation subset losslessly.
`sample.tsv` contains a smaller selection from both files.
All use ASCII TSV with an LF newline and this header:

```text
id	kind	data	expected	meta
```

| Column | Meaning |
| --- | --- |
| `id` | Curve identifier, used together with `kind` as the key. Genus 2 uses LMFDB labels; genus 3 appends `.k` to the source id for its kth occurrence. |
| `kind` | `g2` or `g3`; all curves are over Q. |
| `data` | For `g2`, `[[f coefficients],[h coefficients]]` in ascending powers, defining `y^2 + h(x)*y = f(x)`. For `g3`, a homogeneous quartic in `x,y,z`, defining a curve in the projective plane. |
| `expected` | Comma-separated, lexicographically sorted multiset of real-algebra factors; repetitions count. |
| `meta` | Genus-2 geometric rational-algebra type, or an empty field for genus 3. |

`RR` means R, `CC` means C, and `M_n(D)` means n by n matrices over D.
For example, `CC,RR` means C x R and `M_2(RR)` means M_2(R).
The files use `RR`, `CC`, `M_2(RR)`, `M_2(CC)`, `M_3(RR)`, and `M_3(CC)` as factors.
They contain no ambiguous-answer tokens.
The `meta` types distinguish rational algebras with the same real algebra:
`CM` and `CM x CM` both give `CC,CC`; `QM` and `M_2(Q)` both give `M_2(RR)`.
The metadata does not specify the individual number fields.

## Provenance

The full lists are the 213,442-row validation subset used by
[pull request 98](https://github.com/edgarcosta/endomorphisms/pull/98).
The upper-bounds fixtures, including `trivial.m` and `unit.m`, live in
`tests/upperbounds/` on that pull request's branch.
Genus 2 comes from a local export of the LMFDB `g2c_curves_new` table.
Its snapshot date is not recorded.
The subset retains all 199,627 non-`Q x Q` rows from the prepared input.
Of the `Q x Q` rows, it retains the union of these selections:

- All 2,849 cases recorded at B >= 200 and all three old-cap mismatches.
- A seeded sample of 4,000 cases recorded at B = 100.
- The 1,000 largest recorded CPU times, with ties resolved by source order.
- A seeded uniform sample of 2,000 cases.

These selections overlap and yield 9,474 `Q x Q` rows.
The seed is `20260922`; ranks are SHA-256 of ASCII `seed:label:id`.
Genus 3 retains all 4,341 prepared plane quartics.
Their original provider, source date, and selection rule are not recorded.
These provenance gaps prevent reconstruction of the full lists from public sources alone.

`select.py` retains the original subset-selection code.
Its `--rebuild-subset SOURCE_ROOT --subset-output DIRECTORY` mode needs the original
external prepared inputs and results under `SOURCE_ROOT`; they are not distributed here.
The compressed lists are the preserved inputs for reuse.

## Counts and sample

The sample takes the 200 smallest seeded SHA-256 ranks in each genus-2 `meta`
type and each genus-3 `expected` answer, or the whole stratum if smaller.
It then adds every identified upper-bounds test fixture present in the full lists.
These mandatory additions can raise the total above 200 per stratum.
The fixture ids are frozen in `select.py`, including matches for older LMFDB
labels verified by Magma isomorphism tests over Q.
Most fixture ids appear directly in `corpus-cells.m`, `regressions.m`, and `g3-*.m`.
These additional sample rows match models named by older labels:

| Sample id | Test file | Test label |
| --- | --- | --- |
| 11664.l1 | lmfdb.m | 11664.a.11664.1 |
| 4096.g1 | lmfdb.m | 4096.b.65536.1 |
| 841.a1 | lmfdb.m | 841.a.841.1 |
| 169.a1 | unit.m | 169.a.169.1 |
| 256.a1 | lmfdb.m | 256.a.512.1 |
| 3721.a1 | lmfdb.m | 3721.a.3721.1 |
| 8788.g1 | unit.m | 8788.g.8788.1 |
| 1331.a1 | lmfdb.m | 1331.a.1331.1 |

Ranks use label `g2:TYPE` or `g3:EXPECTED`, seed `20260922`, and id as above.
Output follows the original genus-2 row order, then the original genus-3 row order.
The sample supports short runs; it does not measure rare-failure rates or guarantee a runtime.

| Genus-2 type | Full | Sample |
| --- | ---: | ---: |
| CM | 72 | 72 |
| CM x CM | 458 | 201 |
| CM x Q | 172773 | 212 |
| M_2(CM) | 1135 | 205 |
| M_2(Q) | 19993 | 207 |
| Q x Q | 9474 | 210 |
| QM | 206 | 200 |
| RM | 4990 | 206 |
| Total | 209101 | 1513 |

| Genus-3 expected | Full | Sample |
| --- | ---: | ---: |
| CC | 6 | 6 |
| CC,CC,RR | 1 | 1 |
| CC,M_2(CC) | 3 | 3 |
| CC,M_2(RR) | 11 | 11 |
| CC,RR | 289 | 201 |
| CC,RR,RR | 63 | 63 |
| M_2(CC),RR | 15 | 15 |
| M_2(RR),RR | 70 | 70 |
| M_3(CC) | 3 | 3 |
| M_3(RR) | 2 | 2 |
| RR,RR | 3640 | 203 |
| RR,RR,RR | 238 | 204 |
| Total | 4341 | 782 |

The test labels `255.a1`, `294.a1`, `363.a1`, and `510.a1` are absent from the subset.
Older LMFDB test labels also absent are `249.a.249.1`, `277.a.277.1`,
`295.a.295.1`, `294.a.294.1`, `847.a.847.1`, `60112.b.480896.1`,
`60480.a.241920.1`, `120802.a.120802.1`, `180336.a.180336.1`,
`240192.c.960768.1`, and `300304.a.600608.1`.
No rows have been invented for these fixtures.
The direct model `y^2 + (x^3+1)*y = x^4+x^2` in `trivial.m`, and
`y^2 + (x^3+1)*y = x^3+x^2` in `unit.m`, have no Q-isomorphic row
in the subset. The `trivial.m` model `y^2 = x^5-x` is present as `4096.g1`.
The direct plane quartics in `unit.m` and `trivial.m` are absent from the
genus-3 list.
Generic genus-2 tests with expected `RR`, and the genus-4 and genus-10 examples,
are outside these lists.

Regenerate the sample from the repository root with Python 3.9 or later:

```sh
python3 data/curves/select.py
```

Use `--output PATH` to write a comparison copy.
No Magma installation or external source files are needed for this command.

## SHA-256

Hashes cover the complete uncompressed TSV bytes, including the header:

| File | SHA-256 |
| --- | --- |
| g2.tsv.gz (after gunzip) | `54230fa29ae25805dbe2d21cc1ed21b54e6ebcf22911b8653f425ec69ea00a0a` |
| g3.tsv.gz (after gunzip) | `5bab9d84444d678732c327b0ffef9fe5b23d1469808adc03863433a630bba2da` |
| sample.tsv | `d6bebf86d3a8550efa4d290bf91747b6f8435ad5e96f29a3c3e21dd44f871d7e` |

Archives were created with `gzip -n -9` to omit filenames and timestamps.
