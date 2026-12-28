# Two poles and complementary projections for five-part partitions in four dimensions

Siyuan Li

The [fourth paper](extension.pdf) and its [LaTeX source](extension.tex)
prove that a bounded set of positive diameter $D$ in Euclidean four-space
has a partition into at most five nonempty sets of diameter strictly
below $D$ when $0.362\le R^2/D^2\le0.3625$. Here $R$ is the minimum
enclosing radius. Combining this with [Corollary 3 of the second paper](threshold.pdf)
removes the upper endpoint. The unrestricted Borsuk problem in four
dimensions remains open.

## Reproduction

Use the files in this directory, Python 3.10 or later, and Rust 1.75
or later with a system linker. Only standard libraries are used. A
temporary directory is created beside the sources, so the directory
must be writable. Keep assertions enabled.

~~~sh
python -I -B extension.py --workers 2
python -I -B advance.py --workers 2
python -I -B final.py --workers 2
~~~

The default is one worker. Each driver compiles [threshold.rs](threshold.rs)
in Rust edition 2021 with integer overflow checks. Its other existing
dependencies are [threshold.py](threshold.py), [threshold.json](threshold.json)
and [verify_four.py](verify_four.py). All four are unchanged from
[the previous version](https://github.com/SatoriYoukai/borsuk-large-radius/tree/5311a1549e2a4e29e4a75c3b6560793e44a05c5c).
The first driver [extension.py](extension.py) covers the upper band
$[.3624,.3625]$ and provides several tests also used for the lower band.
The second driver [advance.py](advance.py) supplies the remaining checks
for $[.3623,.3624]$. Help messages about these two drivers refer to
the first ten groups. The third driver [final.py](final.py) supplies
the remaining checks for $[.362,.3623]$. All three are needed for
the whole interval and recompute the geometric bounds at the stated
parameters. With two workers, one full run per driver took
26 min 32 s for `extension.py`, 24 min 40 s for `advance.py` and
25 min 3 s for `final.py`, about 76 minutes in total. These elapsed
times exclude sample runs and separate checks of the older papers.
Times vary by machine and system load.

To test the installation on three middle records use
`python -I -B extension.py sample`. This checks the conversion and
coverage of the input data, including the fifth-height cut, then
compares vertices for three records. It does not prove the theorem.
The corresponding test for the second driver is `python -I -B advance.py sample`.
It compares vertices for six records, including both variants of the last
group. Use `python -I -B final.py sample` for four records from
the last three groups, including both types of tail record.
Complete runs end with `PASS extension: all five groups`,
`PASS advance: all five groups` and `PASS final: all three groups`,
respectively.

For the first two drivers a table argument selects one or two groups.
For instance
`python -I -B extension.py middle --workers 2` selects the first middle strip.
The last two columns bound **squared** distance by their ratio.
The checker requires every bound to be strictly below one and
also checks the maxima as regression tests.

| Argument | Paper section | Records | Maximum numerator | Denominator |
| --- | --- | ---: | ---: | ---: |
| `poles` | 3 | 25 | 40532309386080966 | 40532396646334464 |
| `low` | 4 | 5 | 72057539883028108 | 72057594037927936 |
| `dual` | 4 | 35 | 72057576805174480 | 72057594037927936 |
| `high` | 4 | 69 | 72057466427633036 | 72057594037927936 |
| `middle` | 5 | 440 | 72057586353253692 | 72057594037927936 |

The following arguments are for `advance.py`. The two `marked` rows
are checked together, as are the two `layers` rows.

| Argument | Paper section | Records | Maximum numerator | Denominator |
| --- | --- | ---: | ---: | ---: |
| `marked` (large) | 6 | 34 | 72057586761885328 | 72057594037927936 |
| `marked` (remaining) | 6 | 72 | 72057556771154528 | 72057594037927936 |
| `layers` (low) | 6 | 14 | 72057490060995900 | 72057594037927936 |
| `layers` (high) | 6 | 24 | 72057574116637020 | 72057594037927936 |
| `strip` | 7 | 289 | 72057588122800800 | 72057594037927936 |

The final driver checks all three groups below in one run. Use
`all` or omit the argument. Its progress messages give the largest
numerator seen so far.

| Group | Paper section | Records | Maximum numerator | Denominator |
| --- | --- | ---: | ---: | ---: |
| `tail` | 8 | 52 | 72057575406806316 | 72057594037927936 |
| `oriented` | 8 | 62 | 72057593513159760 | 72057594037927936 |
| `bridge` | 8 | 258 | 72057592181853648 | 72057594037927936 |

## Reading the certificate

* [poles.py](poles.py) and [poles.json](poles.json) handle two poles
  and three sectors. The 25 intervals concern the **half-distance**
  between the poles. Table boxes use units of $10^{-4}$ and score
  coefficients use $10^{-6}$. The height table uses $10^{-4}$ for
  heights and $10^{-3}$ for $\epsilon$. The transfer check visits
  30 height intervals and 99 intersections with the half-distance
  intervals. Here there are three horizontal labels. A grid of step
  $2^{-26}$ gives denominator $(3\cdot2^{26})^2$ and correction
  6 per absolute coordinate difference. All other groups have four
  horizontal labels, denominator $(4\cdot2^{26})^2$ and correction 12.
* [flanks.py](flanks.py) and [flanks.json](flanks.json) handle
  alternating width tests at small deletion height, a marked short
  edge at intermediate height, and joint bounds for a retained
  contact and the deleted one at larger height. The data format
  is specified at the end of Section 4. Heights, thresholds and
  other geometric parameters are integers in units of $10^{-8}$.
  Nonnegative polynomial multipliers use $10^{-7}$. The two
  orientations of a width test are alternatives for the whole set.
* [middle.py](middle.py) and [middle.json](middle.json) start from
  the 436 `lower_layers` records, with 80 zero-based patch indices.
  Each patch gives a level count, a spacing, six changes to the
  constant terms and an optional common change to the first
  coefficient. Except for counts, the patch units are $10^{-8}$.
  Two records, 241 and 372, split into three height intervals each.
  The coverage check uses 36 height intervals and 286 closed matching
  strips. All 440 resulting records are replayed with the new radius,
  the new fifth-height bound and the translated supporting planes.
  The program checks 57,392 central comparisons and 26,400 peripheral
  comparisons. Levels aid the distance test without adding parts.
  The initial cover messages come from reading the earlier certificate
  and do not replay its distance computations.
* [marked.py](marked.py) and [marked.json](marked.json) use
  34 records for a maximum deficit of at least $0.20$ and 72
  additional records for the tests in Section 6. The marked edge
  has **maximum individual deficit**. It need not belong to the
  maximum matching. Both orientations of the test are checked.
* [layers.py](layers.py) and [layers.json](layers.json) give
  14 tests at low height or small matching sum and 24 tests at
  heights from $0.076$ through $0.08$. They use complementary
  positions without marking an edge. Section 6 lists the formats.
* [strip.py](strip.py) and [strip.json](strip.json) reuse
  the `lower_layers` multipliers with new caps, height intervals
  and threshold vectors. The mark returns to the larger edge
  deficit in a **maximum matching**. The cover has 37 height
  intervals and 233 closed matching strips. Of the 289 records,
  52 include prices for an extra bound from the last two anchors.
  Here the code checks 38,590 central and 17,340 peripheral
  comparisons. All three modules of the second driver use the
  same $10^{-8}$ units for geometric parameters and $10^{-7}$
  units for multipliers.
* [directed.py](directed.py) and [matching_data.py](matching_data.py)
  handle [tail.json](tail.json), [oriented.json](oriented.json) and
  [bridge.json](bridge.json). The mark is the larger deficit of a
  maximum matching. The second group orders its two ends by the sum of
  their incident deficits, distinguishing twelve positions. In each
  row `[i,a,b,P,U,W,E0,J0,l,u,vec,prices]`, `i` is a zero-based
  index into the 34 ordinary multiplier records selected in Section 4.
  For `a,b,vec` use $10^{-8}$, for `P,U,W,E0,J0` use $10^{-3}$,
  and for `prices` use $10^{-7}$. The squared-radius endpoints
  `l,u` use $10^{-4}$, so 3620 and 3623 denote 0.362 and 0.3623.

## Dependencies outside these thirteen groups

For four contacts the proof uses Theorem 1 of [the third paper](anchors.pdf).
For deletion height at least $0.1322$ it uses the **weight** column in
Theorem 2, Table 1 of the same paper. Section 1 of the fourth paper
checks both reductions. See [ANCHORS.md](ANCHORS.md) for the separate
reproduction instructions. The estimates and clipping algorithm from
the other companion papers can be checked using [THRESHOLD.md](THRESHOLD.md)
and the [first paper's instructions](README.md#reproduction).

Above $0.3625$ the argument uses the earlier general results, including
[Pullagurla, Theorem 1](https://doi.org/10.5281/zenodo.25596676)
and [Xiang, Theorem 1.1](https://hexagonmath.org/pdf/2612.02070v1).
The commands on this page do not certify those references.
The maxima in the tables apply just to the stated groups.

