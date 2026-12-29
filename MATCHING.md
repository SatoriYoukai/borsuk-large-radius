# Verifying the interval from 0.361 to 0.3615

The [paper](matching.pdf) and its [source](matching.tex) use
$r=R^2/D^2$, where $R$ is the minimum enclosing radius and $D>0$ is
the diameter. The new calculation covers $0.361\le r\le0.3615$.
The result for larger $r$ uses [the preceding paper](corridor.pdf),
Corollary 2. Its [verification guide](CORRIDOR.md) describes that
separate calculation.

## Replaying the new tables

Keep the files of this release together in a single directory.
Check the files against [SHA256SUMS](SHA256SUMS). Use 64-bit
Python 3.10 or later and Rust 1.75 or later with `rustc` and a
system linker on the command search path. Both languages use only
their standard libraries. Keep Python assertions enabled. Allow a
writable temporary directory from which a shared library can be
loaded. The older drivers also require a writable source directory.

For a complete run of the new tables use

~~~text
python -IBS -X utf8 matching.py --workers 2
~~~

The default is one worker. The driver accepts one through eight.
It compiles [threshold.rs](threshold.rs) in Rust edition 2021 with
`-C opt-level=3 -C overflow-checks=yes` and loads the resulting
library in each worker. All comparisons use integer or rational
bounds. The printed elapsed time has no role in these comparisons.

These shorter commands illustrate the other modes.

~~~text
python -IBS -X utf8 matching.py coverage
python -IBS -X utf8 matching.py --sample --workers 2
python -IBS -X utf8 matching.py pairs --workers 2
python -IBS -X utf8 matching.py pairs --group 1
python -IBS -X utf8 matching.py pairs --group 1 --rows 0 6
python -IBS -X utf8 matching.py crossing --group 0 --row 80
~~~

All commands first read every new table. The `coverage` command
checks the new table digests, row counts, record formats, closed
interval covers and the joins between small and large matching sums.
It also runs the height and weight calculations below. It stops
before compilation and the 1,467 new distance tests. The proof
explains why the geometric hypotheses of each test hold.

* A module name selects that entire module. Running all nine modules
  separately gives the same tests as the complete command.
* `--group G` requires a module name. Both group numbers and row
  numbers start at zero, with rows counted within a group.
  `pairs[1]` in the paper means `pairs --group 1`.
* `--row I` selects one row of the specified group. It gives the
  same test as `--rows I J` with $J=I+1$. More generally
  `--rows START STOP` includes START and excludes STOP. The
  example above tests rows 0 through 5, all six records with two
  orientations in that group. Empty and out-of-range slices fail.
* `--sample` runs the one row shown in the sample column for each
  selected group. It can accompany a module or group selection.
  It excludes `coverage`, `--row` and `--rows`.

For a complete group the calculated maximum must **equal** the
reference numerator. This applies to both `PASS` (whole modules)
and `GROUP` (one complete group). Samples and slices use `SAMPLE`
and `SLICE`. Each selected row must give a positive integer at most
the reference numerator. Neither mode checks attainment of the
maximum or verifies the omitted rows. A progress line reports the
maximum so far. For all nine modules require a successful exit,
all 23 `PASS` lines and a final line beginning `PASS matching all`.

For planning, a two-worker run averaging ten CPU seconds per
record would take about two hours, plus setup. Actual costs depend
on the machine and the number of cuts. The 23-row sample gives
a quick installation check. Its mix differs from a full run, in
which `interior` and `infill` account for 706 rows.

## Reference values

The final three lines of the preliminary checks are

~~~text
Height transfer: 24 intervals, largest ratio rounded up 99999934 / 100000000
Weight check: 25 intervals, 99897495 / 100000000
Coverage: 23 groups, 1467 records
~~~

[span.py](span.py) checks the height transfer on the grid
$[.030,.090]$ of step $.0025$. Each ratio is rounded up in
units of $10^{-8}$. The maximum on the first 20 intervals is
99999243 in those units. The last four values are
99217839, 99571687, 99999934 and 99279802. The weight test
in [altitude.py](altitude.py) checks 1,269 vertex records including
pairs from different intervals. Its output bounds a squared distance.

Each of the following numerators bounds **squared distance** with
the same denominator $2^{56}=72057594037927936$. For example,
the final group should give

~~~text
PASS infill 0 386 rows, max numerator 72057594024318780 denominator 72057594037927936
~~~

| Module | Group | Rows | Sample row | Maximum numerator |
| --- | ---: | ---: | ---: | ---: |
| crest | 0 | 54 | 0 | 72057582685233568 |
| crest | 1 | 110 | 0 | 72057584859192204 |
| crest | 2 | 12 | 0 | 72057500544902540 |
| crest | 3 | 39 | 0 | 72057589940676480 |
| thin | 0 | 6 | 0 | 72057570323452556 |
| thin | 1 | 7 | 0 | 72057587763811840 |
| thin | 2 | 9 | 6 | 72057576642414064 |
| limits | 0 | 147 | 20 | 72057593441653680 |
| limits | 1 | 40 | 0 | 72057593609576352 |
| limits | 2 | 69 | 35 | 72057593918877932 |
| pairs | 0 | 28 | 0 | 72057590143050028 |
| pairs | 1 | 24 | 0 | 72057580974102000 |
| pairs | 2 | 17 | 0 | 72057590160019452 |
| pairs | 3 | 35 | 0 | 72057590550905500 |
| interior | 0 | 320 | 0 | 72057593612972448 |
| bottom | 0 | 7 | 3 | 72057575748058176 |
| bottom | 1 | 2 | 0 | 72057558132028224 |
| bottom | 2 | 2 | 0 | 72057408035584304 |
| bottom | 3 | 1 | 0 | 72057056888070496 |
| refined | 0 | 17 | 0 | 72057588775373072 |
| refined | 1 | 20 | 12 | 72057589800654508 |
| crossing | 0 | 115 | 80 | 72057593611834896 |
| infill | 0 | 386 | 0 | 72057594024318780 |

## Finding a record

Each module uses a Python file and a JSON table of the same name.
The outer array contains the groups in order, with two exceptions.
[interior.json](interior.json) and [infill.json.gz](infill.json.gz)
are direct arrays of the records of group 0. The driver decompresses
the latter in memory and checks the SHA-256 digest of the resulting
JSON bytes. [crossing.json](crossing.json) retains the group array,
so its sample is entry `[0][80]`.

Use diameter one. Fix a lightest deleted contact and let $h$ be
the distance of the centre from the affine hull of the four
retained contacts. An edge deficit is one minus its squared length.
Write $M$ for the largest such deficit and $p$ for the largest
sum on opposite edges. A largest single deficit can lie outside
a matching of sum $p$. Ties and choices of orientation are fixed
for the whole partition.

* In [thin.py](thin.py) and [bottom.py](bottom.py) each record
  starts with a six-entry box, $(U,W)$ and $(S,\eta)$. These
  entries use units of $10^{-8}$. The box gives lower and upper
  endpoints for $r,h$ and the height of the deleted contact.
  The bounds $M\le U$ and $p\le W$ use $W=1$ for an edge test
  and $U=W$ for a matching test. The same units apply to layer
  gaps and the coefficients of each alternating test.
* The standard record starts with an index $i$ and the height
  endpoints $a,b$ in units of $10^{-8}$. Next come
  $P,U,W,E_0,J_0$ in units of $10^{-3}$ and the **squared**
  radius endpoints $l,u$ in units of $10^{-4}$. In the standard
  order $P\le p\le W$ and $M\le U$. Write $x\ge y$ for the two
  deficits in the first matching, so $x+y=p$. The lower bounds
  $E_0,J_0$ apply to $x,y$ respectively, on opposite edges.
  A second mark, when used, lies in a different matching.
  The cut vector uses $10^{-8}$ and nonnegative multipliers
  use $10^{-7}$. The index selects one of 34 ordinary multiplier
  arrays recovered from [threshold.json](threshold.json) by
  [flanks.py](flanks.py). The bounds are recomputed on the new box.
* In `limits` the five deficit fields are $E,J,U,W,P$ in that
  order. The value $P=-150$ flags an additional restriction in
  the case where the leading edge in the first matching has
  deficit below $.15$. In `crest[3]` the fields are $E,J,U,W$.
  In `refined[1]` an outer pair contains a flag and the record.
  Flag 1 interchanges the two leading matchings. In that case
  $P$ bounds the second matching sum from below, $W$ still caps $p$,
  and $E_0,J_0$ apply to the larger and smaller deficits of the
  second matching, with $J_0=0$.
* Records in `crest[1]` start with a six-entry box, two multiplier
  arrays and two effective coefficients. The box and coefficients
  use $10^{-8}$. Records from row 32 on add the lower and upper
  edge limits in units of $10^{-3}$ and the corresponding split
  data.

## How the groups fit together

Within the full interval $[.361,.3615]$, call $[.3613,.3615]$
the upper interval and $[.361,.3613]$ the lower interval.
The ranges below locate tests. The hypotheses in the paper
determine when a row applies.

* [crest.py](crest.py) checks large matching sums at heights
  $.040$ through $.080$ in group 0. Groups 1 and 3 combine
  along the largest single deficit above height $.080$.
  Group 2 checks two large-sum bounds meeting at $.0825$.
* [limits.py](limits.py) uses one marked edge. Group 0 covers
  large deficits in the full interval, with the earlier records
  below. In the upper interval group 1 checks the ranges
  $[.044,.048]$ and $[.060,.080]$. Group 2 contributes at
  $[.060,.080]$ when the first matching has no edge of deficit
  at least $.15$.
* [pairs.py](pairs.py) marks two matchings. Groups 0 and 1
  apply to both radius intervals. Group 0 covers 16 rectangles
  starting at height $.080$. Group 1 uses 21 height intervals
  for sums from $.180$ to $.195$. The upper interval uses group
  2 for a large leading edge and group 3 for the band
  $[.049,.0505]$ with 16 rectangles. [interior.py](interior.py)
  continues group 3 to $.080$, with 8, 13, 52, 5, 10 and 48
  rectangles in the six successive bands.
* `thin[0]` gives the common low-height tests from $.03162$ to
  $.044$. Groups 1 and 2 continue through $.072$ in the upper
  interval. The lower interval uses `bottom`. Group 0 has seven
  rows with wider radius bounds. Groups 1 through 3 fill the
  remaining height ranges, including the stronger small-sum
  test on $[.047,.0475]$. The earlier small-sum rows finish
  both intervals.
* [refined.py](refined.py) treats large single deficits in
  the lower interval. Group 0 ends at height $.0525$. Group 1
  starts there with flag 0 and at $.0575$ with flag 1. Both reach
  $.080$.
* [crossing.py](crossing.py) and [infill.py](infill.py) use
  the same 17 objectives for each of 24 label orders in the
  lower interval. The first table checks 37 rectangles between
  $.047$ and $.0505$. The second extends to $.080$ with 10, 10,
  5, 22, 16, 66 and 24 rectangles. These counts precede the
  subdivision using the smaller deficit $y$ of the first matching,
  scaled as in Section 9. All geometric interval endpoints are included.

## Checking the earlier results

The following commands repeat the earlier calculations used
directly in the new interval. They can run independently. The
new driver checks the identities of several earlier data files
and reuses formulas, multipliers and the weight calculation.
It relies on the cited results for the following distance bounds.

~~~text
python -IBS -X utf8 verify_four.py
python -IBS -X utf8 extension.py poles
python -IBS -X utf8 corridor.py mixtures --group 0 --workers 2
python -IBS -X utf8 corridor.py edge_cases --group 0 --workers 2
~~~

1. The [four-point criterion](ANCHORS.md) applies at squared
   radius at least $.360$ for the four points themselves. The
   13 intervals give maximum numerator 72057589859554752 over
   $2^{56}$.
2. The [two-pole test](EXTENSION.md) supplies the 25 bounds
   used by the transfer. Its maximum is
   $40532309386080966/40532396646334464$. It uses a different
   denominator from the new tables.
3. In [mixtures.py](mixtures.py) group 0 the required rows are
   10 through 16. Row 10 gives $p\le.110$ on $[.058,.060]$,
   rows 11 through 14 give $p\le.1025$ on $[.060,.072]$ and
   rows 15 and 16 give $p\le.110$ on $[.072,.080]$. Here each
   bound on $p$ is a sufficient condition. Only the last two
   rows are needed in the upper interval. The command checks all
   31 rows and their maximum numerator 72057554453399344. Append
   `--rows 10 17` to check only the seven required rows against
   that bound.
4. For $h\in[.0447,.080]$, `limits[0]` relies on all 36 rows
   of [edge_cases.py](edge_cases.py) group 0 for
   $.27\le M\le.40$. Its maximum numerator is
   72057552784116944. Both groups from [the preceding paper](CORRIDOR.md)
   use denominator $2^{56}$ and cover the required radii
   inside $[.361,.362]$.

To recheck the result above $.3615$, follow [CORRIDOR.md](CORRIDOR.md)
for the full preceding interval, then the earlier guides linked
there for the remaining ranges.
