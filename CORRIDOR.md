# How to check the interval from 0.3615 to 0.362

Scale the diameter to one. The paper treats sets in four dimensions whose smallest enclosing radius squared is in the closed interval from 0.3615 to 0.362. Its corollary invokes [the previous paper](extension.pdf) above that interval. The calculation here supplies the new boxes. The earlier two-pole partition, the criterion for four points and the earlier radius bounds have [their own verification instructions](EXTENSION.md).

## What to run

Use a writable clone with Python 3.10 or later, Rust 1.75 or later and a system linker. The files use only Python's standard library and the Rust standard library. Leave Python assertions enabled and use the driver so that Rust overflow checks are enabled. From the directory containing the paper, run

```text
python -I -B corridor.py --workers 2
```

Omitting the worker option gives a serial replay. The argument `coverage` checks the seven JSON files, the coverage tests and the strengthened height estimate. The option `--sample` selects a few rows per group. A sample or a coverage run cannot substitute for the full computation.

To split the work, run all seven commands below. Each repeats the preliminary checks.

```text
python -I -B corridor.py altitude --workers 2
python -I -B corridor.py mixtures --workers 2
python -I -B corridor.py edge_cases --workers 2
python -I -B corridor.py matching_cases --workers 2
python -I -B corridor.py blends --workers 2
python -I -B corridor.py end_ranges --workers 2
python -I -B corridor.py two_marks --workers 2
```

For a single group, append `--group 1` to a named module command, choosing a group from the table below. One can also append `--rows 0 20` to run its first twenty records, if present. Row indices are zero-based and the second endpoint is excluded. A slice checks the selected rows against the group's bound. Only the unsliced group run checks equality with the stated maximum.

The driver compiles `threshold.rs` in a temporary subdirectory. It checks the SHA-256 hashes of the seven new JSON tables against its own list, then tests the row counts and the exact integer maxima. To check all inputs, including the earlier table `threshold.json`, compare their SHA-256 hashes with `SHA256SUMS`. Search routines and proposed cuts do not certify any distance. The actual checks use integer and rational bounds.

Every input is local. Each completed group prints its record count, maximum numerator, denominator and elapsed time in seconds. A progress line gives a running maximum. The sample and slice modes use separate output labels.

For planning, allow roughly one to two hours with two workers. The largest jobs are the 563 one-mark records in `matching_cases` and the 131 two-mark records in the last group of `two_marks`. On a Linux x86-64 CPU instance with Python 3.13.18 and Rust 1.100.1, one sample run for all seven modules took 173 seconds. The sample contains a mixture of easy and difficult records, so its time per record may differ from that of the full check.

## Expected checks

The transfer test uses 20 height intervals. The largest ratio of the bound on the cross deficit to its allowed value, rounded up in units of $10^{-8}$, is 99999243 in those units. The weight test in `altitude` uses 25 intervals, 1269 vertex records and an upper bound of 99897495 in the same units for the squared distance. The two numbers measure different quantities.

The 23 groups below have 1,230 records. The table gives numerators for **squared distance** with common denominator $2^{56}=72057594037927936$. Group numbers and record indices start at zero. Maxima refer to entire groups, including rows that are only needed for the wider range of a subsidiary result.

| Module | Group | Records | Maximum numerator |
| --- | ---: | ---: | ---: |
| altitude | 0 | 14 | 72056928417021776 |
| altitude | 1 | 15 | 72056225416607500 |
| altitude | 2 | 98 | 72057411277668528 |
| mixtures | 0 | 31 | 72057554453399344 |
| mixtures | 1 | 6 | 72057484472430176 |
| mixtures | 2 | 12 | 72057567190363824 |
| mixtures | 3 | 3 | 72057583435733388 |
| edge_cases | 0 | 36 | 72057552784116944 |
| edge_cases | 1 | 28 | 72057590220025104 |
| edge_cases | 2 | 43 | 72057478635021024 |
| edge_cases | 3 | 20 | 72057586711473632 |
| edge_cases | 4 | 19 | 72057584058449520 |
| edge_cases | 5 | 6 | 72057563849017008 |
| edge_cases | 6 | 12 | 72057587514915520 |
| matching_cases | 0 | 72 | 72057578380070176 |
| matching_cases | 1 | 563 | 72057592499082784 |
| blends | 0 | 13 | 72057593118450880 |
| blends | 1 | 7 | 72057441893788332 |
| end_ranges | 0 | 32 | 72057576600949584 |
| end_ranges | 1 | 66 | 72057593827007216 |
| two_marks | 0 | 1 | 72057552083013420 |
| two_marks | 1 | 2 | 72057554363398320 |
| two_marks | 2 | 131 | 72057593680474012 |

## How to read the records

* `altitude` treats a deletion height of at least 0.08. The weight test applies first if the least weight is at least 0.175. At smaller weights the first two groups split at single-edge deficit 0.22. Group 2 starts at height 0.0875.
* `mixtures` covers the lowest heights and then the small matching sums. Table 1 of the paper gives the matching thresholds by height. The two choices for the last two anchors can differ between ordinary and complementary pairs.
* `edge_cases` usually marks a shortest edge, chosen once for the full set. Group 3 marks the edge with larger deficit in a matching of maximum total deficit. A shortest edge may lie outside that matching.
* `matching_cases` always marks the larger deficit of a fixed maximum matching. Group 0 checks large sums. Group 1 cuts the eight columns at their record boundaries into 68 height intervals and 274 closed rectangles. It checks coverage of the smaller deficit inside each rectangle before the distance calculations.
* `blends` adds the low-height and small-sum branches of Table 2. Group 1 takes seven smaller height ranges in three records of `mixtures`, with new edge and matching bounds.
* `end_ranges` covers large matching sums and large single deficits in the lower interval. The first group covers sums from 0.16 to 0.18. The second line of the large-sum proposition supplies the case above 0.18. The second group uses the seven height ranges just mentioned in its coverage check.
* `two_marks` also ranks the second matching. Its three groups use the same test for all 134 records. Together they cover 24 height intervals and 75 rectangles in Table 2. The two marks determine the physical labels of all four ranks.

`edge_cases`, `matching_cases`, `end_ranges` and `two_marks` use ordinary multipliers from 34 earlier records in `threshold.json`. In `edge_cases`, all 36 records of group 0 and 15 of group 1 also reuse multipliers for a marked edge. The corresponding bounds are recomputed for the current boxes. A row of a table determines one partition rule for the full set. Its levels control the distance proof for a pair of points without changing their assignments.
