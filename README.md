# Five-part partitions in four dimensions at large circumradius

Siyuan Li

Let $X$ be a bounded subset of Euclidean four-space with diameter
$D>0$. Set $r=R(X)^2/D^2$, where $R$ is the **minimum enclosing
radius**. A partition into at most five nonempty sets of diameter
strictly less than $D$ exists in both of these ranges.

* **Large radius** $r\ge0.361$. See [Corollary 2](matching.pdf) and its dependencies below.
* **Small radius** $r\le0.319$. See the [separate proof and certificates](https://github.com/SatoriYoukai/borsuk-small-radius/tree/6aff0ea66bfb275b69cebd1abdd634bc31da6db4) and [paper](https://github.com/SatoriYoukai/borsuk-small-radius/blob/6aff0ea66bfb275b69cebd1abdd634bc31da6db4/chords.pdf).

The radius tests leave **$0.319<r<0.361$**. The four-dimensional
Borsuk problem remains open.

There is a separate [four-point criterion](anchors.pdf). If four
points $B$ can be added together without increasing the diameter
and $R(B)^2\ge0.360D^2$, a strict partition exists. This test uses
the radius of the four points and the diameter of the original set.

## Joint anchor bounds for five-part Borsuk partitions in four dimensions

The [sixth paper](matching.pdf) covers $0.361\le r\le0.3615$.
The endpoint $0.3615$ joins the [previous result](corridor.pdf).
After deleting a lightest contact of the smallest ball, we mark
two edges of the remaining tetrahedron. These marks allow a
consistent comparison across changes of coordinate order. Joint
bounds on the coefficients of one ball constraint give stronger
linear cuts in the lower part of the interval.

Read the [source](matching.tex) and the [verification guide](MATCHING.md).
The [new driver](matching.py) checks 23 groups with 1,467 records.
The first command below checks coverage, height transfer and the
support weight test. The second also checks the new diameter bounds.
Use Python 3.10 or later, Rust 1.75 or later and a system linker.

~~~text
python -I -B matching.py coverage
python -I -B matching.py all --workers 2
~~~

The earlier certificates have their own drivers. To check the
full result, follow the dependency instructions in the guide and
the instructions below for the earlier papers. The [five-paper version](https://github.com/SatoriYoukai/borsuk-large-radius/tree/58859031c5bd683d1c4ac300d26ec8a304c83475)
preserves the previous release.

## Short edges and perfect matchings in the four-dimensional Borsuk problem

The [fifth paper](corridor.pdf) proves the range
$0.3615\le r\le0.362$. The case above this interval follows
from the [fourth paper](extension.pdf). After removing a lightest
point from a five-point support of the smallest ball, we use the
six remaining squared distances. Their minimum and the minimum sum
on a pair of opposite edges can select different edges.
In the lower part of the new interval we also use a second matching
to distinguish the four labels. The examples in the fifth paper
realise every one of the 697 middle records.

The [source](corridor.tex), [verification guide](CORRIDOR.md) and
[driver](corridor.py) give the proof and the exact tests.
Run the following in this directory with Python 3.10 or later,
Rust 1.75 or later and a system linker.

~~~text
python -I -B corridor.py --workers 2
~~~

The 23 groups contain 1,230 records. For these records all squared
distance bounds have denominator $2^{56}$. The separate tests for
the height transfer and support weights use units of $10^{-8}$.
Allow roughly one to two hours on a two-worker CPU instance.
The running time depends on the system and its load.
See the guide for the individual maxima and how to run parts of the
calculation. The previous [four-paper version](https://github.com/SatoriYoukai/borsuk-large-radius/tree/83b420511110152f20c71f02374835113fab6fad)
preserves the preceding release.

## Two poles and complementary projections for five-part partitions in four dimensions

The [fourth paper](extension.pdf) proves the range
$0.362\le r\le0.3625$. When the smallest support weight is close
to an upper bound, we use two contacts as poles and order the other
three in a plane. For the remaining intermediate heights we sharpen
a projection bound for pairs with disjoint leading labels. The
last two anchor constraints give an extra estimate for the final
ordered gap. For the lowest subinterval we can distinguish the
ends of a marked edge by comparing their incident deficits.
The general Borsuk problem in dimension four remains open.

The [source](extension.tex) and [verification guide](EXTENSION.md)
give the proofs and exact checks. Run **all three drivers** for the
1,379 records of the fourth paper. The table gives elapsed times
for one full run of each driver with two workers. Times vary by machine
and system load.
The denominators refer to upper bounds on squared distance.

| Driver | Squared-radius range | Records | Denominator | Measured time |
| --- | --- | ---: | --- | ---: |
| [extension.py](extension.py) | $[.3624,.3625]$ and shared tests | 574 | $(3\cdot 2^{26})^2$ for poles, $2^{56}$ otherwise | 26 min 32 s |
| [advance.py](advance.py) | $[.3623,.3624]$ and shared tests | 433 | $2^{56}$ | 24 min 40 s |
| [final.py](final.py) | $[.362,.3623]$ | 372 | $2^{56}$ | 25 min 3 s |

The first two drivers check the first ten groups. The last driver
checks another three groups. They use the older papers and their
unchanged verification routines. The earlier version containing
the first three papers is [available here](https://github.com/SatoriYoukai/borsuk-large-radius/tree/5311a1549e2a4e29e4a75c3b6560793e44a05c5c).

## Four anchors and two tests for five contacts in the Borsuk problem in four dimensions

The [third paper](anchors.pdf) improves the four-point threshold
from $0.3614$ to $0.360$ using alternating width tests. It also
treats five affinely independent contacts supporting the smallest
ball of the closure, with the centre in the interior of their
simplex. For $r\ge0.361$, either all five weights at least $0.18$
or all ten squared edge lengths at least $0.80D^2$ suffice.
Table 1 treats further restricted classes. The unconditional
threshold at the time of the third paper was $0.3625$.

See the [source](anchors.tex) and [verification guide](ANCHORS.md).
The two new checks use [verify_four.py](verify_four.py),
[four.json](four.json), the existing [threshold.rs](threshold.rs)
and [verify_five.py](verify_five.py). The earlier papers and
their verification files remain available below.

## Complementary pairs and a squared circumradius threshold of 0.3625 in four dimensions

The [second paper](threshold.pdf) extends the range down to
$0.3625\le r\le 0.364$. It treats difficult pairs by bounding the
sum of two projection coefficients. The two contributions from an
unknown displacement cancel. The four-point criterion is proved
directly for $R(X\cup B)^2\le 0.363D^2$. The corollary uses the
earlier paper's Corollary 3 to remove the upper bounds.

Read the [source](threshold.tex) and the
[verification guide](THRESHOLD.md) for these finite checks.
They use [Python](threshold.py), [Rust](threshold.rs) and the
[integer certificate](threshold.json). The proof also uses estimates
and Theorem 2 of the earlier paper, which has a separate
[reproduction procedure](#reproduction). The earlier paper and its
verification files remain unchanged.

## Four anchors and five-part Borsuk partitions at large circumradius in four dimensions

For a bounded set $X$ in Euclidean four-space with diameter $D>0$, write
$r=R(X)^2/D^2$, where $R(X)$ is its minimum enclosing radius.
The [paper](main.pdf) gives a computer-assisted proof that $X$ splits
into at most five nonempty parts, each of diameter strictly below $D$,
under either of the following conditions.

* **Theorem 1.** The ratio satisfies $0.364\le r\le0.3655$.
* **Theorem 2.** We have $r\le0.3655$ and four points of the closed
  convex hull have their own minimum enclosing radius at least
  $\sqrt{0.36225}\,D$. Their ball may have a different centre.

Both theorems cover infinite and nonclosed sets. The examples in
Section 8 show that each criterion can apply when the other fails.

**Corollary 3** removes the upper bound $r\le0.3655$ in both criteria
by using two further results. [Pullagurla, Theorem 1](https://doi.org/10.5281/zenodo.25596676)
covers $0.3655\le r\le0.3665$, while [Xiang, Theorem 1.1](https://hexagonmath.org/pdf/2612.02070v1)
covers $r\ge0.36635$. The accompanying verifier checks the finite
steps of Theorems 1 and 2. The two external results have their own
proofs and computational certificates.

### Proof and verification

The [source](main.tex) gives the geometric reductions. Four anchors
determine a tetrahedral frame. With five supporting contacts, a
lightest contact supplies a further constraint through its unit ball.
The partition uses three ordered coordinate gaps and the vertical
coordinate. If a width test fails, a violating point determines
additional inequalities for the opposite orientation.

The [Python verifier](band.py) checks parameter coverage, derives
the constraints from the [integer data](data.json) and invokes the
[Rust verifier](poly.rs). The latter refines rational polytopes and
checks vertex pairs with outward rounding. The verification includes
ties and boundaries and needs no numerical optimiser.

### Reproduction

Use Python 3.12, Rust 1.96.1 and Tectonic. In the directory containing
all three verification files, run the commands below. The Python
script compiles the Rust program with overflow checks enabled. It
needs only the Python standard library and no third-party Rust crates.

~~~sh
python -I -B band.py
tectonic main.tex
~~~

A successful verification covers two height intervals for four
anchors and 274 boxes for five contacts. The three groups together
give 684 cases and 7,293 region pairs. The expected output is

~~~text
Closed cells [112, 51, 154]
Interpolated rows 91
Four anchors 8 branches 76 pairs 72057193209422346
Middle heights 565 branches 6995 pairs 72057592482775372
Upper heights 111 branches 222 pairs 72057033622649894
PASS: maximum squared-diameter bound 72057592482775372 / 72057594037927936
~~~

### Reading the certificate

The first array contains four-anchor scores for two height intervals.
The second contains 163 records for the first two boxes in Section 2
and 111 for the third. Each record has six fields in this order.

1. The six endpoints for $r,h,T$, with each lower endpoint followed by its upper endpoint.
2. The proposed bound $S$ on the sum of the six edge deficits.
3. Sparse pairs of zero-based position and nonnegative multiplier. The nine entries of $C$ are in row-major order, with 29 positions each. The first is the determinant correction. Each of the six lexicographically ordered edges and the null type has four row corrections.
4. A choice of width tests. The empty list selects procedure 1 of Section 6. A list of triples $(a',b',d')$ selects procedure 2. Five integers represent $(H_+,a'_+,d'_+,a'_-,d'_-)$ for procedure 3.
5. Scores for the corresponding cases. Each direct case has one quadruple. Each witness case has two, used for ranks 3 and 4 and for ranks 1 and 2 respectively.
6. Either an empty list for the direct fifth-ball estimate or two lists of interpolation parameters, one per gap. Each entry is $100\eta$ or null for the norm estimate.

Parameters in fields 1, 2, 4 and 5 and the four-anchor scores are in
units of $10^{-8}$. The multiplier values in field 3 are in units of
$10^{-7}$. The verifier recomputes the coefficients and all distance
bounds from these inputs.

### Scope and disclosure for all six papers

The general four-dimensional Borsuk problem remains open in this work.

Siyuan Li organized the research and set the goals and acceptance
criteria.
OpenAI Codex with GPT models developed the proofs, wrote the
manuscripts and verification code, and conducted the internal reviews.
For the fourth paper, Google Antigravity with Gemini 4 Neon
assisted in comparing the previously published verification routines.
For the fifth paper it helped check the geometric construction of
the examples.
For the sixth paper it contributed preliminary tests of alternative
frames, poles and height bounds and gave feedback on navigation.
The proof does not rely on the outcomes of these exploratory tests.
There has been no independent human verification. We make no
priority claim.
