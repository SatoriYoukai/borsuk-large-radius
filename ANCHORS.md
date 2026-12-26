# Four anchors and two tests for five contacts in the Borsuk problem in four dimensions

Siyuan Li

Read the [paper](anchors.pdf) or the [LaTeX source](anchors.tex).
Here the diameter is one, all radii and edge thresholds are squared,
and a strict partition has at most five parts of diameter below one.
Write $r$ for the squared radius of a smallest enclosing ball.

* **Theorem 1** gives a strict partition if four points can be added
  without increasing the diameter and the squared radius of their
  own smallest enclosing ball is at least $0.360$. The points may
  already be in the set.
* **Theorem 2** concerns a compact set with five affinely independent
  contacts on the smallest enclosing ball and the centre in the
  interior of their simplex. When $0.361\le r\le0.3625$, it suffices
  that all five barycentric weights of the centre are at least $0.18$
  or that all ten squared edge lengths are at least $0.80$.
  Table 1 gives explicit contraction bounds and more cases at smaller
  radii. At $r=0.353$ the table requires all squared edges to be
  at least $0.88$.
* **Corollary 3** combines both arguments to constrain all minimal
  supporting simplices in a hypothetical counterexample at large radius.

For $r\ge0.3625$ we rely on [Corollary 3 of the earlier paper](threshold.pdf)
and its cited results. Its [verification guide](THRESHOLD.md)
explains those separate checks. The unconditional threshold stays
at $0.3625$. The general four-dimensional problem remains open.

## Four-point calculation

Place [verify_four.py](verify_four.py), [four.json](four.json) and
[threshold.rs](threshold.rs) in one writable directory.
The Rust source is unchanged from the earlier paper. Use
Python 3.10 or later and Rust 1.75 or later, with `rustc` and a
system linker on the executable search path. Only the standard
libraries are used. Keep assertions enabled.

~~~sh
python -I -B verify_four.py
~~~

The script recomputes the four coefficient rows in Section 2.2,
compiles a temporary shared library with overflow checks and runs
11,856 comparisons for 13 closed height intervals. It uses one worker.
The reference run on Linux took about 67 seconds.
The last line is

~~~text
PASS four 13 intervals max numerator 72057589859554752 denominator 72057594037927936
~~~

Each record in the certificate contains two height endpoints and a
ten-row table. All entries are integers in units of $10^{-8}$.
Read the first sixteen entries of a row as four quadruples of
coefficients, each ending with the constant. They specify the
central cut at the four possible ranks of the witness label.
The remaining entries are the reassignment threshold, the two
width coefficients and the right side of the width test.
Section 2.4 explains how a successful test is chosen.

## Five-point calculation

The [second verifier](verify_five.py) is self-contained.
Use Python 3.9 or later with assertions enabled.

~~~sh
python -B verify_five.py
~~~

It prints and checks the eight rows of the weight test and the
nine rows of the edge test in Table 1. Leading inputs are in units
of $10^{-4}$. Each row ends with the number of feasible bases,
possibly counting a vertex more than once, and the upper bound
on squared diameter rounded up in units of $10^{-8}$.
The first and last lines are

~~~text
3610 1800 50 99764808
3530 3625 1200 43 99661175
~~~

For the edge test at lower endpoint $0.357$ the row ends at $0.3580$.
Above it, the row starting at $0.358$ also works for the same edge
condition. The larger of the two squared diameter bounds is
$0.99996538$.

## Attribution

The paper discusses the methods of Peng and Wu, Xiang, and
Pullagurla. The earlier parameter searches in this project used
Pullagurla's [pilot table](https://doi.org/10.5281/zenodo.25596676)
for starting values. The two calculations above require no external
tables or third-party verifier.

Siyuan Li organised the research and set the goals and acceptance
criteria. OpenAI Codex with GPT models developed the proofs, wrote
the manuscript and verification code, and conducted the internal
reviews. There has been no independent human verification.
We make no priority claim.
