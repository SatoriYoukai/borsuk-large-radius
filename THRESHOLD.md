# Complementary pairs and a squared circumradius threshold of 0.3625 in four dimensions

Siyuan Li

The [paper](threshold.pdf) and [source](threshold.tex) extend the
[companion paper](https://github.com/SatoriYoukai/borsuk-large-radius/tree/21a9886581a6c5c2b6f4896b0508a09490adbd29).
For a bounded set $X$ in Euclidean four-space write $D>0$ for its
diameter and $R(X)$ for its minimum enclosing radius.

* **Theorem 1** gives a partition into at most five nonempty parts of
  diameter strictly below $D$ when $0.3625\le R(X)^2/D^2\le0.364$.
* **Theorem 2** gives the same conclusion if four points $B$ can be
  added with $\operatorname{diam}(X\cup B)=D$,
  $R(B)^2\ge0.3614D^2$ and $R(X\cup B)^2\le0.363D^2$.

The corollary removes both upper radius bounds by using the companion
paper's Corollary 3. Its external inputs are
[Pullagurla, Theorem 1](https://doi.org/10.5281/zenodo.25596676)
and [Xiang, Theorem 1.1](https://hexagonmath.org/pdf/2612.02070v1).
The general four-dimensional Borsuk problem remains open in this work.

## Reproducing the computation

Place [threshold.py](threshold.py), [threshold.rs](threshold.rs) and
[threshold.json](threshold.json) together in a writable directory.
Use Python 3.10 or later and Rust 1.75 or later (edition 2021),
with `rustc` and the system linker on the executable search path.
Only the standard libraries are used. The script checks coverage of
the closed parameter boxes, compiles a temporary shared library with
overflow checks and recomputes the distance bounds using exact
arithmetic and outward rounding.

~~~sh
python -I -B threshold.py
~~~

The default uses one worker. For eight workers set the environment
variable `THRESHOLD_WORKERS=8` before running the same command.
Values from 1 to 8 are accepted. Keep assertions enabled. The output
includes 11 group summaries for 2,348 records. Section 10 gives the
expected numerator in each group. The final line is

~~~text
PASS threshold max numerator 72057593843781088 denominator 72057594037927936
~~~

For the new finite checks, the maximum numerator of the squared-distance
bound is 194,146,848 below the denominator.
The supplement has its own executable proof files. Theorem 1 also
uses the companion paper's Theorem 2 for four anchors of squared
radius at least $0.36225D^2$ in the upper band. To reproduce this
earlier computation as well, follow the
[companion instructions](https://github.com/SatoriYoukai/borsuk-large-radius/blob/21a9886581a6c5c2b6f4896b0508a09490adbd29/README.md).
The external results used by the corollary have their own proofs and
checks.

To typeset the paper run `tectonic threshold.tex`.

## Reading the certificate

Section 2 fixes a tetrahedron of anchors and the largest sum of
deficits on opposite edges. Section 3 derives constraints using the
ordered coordinates of a point. For pairs with disjoint leading
two-label sets, Section 4 bounds the sum of two projection
coefficients. Several threshold levels let one point use a weaker
bound when its partner satisfies a stronger one. The levels only
affect distance tests, so the partition still has at most five parts.
Sections 5–7 derive additional constraints from the fifth ball.
Sections 8–10 describe the partition, verification and coverage.

The four-anchor case `tetra` has its constants in the Python file.
The JSON object has ten arrays of records, one per remaining group,
and a table called `vectors`. A reference `{"v":i}` denotes entry
`i` in that table, counting from zero. Each entry has the form
`[length, "hexadecimal mask", value, ...]`. Its first number is the
length of the expanded vector. Mask bit $j$ indicates whether its
zero-based position $j$ is nonzero. Fill the selected positions in
increasing order and put zero elsewhere.

Box endpoints, scores, width parameters, offsets and deficit bounds
are in units of $10^{-8}$. Multipliers are nonnegative integers in
units of $10^{-7}$. Counts, indices and flags are unscaled. A box
lists the lower and upper endpoints of $r,h,T$ in that order. A
score is the four coefficients of the central test in Section 8.
Edge positions follow the order $12,13,14,23,24,34$. The following
guide uses the record names in the Python file.

| Group | Contents after expanding the vectors |
| --- | --- |
| `upper_high` | Box, concentration flag, score and ordinary multiplier table. |
| `upper_edge2` | Box, $(E,J,U,W,d_t,d_2,d_3)$, six scores, ordinary multipliers and marked multipliers. |
| `upper_edge` | Box, interval for the maximum edge deficit, ordinary and marked tables, optional width cut and one set of scores and biases per orientation. |
| `upper_low`, `upper_cut` | Box, two or four deficit parameters, ordinary and auxiliary tables, width parameters and scores. The two-parameter case uses a direct test and a witness case. Four parameters use a marked edge, with a maximum matching required in `upper_cut`. |
| `upper_balance`, `upper_star` | As in `upper_edge2`, using a maximum matching, plus a flag. Value 1 adds the pairwise weight bounds. Value 2 also uses the opposite-edge comparison in Section 4. |
| `lower_low` | Either a marked record as in `upper_cut` or a translated record beginning with $a,b,U,W$, then a multiplier table, 49 partition parameters and optionally an ordinary table. |
| `lower_ends` | A case name and a record. The two base cases use `upper_high`, `extend` uses a translated record and `dual` a marked width cut. The `free` and `marked` cases use additional polar tables and allow the concentration estimate. |
| `lower_layers` | As in `upper_edge2` with a maximum matching, followed by the transverse projection tables, number of levels, spacing, list of gap indices for weight bounds, lower bound $P_0$ and optional translation flag 1. |

In the translated records of `lower_low` and `extend`, the first
40 partition parameters give five scores for each orientation, first
the direct test and then the four witness ranks. The last nine give
$w_+,w_-,D_+,D_-,H_+,s_+,s_-,c_+,c_-$ from the witness test.
The three bias parameters in marked records select the partner of
rank four when the test in Section 8 holds.

Each ordinary multiplier table has nine rows in anchor-row order,
then gap order. Its 29 columns correspond to the determinant and
the four row bounds for each of seven types. For auxiliary tables
`polar` forms columns from the available conditions in Section 3.
For each marked position the transverse table uses two rows,
one for each of the first and third projections after subtracting
half the middle projection. The only required input from the
multiplier search is the proposed nonnegative integers. The verifier
recomputes the upper bounds over all 924 count vectors. Pullagurla's
`pilot.json` table supplied starting values for the threshold search.

## Disclosure

Siyuan Li organised the research and set the goals and acceptance
criteria. OpenAI Codex with GPT models developed the proofs, wrote
the manuscript and verification code, and conducted the internal
reviews. There has been no independent human verification. We make
no priority claim.
