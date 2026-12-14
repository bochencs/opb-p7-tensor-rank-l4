# OpenPhysics-Bench Problem 7 · Algebra tensor rank

**Level A · Milestone L4 · Checker score 48.75** (weighted total $W = 48.75$; statement points $P = 20 + 8(W - 30)/7 = 290/7 \approx 41.43$). Seven decompositions over the rationals give
bilinear algorithms for two Lie brackets and five algebra products. The
21-term certificate for the compact Lie algebra $\mathfrak{su}(3)$ meets the
strong L4 target. Octonion multiplication takes 24 terms and complex $2\times2$
matrix multiplication takes 20, each one below the corresponding benchmark
record in records version `aa177cefeae2`.

| Track | Operation | Dimension | Terms | Track score | Equations |
|:---|:---|---:|---:|---:|---:|
| `su3` | Compact $\mathfrak{su}(3)$ bracket | 8 | 21 | 100 | 512 |
| `octonion` | Octonion product | 8 | 24 | 65 | 512 |
| `m2c` | $2\times2$ complex matrix product | 8 | 20 | 65 | 512 |
| `sl3` | Split $\mathfrak{sl}(3,\mathbb R)$ bracket | 8 | 19 | 30 | 512 |
| `m4r` | $4\times4$ real matrix product | 16 | 48 | 30 | 4,096 |
| `m2h` | $2\times2$ quaternion matrix product | 16 | 56 | 0 | 4,096 |
| `m3c` | $3\times3$ complex matrix product | 18 | 69 | 0 | 5,832 |
| **Total** | | | **257** | | **16,072** |

The 19-term split bracket and 48-term real matrix product match the benchmark
records. The weighted score is $0.20(100)+0.25(65)+0.10(65)+0.10(30)+0.10(30)=48.75$.
The term counts certify upper bounds over $\mathbb Q$ and $\mathbb R$.

## Reading the certificates

Each entry `[a,b,c]` in `submission/decomp.json` contributes one scalar
multiplication of two linear forms and a vector output. For input coordinates
$x,y$ and structure constants $T_{ijk}$, the identities are

$$
B(x,y)=\sum_{s=1}^r (a_s^\top x)(b_s^\top y)c_s,
\qquad T_{ijk}=\sum_{s=1}^r a_{si}b_{sj}c_{sk}.
$$

**Octonions.** A sparse numerical 24-term fit was normalized by fixing a
coordinate in each input factor. In this frame, setting the first left
factor's $e_4$ coefficient to $1/2$ and refining on the fixed support exposed
a rational point. Clearing input denominators and transferring the scales to
the output gives integer input forms. All output denominators divide 1,200.
For example, the first product is

$$
(-x_2-x_3+x_4+2x_5+2x_6-x_7)(y_0-y_1-2y_3+y_5-y_6+2y_7),
$$

with output vector $(0,-3,3,0,1,0,3,-5)/24$. The unit is $e_0$; the oriented
triples are `124 235 346 457 561 672 713`. Reversing a triple reverses the sign.

**Lie brackets.** Both use $[X,Y]=XY-YX$. Write $H_j=E_{jj}-E_{j+1,j+1}$
with one-based matrix indices. The compact basis starts with $iH_1,iH_2$,
then takes $E_{jk}-E_{kj},i(E_{jk}+E_{kj})$ for pairs $12,13,23$ in order.
The split basis uses the six off-diagonal matrix units in row-major order,
followed by $H_1,H_2$.

**Matrix products.** Entries are in row-major order, with scalar coordinates
contiguous in the basis $1$, $(1,i)$ or $(1,i,j,k)$. In the real $4\times4$
certificate, 16 terms have denominator 16 and 32 have denominator 8.

## Reproduction

From this directory, with Python 3.9 or later:

```sh
shasum -a 256 -c SHA256SUMS
python3 -B verify.py
python3 -BO verify.py
python3 -BOO verify.py
```

The standard-library verifier checks the manifest and rank counts, constructs
the products and brackets directly from their bases, and sums the submitted
terms with `Fraction`. It compares all coordinates, including zeros. The
largest vector denominator is 1,587,723,228 (limit $10^{12}$). The largest
track LCM has 49 bits (local verifier: fewer than 1,024; official checker: at most 1,024), computed over the products
of the three vector denominators in each term.

```text
PASS: SHA-256 manifest, 7 tracks, 257 terms, 16,072 exact equations
```

For benchmark scoring, set `CHECKER` to the unmodified task checker and run
`python3 -B "$CHECKER" submission`. Its recorded stdout is `check_output.txt`.
