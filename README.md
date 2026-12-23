# Equivalence and isolation of McNulty-Weigert matrices

**Teo Banica and Santiago Pineda Montoya** (December 2026)

[Read the paper](119.pdf) (28 pages) · [LaTeX source](119.tex) · [Programs and expected outputs](code/README.md)

## What happens if we exchange two bases?

Start with the six standard mutually unbiased bases of $\mathbb C^5$, labelled by $\infty,0,1,2,3,4$. Put three on the left and three on the right. Form the nine transition matrices, multiply each block by the corresponding entry of the Fourier matrix $F_3$, and normalize. This gives a complex Hadamard matrix of order 15.

Keep the left list fixed and exchange the last two bases on the right.

| Left | Right |
| --- | --- |
| $\infty,0,1$ | $2,3,4$ |
| $\infty,0,1$ | $2,4,3$ |

Can we get from one matrix to the other by permuting rows and columns and multiplying them by phases?

**No.** The exchange moves the bases while the Fourier factors stay in place. In fact, the six labels give exactly **four inequivalent matrices**, all isolated. [Example 10.1](119.pdf#page=26) gives representatives of all four classes.

## How many isolated matrices do we get?

We recover the block partitions from the matrix and determine exactly which permutations of the labels preserve its equivalence class. For outer matrix $F_3$ and every prime $q\geq 5$, all choices of six distinct labels on the projective line over $\mathbb F_q$ give defect zero.

| Matrix order $3q$ | 15 | 21 | 33 | 39 | 51 | 57 | 69 | 87 | 93 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Classes in this family | 4 | 8 | 60 | 124 | 324 | 460 | 896 | 1,988 | 2,448 |

The count grows as $q^3/9$. See [Corollary 3.2](119.pdf#page=8) for the exact formula and [Sections 6–7](119.pdf#page=15) for the isolation proof.

## What about larger Fourier matrices?

For every fixed odd prime $N$, take the even labels on one side and the odd labels on the other among $0,1,\ldots,2N-1$. For all sufficiently large primes $q$, **every ordering** on the two sides gives defect zero. For $N\geq 5$ this one split gives exactly $(N-1)!(N-2)!$ classes. See [Sections 8–9](119.pdf#page=21).

## Reproducing the computations

The [code folder](code/README.md) contains three independent checks, with commands and expected outputs. [classes.py](code/classes.py) enumerates classes and checks determinant coefficients, [tangent.py](code/tangent.py) tests the linearized orthogonality equations directly, and [directions.cpp](code/directions.cpp) checks the normalized directional systems for outer order 3 through $q=79$.

To build the paper, run pdfLaTeX on `119.tex` until the contents and references stabilize. The bibliography is included in the source.
