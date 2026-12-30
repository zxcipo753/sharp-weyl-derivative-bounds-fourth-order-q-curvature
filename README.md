# Sharp Weyl derivative bounds and compactness for the fourth-order constant Q-curvature equation

Peiwei Wu and Qian Peng

Correspondence to Qian Peng at [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)

[Current manuscript source](main.tex) · [Exact arithmetic](verify.py) · [Citation](CITATION.cff)

First released December 30, 2026. The [first-release PDF](main.pdf) and release identifier 1.0.0 refer to the [archived version](https://doi.org/10.5281/zenodo.25768825). **The PDF predates the source revision.** It gives the original global-maximum theorem. Rebuild from `main.tex` and refresh the checksums before distributing the revision.

## Result

Let $P_g$ be invertible with strictly positive Green function off the diagonal on a smooth connected closed manifold. For the fourth-order constant positive $Q$-curvature equation normalized to the unit round value, write $Z_j$ for the common zero set of $W_g$ and its covariant derivatives through order $j$.

| Dimension | First possible nonzero order $\ell$ | Compactness follows from | Blow-up is possible with |
| --- | ---: | --- | --- |
| 25 | 8 | $Z_7=\varnothing$ | $Z_8=\varnothing$ |
| 26–29 | 6 | $Z_5=\varnothing$ | $Z_6=\varnothing$ |
| 30–51 | 4 | $Z_3=\varnothing$ | $Z_4=\varnothing$ |
| 52 and above | 2 | $Z_1=\varnothing$ | $Z_2=\varnothing$ |

For each fixed $0<\theta\le1$, put $m=\max u$ and $\lambda=m^{-2/(n-4)}$. Theorem 1.1 gives

$$
\sup_{\{u\ge\theta m\}}|\nabla^b W_g|_g\le C_{g,\theta}\lambda^{\ell-b},
\qquad 0\le b<\ell .
$$

In each dimension a single smooth sphere metric with positive scalar and $Q$-curvatures has just one Weyl zero and realizes all the rates at unique nondegenerate global maxima. Its conformal volumes approach the round volume from below and concentrate at that zero.

The source revision describes how points of comparable height approach the common zero set. When the order-$\ell$ derivative survives at their blow-up limit, all even rates are attained at comparable **critical points**, with strict sign constraints on the pairings of iterated Laplacians (Theorem 1.2). Proposition 5.2 controls the lower derivatives and the separation of distinct comparable critical points in terms of the last derivative. If $Z_{\ell-1}=Z_\ell$ and the metric is locally conformal to a real analytic metric near this set, Corollary 5.3 gives a power improvement. For a smooth metric the estimates improve to little-oh whenever the last derivative vanishes at the limiting point. Examples with any higher prescribed first nonzero order, including infinite order, rule out a common modulus for that improvement (Theorem 1.3).

## Checking the proof

Run the verifier offline with Python 3.8 or newer. It uses only the standard library.

~~~sh
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

The proof uses exact computer-assisted sign tests. Section 9 specifies the computations and their scope.

- `sign_certificate` tests ten polynomial determinants over intervals (250 positive coefficients), 25 remaining pivot ratios, transverse negative directions and the exceptional eleven-column system in dimension 25.
- `terminal_certificate` checks 99 other blocks, 60 deletions and 27 alternating directions at the first indefinite degree. The infinite dimension range also has explicit polynomial factorizations in Sections 3 and 6.
- As cross-checks the program evaluates the original 279 angular matrices and 420 positive pivots and leading minors, checks the split and radial identities, and retains the 41-node check of the earlier transverse determinant.

The paper derives the matrices and proves the geometric and analytic steps, including gluing and passage to actual maxima. The verifier exits with status zero on success.

## File integrity

Run the following on the distributed files before rebuilding. A fresh PDF build can change its creation timestamp.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
~~~

The manifest covers the manuscript source, first-release PDF, verifier, this overview and the citation file. The preprint is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
