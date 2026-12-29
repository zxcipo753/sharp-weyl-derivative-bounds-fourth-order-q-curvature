# Sharp Weyl derivative bounds and compactness for the fourth-order constant Q-curvature equation

Peiwei Wu ([ORCID](https://orcid.org/0009-0008-3096-1669)) and Qian Peng ([ORCID](https://orcid.org/0009-0009-2486-2485)). Qian Peng is the corresponding author ([email](mailto:qianpeng@student.unimelb.edu.au)).

[Preprint](main.pdf) · [LaTeX source](main.tex) · [Exact arithmetic](verify.py) · [Repository](https://github.com/zxcipo753/sharp-weyl-derivative-bounds-fourth-order-q-curvature)

## Result

Let $P_g$ be invertible with strictly positive Green function off the diagonal on a smooth connected closed manifold. For the fourth-order constant positive $Q$-curvature equation normalized to the unit round value, write $Z_j$ for the common zero set of $W_g$ and its covariant derivatives through order $j$.

| Dimension | First possible nonzero order $\ell$ | Compactness follows from | Blow-up is possible with |
| --- | ---: | --- | --- |
| 25 | 8 | $Z_7=\varnothing$ | $Z_8=\varnothing$ |
| 26–29 | 6 | $Z_5=\varnothing$ | $Z_6=\varnothing$ |
| 30–51 | 4 | $Z_3=\varnothing$ | $Z_4=\varnothing$ |
| 52 and above | 2 | $Z_1=\varnothing$ | $Z_2=\varnothing$ |

At every global maximum $x$ of height $m$ the bounds are

$$
|\nabla^b W_g(x)|_g \le C_g m^{-2(\ell-b)/(n-4)},\qquad 0\le b<\ell .
$$

In each dimension one fixed smooth metric on the sphere realizes all the rates simultaneously. In these examples the order-$\ell$ derivative stays bounded away from zero at the maxima and the conformal volumes approach the round volume from below. The criterion leaves open whether any given metric with $Z_{\ell-1}\ne\varnothing$ admits blow-up.

## Reproduction

From this directory, run the following commands with Tectonic and Python 3.8 or newer. The Python program uses only the standard library and runs offline.

~~~sh
tectonic main.tex
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

The program exits with status zero on success. Its three computations correspond to Sections 3, 6 and 9 of the paper.

- For dimensions 25 through 51 it evaluates 279 angular matrices, tests 420 positive elimination pivots and independently expands all 420 leading minors of the same matrices by cofactors. It also compares the mixed pairings and tests the applicable divergence identities.
- For dimensions 25 through 52 it evaluates the split moments, the Schur equations, the even coefficients, scale stationarity, the energy sign and the two pure second derivatives. Recombining the two variables gives a check against the radial tensor block.
- At the 41 integers from 52 through 92 it checks the first entry and determinant formulas for the two-column matrix. It tests the shifted polynomial coefficients. The degree bounds in Section 6 justify interpolation. The one-entry positivity argument for compactness from dimension 52 is analytic.

The moment formulas, the relation of the matrices to the metric Hessian, and the parity argument are proved in the paper. The program does not establish the analytic estimates, smooth gluing, existence of solutions or the passage to actual maxima.

## File integrity

Run the following on the distributed files before rebuilding. A fresh PDF build can change its creation timestamp.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
~~~

The manifest covers the manuscript source, compiled paper, verifier, this overview and the citation file. The preprint is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
