# Ranks of universal quadratic forms and the discriminant of a totally real field

**Shiwei Chen** | Nanjing Tech University, Nanjing 211816, China

[zabc@njtech.edu.cn](mailto:zabc@njtech.edu.cn) | [ORCID 0009-0001-2523-700X](https://orcid.org/0009-0001-2523-700X)

[Read the paper](main.pdf) | [TeX source](main.tex) | [Exact checks](verify_certificates.py) | [Citation](CITATION.cff) | [DOI 10.5281/zenodo.25396144](https://doi.org/10.5281/zenodo.25396144) | [GitHub](https://github.com/shiwei-math/universal-quadratic-forms-discriminant-rank)

## Theorem A. Classical and diagonal ranks

Fix $e\ge 2$. Let $K$ be a totally real number field of degree $e$,
$\mathcal O_K$ its ring of integers and $D$ its discriminant. A universal
form is positive definite at every real place and represents every totally
positive integer of $K$. Let $m$, $m_{\rm cl}$ and $m_{\rm diag}$ be the
minimum ranks on free modules for integer-valued, classical and diagonal
forms. Classical forms have integral bilinear Gram matrices.

Every such field admits a diagonal universal form with

$$
m_{\rm diag}(\mathcal O_K)\ll_e \sqrt D\,(\log(2D))^{C_e}.
$$

For the maxima of the minima over fields with $D\le X$ this gives

$$
\sqrt X\ll_e M_{\rm cl}(X)\le M_{\rm diag}(X)
\ll_e\sqrt X\,(\log(2X))^{C_e}.
$$

The lower bound uses [Yatsyna, Theorem 1.1(i)](https://arxiv.org/pdf/2611.39917v1#page=2)
for the degree-$e$ subfield of the cyclotomic field of prime conductor
$p\equiv 1\pmod{2e}$ with $p\ge e^2(e-1)$. Thus the exponent $1/2$
concerns the worst field up to $X$. The quadratic upper exponent was
already known from [Blomer and Kala](https://arxiv.org/abs/1705.03671v2).

## Theorem B. Signed indecomposables

For each ordinary ideal class choose one fractional ideal $J$. A signed
atom of $J$ cannot split as a sum of two elements of $J$ both having
its signature. Sum the numbers of atom orbits modulo square units over
all chosen ideals and all orthants to get $A(K)$. For $U=\mathcal O_K^\times$
and $t=|\operatorname{sgn}U|$, the same count is $t$ times the sum of
**positive** atom orbit counts over narrow classes. In particular,
$h_K^+/h_K=[U^+:U^2]=2^e/t$.

$$
\frac{h_K R_K}{(\log(2D))^{e-1}}\ll_e A(K)
\ll_e\sqrt D\,(\log(2D))^{C_e}.
$$

Here $h_K$ is the ordinary class number and $R_K$ is the regulator.
Brauer-Siegel gives $A(K)=D^{1/2+o(1)}$ along every fixed-degree sequence
with $D\to\infty$. No effective uniform lower threshold is asserted.
The lower estimate requires the full sum over classes and signs.

The proof retains the product of an atom and a signed dual witness
as in [Man, Pezlar and Yatsyna](https://arxiv.org/pdf/2610.18737v1#page=7).
A divisor of the resulting ideal determines the original ideal class.
Short vectors in inverse ideals of small denominator lie in proper
subfields, which controls the divisor average.

## Theorem C. Unrestricted rank

Allowing arbitrary integral cross coefficients gives

$$
m(\mathcal O_K)\ll_e D^{1/4}\sqrt{1+R_K}\,(\log(2D))^{C'_e},
\qquad C'_e=(C_e+1)/2.
$$

The general estimate retains the regulator. A separate construction
applies to the Shanks cubic with largest root $\rho$ of
$X^3-aX^2-(a+3)X-1$ for integers $a\ge 1$ satisfying
$\mathcal O_K=\mathbb Z[\rho]$. Three forms on modules of coordinate
sum zero represent the triangular list of [Kala and Tinkov&aacute;](https://arxiv.org/pdf/2005.12312v1#page=3).
Their lower bounds and diagonal construction, together with the linear
upper construction here, give for $a\ge 21$

$$
\frac{\sqrt{a^2+3a+8}}{3\sqrt 2}\le m(\mathcal O_K)
\le 32(3(a+1)+2),\qquad
\frac{m_{\rm cl}(\mathcal O_K)}{m(\mathcal O_K)}\asymp D^{1/4}.
$$

The ratio grows without bound since $D=(a^2+3a+9)^2$.
The lower bounds also hold for projective lattices.

## Reproduce the finite checks

Use Python 3.10 or newer in this directory. The verifier uses only the
standard library, with integers and exact rational intervals. It prints
the predeclared case counts only after all checks have passed.

```sh
python -B verify_certificates.py
python -O verify_certificates.py
python -B verify_certificates.py --mutate
python -B verify_certificates.py --unknown
```

| Mode | Exit | Expected behavior |
| --- | ---: | --- |
| `-B` | 0 | All eight groups pass |
| `-O` | 1 | Explicit guard rejects disabled assertions |
| `--mutate` | 1 | Changing one doubled weight by 2 preserves parity and breaks the value identity at $a=7$, triple $(1,0,6)$ |
| `--unknown` | 2 | Usage message for invalid arguments |

| Group | Scope |
| --- | --- |
| `FIELDS` | 1,958 nonzero elements in ten trace balls, 862 signed atoms, 75 positive atoms and 826 selected mixed-sign witnesses |
| `ORBITS` | Complete square-unit orbit counts $A(\mathbb Q(\sqrt3))=12$ and $A(\mathbb Q(\sqrt{10}))=40$ |
| `BOX` | 3,400 positive quadratic elements and 58 atoms under a coefficient cutoff |
| `DIVISORS` | 4,318 ramification comparisons, 459 prime-power bounds and 15,029 multiset encodings |
| `MIDPOINT` | 1,380 targets and 89,200 choices, including four-square reconstruction of multiplicities |
| `RUNS` | All 131,328 indices across progression lengths 1 through 512 |
| `DIGITS` | 2,918 coefficient pairs for 32 integral centers in four real quadratic fields |
| `TRIANGLE` | 47,904 triples for $1\le a\le64$, 6,528 weight positions and 512 required roots at $a=21$ |

The trace balls include the nonprincipal ideal $(2,\sqrt{10})$, two
Shanks cubics and two quartic fields. Section 7 proves why the separate
quadratic orbit enumeration is exhaustive. The triangle identities
are checked in polynomial orders, including parameters for which the
order need not be maximal. These finite checks supplement the proofs
in the paper.

## Build and integrity

The preprint is dated December 19, 2026. The TeX file contains the
bibliography and a disclosure of generative AI assistance.

```sh
tectonic main.tex
```

[SHA256SUMS.txt](SHA256SUMS.txt) covers all tracked files except itself.
Before rebuilding, check the distributed files with GNU coreutils
(for example, in Git Bash).

```sh
sha256sum -c SHA256SUMS.txt
```

Rebuilding may change the PDF metadata and checksum.

## License

[MIT](LICENSE) | Copyright (c) 2026 Shiwei Chen.
