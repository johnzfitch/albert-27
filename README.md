# Albert 27

*The Cartan–Albert cubic, two exceptional reconstructions, and chiral realizations at c = ±26*

John Zachary Fitch (zack@internetuniverse.org) · ORCID [0009-0007-7953-1531](https://orcid.org/0009-0007-7953-1531)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25740802.svg)](https://doi.org/10.5281/zenodo.25740802)

**DOI:** [10.5281/zenodo.25740802](https://doi.org/10.5281/zenodo.25740802) (all versions; resolves to the latest). Release `v1.0.0` is archived as [10.5281/zenodo.25740803](https://doi.org/10.5281/zenodo.25740803).

The paper is [`albert-27.pdf`](albert-27.pdf), 69 pages. This repository also has the LaTeX source and the code.

## Abstract

The Albert algebra J = H<sub>3</sub>(𝕆) consists of the Hermitian 3 × 3 matrices over the octonions and has dimension 27. Its trace-free part V = J<sub>0</sub> has dimension 26. The automorphism group F<sub>4</sub> preserves on V the trace form q and a cubic tensor d, the polarized determinant. We describe the finite geometry that (V, q, d) reconstructs, and we determine where d is found in four natural chiral realizations at central charge c = ±26.

The derivative of the determinant at the unit identifies V canonically with T<sub><strong>1</strong></sub>(E<sub>6(−26)</sub>/F<sub>4</sub>). Restricted to V and scaled to Φ = 3√6N|<sub>V</sub>, the determinant is Cartan’s exceptional isoparametric cubic. It parametrizes S(V)/F<sub>4</sub> ≅ [−1, 1], with focal leaves ±𝕆P<sup>2</sup> and regular leaves F<sub>4</sub>/Spin(8). From q and d we recover the projected Jordan product, and so J itself. The commutators of Jordan multiplications span 𝔣<sub>4</sub>, and with them we recover 𝔢<sub>6(−26)</sub> = 𝔣<sub>4</sub> ⊕ V, in which the Jordan associator is the curvature operator of the symmetric space. A module of dimension 273 is left over. It is at the same time the kernel of the curvature projection, the tangent space to the orbit of Albert markings (the tensors equivalent to d), and the Jacobi nullity of the focal Cayley plane. The same holds in all four magical rows, over ℝ, ℂ, ℍ and 𝕆.

In the rank-26 Heisenberg algebra, the algebra of 26 free bosons, d is a primary marking of weight three. At level nine it is the unique self-intertwiner of the F<sub>4</sub>-module with top V. In the universal algebra V<sup>k</sup>(𝔢<sub>6</sub>), k ≠ −12, it is a primary, and its image in the simple quotient L<sub>k</sub>(𝔢<sub>6</sub>) vanishes exactly for k ∈ {0, −3, −6}. So it is nonzero in L<sub>6</sub>(𝔢<sub>6</sub>), and null at the level of the conformal embedding L<sub>−3</sub>(𝔣<sub>4</sub>) ⊂ L<sub>−3</sub>(𝔢<sub>6</sub>). The critical central charge therefore permits an Albert marking of a Euclidean theory of 26 bosons, but does not select one canonically. No real radial background charge makes the full determinant on J a weight-three primary at c = 26.

## Files

| Path | What it is |
|---|---|
| `albert-27.pdf` | the paper |
| `albert-27.tex` | its LaTeX source |
| `albert-27.bib` | the bibliography |
| `code/` | the programs, with their stored outputs |
| `figs/` | the figures and the scripts that draw them |

## Running the programs

From `code/`: `python reps.py`, `python albert.py`, `python jacobi.py` and `python fock52.py`. They use exact arithmetic and need only Python 3. `verify.lie` is for the program LiE. The stored outputs are next to the scripts. The scripts in `figs/` need the style kit (see below).

## Lean proofs

Results of this paper are proved in Lean 4 with Mathlib, in [`lean/Albert27`](https://github.com/johnzfitch/lean-proofs/tree/main/lean/Albert27) of the repository [`lean-proofs`](https://github.com/johnzfitch/lean-proofs). The `README.md` there says which statements are proved, where the formal statement differs from the paper, and what is not formalized.

## The source

The LaTeX source uses Etch & Sketch, my own LaTeX style, which is not public. So the PDF in this repository is the reference copy, and the source is here to be read.

## Use of AI

The paper says in its text what language models did in this work.

## License

The paper, its figures, the stored outputs and the data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); the code is under the MIT License. See [`LICENSE`](LICENSE).
