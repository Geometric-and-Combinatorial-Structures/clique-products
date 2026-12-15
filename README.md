# clique-products — verification code

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23848138.svg)](https://doi.org/10.5281/zenodo.23848138)

Companion code for the article

> N. Campanelli, M. E. Frías-Armenta, J. L. Martínez-Morales,
> *Graph products that induce homomorphisms onto algebras of clique polynomials* (submitted).
>
> José Luis Martínez-Morales passed away in October 2021; this work is dedicated to his memory.

A graph product in the sense of Harary–Wilcox and Imrich–Izbicki decides whether two vertices
(g, h), (g', h') of V(G) × V(H) are adjacent from the relations (equal, adjacent, or distinct and
non-adjacent) between g, g' and between h, h'. There are 2^8 = 256 such products. The article
determines for which of them the clique polynomial C(G∧H, x) is a function of C(G, x) and C(H, x),
and studies several related questions. This repository contains every computer verification used
in the article.

## Requirements

* Python ≥ 3.9
* `networkx` and `sympy` (`pip install -r requirements.txt`)
* Optional: a C compiler, for a faster clique counter (results are identical without it)
* Optional: `nauty` (`geng`), only for the exploratory 8-vertex probe mentioned below

## Quick start

```bash
pip install -r requirements.txt
# optional speed-up (Linux/macOS):
gcc -O2 -shared -fPIC -o cliqueprod/libcclique.so cliqueprod/_cclique.c
python scripts/reproduce_all.py
```

Every check prints `[OK]` or `[FAIL]`; the script stops with a non-zero exit status at the first
failure. The whole run takes a few minutes on a laptop.

## What each script verifies

| Script | Result in the article |
|---|---|
| `scripts/s01_classify.py` | Theorem 1.1: exactly 29 of the 256 products have no counterexample (graphs with ≤ 5 vertices); they are the products of Table 1. |
| `scripts/s02_formulas.py` | Table 1, Theorems 4.1 and 5.1: the 29 closed formulas agree with brute-force clique counting for all pairs with n(G), n(H) ≤ 5 and n(G)n(H) ≤ 15. |
| `scripts/s03_witnesses.py` | Lemma 6.1, Proposition 6.2, Theorem 1.2: the universal witnesses P₃ ∪ K₁ and 2K₂ separate all 227 remaining products; writes the rows of Table A1 to `output/tableA1_rows.tex`. |
| `scripts/s04_symmetry.py` | Proposition 7.1, Theorem 1.3, Proposition 7.3: the symmetry group of order 16, the eight flavours (29 products each, 96 in total), the 27 orbits (13 of them meeting Table 1), the commutative products; Theorem 5.1: the closure of the nine basic products has 29 elements (25 from the eight bilinear ones); the associativity remark of Section 8. |
| `scripts/s05_clique_independence.py` | Theorem 7.5: exactly 64 products are determined by the clique and independence polynomials of the factors; witnesses C₄ ∪ K₁ / chair and their complements; the remark that six further products are not separated when the second factor has ≤ 3 vertices. |
| `scripts/s06_real_roots.py` | Proposition 9.1, Table 3 and the remark in Problem 10.4: which of the 29 operations preserve real-rootedness; every row of Table 3; connected witnesses (e.g. K₂ ⊠ paw). |
| `scripts/s07_induced_counts.py` | Proposition 10.2 (equivalence product), the counterexample 2P₃ vs P₄ ∪ K₂ for complete multipartite counts; with `--level4`, the probe for Problem 10.3 (slow; compile the C helper first). |

## Conventions

A product is written as a string `r1/r2/r3` giving the entries of the Imrich–Izbicki matrix row by
row (rows and columns ordered E, △, C; the centre entry is omitted). For example, the strong product
is `EEC/EC/CCC` and the lexicographic product `EEE/EC/CCC`. `cliqueprod.TABLE1` lists the 29
determined products in the numbering of Table 1 of the article, and `cliqueprod.formulas.formula(n, g, h)`
returns the closed formula of product number `n` as a `sympy` expression.

```python
import networkx as nx
from cliqueprod import masks, product_clique_poly, clique_poly
from cliqueprod.formulas import formula, coeffs

G, H = masks(nx.path_graph(4)), masks(nx.cycle_graph(4))
print(product_clique_poly('EEC/EC/CCC', G, H))                      # strong product, brute force
print(coeffs(formula(8, clique_poly(G), clique_poly(H))))           # Table 1, product 8
```

## Layout

```
cliqueprod/            Python package
  products.py          the 256 products, symmetries, Table 1
  cliques.py           bitmask graphs, products, clique polynomials
  formulas.py          the 29 closed formulas
  _cclique.c           optional C clique counter
scripts/               one script per result, plus reproduce_all.py
```

## License

MIT (see `LICENSE`). If you use this code, please cite the article (see `CITATION.cff`).
