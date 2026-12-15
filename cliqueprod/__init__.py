"""clique-products -- verification code.

Companion code for: N. Campanelli, M. E. Frias-Armenta, J. L. Martinez-Morales,
"Graph products that induce homomorphisms onto algebras of clique polynomials".
"""
from .products import (KEYS, parse, to_str, all_products, tau, rho, gamma, kappa,
                       orbit, TABLE1, NUMBER)
from .cliques import (masks, to_networkx, clique_poly, clique_poly_nx, independence_poly_nx,
                      product, product_clique_poly, small_graphs, separates)

__version__ = '1.0.1'
