"""Clique polynomials of the 256 graph products -- verification code.

Companion code for: N. Campanelli, M. E. Frias-Armenta, J. L. Martinez-Morales,
"Clique polynomials of the 256 graph products".
"""
from .products import (KEYS, parse, to_str, all_products, tau, rho, gamma, kappa,
                       orbit, TABLE1, NUMBER)
from .cliques import (masks, to_networkx, clique_poly, clique_poly_nx, independence_poly_nx,
                      product, product_clique_poly, small_graphs, separates)

__version__ = '1.0.0'
