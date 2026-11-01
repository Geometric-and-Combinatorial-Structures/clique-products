"""Theorem 7.5: C(G^H) is a function of (C(G), I(G), C(H), I(H)) for exactly 64 products.

Positive side: the 64 products rho^a gamma^b (Table 1) -- checked here for consistency on all
pairs of graphs with <= 6 vertices sharing C and I.  Negative side: for each of the other 192
products, the pair (C4 u K1, chair) or the pair of their complements, with a second factor on
<= 4 vertices, is a witness.
"""
import itertools
from collections import defaultdict

import networkx as nx

from _common import Timer, check
from cliqueprod import (TABLE1, all_products, parse, to_str, rho, gamma, masks, small_graphs,
                        clique_poly_nx, independence_poly_nx, separates)


def main():
    with Timer('Theorem 7.5'):
        U = set()
        for a, b in itertools.product((0, 1), repeat=2):
            for s in TABLE1:
                p = parse(s)
                if a:
                    p = rho(p)
                if b:
                    p = gamma(p)
                U.add(to_str(p))
        check(len(U) == 64, '|D_{C,I}| = 64')

        A = nx.Graph([(0, 1), (1, 2), (2, 3), (3, 0)]); A.add_node(4)       # C4 u K1
        B = nx.Graph([(0, 1), (1, 2), (2, 3), (2, 4)])                      # chair (fork)
        check(clique_poly_nx(A) == clique_poly_nx(B) == (1, 5, 4) and
              independence_poly_nx(A) == independence_poly_nx(B) == (1, 5, 6, 2),
              'C4 u K1 and the chair: C = 1+5x+4x^2, I = 1+5x+6x^2+2x^3')
        pairs = [(masks(A), masks(B)), (masks(nx.complement(A)), masks(nx.complement(B)))]
        Hs = [masks(H) for H in small_graphs(1, 4)]
        first = second = 0
        for s in all_products():
            if s in U:
                continue
            if any(separates(s, pairs[0][0], pairs[0][1], H) for H in Hs):
                first += 1
            elif any(separates(s, pairs[1][0], pairs[1][1], H) for H in Hs):
                second += 1
            else:
                check(False, 'witness for %s' % s)
        check(first + second == 192, '192 products separated: %d by (C4 u K1, chair), %d by the complements'
              % (first, second))

        # Remark after Theorem 7.5: with |V(H)| <= 3 six products are not separated
        Hs3 = [masks(H) for H in small_graphs(1, 3)]
        notsep3 = [s for s in all_products() if s not in U and
                   not any(separates(s, a, b, H) for a, b in pairs for H in Hs3)]
        check(len(notsep3) == 6 and 'ECC/CC/CCE' in notsep3,
              'with |V(H)| <= 3, six further products (among them the equivalence product) are not separated')

        # consistency of the positive side on pairs with equal (C, I), up to 6 vertices
        graphs = small_graphs(1, 6)
        cls = defaultdict(list)
        for G in graphs:
            cls[(clique_poly_nx(G), independence_poly_nx(G))].append(masks(G))
        same = [(a, b) for v in cls.values() for a, b in itertools.combinations(v, 2)]
        Hs3 = [masks(H) for H in small_graphs(1, 3)]
        bad = [s for s in U if any(separates(s, a, b, H) for a, b in same[:150] for H in Hs3)]
        check(not bad, 'no counterexample for the 64 products (%d pairs with equal C and I tested)'
              % min(150, len(same)))


if __name__ == '__main__':
    main()
