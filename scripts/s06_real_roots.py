"""Proposition 9.1, Table 3 and the remark in Problem 10.4 (real zeros).

* Products 2, 13, 14, 19, 20, 27, 28 preserve real-rootedness; 1, 15, 23, 24, 29 always give
  real-rooted polynomials (proved in the paper via Schur's theorem; tested here).
* Each of the other 17 products has a witness with factors on <= 4 vertices (Table 3), and also a
  witness with *connected* factors on <= 4 vertices (e.g. K2 [x] paw for the strong product).
"""
import itertools

from sympy import Poly, sqf_part

from _common import Timer, check
from cliqueprod import TABLE1, masks, small_graphs, clique_poly, product_clique_poly
from cliqueprod.formulas import x, poly
import networkx as nx

PRESERVE = {1, 2, 13, 14, 15, 19, 20, 23, 24, 27, 28, 29}


def real_rooted(c):
    P = Poly(poly(c), x)
    if P.degree() <= 1:
        return True
    S = Poly(sqf_part(P.as_expr()), x)
    return S.count_roots() == S.degree()


def main():
    with Timer('Proposition 9.1'):
        check(not real_rooted(clique_poly(masks(nx.disjoint_union(nx.complete_graph(3), nx.complete_graph(3))))),
              'C(2K3) = 2(1+x)^3 - 1 has non-real zeros')
        all_g = [masks(G) for G in small_graphs(1, 4)]
        rr = [g for g in all_g if real_rooted(clique_poly(g))]
        conn = [masks(G) for G in small_graphs(1, 4) if nx.is_connected(G)]
        conn = [g for g in conn if real_rooted(clique_poly(g))]
        for num, s in enumerate(TABLE1, 1):
            w = next(((G, H) for G, H in itertools.product(rr, rr)
                      if not real_rooted(product_clique_poly(s, G, H))), None)
            if num in PRESERVE:
                check(w is None, 'product %2d: no witness (preserves real-rootedness)' % num)
            else:
                wc = next(((G, H) for G, H in itertools.product(conn, conn)
                           if not real_rooted(product_clique_poly(s, G, H))), None)
                check(w is not None and wc is not None,
                      'product %2d: witness on <= 4 vertices, also with connected factors' % num)
        # the specific rows of Table 3
        coK2 = masks(nx.empty_graph(2)); coK3 = masks(nx.empty_graph(3)); coK4 = masks(nx.empty_graph(4))
        K2 = masks(nx.complete_graph(2)); K3 = masks(nx.complete_graph(3)); K4 = masks(nx.complete_graph(4))
        K2K1 = masks(nx.Graph([(0, 1)])); K2K1 = K2K1 + [0]
        TABLE3 = [((3, 5, 7, 8, 9), coK2, K3), ((4, 6), K3, coK2), ((11, 16, 21, 25), coK2, coK3),
                  ((12, 22), coK3, coK2), ((10,), K2, K2K1), ((26,), coK2, K2K1),
                  ((17,), coK2, K4), ((18,), coK2, coK4)]
        listed = sorted(n for nums, _, _ in TABLE3 for n in nums)
        check(listed == sorted(set(range(1, 30)) - PRESERVE), 'Table 3 lists exactly the 17 products')
        for nums, G, H in TABLE3:
            for n in nums:
                check(real_rooted(clique_poly(G)) and real_rooted(clique_poly(H)) and
                      not real_rooted(product_clique_poly(TABLE1[n - 1], G, H)),
                      'Table 3 row for product %2d verified' % n)
        paw = masks(nx.Graph([(0, 3), (1, 2), (1, 3), (2, 3)]))
        c = product_clique_poly(TABLE1[7], masks(nx.complete_graph(2)), paw)
        check(c == (1, 8, 20, 24, 16, 6, 1) and not real_rooted(c),
              'C(K2 [x] paw) = %s is not real-rooted, while C(paw) = %s is' % (c, clique_poly(paw)))


if __name__ == '__main__':
    main()
