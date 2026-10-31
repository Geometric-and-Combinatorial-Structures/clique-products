"""Table 1 / Theorems 4.1 and 5.1: check the 29 closed formulas against brute force.

For every pair (G, H) of graphs with n(G), n(H) <= 5 and n(G) n(H) <= 15, the clique polynomial
of G ^ H computed by enumerating cliques must equal the closed formula of Table 1.
"""
from _common import Timer, check
from cliqueprod import TABLE1, masks, small_graphs, clique_poly, product_clique_poly
from cliqueprod.formulas import formula, coeffs


def main():
    with Timer('Table 1: closed formulas vs brute force'):
        graphs = [masks(G) for G in small_graphs(1, 5)]
        tests = [(G, H) for G in graphs for H in graphs if len(G) * len(H) <= 15]
        print('   %d pairs (G, H)' % len(tests))
        for num, s in enumerate(TABLE1, 1):
            bad = sum(1 for G, H in tests
                      if product_clique_poly(s, G, H) != coeffs(formula(num, clique_poly(G), clique_poly(H))))
            check(bad == 0, 'product %2d  %s' % (num, s))


if __name__ == '__main__':
    main()
