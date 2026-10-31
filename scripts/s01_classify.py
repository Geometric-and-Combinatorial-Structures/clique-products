"""Theorem 1.1 (search side): exactly 29 of the 256 products show no counterexample.

For every product we look for graphs G, G' with C(G)=C(G') (all graphs with <= 5 vertices)
and a second factor H (<= 3 vertices) such that C(G^H) != C(G'^H) or C(H^G) != C(H^G').
The 29 products without a counterexample must coincide with Table 1 of the paper.
"""
import itertools
from collections import defaultdict

from _common import Timer, check
from cliqueprod import all_products, masks, small_graphs, clique_poly, separates, TABLE1


def main():
    with Timer('Theorem 1.1: search for counterexamples among the 256 products'):
        graphs = small_graphs(1, 5)
        M = [masks(G) for G in graphs]
        classes = defaultdict(list)
        for i, m in enumerate(M):
            classes[clique_poly(m)].append(i)
        pairs = sorted(((a, b) for v in classes.values() for a, b in itertools.combinations(v, 2)),
                       key=lambda ab: len(M[ab[0]]))
        others = sorted((i for i, m in enumerate(M) if len(m) <= 3), key=lambda i: len(M[i]))
        print('   %d graphs, %d pairs with equal clique polynomial' % (len(M), len(pairs)))
        undetermined = []
        for s in all_products():
            if not any(separates(s, M[a], M[b], M[o]) for a, b in pairs for o in others):
                undetermined.append(s)
        check(len(undetermined) == 29, '%d products without counterexample (expected 29)' % len(undetermined))
        check(set(undetermined) == set(TABLE1), 'they are exactly the products of Table 1')


if __name__ == '__main__':
    main()
