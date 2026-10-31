"""Section 10.1: Proposition 10.2 (equivalence product), the multipartite counterexample,
and (optional, slow) the probe for Problem 10.3.

Usage:  python s07_induced_counts.py            # quick checks
        python s07_induced_counts.py --level4   # also the level-4 probe (graphs on 7 vertices;
                                                #   compile the C helper first, see README)
"""
import itertools
import sys
from collections import Counter, defaultdict
from functools import lru_cache

import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher

from _common import Timer, check
from cliqueprod import (TABLE1, all_products, parse, to_str, rho, gamma, masks, small_graphs,
                        clique_poly_nx, independence_poly_nx, product_clique_poly, separates)

EQUIVALENCE = 'ECC/CC/CCE'


def complete_multipartite_counts(G):
    """Non-induced counts of complete multipartite subgraphs K_lambda (>= 2 parts), by shape."""
    def partitions(s):
        if not s:
            yield []
            return
        f, rest = s[0], s[1:]
        for p in partitions(rest):
            for i in range(len(p)):
                yield p[:i] + [[f] + p[i]] + p[i + 1:]
            yield [[f]] + p
    cnt = Counter()
    for k in range(2, G.number_of_nodes() + 1):
        for S in itertools.combinations(G.nodes, k):
            for P in partitions(list(S)):
                if len(P) >= 2 and all(G.has_edge(a, b) for X, Y in itertools.combinations(P, 2)
                                       for a in X for b in Y):
                    cnt[tuple(sorted(map(len, P)))] += 1
    return cnt


def main():
    with Timer('Proposition 10.2: c_i = sum_F |Aut F| ind(F,G) ind(F,H) for the equivalence product'):
        graphs = small_graphs(1, 4)
        ok = True
        for G, H in itertools.product(graphs, graphs):
            c = product_clique_poly(EQUIVALENCE, masks(G), masks(H))
            for i in range(1, min(len(G), len(H)) + 1):
                val = sum(sum(1 for _ in GraphMatcher(G.subgraph(A), H.subgraph(B)).isomorphisms_iter())
                          for A in itertools.combinations(G.nodes, i)
                          for B in itertools.combinations(H.nodes, i))
                ok &= (c[i] if i < len(c) else 0) == val
        check(ok, 'formula verified for all pairs of graphs with <= 4 vertices')

    with Timer('Multipartite counts do not suffice: 2P3 versus P4 u K2'):
        A = nx.Graph([(0, 1), (1, 2), (3, 4), (4, 5)])
        B = nx.Graph([(0, 1), (1, 2), (2, 3), (4, 5)])
        check(complete_multipartite_counts(A) == complete_multipartite_counts(B),
              'same counts of complete multipartite subgraphs of every shape')
        check(clique_poly_nx(A) == clique_poly_nx(B) == (1, 6, 4), 'same clique polynomial 1+6x+4x^2')
        check(independence_poly_nx(A) == (1, 6, 11, 6, 1) and independence_poly_nx(B) == (1, 6, 11, 6),
              'I(2P3) = 1+6x+11x^2+6x^3+x^4  !=  I(P4 u K2) = 1+6x+11x^2+6x^3')

    if '--level4' in sys.argv:
        level4_probe()


@lru_cache(None)
def _canon(k, emask):
    pairs = list(itertools.combinations(range(k), 2))
    idx = {p: i for i, p in enumerate(pairs)}
    best = None
    for perm in itertools.permutations(range(k)):
        m = 0
        for i, (a, b) in enumerate(pairs):
            if emask >> i & 1:
                u, v = sorted((perm[a], perm[b]))
                m |= 1 << idx[(u, v)]
        best = m if best is None or m < best else best
    return best


def induced_counts(G, K):
    nodes = list(G.nodes)
    cnt = Counter()
    for k in range(2, K + 1):
        pairs = list(itertools.combinations(range(k), 2))
        for S in itertools.combinations(nodes, k):
            m = 0
            for i, (a, b) in enumerate(pairs):
                if G.has_edge(S[a], S[b]):
                    m |= 1 << i
            cnt[(k, _canon(k, m))] += 1
    return tuple(sorted(cnt.items()))


def level4_probe():
    with Timer('Problem 10.3 probe: pairs (7 vertices) with equal induced counts up to 4 vertices'):
        U = set()
        for a, b in itertools.product((0, 1), repeat=2):
            for s in TABLE1:
                p = parse(s)
                p = rho(p) if a else p
                p = gamma(p) if b else p
                U.add(to_str(p))
        outside = [s for s in all_products() if s not in U]
        cls = defaultdict(list)
        for G in small_graphs(7, 7):
            cls[induced_counts(G, 4)].append(masks(G))
        pairs = [(a, b) for v in cls.values() for a, b in itertools.combinations(v, 2)]
        print('   %d pairs' % len(pairs))
        Hs = [masks(H) for H in small_graphs(1, 4)]
        notsep = [s for s in outside if not any(separates(s, a, b, H) for a, b in pairs for H in Hs)]
        print('   separated: %d of %d;  not separated: %s' % (len(outside) - len(notsep), len(outside), notsep))
        check(len(notsep) == 6, '186 products need induced counts beyond 4 vertices; 6 not separated here')


if __name__ == '__main__':
    main()
