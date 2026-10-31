"""Lemma 6.1, Proposition 6.2, Theorem 1.2 and Table A1 (universal witnesses).

G = P3 u K1 and G' = 2K2 share C = 1+4x+2x^2.  For each of the 227 products outside Table 1
some H in {K1, complement of K3, K3 u K1} separates them.  The 115 rows of Table A1 are written
to output/tableA1_rows.tex.
"""
import os

import networkx as nx

from _common import OUTDIR, Timer, check
from cliqueprod import (TABLE1, all_products, masks, clique_poly, product_clique_poly, separates)

def graph(n, edges):
    H = nx.Graph()
    H.add_nodes_from(range(n))
    H.add_edges_from(edges)
    return masks(H)


P3K1 = graph(4, [(1, 3), (2, 3)])          # P3 u K1 (path 1-3-2, isolated 0)
TWO_K2 = graph(4, [(0, 1), (2, 3)])        # 2K2
K1 = graph(1, [])
CO_K3 = graph(3, [])
K3K1 = graph(4, [(1, 2), (1, 3), (2, 3)])
H_NAMES = [(CO_K3, r'$\overline{K_3}$'), (K3K1, r'$K_3\cup K_1$')]


def complement_lemma(s):
    """Lemma 6.1: entries (E,D)=C,(C,D)=E  or  (D,E)=C,(D,C)=E."""
    r = s.replace('/', '')
    # r indices: 0 EE 1 ED 2 EC 3 DE 4 DC 5 CE 6 CD 7 CC
    return (r[1] == 'C' and r[6] == 'E') or (r[3] == 'C' and r[4] == 'E')


def mat(s):
    return r'$\mat' + ''.join('{%s}' % c for c in s.replace('/', '')) + '$'


def seq(c):
    return '(' + ', '.join(map(str, c)) + ')'


def main():
    with Timer('Lemma 6.1, Proposition 6.2, Theorem 1.2, Table A1'):
        check(clique_poly(P3K1) == clique_poly(TWO_K2) == (1, 4, 2), 'C(P3 u K1) = C(2K2) = 1+4x+2x^2')
        rest = [s for s in all_products() if s not in TABLE1]
        check(len(rest) == 227, '227 products outside Table 1')
        lem = [s for s in rest if complement_lemma(s)]
        check(len(lem) == 112 and all(complement_lemma(s) <= (s not in TABLE1) for s in all_products()),
              'Lemma 6.1 covers 112 products, none of them in Table 1')
        check(all(separates(s, P3K1, TWO_K2, K1) for s in lem), 'H = K1 separates all 112 of them')
        others = sorted(s for s in rest if not complement_lemma(s))
        check(len(others) == 115, '115 remaining products (Proposition 6.2)')
        rows = []
        for s in others:
            row = None
            for H, name in H_NAMES:
                for side in ('L', 'R'):
                    if side == 'L':
                        A, B = product_clique_poly(s, P3K1, H), product_clique_poly(s, TWO_K2, H)
                        lab = r'$G\wedge H$'
                    else:
                        A, B = product_clique_poly(s, H, P3K1), product_clique_poly(s, H, TWO_K2)
                        lab = r'$H\wedge G$'
                    if A != B:
                        row = ' & '.join([mat(s), name, lab, seq(A), seq(B)]) + r' \\'
                        break
                if row:
                    break
            if row is None:
                check(False, 'witness found for %s' % s)
            rows.append(row)
        check(len(rows) == 115, 'all 115 separated by H in {complement of K3, K3 u K1}')
        path = os.path.join(OUTDIR, 'tableA1_rows.tex')
        with open(path, 'w') as f:
            f.write('\n'.join(rows) + '\n')
        print('   Table A1 rows written to', os.path.relpath(path))


if __name__ == '__main__':
    main()
