"""Graphs as adjacency bitmasks, graph products, and clique polynomials.

A graph on n vertices is a list `m` of n integers; bit j of m[i] is set iff i~j.
`clique_poly(m)` returns the coefficient tuple (c_0, c_1, ..., c_d) of the clique
polynomial, with c_0 = 1 and trailing zeros removed.

If the optional C helper `_cclique.c` has been compiled to `libcclique.so`
(see README), it is used automatically for graphs with at most 32 vertices;
otherwise a pure-Python routine is used (same results, slower on dense graphs).
"""
import ctypes
import os

import networkx as nx

from .products import parse


def masks(G):
    """networkx graph -> (vertex list, bitmask list)"""
    nodes = list(G.nodes)
    idx = {v: i for i, v in enumerate(nodes)}
    m = [0] * len(nodes)
    for a, b in G.edges:
        m[idx[a]] |= 1 << idx[b]
        m[idx[b]] |= 1 << idx[a]
    return m


def to_networkx(m):
    G = nx.Graph()
    G.add_nodes_from(range(len(m)))
    G.add_edges_from((i, j) for i in range(len(m)) for j in range(i + 1, len(m)) if m[i] >> j & 1)
    return G


_lib = None
for _name in ('libcclique.so', 'libcclique.dylib', 'cclique.dll'):
    _path = os.path.join(os.path.dirname(os.path.abspath(__file__)), _name)
    if os.path.exists(_path):
        try:
            _lib = ctypes.CDLL(_path)
            break
        except OSError:
            pass


def _clique_poly_py(m):
    n = len(m)
    a = [0] * (n + 1)
    a[0] = 1

    def rec(cand, size):
        while cand:
            v = (cand & -cand).bit_length() - 1
            cand &= cand - 1
            a[size + 1] += 1
            rec(cand & m[v], size + 1)

    rec((1 << n) - 1, 0)
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return tuple(a)


def clique_poly(m):
    if _lib is not None and len(m) <= 32:
        n = len(m)
        arr = (ctypes.c_uint32 * max(n, 1))(*m)
        out = (ctypes.c_int64 * (n + 1))()
        _lib.cpoly(arr, n, out)
        a = list(out)
        while len(a) > 1 and a[-1] == 0:
            a.pop()
        return tuple(a)
    return _clique_poly_py(m)


def clique_poly_nx(G):
    return clique_poly(masks(G))


def independence_poly_nx(G):
    return clique_poly(masks(nx.complement(G)))


def product(p, Gm, Hm):
    """Bitmask graph of G ^ H for the product p (dict or string).
    Vertex (i, j) of V(G) x V(H) gets index i*|V(H)| + j."""
    if isinstance(p, str):
        p = parse(p)
    nG, nH = len(Gm), len(Hm)

    def rel(m, a, b):
        if a == b:
            return 'D'
        return 'E' if m[a] >> b & 1 else 'C'

    out = [0] * (nG * nH)
    for i in range(nG):
        for j in range(nH):
            acc = 0
            for i2 in range(nG):
                rg = rel(Gm, i, i2)
                for j2 in range(nH):
                    if i == i2 and j == j2:
                        continue
                    if p[rg + rel(Hm, j, j2)]:
                        acc |= 1 << (i2 * nH + j2)
            out[i * nH + j] = acc
    return out


def product_clique_poly(p, Gm, Hm):
    return clique_poly(product(p, Gm, Hm))


def small_graphs(nmin=1, nmax=5):
    """All graphs up to isomorphism with nmin..nmax vertices (nmax <= 7), from the networkx atlas."""
    return [G for G in nx.graph_atlas_g() if nmin <= G.number_of_nodes() <= nmax]


def separates(p, G, Gp, H):
    """True if C(G^H) != C(G'^H) or C(H^G) != C(H^G')  (all arguments are bitmask lists)."""
    return (product_clique_poly(p, G, H) != product_clique_poly(p, Gp, H) or
            product_clique_poly(p, H, G) != product_clique_poly(p, H, Gp))
