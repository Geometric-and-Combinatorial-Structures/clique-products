"""Proposition 7.1, Theorem 1.3 and Proposition 7.3 (symmetry group, flavours, orbits).

* The maps tau, rho, gamma, kappa generate a group Gamma of order 16.
* Each of the eight flavours (P1, P2, P3) in {C, I}^3 has exactly 29 products; the union has 96.
* Gamma has 27 orbits on the 256 products; 13 of them meet Table 1 and their union is the 96.
* Proposition 7.1 is also checked directly on graphs: complementing G, H or G^H.
"""
import itertools

import networkx as nx

from _common import Timer, check
from cliqueprod import (TABLE1, NUMBER, all_products, parse, to_str, tau, rho, gamma, kappa,
                        orbit, masks, small_graphs, product, to_networkx)


def flavour_set(a, b, c):
    out = set()
    for s in TABLE1:
        p = parse(s)
        if c:
            p = kappa(p)
        if a:
            p = rho(p)
        if b:
            p = gamma(p)
        out.add(to_str(p))
    return out


def main():
    with Timer('Proposition 7.1: complementation identities on graphs with <= 3 vertices'):
        graphs = small_graphs(1, 3)
        ok = True
        for s in all_products():
            p = parse(s)
            for G, H in itertools.product(graphs, graphs):
                g, h = masks(G), masks(H)
                gc, hc = masks(nx.complement(G)), masks(nx.complement(H))
                P = to_networkx(product(p, g, h))
                ok &= nx.is_isomorphic(to_networkx(product(p, gc, h)), to_networkx(product(rho(p), g, h)))
                ok &= nx.is_isomorphic(to_networkx(product(p, g, hc)), to_networkx(product(gamma(p), g, h)))
                ok &= nx.is_isomorphic(nx.complement(P), to_networkx(product(kappa(p), g, h)))
                ok &= nx.is_isomorphic(P, to_networkx(product(tau(p), h, g)))
        check(ok, 'rho, gamma, kappa, tau act as stated for all 256 products')

    with Timer('Group order, flavours (Theorem 1.3) and orbits (Proposition 7.3)'):
        prods = all_products()
        gens = (tau, rho, gamma, kappa)
        elements = set()
        for L in range(8):
            for w in itertools.product(range(4), repeat=L):
                sig = []
                for s in prods:
                    p = parse(s)
                    for i in w:
                        p = gens[i](p)
                    sig.append(to_str(p))
                elements.add(tuple(sig))
        check(len(elements) == 16, '|Gamma| = 16')
        flav = {abc: flavour_set(*abc) for abc in itertools.product((0, 1), repeat=3)}
        check(all(len(v) == 29 for v in flav.values()), 'each of the 8 flavours has 29 products')
        U = set().union(*flav.values())
        check(len(U) == 96, 'union of the flavours: %d products' % len(U))
        orbits, seen = [], set()
        for s in prods:
            if s not in seen:
                o = orbit(s)
                seen |= o
                orbits.append(o)
        check(len(orbits) == 27, 'Gamma has %d orbits on the 256 products' % len(orbits))
        meet = [o for o in orbits if o & set(TABLE1)]
        check(len(meet) == 13 and set().union(*meet) == U, '13 orbits meet Table 1 and their union is the 96')
        print('   Orbits meeting Table 1 (size: members of Table 1):')
        for o in sorted(meet, key=lambda o: min(NUMBER[s] for s in o if s in NUMBER)):
            print('     %2d : %s' % (len(o), sorted(NUMBER[s] for s in o if s in NUMBER)))
        comm = [NUMBER[s] for s in TABLE1 if to_str(tau(parse(s))) == s]
        check(comm == [1, 2, 5, 8, 15, 18, 29], 'commutative products in Table 1: %s' % comm)

    with Timer('Theorem 5.1: closure of the nine basic products under transposition and blinding'):
        def beta1(p):   # copy the E-row into the C-row
            q = dict(p); q['CE'], q['CD'], q['CC'] = p['EE'], p['ED'], p['EC']; return q

        def beta2(p):   # copy the E-column into the C-column
            q = dict(p); q['EC'], q['DC'], q['CC'] = p['EE'], p['DE'], p['CE']; return q

        trivial_row = lambda p: not (p['CE'] or p['CD'] or p['CC'])
        trivial_col = lambda p: not (p['EC'] or p['DC'] or p['CC'])
        basic = [s for s in all_products() if trivial_row(parse(s)) and trivial_col(parse(s))]
        check(len(basic) == 8, '8 products with trivial C-row and C-column')
        basic.append('EEE/EC/CCC')
        closure, stack = set(basic), list(basic)
        while stack:
            s = stack.pop()
            for f in (tau, beta1, beta2):
                t = to_str(f(parse(s)))
                if t not in closure:
                    closure.add(t); stack.append(t)
        check(closure == set(TABLE1), 'the closure has 29 elements and is Table 1')
        fam = set()
        for s in basic[:8]:
            p = parse(s)
            fam |= {s, to_str(beta1(p)), to_str(beta2(p)), to_str(beta1(beta2(p)))}
        check(len(fam) == 25 and all(to_str(tau(parse(s))) in fam for s in fam),
              'the four blinded families of the 8 products have 25 elements, closed under transposition')
        check(to_str(beta2(parse('EEE/EC/CCC'))) in fam and to_str(beta2(parse('EEE/EC/CCC'))) == TABLE1[24],
              'beta_2 of the lexicographic product is product 25, already in the union')

    with Timer('Remark in Section 8: associativity on graphs with <= 3 vertices'):
        graphs = [masks(G) for G in small_graphs(1, 3)]
        assoc = []
        for s in TABLE1:
            p = parse(s)
            ok = True
            for G, H, K in itertools.product(graphs, repeat=3):
                left = product(p, product(p, G, H), K)
                right = product(p, G, product(p, H, K))
                # the natural bijection ((g,h),k) -> (g,(h,k)) preserves the index i*nH*nK + j*nK + k
                if left != right and not nx.is_isomorphic(to_networkx(left), to_networkx(right)):
                    ok = False
                    break
            if ok:
                assoc.append(NUMBER[s])
        check(assoc == [1, 2, 3, 4, 5, 8, 9, 10, 19, 20, 25, 26, 27, 28, 29],
              'associative on such graphs: %s' % assoc)


if __name__ == '__main__':
    main()
