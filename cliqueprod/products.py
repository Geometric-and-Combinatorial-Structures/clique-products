"""The 256 graph products in the Imrich--Izbicki matrix notation.

A product is stored as a dict mapping each of the eight relation pairs
(relation between g,g' ; relation between h,h') to True (edge) or False (no edge).
Relations: 'E' adjacent, 'D' equal (the symbol \\triangle in the paper), 'C' distinct and non-adjacent.

String form used throughout (and in the paper's tables, read row by row):

    "r1/r2/r3"  with  r1 = entries (E,E)(E,D)(E,C)   -- E-row
                      r2 = entries (D,E)(D,C)        -- Delta-row (centre omitted)
                      r3 = entries (C,E)(C,D)(C,C)   -- C-row

e.g. the strong product is "EEC/EC/CCC" and the lexicographic product "EEE/EC/CCC".
"""
import itertools

KEYS = ['EE', 'ED', 'EC', 'DE', 'DC', 'CE', 'CD', 'CC']


def parse(s):
    """'EEC/EC/CCC' -> dict"""
    r = s.replace('/', '')
    assert len(r) == 8 and set(r) <= {'E', 'C'}, s
    return dict(zip(KEYS, [c == 'E' for c in r]))


def to_str(p):
    c = lambda k: 'E' if p[k] else 'C'
    return ''.join(map(c, KEYS[:3])) + '/' + ''.join(map(c, KEYS[3:5])) + '/' + ''.join(map(c, KEYS[5:]))


def all_products():
    """All 256 products, as strings."""
    return [to_str(dict(zip(KEYS, bits))) for bits in itertools.product([False, True], repeat=8)]


def _swap(p, pairs):
    q = dict(p)
    for a, b in pairs:
        q[a], q[b] = p[b], p[a]
    return q


# Symmetries (Proposition 7.1 of the paper); each acts on dicts.
def tau(p):    # transpose:  G ^_M H  ~  H ^_{M^t} G
    return _swap(p, [('ED', 'DE'), ('EC', 'CE'), ('DC', 'CD')])


def rho(p):    # complement the first factor: exchange E-row and C-row
    return _swap(p, [('EE', 'CE'), ('ED', 'CD'), ('EC', 'CC')])


def gamma(p):  # complement the second factor: exchange E-column and C-column
    return _swap(p, [('EE', 'EC'), ('DE', 'DC'), ('CE', 'CC')])


def kappa(p):  # complement the product
    return {k: not v for k, v in p.items()}


GENERATORS = (tau, rho, gamma, kappa)


def orbit(s):
    seen, stack = {s}, [s]
    while stack:
        t = stack.pop()
        for g in GENERATORS:
            u = to_str(g(parse(t)))
            if u not in seen:
                seen.add(u)
                stack.append(u)
    return seen


# The 29 C-determined products, numbered as in Table 1 of the paper.
TABLE1 = [
    'CCC/CC/CCC',  # 1  empty
    'ECC/CC/CCC',  # 2  tensor
    'CCC/EC/CCC',  # 3  g1 copies of H
    'CEC/CC/CCC',  # 4  h1 copies of G
    'CEC/EC/CCC',  # 5  Cartesian
    'EEC/CC/CCC',  # 6  surjection
    'ECC/EC/CCC',  # 7  transposed surjection
    'EEC/EC/CCC',  # 8  strong
    'EEE/EC/CCC',  # 9  lexicographic
    'EEC/EC/ECC',  # 10 transposed lexicographic
    'CCC/EE/CCC',  # 11
    'CEC/CC/CEC',  # 12
    'ECE/CC/CCC',  # 13
    'ECC/CC/ECC',  # 14
    'ECE/CC/ECE',  # 15
    'CEC/EE/CCC',  # 16
    'CEC/EC/CEC',  # 17
    'CEC/EE/CEC',  # 18 rook's graph
    'EEE/CC/CCC',  # 19
    'ECC/EC/ECC',  # 20
    'ECE/EE/CCC',  # 21
    'EEC/CC/EEC',  # 22
    'EEE/CC/EEE',  # 23
    'ECE/EE/ECE',  # 24
    'EEE/EE/CCC',  # 25
    'EEC/EC/EEC',  # 26
    'EEE/EC/EEE',  # 27
    'EEE/EE/ECE',  # 28
    'EEE/EE/EEE',  # 29 complete
]
NUMBER = {s: i + 1 for i, s in enumerate(TABLE1)}
