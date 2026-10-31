"""Run every verification of the paper in order (a few minutes in total).

    python scripts/reproduce_all.py            # all quick checks
    python scripts/reproduce_all.py --level4   # also the slow probe for Problem 10.3
"""
import time

import s01_classify
import s02_formulas
import s03_witnesses
import s04_symmetry
import s05_clique_independence
import s06_real_roots
import s07_induced_counts

if __name__ == '__main__':
    t = time.time()
    for module in (s01_classify, s02_formulas, s03_witnesses, s04_symmetry,
                   s05_clique_independence, s06_real_roots, s07_induced_counts):
        module.main()
    print('\nAll checks passed in %.0f s.' % (time.time() - t))
