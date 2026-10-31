import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

OUTDIR = os.path.join(ROOT, 'output')
os.makedirs(OUTDIR, exist_ok=True)


def check(condition, message):
    """Print OK/FAIL and exit with error status on failure."""
    print(('  [OK]   ' if condition else '  [FAIL] ') + message, flush=True)
    if not condition:
        sys.exit(1)


class Timer:
    def __init__(self, title):
        self.title = title

    def __enter__(self):
        print('\n== ' + self.title, flush=True)
        self.t = time.time()
        return self

    def __exit__(self, *a):
        print('   (%.1f s)' % (time.time() - self.t), flush=True)
