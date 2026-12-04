"""Check linked_expected (closed form, full linkage) against the exact recursion."""

import itertools
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.deletion_window import PAIR, SEG, conditioned_moments  # noqa: E402
from scripts.linked_deletion import branch_classes, harmonic, linked_expected  # noqa: E402

worst = 0.0
for total, carriers in [(4, 1), (5, 2), (6, 2), (6, 3), (8, 1), (9, 4), (10, 7), (12, 5)]:
    for cc, co in itertools.product(range(carriers + 1), range(total - carriers + 1)):
        if cc + co < 2:
            continue
        cells = [c for c in (cc, carriers - cc, co, total - carriers - co)]
        ids = [i for i, c in enumerate(cells) if c]
        sizes = tuple(cells[i] for i in ids)
        index = {old: new for new, old in enumerate(ids)}
        deletion = tuple(index[i] for i in (0, 1) if cells[i])
        called = tuple(index[i] for i in (0, 2) if cells[i])
        mean, _ = conditioned_moments(sizes, (deletion,), (called,))
        exact = (mean[SEG] / 2, mean[PAIR] / 2)
        mine = linked_expected(total, carriers, cc, co)
        err = max(abs(a - b) for a, b in zip(exact, mine))
        worst = max(worst, err)
        if err > 1e-9:
            print(f"MISMATCH N={total} d={carriers} cc={cc} co={co}: recursion {exact} closed {mine}")
print(f"worst abs error {worst:.2e}")
