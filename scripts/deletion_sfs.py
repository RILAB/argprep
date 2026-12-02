"""Per-site SFS expectations inside a deletion (Ramos-Onsins et al. 2026)."""

import math
from functools import lru_cache


def pairwise(n, k):
    return 2 * k * (n - k) / (n * (n - 1))


@lru_cache(maxsize=4096)
def expected(called, deleted):
    """Expected segregating sites and pairwise diversity per unit theta."""
    if not deleted:
        return math.fsum(1 / k for k in range(1, called)), 1.0
    # Ramos-Onsins et al. (2026), eqs. 6 and 10. The deletion-count beta
    # terms cancel when the strictly disjoint and enclosing terms are added.
    total = called + deleted
    tail = 1 / total
    beta_next = None
    spectrum = []
    for k in range(total - 1, 0, -1):
        tail += 1 / k
        remaining = total - k
        beta = 2 * (total * tail / (remaining + 1) - 1) / remaining
        if k < called:
            spectrum.append((k, 1 / k - deleted * (beta - beta_next) / 2))
        beta_next = beta
    return (math.fsum(value for _, value in spectrum),
            math.fsum(value * pairwise(called, k) for k, value in spectrum))
