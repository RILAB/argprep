import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.linked_deletion import simulate_decay
import numpy as np
n, reps = int(sys.argv[1]), int(sys.argv[2])
t = time.time()
rhos, fs, fp = simulate_decay(n, reps=reps)
print(f"N={n} reps={reps} time {time.time()-t:.0f}s")
np.savez(f"decay_N{n}_r{reps}.npz", rhos=rhos, fs=fs, fp=fp)
for d in (1, 2, 7, 14, 27):
    if d < n:
        print(d, "seg", np.round(fs[d-1], 2).tolist())
        print(d, "pair", np.round(fp[d-1], 2).tolist())
