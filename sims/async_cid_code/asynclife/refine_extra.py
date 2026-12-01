"""Supplementary runs: finer alpha near Seeds' and 2x2's transitions, more
seeds for HighLife near alpha_c. Appends to refine_rules.jsonl (L = 256)."""
import json, sys, time
from multiprocessing import Pool
import refine_rules as R

EXTRA = {"Seeds": ([0.382, 0.385, 0.388, 0.391, 0.394, 0.397, 0.40], range(3, 9)),
         "HighLife": ([0.945, 0.95, 0.955, 0.96, 0.965, 0.97], range(3, 9)),
         "2x2": ([0.235, 0.24, 0.245, 0.25, 0.255, 0.26], range(3, 6))}

if __name__ == "__main__":
    R.bernoulli_reference(256 * 256)
    jobs = [(n, a, 256, s) for n, (g, ss) in EXTRA.items() for a in g for s in ss]
    t0 = time.time()
    with Pool(2) as p:
        for k, r in enumerate(p.imap_unordered(R.job, jobs), 1):
            with open("refine_rules.jsonl", "a") as f:
                f.write(json.dumps(r) + "\n")
            if k % 20 == 0 or k == len(jobs):
                print(f"[{time.time() - t0:5.0f}s] {k}/{len(jobs)}", flush=True)
