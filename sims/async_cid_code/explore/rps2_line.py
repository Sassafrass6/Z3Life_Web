"""A's density along the line w_B = w_C (from the BC edge to vertex A), fine steps, alpha 0.5 / 0.8 / 1.0.
Output: rps2_line.jsonl"""
import json
from multiprocessing import Pool

import numpy as np

import rps2

if __name__ == "__main__":
    jobs = [(a, (wa, (1 - wa) / 2, (1 - wa) / 2), sd) for a in (0.5, 0.8, 1.0)
            for wa in np.round(np.arange(0.0, 0.401, 0.025), 3) for sd in (0, 1)]
    with Pool(2) as p, open("rps2_line.jsonl", "w") as fh:
        for r in p.imap_unordered(rps2.run, jobs):
            fh.write(json.dumps(r) + "\n")
