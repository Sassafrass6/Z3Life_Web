"""Close the hysteresis loop of the Life-Seeds competition: Seeds-rich starts for alpha 0.40-0.60
(L = 128, 2000 updates per cell), and the time series at alpha = 0.72 (Life-rich start).
Output: loop.jsonl"""
import json
from multiprocessing import Pool

import numpy as np

from followup import job

if __name__ == "__main__":
    jobs = [("lifeseeds", round(a, 2), 128, "seeds_rich", s) for a in np.arange(0.40, 0.6001, 0.02) for s in (0, 1)]
    with Pool(2) as p, open("loop.jsonl", "w") as fh:
        for r in p.imap_unordered(job, jobs):
            fh.write(json.dumps(r) + "\n")
