"""Supplementary Seeds runs at alpha = 0.395-0.400, where alpha_c actually lies."""
import json, time
from multiprocessing import Pool
import run_seeds as R

DEC = [0.395, 0.397, 0.398, 0.399, 0.400]
SPR = [0.395, 0.396, 0.397, 0.398, 0.399, 0.400]

if __name__ == "__main__":
    R.bernoulli_reference(R.L_A * R.L_A)
    t0 = time.time()
    with Pool(2) as pool:
        jobs = [(a, s, s < 2) for a in DEC for s in range(3)]
        for k, r in enumerate(pool.imap_unordered(R.decay_job, jobs), 1):
            with open("decay.jsonl", "a") as f:
                f.write(json.dumps(r) + "\n")
            print(f"[{time.time() - t0:6.0f}s] decay {k}/{len(jobs)} α={r['alpha']} absorbed={r['absorbed_at']}", flush=True)
        sjobs = [(a, c) for a in SPR for c in range(R.N_SPREAD // 250)]
        for k, r in enumerate(pool.imap_unordered(R.spread_job, sjobs), 1):
            with open("spread.jsonl", "a") as f:
                f.write(json.dumps(r) + "\n")
            if k % 12 == 0:
                print(f"[{time.time() - t0:6.0f}s] spread {k}/{len(sjobs)}", flush=True)
    print("done")
