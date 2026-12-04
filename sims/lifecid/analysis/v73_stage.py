"""Adaptive staging for the v7.3 many-seed rerun at alpha = 0.58.
  python analysis/v73_stage.py <stage.jsonl> <next_runs.txt>
Reads one stage's records and writes every run still moving at the cap to next_runs.txt ("wA,wB,wC,seed", for
--runs-file), so the next stage extends exactly those. A point drops out once all its seeds have stopped.

No run is skipped as a "stationary liquid": tested on the single-seed 25k -> 80k reruns, 343 of 461 runs whose
activity was >= 0.01 and flat at 25k still froze or became a single species by 80k, about the same rate as the
rest (329 of 439). The liquid has a finite lifetime that its activity does not predict.
For the record, still-moving runs are reported as active (activity >= 0.01) or slow.
"""
import json
import sys
from collections import Counter

import numpy as np

src, nxt = sys.argv[1], sys.argv[2]
end = Counter()
ext = []
for line in open(src):
    r = json.loads(line)
    if r["mono_step"] is not None:
        end["single species"] += 1
    elif r.get("caged"):
        end["caged (--stop-caged)"] += 1
    elif r["settled_step"] is not None:
        end["quiet (loose rule)"] += 1
    elif r["absorbed_step"] is not None:
        end["frozen"] += 1
    else:
        end["moving, active" if r["act"][-1] >= 0.01 else "moving, slow"] += 1
        ext.append(r)
print(src, sum(end.values()), "runs:", dict(end))
with open(nxt, "w") as f:
    for r in ext:
        f.write(",".join(repr(float(x)) for x in r["w"]) + f",{r['seed']}\n")
if ext:
    W = np.array([r["w"] for r in ext])
    print(f"  still moving: {len(ext)} runs at {len(set(map(tuple, W)))} points, mean w {W.mean(0).round(3)}, "
          f"w_B > 1/3: {(W[:, 1] > 1 / 3).sum()}")
print(f"-> {nxt}: {len(ext)} runs to extend")
