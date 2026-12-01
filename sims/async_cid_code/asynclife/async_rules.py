"""alpha-asynchronous versions of Life-like rules.

Each step every cell applies the rule with probability alpha. Active cells are
cells the rule would change. For rules whose live and dead states play
symmetric roles (Day & Night, Anneal) "active" cells sit on domain walls."""
import sys

import numpy as np

from pathlib import Path  # repo-relative imports
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "life"))
from rules import RHO0, RULES, make_step  # noqa: E402

RULES_ASYNC = {k: v for k, v in RULES.items() if k != "Life"}
RULES_ASYNC["Life"] = RULES["Life"]


def make_async(rule):
    f = make_step(rule)

    def step(s, alpha, rng):
        new = f(s)
        active = new != s
        return np.where(rng.random(s.shape) < alpha, new, s), float(active.mean())
    return step
