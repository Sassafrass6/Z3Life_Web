#!/bin/bash
# Follow-on to configs/centre_lifetime.sh: the sizes that are not powers of two (they failed there with the estimator on).
# Waits for the first script to finish, then runs them with the estimators off. L 48-96 trimmed to 500k steps (user, 2026-12-04).
until grep -q "centre lifetime done" D:/TriLife/runs/crit/centre_life.log 2>/dev/null; do sleep 60; done
SPECS="48:256:500000 80:256:500000 96:256:500000 112:128:500000 160:128:300000 192:128:200000" bash configs/centre_lifetime.sh
echo "centre lifetime b done"
