#!/usr/bin/env bash
# Order tests at five crossings of the alpha = 0.91 critical line (runs/a091/crossings.json).
# Dense start (0.4, 0.2, 0.2, 0.2) at L = 256, 512, 1024; sparse start (0.75 empty, 1/12 each species) at L = 512.
# 41 points per path, 8 seeds, tau = 2e4 updates per cell, chi and rho in 50 log bins. Run from sims/lifecid.
set -euo pipefail
X=./target/release/lifecid
mkdir -p runs/a091
C="--rules RPS2 --npts 41 --alphas 0.91 --seeds 8 --tau-max 20000 --bins 50 --snaps 0"
$X sweep $C --path "(0.0448,0.9427,0.0125)>(0.1156,0.8719,0.0125)" --sizes 256,512,1024 --out runs/a091/X1_dense.jsonl
$X sweep $C --path "(0.0448,0.9427,0.0125)>(0.1156,0.8719,0.0125)" --sizes 512 --init 0.75,0.0833,0.0833,0.0834 --out runs/a091/X1_sparse.jsonl
$X sweep $C --path "(0.15,0.6982,0.1517)>(0.225,0.6889,0.0862)" --sizes 256,512,1024 --out runs/a091/X2_dense.jsonl
$X sweep $C --path "(0.15,0.6982,0.1517)>(0.225,0.6889,0.0862)" --sizes 512 --init 0.75,0.0833,0.0833,0.0834 --out runs/a091/X2_sparse.jsonl
$X sweep $C --path "(0.1679,0.5098,0.3223)>(0.2481,0.4563,0.2956)" --sizes 256,512,1024 --out runs/a091/X3_dense.jsonl
$X sweep $C --path "(0.1679,0.5098,0.3223)>(0.2481,0.4563,0.2956)" --sizes 512 --init 0.75,0.0833,0.0833,0.0834 --out runs/a091/X3_sparse.jsonl
$X sweep $C --path "(0.1021,0.3697,0.5282)>(0.1729,0.2989,0.5282)" --sizes 256,512,1024 --out runs/a091/X4_dense.jsonl
$X sweep $C --path "(0.1021,0.3697,0.5282)>(0.1729,0.2989,0.5282)" --sizes 512 --init 0.75,0.0833,0.0833,0.0834 --out runs/a091/X4_sparse.jsonl
$X sweep $C --path "(0.0,0.2501,0.7499)>(0.0522,0.1979,0.7499)" --sizes 256,512,1024 --out runs/a091/X5_dense.jsonl
$X sweep $C --path "(0.0,0.2501,0.7499)>(0.0522,0.1979,0.7499)" --sizes 512 --init 0.75,0.0833,0.0833,0.0834 --out runs/a091/X5_sparse.jsonl
