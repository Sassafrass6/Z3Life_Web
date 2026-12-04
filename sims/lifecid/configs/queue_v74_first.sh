#!/bin/sh
# One-off queue (2026-12-02): after v7.3 stage 2, run the v7.4 alpha scan before v7.3 stage 3 and the C+O cut.
# v73_seeds_stages.sh was already running and goes straight on to stage 3, so stage 3 is stopped as soon as it
# starts (it loses seconds) and rerun afterwards from configs/v73_seeds_stage3.sh.
LOG=runs/v73_seeds_s23.log
until grep -q "done in .*seeds_s2.jsonl" $LOG; do
  if grep -qE "panic|Traceback|error:" $LOG; then echo "stage 2 failed"; tail -5 $LOG; exit 1; fi
  sleep 5
done
echo "stage 2 done $(date +%T)"
killed=0
for i in $(seq 1 360); do
  if grep -q "all stages done" $LOG; then break; fi
  k=$(powershell -NoProfile -Command "Get-CimInstance Win32_Process -Filter \"Name='lifecid.exe'\" | Where-Object { \$_.CommandLine -like '*seeds_s3_runs*' } | ForEach-Object { Stop-Process -Id \$_.ProcessId -Force; 'killed' }")
  if [ -n "$k" ]; then killed=1; echo "stage 3 stopped $(date +%T)"; break; fi
  sleep 2
done
# wait for the GPU to be free
while powershell -NoProfile -Command "if (Get-Process lifecid -ErrorAction SilentlyContinue) { exit 0 } else { exit 1 }"; do sleep 5; done
[ $killed = 1 ] && rm -f runs/v73/seeds_s3.jsonl
echo "v7.4 scan starting $(date +%T)"
sh configs/v74_sweep.sh > runs/v74_sweep.log 2>&1 || { echo "v7.4 scan failed"; tail -5 runs/v74_sweep.log; exit 1; }
echo "v7.4 scan done $(date +%T)"
if [ $killed = 1 ]; then
  sh configs/v73_seeds_stage3.sh > runs/v73_seeds_s3.log 2>&1 || { echo "stage 3 failed"; tail -5 runs/v73_seeds_s3.log; exit 1; }
  echo "v7.3 stage 3 done $(date +%T)"; tail -3 runs/v73_seeds_s3.log
fi
sh configs/v73_cut_AC.sh > runs/v73_cut_AC.log 2>&1 || { echo "cut failed"; tail -5 runs/v73_cut_AC.log; exit 1; }
echo "cut done $(date +%T)"; tail -3 runs/v73_cut_AC.log
