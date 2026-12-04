cd "c:/Users/sassa/Documents/Life_CID/TriLife/sims/lifecid"
until [ -f D:/TriLife/runs/crit/sync099/life_L2048.jsonl ] && [ "$(wc -l < D:/TriLife/runs/crit/sync099/life_L2048.jsonl)" -ge 8 ]; do sleep 20; done
sleep 5; bash configs/hidden_end2_movie.sh
