# waitfor.sh N TASK... : returns when at least N of the tasks have ended
n=$1; shift
for k in $(seq 40); do
 e=0; for t in "$@"; do python3 -E ~/agent-scratch/bio-claude/pool/state.py $t 2>/dev/null | head -1 | grep -q -E "done|failed|too much|too long|stopped|lost" && e=$((e+1)); done
 [ $e -ge $n ] && break; sleep 240
done
for t in "$@"; do python3 -E ~/agent-scratch/bio-claude/pool/state.py $t | head -1 | cut -c1-120; done
