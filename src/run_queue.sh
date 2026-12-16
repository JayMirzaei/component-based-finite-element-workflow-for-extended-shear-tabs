#!/usr/bin/env bash
# Run many models one after the other. One job per line in a queue file (default models/queue.txt):
#     <run name> | <generator> | <arguments for the generator ...>
# Lines starting with # are ignored. The file is re-read before every job, so jobs can be appended while it
# runs; finished jobs are removed from it and listed in <queue file>.done. Each job goes through src/run.sh
# (generate, solve, post-process); the .frd is then gzipped (src/frd.py reads .frd.gz).
#
#   python src/building_path.py --spans 15,20,25 data/connections/p_*.json >> models/queue.txt
#   src/run_queue.sh [queue file]
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
Q="${1:-$ROOT/models/queue.txt}"; D="$Q.done"
while true; do
  line=$(grep -v '^\s*#' "$Q" 2>/dev/null | grep -v '^\s*$' | head -1)
  [ -z "$line" ] && { echo "queue empty"; exit 0; }
  name=$(echo "$line" | cut -d'|' -f1 | xargs); gen=$(echo "$line" | cut -d'|' -f2 | xargs)
  args=$(echo "$line" | cut -d'|' -f3-)
  # shellcheck disable=SC2086
  "$ROOT/src/run.sh" "$gen" "$name" $args
  if grep -q "R_FE" "$ROOT/models/$name/post.txt" 2>/dev/null; then
    gzip -1 -f "$ROOT/models/$name/$name.frd"
  fi
  echo "$(date '+%F %T') $name" >> "$D"
  grep -vF -x "$line" "$Q" > "$Q.tmp"; mv "$Q.tmp" "$Q"
done
