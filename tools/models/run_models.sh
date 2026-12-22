#!/bin/bash
# Runs tetramesh on the models of https://github.com/alecjacobson/common-3d-test-models
# (cloned into the work directory; see their README for the licenses).
#
# Usage: tools/models/run_models.sh path/to/tetramesh_bench_refine [workdir]
set -u
BENCH=$1
WORK=${2:-/tmp/tetramesh_models}
mkdir -p "$WORK"
if [ ! -d "$WORK/common-3d-test-models" ]; then
  git clone --depth 1 https://github.com/alecjacobson/common-3d-test-models.git "$WORK/common-3d-test-models" || exit 1
fi
D="$WORK/common-3d-test-models/data"
for f in "$D"/*.obj; do
  name=$(basename "$f" .obj)
  # h = bounding-box diagonal / 30
  h=$(awk '$1=="v"{for(i=2;i<=4;i++){if(n==0||$i<lo[i])lo[i]=$i;if(n==0||$i>hi[i])hi[i]=$i}n++}
           END{d=0;for(i=2;i<=4;i++)d+=(hi[i]-lo[i])^2;print sqrt(d)/30}' "$f")
  plain=$(timeout 600 "$BENCH" --mesh "$f" "$WORK/$name.txt" 0 0 0 1 0 2>&1 | grep -E "failed|cannot|stages" | sed 's/.*total \([0-9.]*\)/total \1 s/' | head -1)
  refined=$(timeout 600 "$BENCH" --mesh "$f" "$WORK/$name.txt" "$h" 2 30 1 0 2>&1 | grep -E "failed|cannot|stages" | sed 's/.*total \([0-9.]*\)/total \1 s/' | head -1)
  echo "| $name | ${plain:-timeout} | h = $h: ${refined:-timeout} |"
done
