#!/usr/bin/env bash
# Runs the whole check end to end. Needs python3 with numpy.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
WORK="${1:-$HERE/work}"
bash "$HERE/fetch.sh" "$WORK"
python3 -I "$HERE/digitize.py" "$WORK/ubr5"  2.5,2.0,1.5,1.0,0.5,0.0
python3 -I "$HERE/digitize.py" "$WORK/dyrk2" 2.5,2.0,1.5,1.0,0.5,0.0
python3 -I "$HERE/digitize.py" "$WORK/cdh1"  2.0,1.5,1.0,0.5,0.0
python3 -I "$HERE/digitize.py" "$WORK/moap1" 2.5,2.0,1.5,1.0,0.5,0.0
python3 -I "$HERE/ubr5_check.py" "$WORK"
python3 -I "$HERE/densito.py" "$WORK"
python3 -I "$HERE/joint.py" "$WORK"
python3 -I "$HERE/export.py" "$WORK" "$HERE/../data/data.json"
python3 -I "$HERE/overlap.py" "$HERE/../data/data.json" "$HERE/../data/overlap.json"
python3 -I "$HERE/explanations.py" "$WORK" "$HERE/../data/data.json" "$HERE/../data/explanations.json"
