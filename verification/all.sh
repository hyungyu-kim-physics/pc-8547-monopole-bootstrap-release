#!/bin/bash
set -eu
cd "$(dirname "$0")/.."
unset PYTHONOPTIMIZE
python -IS verification/audit.py
python -IS verification/geometry_check.py
for i in primary fourier prior prior1 prior2 nine positive alternate signed; do bash verification/run.sh "$i"; done
bash verification/legacy.sh
python -IS verification/hostile.py .
python -IS verification/mutation.py .
(cd certificates/work/primal && python -B ../../../verification/outward.py)
echo 'All verification groups passed'
