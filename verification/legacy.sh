set -eu
cd "$(dirname "$0")/../certificates/legacy"
python -B verify.py best0.91.json
python -B hostile2.py best0.91.json
python -B axial_check.py
python -B recheck.py
echo SUCCESS
