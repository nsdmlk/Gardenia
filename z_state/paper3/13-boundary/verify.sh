set -eu
export PYTHONDONTWRITEBYTECODE=1
python3 cert.py
python3 upper.py
python3 refine.py
