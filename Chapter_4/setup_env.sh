#!/usr/bin/env bash
# =============================================================================
# setup_env.sh — build a self-contained Python environment for MultiNBS
#
# Creates a virtual environment called `.venv` in the project root
# (the MultiNBS/ folder that contains code/, Data/, networks/, results/)
# and installs everything run_multinbs.py needs from requirements.txt.
#
# Run ONCE:
#     cd /mnt/8TB/Projects/PRECEDENCE/Anastasiia/Projects/Main/MultiNBS/code
#     bash setup_env.sh
#
# Then, every time you want to run the pipeline:
#     source ../.venv/bin/activate      # (from code/)
#     python run_multinbs.py --beta 0.4 --clusters 5
#     deactivate                        # when done
# =============================================================================
set -euo pipefail

# Resolve paths relative to THIS script, so it works no matter where it's called.
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"   # .../MultiNBS/code
PROJECT_ROOT="$(dirname "$SCRIPT_DIR")"                       # .../MultiNBS
VENV_DIR="$PROJECT_ROOT/.venv"
REQ_FILE="$SCRIPT_DIR/requirements.txt"

echo "Project root : $PROJECT_ROOT"
echo "Venv target  : $VENV_DIR"
echo "Requirements : $REQ_FILE"
echo

# Pick a python3 to build the venv from. Prefer python3.11/3.10 if present.
PYBIN="$(command -v python3.11 || command -v python3.10 || command -v python3)"
echo "Base python  : $PYBIN ($($PYBIN --version 2>&1))"

if [ -d "$VENV_DIR" ]; then
    echo "NOTE: $VENV_DIR already exists — reusing it. Delete it to rebuild from scratch."
else
    echo "Creating venv ..."
    "$PYBIN" -m venv "$VENV_DIR"
fi

# shellcheck disable=SC1091
source "$VENV_DIR/bin/activate"

echo "Upgrading pip ..."
python -m pip install --upgrade pip wheel setuptools

echo "Installing requirements ..."
python -m pip install -r "$REQ_FILE"

echo
echo "Verifying imports ..."
python -c "import numpy,pandas,scipy,networkx,sklearn,matplotlib,seaborn,lifelines,requests; print('all packages import OK')"

echo
echo "============================================================"
echo "Done. To use the environment:"
echo "    source $VENV_DIR/bin/activate"
echo "    cd $SCRIPT_DIR"
echo "    python run_multinbs.py --beta 0.2 --clusters 4"
echo "============================================================"
