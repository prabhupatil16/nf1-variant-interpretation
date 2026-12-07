#!/bin/bash
# Report for one NF1 variant. Double-click on a Mac. Needs internet.
cd "$(dirname "$0")"
[ -d .venv ] || python3 -m venv .venv
.venv/bin/pip install -q -r requirements.txt
echo "Type an NF1 variant, for example c.5425C>T, then press Return:"
read -r V
PYTHONPATH=src .venv/bin/python -m nf1study.report "$V" --open
