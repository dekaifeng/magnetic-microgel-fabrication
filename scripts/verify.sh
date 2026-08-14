#!/usr/bin/env bash
set -euo pipefail

python -m ruff check .
python -m pytest -q
tmp_dir="$(mktemp -d)"
trap 'rm -rf -- "$tmp_dir"' EXIT
microgel-design-study --output "$tmp_dir/results" >/dev/null
test -s "$tmp_dir/results/summary.json"
test -s "$tmp_dir/results/design_space.csv"
test -s "$tmp_dir/results/design_space.png"
microgel-cfd-generate --output "$tmp_dir/cfd" >/dev/null
test -s "$tmp_dir/cfd/manifest.json"
test -s "$tmp_dir/cfd/medium/system/blockMeshDict"
microgel-phase3-study --output "$tmp_dir/phase3" --tolerance-samples 20 >/dev/null
test -s "$tmp_dir/phase3/phase3_summary.json"
test -s "$tmp_dir/phase3/pareto_designs.csv"
test -s "$tmp_dir/phase3/magnetic_field_trajectory.png"
microgel-field-validate --output "$tmp_dir/field-validation" >/dev/null
test -s "$tmp_dir/field-validation/field_validation_summary.json"
test -s "$tmp_dir/field-validation/field_validation.png"
