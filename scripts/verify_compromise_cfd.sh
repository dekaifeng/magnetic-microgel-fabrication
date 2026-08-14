#!/usr/bin/env bash
set -euo pipefail

project_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
foam_bashrc="${FOAM_BASHRC:-/opt/openfoam14/etc/bashrc}"
nprocs="${CFD_NPROCS:-4}"
if [[ ! -f "$foam_bashrc" ]]; then
    echo "OpenFOAM environment not found: $foam_bashrc" >&2
    exit 2
fi
if [[ "$nprocs" != "1" && "$nprocs" != "4" ]]; then
    echo "CFD_NPROCS must be 1 or 4" >&2
    exit 2
fi

work_dir="$(mktemp -d)"
cleanup() {
    if [[ "${KEEP_CFD_WORK:-0}" == "1" ]]; then
        echo "Keeping compromise CFD work directory: $work_dir"
    else
        rm -rf -- "$work_dir"
    fi
}
trap cleanup EXIT

cd "$project_dir"
set +u
source "$foam_bashrc"
set -u
microgel-cfd-compromise-generate --output "$work_dir/case" --end-time 2.0 >/dev/null
blockMesh -case "$work_dir/case" >"$work_dir/blockMesh.log"
checkMesh -case "$work_dir/case" -allGeometry -allTopology >"$work_dir/checkMesh.log"
grep -q "Mesh OK" "$work_dir/checkMesh.log"
if [[ "$nprocs" == "4" ]]; then
    decomposePar -case "$work_dir/case" >"$work_dir/decomposePar.log"
    mpirun --oversubscribe -np 4 foamRun -parallel \
        -case "$work_dir/case" >"$work_dir/case/log.foamRun"
else
    foamRun -case "$work_dir/case" >"$work_dir/case/log.foamRun"
fi
grep -q '^End$' "$work_dir/case/log.foamRun"
microgel-cfd-compromise-analyze --case "$work_dir/case" --output results
