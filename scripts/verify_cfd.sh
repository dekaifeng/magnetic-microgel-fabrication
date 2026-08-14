#!/usr/bin/env bash
set -euo pipefail

project_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
foam_bashrc="${FOAM_BASHRC:-/opt/openfoam14/etc/bashrc}"
nprocs="${CFD_NPROCS:-1}"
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
        echo "Keeping CFD work directory: $work_dir"
    else
        rm -rf -- "$work_dir"
    fi
}
trap cleanup EXIT

cd "$project_dir"
set +u
source "$foam_bashrc"
set -u
microgel-cfd-generate --output "$work_dir/cases" --end-time 2.0 >/dev/null

for mesh in coarse medium fine; do
    blockMesh -case "$work_dir/cases/$mesh" >"$work_dir/$mesh-blockMesh.log"
    checkMesh -case "$work_dir/cases/$mesh" -allGeometry -allTopology \
        >"$work_dir/$mesh-checkMesh.log"
    grep -q "Mesh OK" "$work_dir/$mesh-checkMesh.log"
    if [[ "$nprocs" == "4" ]]; then
        decomposePar -case "$work_dir/cases/$mesh" \
            >"$work_dir/$mesh-decomposePar.log"
        mpirun --oversubscribe -np 4 foamRun -parallel \
            -case "$work_dir/cases/$mesh" >"$work_dir/cases/$mesh/log.foamRun"
        reconstructPar -case "$work_dir/cases/$mesh" -latestTime \
            >"$work_dir/$mesh-reconstructPar.log"
    else
        foamRun -case "$work_dir/cases/$mesh" >"$work_dir/cases/$mesh/log.foamRun"
    fi
    grep -q '^End$' "$work_dir/cases/$mesh/log.foamRun"
done

microgel-cfd-analyze --cases "$work_dir/cases" --output results

foamToVTK -ascii -case "$work_dir/cases/medium" -time 1.9 \
    -fields '(alpha.dispersed)' >/dev/null
vtk_file="$(find "$work_dir/cases/medium/VTK" -maxdepth 1 -type f -name '*.vtk')"
microgel-cfd-snapshot "$vtk_file" results/cfd_interface_medium.png \
    --title "Medium mesh VOF interface at t = 1.90 s"
