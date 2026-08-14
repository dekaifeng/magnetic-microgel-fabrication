"""Generate parameterized OpenFOAM 14 T-junction VOF cases."""

from __future__ import annotations

import argparse
import json
import math
from dataclasses import asdict, dataclass
from pathlib import Path

from .droplet import microlitres_per_hour


@dataclass(frozen=True)
class CfdCaseSpec:
    channel_width_m: float = 100.0e-6
    channel_depth_m: float = 80.0e-6
    upstream_length_m: float = 1.0e-4
    downstream_length_m: float = 3.0e-4
    branch_length_m: float = 0.5e-4
    dispersed_flow_m3_s: float = microlitres_per_hour(10.0)
    continuous_flow_m3_s: float = microlitres_per_hour(80.0)
    dispersed_density_kg_m3: float = 1000.0
    continuous_density_kg_m3: float = 850.0
    dispersed_dynamic_viscosity_pa_s: float = 0.010
    continuous_dynamic_viscosity_pa_s: float = 0.005
    interfacial_tension_n_m: float = 0.020
    cells_across_channel: int = 20
    end_time_s: float = 2.0

    def __post_init__(self) -> None:
        positive = {
            name: value
            for name, value in asdict(self).items()
            if name != "cells_across_channel"
        }
        if any(float(value) <= 0.0 for value in positive.values()):
            raise ValueError("all physical values must be positive")
        if self.cells_across_channel < 8:
            raise ValueError("cells_across_channel must be at least 8")
        cell_size = self.channel_width_m / self.cells_across_channel
        for length in (
            self.upstream_length_m,
            self.downstream_length_m,
            self.branch_length_m,
        ):
            divisions = length / cell_size
            if not math.isclose(divisions, round(divisions), abs_tol=1.0e-9):
                raise ValueError("channel lengths must be integer multiples of cell size")

    @property
    def continuous_velocity_m_s(self) -> float:
        return self.continuous_flow_m3_s / (
            self.channel_width_m * self.channel_depth_m
        )

    @property
    def dispersed_velocity_m_s(self) -> float:
        return self.dispersed_flow_m3_s / (
            self.channel_width_m * self.channel_depth_m
        )

    @property
    def cell_size_m(self) -> float:
        return self.channel_width_m / self.cells_across_channel

    @property
    def total_cells(self) -> int:
        nx_up = round(self.upstream_length_m / self.cell_size_m)
        nx_down = round(self.downstream_length_m / self.cell_size_m)
        ny_branch = round(self.branch_length_m / self.cell_size_m)
        n = self.cells_across_channel
        return (nx_up + n + nx_down) * n + n * ny_branch


def _foam_header(object_name: str, object_class: str, location: str) -> str:
    return f"""/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | Generated for OpenFOAM 14
    \\\\  /    A nd           | https://openfoam.org
     \\\\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
FoamFile
{{
    format      ascii;
    class       {object_class};
    location    "{location}";
    object      {object_name};
}}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

"""


def _render_block_mesh(spec: CfdCaseSpec) -> str:
    w = spec.channel_width_m
    x0 = 0.0
    x1 = spec.upstream_length_m
    x2 = x1 + w
    x3 = x2 + spec.downstream_length_m
    y0 = -w / 2.0
    y1 = w / 2.0
    y2 = y1 + spec.branch_length_m
    z0 = 0.0
    z1 = spec.channel_depth_m
    values = (
        (x0, y0, z0),
        (x1, y0, z0),
        (x2, y0, z0),
        (x3, y0, z0),
        (x0, y1, z0),
        (x1, y1, z0),
        (x2, y1, z0),
        (x3, y1, z0),
        (x1, y2, z0),
        (x2, y2, z0),
        (x0, y0, z1),
        (x1, y0, z1),
        (x2, y0, z1),
        (x3, y0, z1),
        (x0, y1, z1),
        (x1, y1, z1),
        (x2, y1, z1),
        (x3, y1, z1),
        (x1, y2, z1),
        (x2, y2, z1),
    )
    vertices = "\n".join(f"    ({x:.12g} {y:.12g} {z:.12g})" for x, y, z in values)
    nx_up = round(spec.upstream_length_m / spec.cell_size_m)
    nx_down = round(spec.downstream_length_m / spec.cell_size_m)
    ny_branch = round(spec.branch_length_m / spec.cell_size_m)
    n = spec.cells_across_channel
    return _foam_header("blockMeshDict", "dictionary", "system") + f"""scale 1;

vertices
(
{vertices}
);

blocks
(
    hex (0 1 5 4 10 11 15 14) ({nx_up} {n} 1) simpleGrading (1 1 1)
    hex (1 2 6 5 11 12 16 15) ({n} {n} 1) simpleGrading (1 1 1)
    hex (2 3 7 6 12 13 17 16) ({nx_down} {n} 1) simpleGrading (1 1 1)
    hex (5 6 9 8 15 16 19 18) ({n} {ny_branch} 1) simpleGrading (1 1 1)
);

defaultPatch
{{
    name frontAndBack;
    type empty;
}}

boundary
(
    continuousInlet
    {{
        type patch;
        faces ((0 10 14 4));
    }}
    dispersedInlet
    {{
        type patch;
        faces ((8 18 19 9));
    }}
    outlet
    {{
        type patch;
        faces ((3 7 17 13));
    }}
    walls
    {{
        type wall;
        faces
        (
            (0 1 11 10)
            (1 2 12 11)
            (2 3 13 12)
            (4 14 15 5)
            (6 16 17 7)
            (5 15 18 8)
            (6 9 19 16)
        );
    }}
);
"""


def _render_u(spec: CfdCaseSpec) -> str:
    uc = spec.continuous_velocity_m_s
    ud = spec.dispersed_velocity_m_s
    return _foam_header("U", "volVectorField", "0") + f"""dimensions      [velocity];
internalField   uniform ({uc:.12g} 0 0);

boundaryField
{{
    #includeEtc "caseDicts/setConstraintTypes"
    continuousInlet {{ type fixedValue; value uniform ({uc:.12g} 0 0); }}
    dispersedInlet  {{ type fixedValue; value uniform (0 {-ud:.12g} 0); }}
    outlet          {{ type pressureInletOutletVelocity; value uniform (0 0 0); }}
    walls           {{ type noSlip; }}
}}
"""


def _render_alpha() -> str:
    return _foam_header("alpha.dispersed", "volScalarField", "0") + """dimensions      [];
internalField   uniform 0;

boundaryField
{
    #includeEtc "caseDicts/setConstraintTypes"
    continuousInlet { type fixedValue; value uniform 0; }
    dispersedInlet  { type fixedValue; value uniform 1; }
    outlet          { type inletOutlet; inletValue uniform 0; value uniform 0; }
    walls
    {
        type contactAngle;
        theta0 180;
        limit gradient;
        value uniform 0;
    }
}
"""


def _render_pressure() -> str:
    return _foam_header("p_rgh", "volScalarField", "0") + """dimensions      [pressure];
internalField   uniform 0;

boundaryField
{
    #includeEtc "caseDicts/setConstraintTypes"
    continuousInlet { type fixedFluxPressure; value uniform 0; }
    dispersedInlet  { type fixedFluxPressure; value uniform 0; }
    outlet          { type prghTotalPressure; p0 uniform 0; value uniform 0; }
    walls           { type fixedFluxPressure; value uniform 0; }
}
"""


def _render_physical_properties(name: str, density: float, viscosity: float) -> str:
    kinematic = viscosity / density
    header = _foam_header(f"physicalProperties.{name}", "dictionary", "constant")
    return header + f"""viscosityModel  constant;
nu              {kinematic:.12g};
rho             {density:.12g};
"""


def _render_control(spec: CfdCaseSpec) -> str:
    probe_x = spec.upstream_length_m + spec.channel_width_m + 0.6 * spec.downstream_length_m
    probe_z = spec.channel_depth_m / 2.0
    header = _foam_header("controlDict", "dictionary", "system")
    return header + f"""solver          incompressibleVoF;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         {spec.end_time_s:.12g};
deltaT          1e-6;
writeControl    adjustableRunTime;
writeInterval   0.05;
purgeWrite      4;
writeFormat     ascii;
writePrecision  8;
writeCompression off;
timeFormat      general;
timePrecision   8;
runTimeModifiable false;
adjustTimeStep  yes;
maxCo           0.25;
maxAlphaCo      0.25;
maxDeltaT       0.0002;

functions
{{
    outletProbe
    {{
        libs            ("libsampling.so");
        type            probes;
        name            outletProbe;
        writeControl    timeStep;
        writeInterval   1;
        fields          (alpha.dispersed);
        probeLocations  (({probe_x:.12g} 0 {probe_z:.12g}));
    }}
}}
"""


FV_SCHEMES = _foam_header("fvSchemes", "dictionary", "system") + """ddtSchemes
{
    default Euler;
}
gradSchemes
{
    default Gauss linear;
}
divSchemes
{
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
    div(rhoPhi,U) Gauss linearUpwind grad(U);
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes
{
    default Gauss linear uncorrected;
}
interpolationSchemes
{
    default linear;
}
snGradSchemes
{
    default uncorrected;
}
"""


FV_SOLUTION = _foam_header("fvSolution", "dictionary", "system") + """solvers
{
    "alpha.dispersed.*"
    {
        nCorrectors 2;
        nSubCycles 1;
        MULESCorr yes;
        MULES { nIter 10; tolerance 1e-2; }
        solver smoothSolver;
        smoother symGaussSeidel;
        tolerance 1e-8;
        relTol 0;
    }
    "pcorr.*"
    {
        solver PCG;
        preconditioner DIC;
        tolerance 1e-5;
        relTol 0;
    }
    p_rgh
    {
        solver GAMG;
        tolerance 1e-8;
        relTol 0.01;
        smoother DIC;
    }
    p_rghFinal
    {
        solver PCG;
        preconditioner
        {
            preconditioner GAMG;
            tolerance 2e-9;
            relTol 0;
            nVcycles 2;
            smoother DICGaussSeidel;
            nPreSweeps 2;
        }
        tolerance 2e-9;
        relTol 0;
        maxIter 20;
    }
    U
    {
        solver smoothSolver;
        smoother GaussSeidel;
        tolerance 1e-6;
        relTol 0;
        minIter 1;
    }
}
PIMPLE
{
    momentumPredictor no;
    nOuterCorrectors 1;
    nCorrectors 3;
    nNonOrthogonalCorrectors 0;
}
relaxationFactors
{
    equations { ".*" 1; }
}
"""


DECOMPOSE_PAR_HEADER = _foam_header("decomposeParDict", "dictionary", "system")
DECOMPOSE_PAR = DECOMPOSE_PAR_HEADER + """numberOfSubdomains 4;
method scotch;
"""


def generate_case(case_dir: Path, spec: CfdCaseSpec) -> dict[str, object]:
    for directory in (case_dir / "0", case_dir / "constant", case_dir / "system"):
        directory.mkdir(parents=True, exist_ok=True)
    files = {
        case_dir / "0" / "U": _render_u(spec),
        case_dir / "0" / "alpha.dispersed": _render_alpha(),
        case_dir / "0" / "p_rgh": _render_pressure(),
        case_dir / "constant" / "g": _foam_header(
            "g", "uniformDimensionedVectorField", "constant"
        )
        + "dimensions [acceleration];\nvalue (0 0 0);\n",
        case_dir / "constant" / "momentumTransport": _foam_header(
            "momentumTransport", "dictionary", "constant"
        )
        + "simulationType laminar;\n",
        case_dir / "constant" / "phaseProperties": _foam_header(
            "phaseProperties", "dictionary", "constant"
        )
        + f"phases (dispersed continuous);\nsigma {spec.interfacial_tension_n_m:.12g};\n",
        case_dir / "constant" / "physicalProperties.dispersed": (
            _render_physical_properties(
                "dispersed",
                spec.dispersed_density_kg_m3,
                spec.dispersed_dynamic_viscosity_pa_s,
            )
        ),
        case_dir / "constant" / "physicalProperties.continuous": (
            _render_physical_properties(
                "continuous",
                spec.continuous_density_kg_m3,
                spec.continuous_dynamic_viscosity_pa_s,
            )
        ),
        case_dir / "system" / "blockMeshDict": _render_block_mesh(spec),
        case_dir / "system" / "controlDict": _render_control(spec),
        case_dir / "system" / "decomposeParDict": DECOMPOSE_PAR,
        case_dir / "system" / "fvSchemes": FV_SCHEMES,
        case_dir / "system" / "fvSolution": FV_SOLUTION,
    }
    for path, content in files.items():
        path.write_text(content, encoding="utf-8", newline="\n")
    metadata: dict[str, object] = {
        "openfoam_version": 14,
        "solver": "incompressibleVoF",
        "specification": asdict(spec),
        "derived": {
            "cell_size_m": spec.cell_size_m,
            "total_cells": spec.total_cells,
            "continuous_velocity_m_s": spec.continuous_velocity_m_s,
            "dispersed_velocity_m_s": spec.dispersed_velocity_m_s,
        },
    }
    (case_dir / "metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
    )
    return metadata


def generate_study(root: Path, end_time_s: float = 2.0) -> dict[str, object]:
    levels = {"coarse": 12, "medium": 20, "fine": 28}
    cases: dict[str, object] = {}
    for name, cells in levels.items():
        spec = CfdCaseSpec(cells_across_channel=cells, end_time_s=end_time_s)
        cases[name] = generate_case(root / name, spec)
    manifest = {"mesh_levels": cases}
    root.mkdir(parents=True, exist_ok=True)
    (root / "manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("cfd/cases"))
    parser.add_argument("--end-time", type=float, default=2.0)
    args = parser.parse_args()
    manifest = generate_study(args.output, args.end_time)
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
