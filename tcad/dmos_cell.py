"""Phase 5 skeleton: 2D planar DMOS half-cell in DEVSIM [sanchez2022].

Structure follows the planar vertical DMOS cell in [baliga2019]; the 2D
C_gd behaviour to reproduce is described in [shenai1991].

This is a structured TODO, not working code - fill it in once a stock DEVSIM
example runs on your machine (see tcad/README.md). Keep geometry and doping
as parameters so the Phase 4 fit can seed them.
"""
from dataclasses import dataclass


@dataclass
class CellGeometry:
    """All lengths in um (DEVSIM examples conventionally use cm - convert once, here)."""
    half_pitch: float = 5.0        # cell half-width
    drift_thickness: float = 4.0   # n- epi above the n+ substrate
    body_depth: float = 1.5        # p-body junction depth
    body_width: float = 2.5        # p-body lateral extent from the cell edge
    source_width: float = 1.0      # n+ source lateral extent
    t_ox: float = 0.05             # gate oxide
    gate_overlap: float = 2.5      # gate extent over the drift (JFET) region


@dataclass
class CellDoping:
    """cm^-3, DEVSIM convention."""
    N_drift: float = 5e15
    N_body_peak: float = 1e17
    N_source: float = 1e20
    N_substrate: float = 1e19


def build_mesh(geom: CellGeometry):
    """TODO: write a gmsh .geo (or use devsim's 2D mesher) with refinement at
    the Si/SiO2 interface and along the body-drift junction; load with
    devsim.create_gmsh_mesh and add regions: oxide, silicon; contacts:
    gate, source (incl. body tie), drain."""
    raise NotImplementedError


def set_doping(device, doping: CellDoping):
    """TODO: node models for NetDoping with Gaussian/erfc body and source
    profiles (devsim.node_model)."""
    raise NotImplementedError


def solve_equilibrium(device):
    """TODO: Poisson-only solve first (potential), then add electron/hole
    continuity (drift-diffusion) - same order as the DEVSIM examples."""
    raise NotImplementedError


def capacitance_sweep(device, vds_values, freq=1e6):
    """TODO: for each V_DS, ramp the drain contact bias in small steps,
    then run devsim.solve(type='ac', frequency=freq) with the AC source on
    gate (-> C_iss, C_rss) and on drain (-> C_oss). Return a dict of arrays
    per unit width; scale by gate periphery to compare with the datasheet."""
    raise NotImplementedError


if __name__ == "__main__":
    raise SystemExit("Skeleton only - see tcad/README.md")
