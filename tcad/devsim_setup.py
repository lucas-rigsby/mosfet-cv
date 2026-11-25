"""Shared DEVSIM setup for Phase 5 [sanchez2022].

DEVSIM works in cm. Its stock helpers (devsim.python_packages.simple_physics)
default to eps_r(Si) = 11.1 and n_i = 1e10 cm^-3; we override both so the
TCAD runs use exactly the same material constants as mosfetcv
(eps_r = 11.7 [sze2007], n_i = 9.65e9 cm^-3 [altermatt2003]). Otherwise the
1D cross-check against mosfetcv.poisson1d would disagree for a trivial reason.

macOS: pip install devsim. If import fails with a BLAS/LAPACK message, set
DEVSIM_MATH_LIBS (see tcad/README.md). On Linux we default it to the system
BLAS/LAPACK.
"""
import os
import sys

# The meshes here are small: multithreaded BLAS only adds contention (a 2D
# sweep took ~13 min with default threading, ~10 s single-threaded).
for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

if sys.platform.startswith("linux"):
    os.environ.setdefault("DEVSIM_MATH_LIBS", "libblas.so.3:liblapack.so.3:libopenblas.so")

import devsim  # noqa: E402
from devsim.python_packages import simple_physics as sp  # noqa: E402
from devsim.python_packages.model_create import CreateSolution  # noqa: E402

from mosfetcv.constants import Vt, eps0, ni_si, q  # noqa: E402

EPS0_CM = eps0 / 100.0          # F/cm
NI_CM = ni_si * 1e-6            # cm^-3


def set_silicon(device, region, T=300.0):
    sp.SetSiliconParameters(device, region, T)
    devsim.set_parameter(device=device, region=region, name="Permittivity", value=11.7 * EPS0_CM)
    devsim.set_parameter(device=device, region=region, name="n_i", value=NI_CM)
    devsim.set_parameter(device=device, region=region, name="n1", value=NI_CM)
    devsim.set_parameter(device=device, region=region, name="p1", value=NI_CM)
    devsim.set_parameter(device=device, region=region, name="ElectronCharge", value=q)
    devsim.set_parameter(device=device, region=region, name="V_t", value=Vt)


def set_oxide(device, region, T=300.0):
    sp.SetOxideParameters(device, region, T)
    devsim.set_parameter(device=device, region=region, name="Permittivity", value=3.9 * EPS0_CM)
    devsim.set_parameter(device=device, region=region, name="ElectronCharge", value=q)


def init_potential(device, region):
    """Start Potential at the local charge-neutral value V_t*asinh(N/2n_i)."""
    if "Potential" not in devsim.get_node_model_list(device=device, region=region):
        CreateSolution(device, region, "Potential")   # node solution + edge copies
    devsim.node_model(device=device, region=region, name="InitialPotential",
                      equation="V_t*asinh(NetDoping/(2*n_i))")
    devsim.set_node_values(device=device, region=region, name="Potential",
                           init_from="InitialPotential")


def set_bias(device, contact, value):
    devsim.set_parameter(device=device, name=sp.GetContactBiasName(contact), value=value)


def solve(max_iter=60, rel=1e-10, abs_=1e10):
    devsim.solve(type="dc", absolute_error=abs_, relative_error=rel, maximum_iterations=max_iter)


def contact_charge(device, contact):
    """Charge on a contact from the Poisson equation [C/cm^2 in 1D, C/cm in 2D]."""
    return devsim.get_contact_charge(device=device, contact=contact, equation="PotentialEquation")


def create_silicon_potential_qf(device, region, phi_n="0", phi_p="0"):
    """Poisson equation with fixed quasi-Fermi potentials (zero-current approximation).

    Same as simple_physics.CreateSiliconPotentialOnly, except carriers are
        n = n_i exp((Potential - PhiN)/V_t),  p = n_i exp((PhiP - Potential)/V_t)
    with PhiN, PhiP given as expressions (they may reference contact-bias
    parameters such as drain_bias). Valid for an off-state device with
    reverse-biased junctions: leakage current is negligible, so each carrier
    type is in equilibrium with the contact it is connected to (electrons in
    the drift region with the drain, holes in the body with the source) -
    the standard assumption behind junction and MOS C-V analysis [sze2007].
    It avoids full drift-diffusion, whose Newton iteration cycles at
    round-off level on this mesh.
    """
    from devsim.python_packages.model_create import CreateNodeModel, CreateNodeModelDerivative
    if "Potential" not in devsim.get_node_model_list(device=device, region=region):
        CreateSolution(device, region, "Potential")
    CreateNodeModel(device, region, "PhiN", phi_n)
    CreateNodeModel(device, region, "PhiP", phi_p)
    models = (
        ("IntrinsicElectrons", "n_i*exp((Potential-PhiN)/V_t)"),
        ("IntrinsicHoles", "n_i*exp((PhiP-Potential)/V_t)"),
        ("IntrinsicCharge", "kahan3(IntrinsicHoles, -IntrinsicElectrons, NetDoping)"),
        ("PotentialIntrinsicCharge", "-ElectronCharge * IntrinsicCharge"),
    )
    for name, expr in models:
        CreateNodeModel(device, region, name, expr)
        CreateNodeModelDerivative(device, region, name, expr, "Potential")
    for name, expr in (("ElectricField", "(Potential@n0-Potential@n1)*EdgeInverseLength"),
                       ("PotentialEdgeFlux", "Permittivity * ElectricField")):
        devsim.edge_model(device=device, region=region, name=name, equation=expr)
        for n in ("n0", "n1"):
            devsim.edge_model(device=device, region=region, name=f"{name}:Potential@{n}",
                              equation=f"diff({expr}, Potential@{n})")
    devsim.equation(device=device, region=region, name="PotentialEquation",
                    variable_name="Potential", node_model="PotentialIntrinsicCharge",
                    edge_model="PotentialEdgeFlux", variable_update="log_damp")
