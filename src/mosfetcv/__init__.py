"""mosfetcv: voltage-dependent MOSFET capacitance from first principles.

Modules
-------
constants   SI constants, Si/SiO2 parameters, unit helpers
analytical  Phase 1 - depletion-approximation MOS, pn junction, DMOS models
poisson1d   Phase 2 - nonlinear 1D Poisson solver, LF/HF C-V
extraction  Phases 3-4 - C-V doping profiling, datasheet decomposition, fitting
plotting    shared figure style (IEEE single-column size)
"""
__version__ = "0.1.0"
