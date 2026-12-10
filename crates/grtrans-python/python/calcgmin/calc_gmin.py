"""Thermal-to-power-law cutoff and normalization from calcgmin.f90."""
from grtrans_python._native import _calc_gmin
from grtrans_python._vectors import vector

def calc_gmin_subroutine(gmin_p, gmin_theta, gmin_etas):
    return _calc_gmin(gmin_p, vector(gmin_theta), vector(gmin_etas))
