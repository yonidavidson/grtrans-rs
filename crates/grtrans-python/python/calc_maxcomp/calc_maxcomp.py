"""Polarized transfer coefficients for a weighted Maxwellian distribution."""
from grtrans_python._native import _maxwell
from grtrans_python._vectors import vector

def calc_maxcomp_subroutine(nu, ncgs, bcgs, tcgs, incang, maxjutt_args):
    return _maxwell(True, *(vector(v) for v in (nu, ncgs, bcgs, tcgs, incang, maxjutt_args)))
