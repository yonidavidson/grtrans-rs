"""The original f2py SARIAF module state and sampling interface."""
import numpy as np
from grtrans_python._native import _sariaf_vals
from grtrans_python._vectors import vector


class _FluidModel:
    def __init__(self):
        for name in ("n0", "t0", "nnth0", "pnth", "beta", "bl06"):
            dtype = np.int32 if name == "bl06" else np.float32
            setattr(self, "riaf_" + name, np.array(0, dtype=dtype))

    def __setattr__(self, name, value):
        # f2py exposes mutable zero-dimensional arrays for module variables.
        if name in self.__dict__:
            self.__dict__[name][...] = value
        else:
            super().__setattr__(name, value)

    def init_sariaf(self, n0=0, t0=0, nnth0=0, pnth=0, beta=0, bl06=0):
        # The generated f2py wrapper passes zero for each omitted optional argument.
        self.riaf_n0, self.riaf_t0, self.riaf_nnth0 = n0, t0, nnth0
        self.riaf_pnth, self.riaf_beta, self.riaf_bl06 = pnth, beta, bl06

    def sariaf_vals(self, a, mu, riaf_u):
        values = _sariaf_vals(a, vector(mu, np.float32), vector(riaf_u, np.float32),
                              self.riaf_n0.item(), self.riaf_t0.item(), self.riaf_nnth0.item(),
                              self.riaf_pnth.item(), self.riaf_beta.item(), self.riaf_bl06.item())
        return (*values, self.riaf_bl06.item())

    def del_sariaf(self):
        """This upstream routine has no allocated resources to release."""


fluid_model_sariaf = _FluidModel()
