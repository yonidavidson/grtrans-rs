"""Array conversion shared by the original rank-one f2py interfaces."""
import numpy as np

def vector(value, dtype=np.float64):
    return np.asarray(value, dtype=dtype).ravel(order="F")
