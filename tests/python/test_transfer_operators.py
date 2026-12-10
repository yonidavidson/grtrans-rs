"""Compare the single-interval and differential transfer operators to f2py."""
from pathlib import Path
import sys
import numpy as np
from radtrans_integrate import radtrans_integrate as rt


def sample():
    a = np.array([[0.82, 0.16, -0.07, 0.02], [0.75, 0.13, -0.09, 0.03]])
    rho = np.array([[0.04, -0.12, 0.2], [0.02, -0.14, 0.23]])
    identity = np.eye(4)
    k = rt.opacity_matrix(a, rho)
    yield "opacity", k
    for name, m in zip(["O", "M1", "M2", "M3", "M4"], rt.calc_O(a[0], rho[0], 1.3, identity)):
        yield name, m
    j = np.array([1.5, -0.06, 0.02, 0.03])
    j1 = np.array([2.2, 0.11, -0.03, 0.05])
    y = np.array([0.9, 0.08, 0.3, 1.1])
    for label, dx in [("thin", 0.004), ("thick", 0.62)]:
        d = dx * a[0, 0]
        if label == "thin":
            m, inverse = rt.invert_delo_matrix_thin_single(dx, k[0], a[0, 0], d, identity)
            src = rt.calc_delo_P_thin_single(inverse, dx, j, j1, a[0, 0], a[1, 0])
            prop = rt.calc_delo_Q_thin_single(inverse, dx, a[0, 0], a[1, 0], k[1], identity)
        else:
            e = np.exp(-d)
            f, g = 1 - e, (1 - (1 + d) * e) / d
            m, inverse = rt.invert_delo_matrix_single(f, g, k[0]/a[0, 0]-identity, identity)
            src = rt.calc_delo_P_single(inverse, f, g, j/a[0, 0], j1/a[1, 0])
            prop = rt.calc_delo_Q_single(inverse, e, f, g, k[1]/a[1, 0]-identity, identity)
        for field, value in [("matrix", m), ("inverse", inverse), ("source", src), ("prop", prop)]:
            yield f"{label}_{field}", value
        yield "inverse_direct", rt.imatrix_4_single(m)
    coeff = np.r_[a[0], rho[0]]
    yield "rhs", rt.radtrans_rhs_form(j, coeff, y)
    yield "scalar_rhs", rt.radtrans_rhs_form_npol(j[:1], coeff[:1], y[:1])
    yield "spherical_rhs", rt.radtrans_rhs_form_sph(j, coeff, y)
    yield "jac", rt.radtrans_jac_form(j, coeff, 4)
    yield "scalar_jac", rt.radtrans_jac_form_npol(j[:1], coeff[:1], 1)
    yield "spherical_jac", rt.radtrans_jac_form_sph(j, coeff, y, 4)
    yield "old_spherical_jac", rt.radtrans_jac_form_sph_old(j, coeff, y, 4)


def check_transfer_operators(root):
    path = root / "reference/fixtures/fortran/python_transfer_operators.txt"
    with path.open() as f:
        for name, value in sample():
            assert f.readline().strip() == name
            expected = np.fromstring(f.readline(), sep=" ").reshape(value.shape)
            assert value.flags.f_contiguous and value.dtype == np.float64
            np.testing.assert_allclose(value, expected, atol=1e-13, rtol=1e-13, err_msg=name)
        assert not f.read().strip()


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--record":
        with Path(sys.argv[2]).open("w") as f:
            for name, array in sample():
                print(name, file=f)
                print(" ".join(f"{x:.17e}" for x in array.ravel()), file=f)
    else:
        check_transfer_operators(Path(__file__).resolve().parents[2])
