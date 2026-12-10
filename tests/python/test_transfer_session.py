"""Record or replay the original radtrans_integrate module's writable state."""
from pathlib import Path
import sys

import numpy as np
from radtrans_integrate import radtrans_integrate as rt


def samples():
    n = 9
    x = np.linspace(3., 1., n)
    z = np.linspace(0., 1., n)
    emission = np.column_stack([1.+.2*z, .13+.03*z, -.04+.02*z, .025+.015*z])
    emission[[0, -1]] = 0.
    k = np.column_stack([.32+.1*z, .022+.02*z, .013-.01*z, .018+.01*z,
                         .042+.01*z, .032-.03*z, .012+.02*z])
    tau = np.r_[0., np.cumsum((k[1:, 0]+k[:-1, 0])*.125)]
    rt.init_radtrans_integrate_data(0, 1, n, n)
    try:
        yield "f2py_defaults", np.array([rt.MAX_TAU, rt.hmax, rt.oatol, rt.ortol, rt.thin, rt.maxsteps])
    finally:
        rt.del_radtrans_integrate_data()
    for neq in (1, 4):
        for mode in range(4):
            prefix = f"{neq}_{mode}"
            rt.init_radtrans_integrate_data(mode, neq, n, n, .51, .055, 1e-10, 1e-7, .09, 10000)
            try:
                depth = np.array(n, dtype=np.int32)
                j = emission[:, :neq]
                op = k[:, :1+neq*(neq-1)//2]
                rt.integrate(x, j, op, tau, depth)
                yield prefix+"_end", np.array([depth, rt.nptsout, rt.IS_LINEAR_STOKES])
                for field in ("s", "s0", "ss", "tau", "intensity"):
                    yield prefix+"_"+field, getattr(rt, field).copy()
                if mode in (0, 3):
                    yield prefix+"_stats", rt.stats.copy()
                    yield prefix+"_lindx", rt.lindx.copy()
                    if mode == 3 and neq == 4:
                        # The original leaves points outside the integrated ray uninitialized.
                        for field in ("stokesq", "stokesu", "stokesv"):
                            yield prefix+"_"+field, getattr(rt, field)[1:int(depth)].copy()
                    lam = 1.41
                    jj, kk = rt.radtrans_aux(neq, lam)
                    yield prefix+"_aux", np.r_[rt.lindx, jj, kk]
                    y = np.array([.5, .2, -.7, .8])[:neq]
                    suffix = "_npol" if neq == 1 else "_sph" if mode == 3 else ""
                    yield prefix+"_rhs", getattr(rt, "radtrans_lsoda_calc_rhs"+suffix)(lam, y)
                    yield prefix+"_jac", getattr(rt, "radtrans_lsoda_calc_jac"+suffix)(lam, y, 0, 0, neq)
                    # The stand-alone driver can run again after callers edit the module arrays.
                    rt.s[:] = x
                    rt.MAX_TAU = 4.
                    rt.jj[:, 0] *= 1.5
                    rt.radtrans_integrate_lsoda()
                    yield prefix+"_rerun", rt.intensity.copy()
                elif mode == 1 and neq == 4:
                    for field in ("PP", "QQ", "imm"):
                        yield prefix+"_"+field, getattr(rt, field).copy()
                    # Upstream writes only n-1 intervals into a caller-provided output.
                    p, q, inv = [np.full_like(getattr(rt, name), -7., order="F")
                                 for name in ("PP", "QQ", "imm")]
                    rt.radtrans_integrate_delo(x, tau, j, op[:, :4], op[:, 4:], p, q, inv)
                    yield prefix+"_delo_tail", np.r_[p[-1], q[-1].ravel(), inv[-1].ravel()]
                elif mode == 2 and neq == 4:
                    rt.radtrans_integrate_formal(x, 2*j, op[:, :4], op[:, 4:])
                    yield prefix+"_direct", rt.intensity.copy()
                elif neq == 1:
                    rt.radtrans_integrate_quadrature(x, 2*j[:, 0], op[:, 0])
                    yield prefix+"_direct", rt.intensity.copy()
            finally:
                rt.del_radtrans_integrate_data()
            assert rt.intensity is None and rt.jj is None


def check_transfer_session(root):
    with (root / "reference/fixtures/fortran/python_transfer_session.txt").open() as f:
        for name, value in samples():
            assert f.readline().strip() == name
            expected = np.fromstring(f.readline(), sep=" ").reshape(value.shape)
            if name == "4_3_stats":
                # Adaptive spherical coordinates amplify libm differences near the pole.
                # The method and Jacobian count agree; the internal mesh can differ.
                np.testing.assert_array_equal(value[1:3], expected[1:3])
                np.testing.assert_allclose(value[[0, 3]], expected[[0, 3]], rtol=.05)
            elif name == "4_3_lindx":
                # The internal final RHS evaluation lands on either side of a grid knot.
                # The subsequent radtrans_aux check uses a prescribed lambda and exact index.
                assert int(value) in (int(expected) - 1, int(expected))
            elif name.startswith("4_3_") and name[4:] in ("intensity", "stokesq", "stokesu", "stokesv", "rerun"):
                np.testing.assert_allclose(value, expected, atol=1e-8, rtol=3e-6, err_msg=name)
            else:
                np.testing.assert_allclose(value, expected, atol=3e-10, rtol=1e-7, err_msg=name)
        assert not f.read().strip()


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--record":
        with Path(sys.argv[2]).open("w") as f:
            for name, value in samples():
                print(name, file=f)
                print(" ".join(format(v, ".17e") for v in value.ravel()), file=f)
    else:
        check_transfer_session(Path(__file__).resolve().parents[2])
