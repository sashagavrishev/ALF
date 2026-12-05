#!/usr/bin/env python3
"""Check operators.h5 against what the stock Hamiltonians set up.

Usage: check_operator_dump.py <case> <operators.h5>, case one of
plain_vanilla, plain_vanilla_adiabatic, hubbard_projector.

The expectations are written down independently of ALF's code: the hopping
of a periodic L x L square lattice, whose spectrum is -2t(cos kx + cos ky),
and the Hubbard vertex couplings. Site order is not assumed anywhere.
"""
import sys

import h5py
import numpy as np

L, T, U, DTAU = 4, 1.0, 4.0, 0.1
NDIM = L * L
TOL = 1e-12


def cplx(dset):
    a = np.asarray(dset)
    return a[..., 0] + 1j * a[..., 1]


def cplx_attr(obj, name):
    a = np.asarray(obj.attrs[name])
    return complex(a[0], a[1])


def torus_spectrum(mu):
    k = 2 * np.pi * np.arange(L) / L
    return np.sort((-2 * T * (np.cos(k)[:, None] + np.cos(k)[None, :]) - mu).ravel())


def embedded(op):
    """The operator as an Ndim x Ndim matrix, via its index list P (1-based)."""
    p = np.asarray(op["P"]) - 1
    m = np.zeros((NDIM, NDIM), complex)
    m[np.ix_(p, p)] = cplx(op["O"])
    return m


def check(cond, message):
    if not cond:
        raise AssertionError(message)


def check_root(f, n_fl, n_sun, projector):
    a = f.attrs
    check(a["format_version"] == 1, f"format_version {a['format_version']}")
    check((a["Ndim"], a["N_FL"], a["N_SUN"]) == (NDIM, n_fl, n_sun),
          f"Ndim, N_FL, N_SUN = {a['Ndim']}, {a['N_FL']}, {a['N_SUN']}")
    check(a["Projector"] == projector, f"Projector {a['Projector']}")
    for name in ("Op_T", "Op_V"):
        check(sorted(f[name].keys(), key=int) == [str(nf) for nf in range(1, n_fl + 1)],
              f"{name} flavours {list(f[name].keys())}")


def check_hopping(ops, mu):
    """Hermitian type-0 operators whose sum, each weighted by its share
    g / (-dtau) of the time step, is the torus hopping with -mu on the diagonal."""
    for op in ops:
        o = cplx(op["O"])
        check(op.attrs["Type"] == 0, f"Op_T type {op.attrs['Type']}")
        check(o.shape == (op.attrs["N"],) * 2, f"Op_T O shape {o.shape}")
        check(np.allclose(o, o.conj().T, atol=TOL), "Op_T O not hermitian")
    h = sum(embedded(op) * cplx_attr(op, "g") / -DTAU for op in ops)
    check(np.allclose(np.diag(h), -mu, atol=TOL), "Op_T diagonal is not -mu")
    off = h - np.diag(np.diag(h))
    check(np.allclose(off[np.abs(off) > TOL], -T, atol=TOL), "Op_T bonds are not -t")
    check(np.all(np.sum(np.abs(off) > TOL, axis=1) == 4), "Op_T is not 4-coordinated")
    check(np.allclose(np.linalg.eigvalsh(h), torus_spectrum(mu), atol=1e-10),
          "Op_T spectrum is not the L x L torus")


def adiabatic_ramp(ltrot, thtrot):
    """Hubbard_Plain_Vanilla's g_t for flavour 1: U ramped linearly over Thtrot slices at both ends."""
    u = np.full(ltrot, U)
    ramp = U * np.arange(1, thtrot + 1) / thtrot
    u[:thtrot], u[ltrot - thtrot:] = ramp, ramp[::-1]
    return np.sqrt(DTAU * u / 2)


def check_hubbard_vertices(f, n_ops, adiabatic=False):
    """One rank-1 type-2 vertex per site and flavour, coupling +-sqrt(dtau U / 2),
    or with adiabatic switching the same through g_t."""
    for nf in (1, 2):
        grp = f["Op_V"][str(nf)]
        check(len(grp) == n_ops and f["Op_V"].attrs["N_op"] == n_ops, f"Op_V count {len(grp)}")
        sites = []
        for n in range(1, n_ops + 1):
            op = grp[str(n)]
            check(op.attrs["N"] == 1 and op.attrs["Type"] == 2,
                  f"Op_V({n},{nf}) N, Type = {op.attrs['N']}, {op.attrs['Type']}")
            check(abs(cplx(op["O"])[0, 0] - 1) < TOL, f"Op_V({n},{nf}) O")
            g = cplx_attr(op, "g")
            if adiabatic:
                ramp = adiabatic_ramp(f.attrs["Ltrot"], f.attrs["Thtrot"])
                g_t = cplx(op["g_t"])
                check(g_t.shape == ramp.shape, f"Op_V({n},{nf}) g_t shape {g_t.shape}")
                check(np.allclose(g_t, (3 - 2 * nf) * ramp, atol=TOL), f"Op_V({n},{nf}) g_t")
            else:
                check("g_t" not in op, f"Op_V({n},{nf}) has g_t")
                check(abs(abs(g) - np.sqrt(DTAU * U / 2)) < TOL, f"Op_V({n},{nf}) |g| = {abs(g)}")
            check(abs(cplx_attr(op, "alpha") + 0.5) < TOL, f"Op_V({n},{nf}) alpha")
            sites.append(int(op["P"][0]))
            if nf == 2 and not adiabatic:
                g1 = cplx_attr(f["Op_V"]["1"][str(n)], "g")
                check(abs(g + g1) < TOL, f"Op_V({n}) flavours do not have opposite g")
        check(sorted(sites) == list(range(1, NDIM + 1)), f"Op_V sites, flavour {nf}")


def plain_vanilla(f):
    check_root(f, 2, 1, 0)
    for nf in (1, 2):
        grp = f["Op_T"][str(nf)]
        check(f["Op_T"].attrs["N_op"] == 1 and len(grp) == 1, "Op_T count")
        op = grp["1"]
        check(op.attrs["N"] == NDIM, f"Op_T N {op.attrs['N']}")
        check(abs(cplx_attr(op, "g") + DTAU) < TOL, f"Op_T g {cplx_attr(op, 'g')}")
        check(sorted(np.asarray(op["P"])) == list(range(1, NDIM + 1)), "Op_T P")
        check_hopping([op], 0.3)
    check_hubbard_vertices(f, NDIM)
    check("WF_L" not in f and "WF_R" not in f, "trial wave functions at finite T")


def hubbard_projector(f):
    check_root(f, 2, 1, 1)
    for nf in (1, 2):
        grp = f["Op_T"][str(nf)]
        ops = [grp[str(n)] for n in range(1, f["Op_T"].attrs["N_op"] + 1)]
        check(all(op.attrs["N"] == 2 for op in ops), "checkerboard Op_T are not bonds")
        check_hopping(ops, 0.0)
    check_hubbard_vertices(f, NDIM)
    check_trial(f)


def plain_vanilla_adiabatic(f):
    check_root(f, 2, 1, 1)
    check(f.attrs["Thtrot"] == 5 and f.attrs["Ltrot"] == 12, "Ltrot, Thtrot")
    for nf in (1, 2):
        check_hopping([f["Op_T"][str(nf)]["1"]], 0.0)
    check_hubbard_vertices(f, NDIM, adiabatic=True)
    check_trial(f)


def check_trial(f):
    """N_part = Ndim/2 orthonormal columns per flavour, normalised against WF_R."""
    for nf in (1, 2):
        wl, wr = cplx(f["WF_L"][str(nf)]["P"]), cplx(f["WF_R"][str(nf)]["P"])
        check(wl.shape == wr.shape == (NDIM, NDIM // 2), f"WF shape {wl.shape}")
        check(np.allclose(wl.conj().T @ wl, np.eye(NDIM // 2), atol=1e-10),
              "WF_L columns not orthonormal")
        check(abs(np.linalg.det(wl.conj().T @ wr) - 1) < 1e-8, "WF_L^dag WF_R not normalised")
        check(f["WF_L"][str(nf)].attrs["Degen"] > 0, "WF_L Degen")


if __name__ == "__main__":
    case, path = sys.argv[1], sys.argv[2]
    with h5py.File(path, "r") as f:
        cases = {
            "plain_vanilla": plain_vanilla,
            "plain_vanilla_adiabatic": plain_vanilla_adiabatic,
            "hubbard_projector": hubbard_projector,
        }
        cases[case](f)
    print(f"PASS: {case}: operator dump content")
