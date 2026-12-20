#!/usr/bin/env python3
# Copyright (C) 2026 Eric C. Brown
"""Generate tests/data/ints_reference.txt with libcint (through PySCF).

Reference data only: nothing in the library links or imports libcint. The AO map between libcint and libaim is
analytic, not fitted: spherical shells are identical (both unit normalised, p ordered x,y,z, l >= 2 ordered m = -l..l);
Cartesian shells share the ordering and libaim's unit-normalised component (a,b,c) equals the libcint function times
sqrt((2l+1)!! / (4 pi (2a-1)!!(2b-1)!!(2c-1)!!)) for l >= 2 (and 1 for l = 0, 1).

Usage: python tools/gen_ints_reference.py tests/data/ints_reference.txt
       python tools/gen_ints_reference.py --scf tests/data/ints_scf_reference.txt
       python tools/gen_ints_reference.py --df tests/data/ints_df_reference.txt
"""
import math
import random
import sys

import numpy as np
import pyscf
from pyscf import gto

MAX_SAMPLES = 120


def dfact(n):
    p = 1.0
    while n > 1:
        p *= n
        n -= 2
    return p


def cart_scale(l):
    if l < 2:
        return [1.0] * (1 if l == 0 else 3)
    out = []
    for a in range(l, -1, -1):
        for b in range(l - a, -1, -1):
            c = l - a - b
            out.append(math.sqrt(dfact(2 * l + 1) / (4 * math.pi * dfact(2 * a - 1) * dfact(2 * b - 1) * dfact(2 * c - 1))))
    return out


def contract_normalise(l, prims):
    s = 0.0
    for ai, ci in prims:
        for aj, cj in prims:
            s += ci * cj * (2 * math.sqrt(ai * aj) / (ai + aj)) ** (l + 1.5)
    return [(a, c / math.sqrt(s)) for a, c in prims]


def emit(fh, name, atoms, shells, cart, forced, nrandom, seed):
    """atoms: [(symbol, Z, xyz)], shells: [(atom, l, [(exp, coef)])] sorted by atom, then l."""
    shells = [(a, l, contract_normalise(l, p)) for a, l, p in shells]
    assert shells == sorted(shells, key=lambda s: (s[0], s[1]))
    labels = ["%s%d" % (sym, i + 1) for i, (sym, _, _) in enumerate(atoms)]
    basis = {}
    for i, lab in enumerate(labels):
        basis[lab] = [[l] + [[a, c] for a, c in p] for a, l, p in shells if a == i]
    mol = gto.Mole()
    mol.atom = [(labels[i], atoms[i][2]) for i in range(len(atoms))]
    mol.basis = basis
    mol.unit = "Bohr"
    mol.cart = bool(cart)
    mol.spin = sum(z for _, z, _ in atoms) % 2
    mol.verbose = 0
    mol.build()
    assert mol.nbas == len(shells)
    for k, (a, l, p) in enumerate(shells):
        assert mol.bas_atom(k) == a and mol.bas_angular(k) == l
        assert np.allclose(mol.bas_exp(k), [x for x, _ in p], rtol=1e-15, atol=0)
    loc = mol.ao_loc_nr()
    nao = int(loc[-1])
    scale = np.ones(nao)
    if cart:
        for k, (_, l, _) in enumerate(shells):
            scale[loc[k]:loc[k + 1]] = cart_scale(l)
    sfx = "_cart" if cart else "_sph"
    fh.write("case %s %d %d %d %d\n" % (name, cart, len(atoms), len(shells), nao))
    for _, z, xyz in atoms:
        fh.write("atom %d %.17g %.17g %.17g\n" % ((z,) + tuple(xyz)))
    for a, l, p in shells:
        fh.write("shell %d %d %d %s\n" % (a, l, len(p), " ".join("%.17g %.17g" % x for x in p)))
    for tag, key in (("S", "int1e_ovlp"), ("T", "int1e_kin"), ("V", "int1e_nuc")):
        m = mol.intor(key + sfx) * np.outer(scale, scale)
        vals = [m[i, j] for i in range(nao) for j in range(i, nao)]
        fh.write("%s %d\n" % (tag, len(vals)))
        for i in range(0, len(vals), 4):
            fh.write(" ".join("%.17g" % v for v in vals[i:i + 4]) + "\n")
    rng = random.Random(seed)
    n = len(shells)
    quartets = list(forced)
    while len(quartets) < len(forced) + nrandom:
        q = tuple(rng.randrange(n) for _ in range(4))
        size = 1
        for s in q:
            size *= loc[s + 1] - loc[s]
        if size <= 20000:
            quartets.append(q)
    fh.write("quartets %d\n" % len(quartets))
    for q in quartets:
        blk = mol.intor("int2e" + sfx, shls_slice=sum(((s, s + 1) for s in q), ()))
        for axis, s in enumerate(q):
            shp = [1, 1, 1, 1]
            shp[axis] = -1
            blk = blk * scale[loc[s]:loc[s + 1]].reshape(shp)
        flat = np.ascontiguousarray(blk).ravel()
        if flat.size <= MAX_SAMPLES:
            idx = list(range(flat.size))
        else:
            big = np.argsort(-np.abs(flat))[:MAX_SAMPLES // 3]
            idx = sorted(set(int(i) for i in big) | set(rng.sample(range(flat.size), MAX_SAMPLES - len(big))))
        fh.write("q %d %d %d %d %d %d\n" % (q + (flat.size, len(idx))))
        for i in range(0, len(idx), 4):
            fh.write(" ".join("%d %.17g" % (k, flat[k]) for k in idx[i:i + 4]) + "\n")
    print(name, "nao", nao, "quartets", len(quartets), flush=True)


def ladder_shells():
    """s..i on three non-collinear atoms."""
    return [
        (0, 0, [(71.6, 0.15), (13.0, 0.53), (3.53, 0.44)]),
        (0, 2, [(0.8, 1.0)]),
        (0, 4, [(1.1, 0.6), (0.45, 0.5)]),
        (0, 6, [(0.9, 1.0)]),
        (1, 0, [(0.42, 1.0)]),
        (1, 1, [(2.9, 0.155), (0.68, 0.6), (0.22, 0.39)]),
        (1, 3, [(1.3, 1.0)]),
        (1, 5, [(0.75, 1.0)]),
        (2, 0, [(3.4, 0.15), (0.62, 0.53), (0.17, 0.44)]),
        (2, 1, [(1.0, 1.0)]),
        (2, 2, [(1.6, 0.4), (0.5, 0.7)]),
    ]


def tight_shells():
    """Heavy-atom core exponents next to a light, diffuse neighbour."""
    return [
        (0, 0, [(1.2e7, 0.0008), (1.8e6, 0.006), (4.1e5, 0.031), (1.1e5, 0.12), (3.7e4, 0.31), (1.3e4, 0.47),
                (5.2e3, 0.25)]),
        (0, 0, [(610.0, 1.0)]),
        (0, 0, [(0.11, 1.0)]),
        (0, 1, [(8.9e4, 0.002), (2.1e4, 0.018), (6.8e3, 0.092), (2.6e3, 0.29)]),
        (0, 1, [(95.0, 1.0)]),
        (0, 2, [(2.4e3, 0.05), (720.0, 0.3), (280.0, 0.7)]),
        (0, 3, [(150.0, 1.0)]),
        (0, 4, [(40.0, 1.0)]),
        (1, 0, [(13.0, 0.02), (1.96, 0.14), (0.44, 0.48), (0.12, 0.5)]),
        (1, 1, [(0.8, 1.0)]),
        (1, 2, [(1.0, 1.0)]),
    ]


# ---- J/K and SCF references: written to a second file --------------------------------------------------------------

SCF_SYSTEMS = [  # name, charge, multiplicity, [(Z, x, y, z)]
    ("H2", 0, 1, [(1, 0, 0, -0.7), (1, 0, 0, 0.7)]),
    ("HeH+", 1, 1, [(2, 0, 0, 0), (1, 0, 0, 1.46)]),
    ("LiH", 0, 1, [(3, 0, 0, 0), (1, 0, 0, 3.0)]),
    ("H2O", 0, 1, [(8, 0, 0, 0), (1, 1.43, 1.1, 0), (1, -1.43, 1.1, 0)]),
    ("Li", 0, 2, [(3, 0, 0, 0)]),
    ("OH", 0, 2, [(8, 0, 0, 0), (1, 0, 0, 1.83)]),
    ("NH", 0, 3, [(7, 0, 0, 0), (1, 0, 0, 1.96)]),
    ("O2", 0, 3, [(8, 0, 0, -1.14), (8, 0, 0, 1.14)]),
]


def geometry_auto_basis(z):
    """The shells of aim_wfn_from_geometry (src/aim_wfx_write.c)."""
    z2 = float(z) ** 2
    if z <= 2:
        return [[0, [260.0 * z2, 0.0062], [39.0 * z2, 0.046], [8.8 * z2, 0.22]], [0, [2.10 * z2, 1.0]],
                [0, [0.58 * z2, 1.0]], [0, [0.165 * z2, 1.0]], [1, [0.85 * z2, 1.0]]]
    if z <= 10:
        zv2 = (0.35 * (z - 2.0) + 0.65) ** 2
        return [[0, [180.0 * z2, 0.0045], [27.0 * z2, 0.034], [5.8 * z2, 0.185], [1.4 * z2, 0.56]], [0, [0.45 * z2, 1.0]],
                [0, [0.52 * zv2, 1.0]], [0, [0.14 * zv2, 1.0]], [1, [1.15 * zv2, 1.0]], [1, [0.26 * zv2, 1.0]],
                [2, [0.55 * zv2, 1.0]]]
    z2c = (float(z) - 3.85) ** 2
    zv3 = (0.21 * (z - 10.0) + 0.59) ** 2
    return [[0, [180.0 * z2, 0.0045], [27.0 * z2, 0.034], [5.8 * z2, 0.185], [1.4 * z2, 0.56]], [0, [0.42 * z2, 1.0]],
            [0, [0.220 * z2c, 0.1600], [0.078 * z2c, 0.5200], [0.028 * z2c, 0.4400]], [0, [0.0105 * z2c, 1.0]],
            [0, [0.12 * zv3, 1.0]], [0, [0.040 * zv3, 1.0]],
            [1, [0.680 * z2c, 0.0320], [0.220 * z2c, 0.1450], [0.078 * z2c, 0.4200], [0.028 * z2c, 0.5400]],
            [1, [0.0105 * z2c, 1.0]], [1, [0.14 * zv3, 1.0]], [1, [0.042 * zv3, 1.0]],
            [2, [0.22 * zv3, 1.0]]]


def analytic_density(n, k):
    """Deterministic non-symmetric test densities (the same formula is in tests/test_ints.c)."""
    i, j = np.meshgrid(np.arange(n), np.arange(n), indexing="ij")
    return np.cos(0.7 * i + 1.3 * j + k) / (1.0 + 0.05 * np.abs(i - j))


def o2_triplet_broken_reference(atoms):
    """Resolve the small triplet fixture's second stationary ROHF density.

    Initialize the physical D-infinity-h triplet with complete pi multiplets.
    The opposite-sign pi_u/pi_g rotations in the two beta channels preserve
    integer occupations while allowing the symmetry-broken minimum to be
    followed in the subsequent unconstrained Newton solve.
    """
    from pyscf import scf, symm

    mol = gto.M(atom=[("O", a[1:]) for a in atoms], unit="Bohr", charge=0, spin=2,
                symmetry=True, basis={"O": geometry_auto_basis(8)}, verbose=0)
    mf = scf.ROHF(mol)
    mf.irrep_nelec = {"A1g": (3, 3), "A1u": (2, 2), "E1gx": (1, 0), "E1gy": (1, 0),
                     "E1ux": (1, 1), "E1uy": (1, 1)}
    mf = mf.newton()
    mf.conv_tol = 1e-12
    symmetric_energy = mf.kernel()
    if not mf.converged:
        raise RuntimeError("O2 symmetry-constrained triplet reference did not converge")
    labels = np.array(symm.label_orb_symm(mol, mol.irrep_name, mol.symm_orb, mf.mo_coeff))
    c = mf.mo_coeff
    occupied = mf.mo_occ
    alpha = c[:, occupied > 0]
    broken = mol.copy()
    broken.symmetry = False  # This small diagnostic deliberately follows a broken density.
    energies = []
    for sx, sy in ((1, -1), (-1, 1)):
        closed_indices = np.flatnonzero(occupied == 2)
        beta = c[:, closed_indices].copy()
        for axis, sign in (("x", sx), ("y", sy)):
            closed = np.flatnonzero((labels == "E1u" + axis) & (occupied == 2))[0]
            open_ = np.flatnonzero((labels == "E1g" + axis) & (occupied == 1))[0]
            slot = np.flatnonzero(closed_indices == closed)[0]
            beta[:, slot] = (c[:, closed] + sign * c[:, open_]) / np.sqrt(2.0)
        trial = scf.ROHF(broken).newton()
        trial.conv_tol = 1e-12
        energy = trial.kernel(dm0=np.array([alpha @ alpha.T, beta @ beta.T]))
        if not trial.converged:
            raise RuntimeError("O2 symmetry-broken ROHF reference did not converge")
        energies.append(energy)
    if abs(energies[0] - energies[1]) > 1e-9 or min(energies) >= symmetric_energy:
        raise RuntimeError("O2 symmetry-related broken reference energies disagree")
    return min(energies)


def emit_scf(path):
    from pyscf import scf
    with open(path, "w") as fh:
        fh.write("# libcint/PySCF %s reference; generator tools/gen_ints_reference.py\n" % pyscf.__version__)
        for name, charge, mult, atoms in SCF_SYSTEMS:
            labels = ["%s%d" % (gto.mole.elements.ELEMENTS[a[0]], i + 1) for i, a in enumerate(atoms)]
            mol = gto.M(atom=[(labels[i], a[1:]) for i, a in enumerate(atoms)], unit="Bohr", charge=charge,
                        spin=mult - 1, basis={labels[i]: geometry_auto_basis(a[0]) for i, a in enumerate(atoms)}, verbose=0)
            best = None
            for guess in ("minao", "1e", "atom"):
                mf = scf.RHF(mol) if mult == 1 else scf.ROHF(mol)
                mf.conv_tol = 1e-12
                mf.init_guess = guess
                mf = mf.newton()
                e = mf.kernel()
                if mf.converged and (best is None or e < best):
                    best = e
            if name == "O2":
                broken = o2_triplet_broken_reference(atoms)
                best = broken if best is None else min(best, broken)
            fh.write("scf %s %d %d %d %.15f\n" % (name, charge, mult, len(atoms), best))
            for a in atoms:
                fh.write("atom %d %.17g %.17g %.17g\n" % a)
            print(name, best, flush=True)
        bent = [("C", 6, (0.0, 0.0, 0.0)), ("N", 7, (1.9, 0.35, -0.4)), ("O", 8, (-0.7, 1.75, 1.1))]
        shells = [(a, l, contract_normalise(l, p)) for a, l, p in ladder_shells()]
        labels = ["%s%d" % (s, i + 1) for i, (s, _, _) in enumerate(bent)]
        mol = gto.M(atom=[(labels[i], bent[i][2]) for i in range(3)], unit="Bohr",
                    basis={labels[i]: [[l] + [list(x) for x in p] for a, l, p in shells if a == i] for i in range(3)},
                    spin=1, verbose=0)
        n = mol.nao_nr()
        for k in range(2):
            vj, vk = scf.hf.get_jk(mol, analytic_density(n, k), hermi=0)
            for tag, m in (("J", vj), ("K", vk)):
                fh.write("%s %d\n" % (tag, n * n))
                v = m.ravel()
                for i in range(0, v.size, 4):
                    fh.write(" ".join("%.17g" % x for x in v[i:i + 4]) + "\n")
        fh.write("end\n")


def aux_shells():
    """Auxiliary basis of the two- and three-centre reference: s..i on atom 0."""
    return [(0, 0, [(30.0, 1.0)]), (0, 0, [(1.7, 0.6), (0.4, 0.5)]), (0, 1, [(2.2, 1.0)]), (0, 2, [(1.3, 1.0)]),
            (0, 3, [(1.9, 1.0)]), (0, 4, [(1.5, 1.0)]), (0, 5, [(1.2, 1.0)]), (0, 6, [(1.4, 1.0)]),
            (1, 0, [(5.0, 1.0)]), (1, 1, [(0.9, 1.0)]), (1, 2, [(2.1, 1.0)]), (2, 0, [(11.0, 0.3), (2.4, 0.8)])]


def emit_df(path):
    bent = [("C", 6, (0.0, 0.0, 0.0)), ("N", 7, (1.9, 0.35, -0.4)), ("O", 8, (-0.7, 1.75, 1.1))]
    labels = ["%s%d" % (s, i + 1) for i, (s, _, _) in enumerate(bent)]

    def build(shells):
        shells = [(a, l, contract_normalise(l, p)) for a, l, p in shells]
        mol = gto.M(atom=[(labels[i], bent[i][2]) for i in range(3)], unit="Bohr", spin=1, verbose=0,
                    basis={labels[i]: [[l] + [list(x) for x in p] for a, l, p in shells if a == i] for i in range(3)})
        return mol, shells

    mol, _ = build(ladder_shells())
    aux, shells = build(aux_shells())
    n, na = mol.nao_nr(), aux.nao_nr()
    both = mol + aux
    t = both.intor("int3c2e_sph", shls_slice=(0, mol.nbas, 0, mol.nbas, mol.nbas, mol.nbas + aux.nbas)).ravel()
    v = aux.intor("int2c2e_sph")
    with open(path, "w") as fh:
        fh.write("# libcint/PySCF %s reference; generator tools/gen_ints_reference.py\n" % pyscf.__version__)
        fh.write("aux %d %d\n" % (len(shells), na))
        for a, l, p in shells:
            fh.write("shell %d %d %d %s\n" % (a, l, len(p), " ".join("%.17g %.17g" % x for x in p)))
        vals = [v[i, j] for i in range(na) for j in range(i, na)]
        fh.write("V %d\n" % len(vals))
        for i in range(0, len(vals), 4):
            fh.write(" ".join("%.17g" % x for x in vals[i:i + 4]) + "\n")
        rng = random.Random(7)
        big = np.argsort(-np.abs(t))[:500]
        idx = sorted(set(int(i) for i in big) | set(rng.sample(range(t.size), 2500)))
        fh.write("T %d\n" % len(idx))
        for i in range(0, len(idx), 4):
            fh.write(" ".join("%d %.17g" % (k, t[k]) for k in idx[i:i + 4]) + "\n")
        fh.write("end\n")
    print("df reference: nao", n, "naux", na, "3c samples", len(idx))


def main():
    if sys.argv[1] == "--df":
        emit_df(sys.argv[2])
        return
    if sys.argv[1] == "--scf":
        emit_scf(sys.argv[2])
        return
    out = sys.argv[1]
    bent = [("C", 6, (0.0, 0.0, 0.0)), ("N", 7, (1.9, 0.35, -0.4)), ("O", 8, (-0.7, 1.75, 1.1))]
    one = [("C", 6, (0.3, -0.2, 0.1))] * 1 + [("N", 7, (0.3, -0.2, 0.1001)), ("O", 8, (9.0, -7.0, 8.0))]
    heavy = [("Xe", 54, (0.01, -0.02, 0.03)), ("H", 1, (1.7, 2.1, -1.3))]
    # shell indices of ladder_shells: 0 s(A) 1 d(A) 2 g(A) 3 i(A) 4 s(B) 5 p(B) 6 f(B) 7 h(B) 8 s(C) 9 p(C) 10 d(C)
    ladder_q = [(0, 0, 0, 0), (3, 3, 3, 3), (3, 3, 0, 0), (3, 0, 3, 0), (7, 7, 7, 7), (3, 7, 2, 6), (7, 2, 6, 1),
                (2, 2, 2, 2), (2, 2, 7, 7), (3, 7, 3, 7), (6, 6, 6, 6), (5, 9, 5, 9), (0, 4, 8, 5), (3, 8, 4, 0),
                (1, 10, 6, 9)]
    tight_q = [(0, 0, 0, 0), (0, 0, 8, 8), (0, 8, 0, 8), (3, 3, 3, 3), (3, 0, 9, 8), (5, 5, 5, 5), (6, 6, 6, 6),
               (7, 7, 7, 7), (7, 10, 0, 8), (7, 7, 0, 0), (5, 10, 6, 9), (2, 8, 2, 8)]
    with open(out, "w") as fh:
        fh.write("# libcint reference via PySCF %s; generator tools/gen_ints_reference.py\n" % pyscf.__version__)
        emit(fh, "ladder_sph", bent, ladder_shells(), 0, ladder_q, 45, 1)
        emit(fh, "ladder_cart", bent, ladder_shells(), 1, ladder_q[:1] + ladder_q[2:4] + ladder_q[5:9] + ladder_q[11:], 25, 2)
        emit(fh, "near_far_sph", one, ladder_shells(), 0, ladder_q, 30, 3)
        emit(fh, "tight_sph", heavy, tight_shells(), 0, tight_q, 40, 4)
        emit(fh, "tight_cart", heavy, tight_shells(), 1, tight_q, 20, 5)
        fh.write("end\n")


if __name__ == "__main__":
    main()
