#!/usr/bin/env python3
"""Frozen-phonon electron-phonon matrix elements from TB-tbG output.

For every k-point in the eigenvector file this computes

    g_mn(k) = < m,k | H_f - H_r | n,k >

where H_r and H_f are the real-space Hamiltonians of the relaxed and the
displaced (frozen-phonon) structure, and |n,k> are eigenvectors of the relaxed
structure. Both structures must have the same cell and atom order.

Inputs (written by tbsolver with WRITEH T and WRITEW T):
    --hr   tb_hr.dat of the relaxed structure
    --hf   tb_hr.dat of the displaced structure
    --wf   tb_wavef.dat of the relaxed structure

The Bloch phases are taken from the relaxed structure for both Hamiltonians,
so g contains only the change of the hoppings.

Output columns: k index, band m, band n, Re(g), Im(g), |g|  (eV).
"""
import argparse

import numpy as np
from scipy.sparse import coo_matrix


def read_hr(path):
    """Return (norbitals, onsite, {(i, j, n1, n2): (d_frac, t)})."""
    norb = onsite = None
    hops = {}
    with open(path) as f:
        for line in f:
            if line.startswith('#'):
                if 'norbitals' in line:
                    norb = int(line.split('=')[1])
                elif 'onsite' in line:
                    onsite = float(line.split('=')[1])
                continue
            p = line.split()
            if len(p) != 8:
                continue
            key = (int(p[0]) - 1, int(p[1]) - 1, int(p[2]), int(p[3]))
            hops[key] = (np.array(p[4:7], dtype=float), float(p[7]))
    if norb is None or onsite is None or not hops:
        raise ValueError(f'{path} is not a TB-tbG Hamiltonian file')
    return norb, onsite, hops


def read_wavef(path):
    """Yield (k index, k_frac, band indices, energies, C[norbitals, nbands]) per k-point."""
    with open(path) as f:
        header = [next(f) for _ in range(3)]
        norb = int(header[1].split('norbitals =')[1].split()[0])
        current, kfrac, bands, energies, vectors = None, None, [], [], []
        while True:
            line = f.readline()
            if not line:
                break
            p = line.split()               # '# k <ik> k1 k2 k3 band <ib> <E>'
            ik = int(p[2])
            if current is not None and ik != current:
                yield current, kfrac, bands, np.array(energies), np.column_stack(vectors)
                bands, energies, vectors = [], [], []
            current, kfrac = ik, np.array(p[3:6], dtype=float)
            bands.append(int(p[7]))
            energies.append(float(p[8]))
            c = np.loadtxt([f.readline() for _ in range(norb)])
            vectors.append(c[:, 0] + 1j * c[:, 1])
        if current is not None:
            yield current, kfrac, bands, np.array(energies), np.column_stack(vectors)


def delta_h(hr, hf, norb, d_onsite):
    """Return a function k_frac -> sparse (H_f - H_r)(k), with relaxed-structure phases."""
    rows, cols, disp, dt = [], [], [], []
    for key in hr.keys() | hf.keys():
        d, t_r = hr.get(key, (None, 0.0))
        d_f, t_f = hf.get(key, (None, 0.0))
        rows.append(key[0])
        cols.append(key[1])
        disp.append(d if d is not None else d_f)
        dt.append(t_f - t_r)
    rows, cols, disp, dt = map(np.array, (rows, cols, disp, dt))
    off = rows != cols                      # pairs i < j are listed once
    eye = np.arange(norb)

    def build(k_frac):
        v = dt * np.exp(2j * np.pi * (disp @ k_frac))
        upper = coo_matrix((v[off], (rows[off], cols[off])), shape=(norb, norb)).tocsr()
        diag = coo_matrix((v[~off], (rows[~off], cols[~off])), shape=(norb, norb)).tocsr()
        onsite = coo_matrix((np.full(norb, d_onsite), (eye, eye)), shape=(norb, norb)).tocsr()
        return upper + upper.getH() + diag + onsite

    return build


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--hr', required=True, help='tb_hr.dat of the relaxed structure')
    ap.add_argument('--hf', required=True, help='tb_hr.dat of the displaced structure')
    ap.add_argument('--wf', required=True, help='tb_wavef.dat of the relaxed structure')
    ap.add_argument('--out', default='g_matrix.dat', help='output file (default g_matrix.dat)')
    args = ap.parse_args()

    norb, onsite_r, hr = read_hr(args.hr)
    norb_f, onsite_f, hf = read_hr(args.hf)
    if norb != norb_f:
        raise SystemExit('The two Hamiltonians have different numbers of orbitals')
    build = delta_h(hr, hf, norb, onsite_f - onsite_r)

    with open(args.out, 'w') as out:
        out.write('# g_mn(k) = <m,k| H_f - H_r |n,k> in eV\n# columns: k m n Re(g) Im(g) |g|\n')
        for ik, k_frac, bands, _, c in read_wavef(args.wf):
            g = c.conj().T @ (build(k_frac) @ c)
            for a, m in enumerate(bands):
                for b, n in enumerate(bands):
                    out.write(f'{ik:6d} {m:6d} {n:6d} {g[a, b].real:23.15e} {g[a, b].imag:23.15e} {abs(g[a, b]):23.15e}\n')
    print(f'Wrote {args.out}')


if __name__ == '__main__':
    main()
