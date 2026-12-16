#!/usr/bin/env python3
"""Loss function for another dielectric constant, from the chi0 columns of tb_eels.dat.

    python tools/eels_epsilon.py tb_eels.dat 3.5 > tb_eels.eps3.5.dat

chi0 does not depend on TB_EPSILON, so one EELS run serves any eps_r:
    L = -Im 1/(1 - e^2/(2 eps0 eps_r q) chi0)
"""
import sys
import numpy as np

E2_EPS0 = 1.602176634e-19 * 1e10 / 8.8541878188e-12   # e^2/eps0 in eV A


def loss(q, chi0, eps_r):
    q = np.maximum(q, 1e-5)                             # same floor as tbsolver
    return -np.imag(1.0 / (1.0 - E2_EPS0 / (2.0 * eps_r * q) * chi0))


def main():
    fname, eps_r = sys.argv[1], float(sys.argv[2])
    d = np.loadtxt(fname)
    if d.shape[1] < 7:
        sys.exit(f'{fname} has no chi0 columns')
    L = loss(np.linalg.norm(d[:, :3], axis=1), d[:, 5] + 1j * d[:, 6], eps_r)
    header = open(fname).readline().split('; eps_r')[0].rstrip()
    print(f'{header}; eps_r={eps_r:8.4f}')
    print('# qx qy qz (1/A), omega (eV), loss function, Re chi0, Im chi0 (1/(eV A^2))')
    for i, row in enumerate(d):
        if i and not np.array_equal(row[:3], d[i - 1, :3]):
            print()
        print('%12.8f%12.8f%12.8f%12.8f%12.8f%18.9E%18.9E' % (*row[:4], L[i], row[5], row[6]))
    print()


if __name__ == '__main__':
    main()
