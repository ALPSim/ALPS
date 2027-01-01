# SPDX-License-Identifier: MIT
"""Is the DMFT loop converged? Usage: python3 convergence.py Greens_0.h5 Greens_1.h5 ...

For each iteration written by dca, prints the impurity self-energy at the
lowest Matsubara frequency and how much the bath changed: the largest
difference of 1/G0 from the previous file, in units of the hopping.
"""
import re
import sys
import numpy as np
import h5py


def spin_average(f, name):
    """A single-site function of dca, averaged over the spins."""
    d = f[name + '/data'][()]
    return (d[..., 0] + 1j * d[..., 1])[:, 0, :].mean(axis=1)


last = None
print('file                          Re Sigma   Im Sigma   change of 1/G0')
# iteration 10 after iteration 9
for path in sorted(sys.argv[1:], key=lambda p: [int(x) if x.isdigit() else x for x in re.split(r'(\d+)', p)]):
    with h5py.File(path, 'r') as f:
        sigma, g0 = spin_average(f, 'Sigma_komega'), spin_average(f, 'G0_komega')
    change = '' if last is None else f'{abs(1 / g0 - 1 / last)[:10].max():.5f}'
    print(f'{path:28s} {sigma[0].real:9.5f}  {sigma[0].imag:9.5f}   {change}')
    last = g0
