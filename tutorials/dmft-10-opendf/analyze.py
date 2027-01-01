# SPDX-License-Identifier: MIT
"""DMFT-10: analysis of the opendf results at U/t = 2, T/t = 1/3, half filling.

Reads the results of run.sh in the current directory, df.h5 and, if it is there,
df_two_runs.h5. Checks the status of opendf, prints the self-energy and the spin
susceptibility at a few momenta, and plots both along (0,0) - (pi,0) - (pi,pi) -
(0,0) to opendf.png.
"""
import os
import sys
import numpy as np
import h5py

RESULTS = [('one run', 'df.h5'), ('G from a second run', 'df_two_runs.h5')]


def read(f, name):
    """A complex array: the last dimension holds the real and the imaginary part."""
    d = f[name + '/data'][()]
    return d[..., 0] + 1j * d[..., 1]


results = {}
for name, path in RESULTS:
    if not os.path.exists(path):
        continue
    with h5py.File(path, 'r') as f:
        status = {key: value[()] for key, value in f['df/status'].items()}
        print(f'Status of opendf, {name} ({path})')
        print('  ' + '  '.join(f'{key} = {status[key]:.3g}' for key in
              ('converged', 'ladder_valid', 'susc_valid', 'max_eigenvalue', 'dmft_mismatch')))
        if not (status['converged'] and status['ladder_valid'] and status['susc_valid']):
            sys.exit(f'analyze.py: {path} is not a converged result')
        sigma, sigma_dmft = read(f, 'df/sigma_lat'), read(f, 'df/sigma_dmft')
        w0 = len(sigma) // 2  # the first positive frequency
        # opendf saves the response of Sz; n_up - n_dn = 2 Sz gives the factor 4
        chi = 4 * read(f, 'df/spin_susc_full_W0.000000_k').real
    results[name] = sigma[w0], sigma_dmft[w0], chi
if not results:
    sys.exit('analyze.py: no df.h5 found. Start it in the directory of run.sh.')

nk = len(next(iter(results.values()))[0])
h = nk // 2  # index of pi
points = {'(0,0)': (0, 0), '(pi,0)': (h, 0), '(pi,pi)': (h, h), '(pi/2,pi/2)': (h // 2, h // 2)}
print('\nSelf-energy at the lowest Matsubara frequency, and static spin susceptibility')
print('             ' + ''.join(f'{name:>33s}' for name in results))
print('  k or q     ' + '    Re Sigma  Im Sigma   chi_spin' * len(results))
for label, p in points.items():
    print(f'  {label:12s}' + ''.join(f'   {s[p].real:9.4f} {s[p].imag:9.4f}  {c[p]:9.4f}' for s, _, c in results.values()))
print('  DMFT        ' + ''.join(f'   {s0.real:9.4f} {s0.imag:9.4f}           ' for _, s0, _ in results.values()))

# --- Plot along the cut
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
cut = [(i, 0) for i in range(h)] + [(h, i) for i in range(h)] + [(h - i, h - i) for i in range(h + 1)]
steps = [0] + [np.hypot(a[0] - b[0], a[1] - b[1]) for a, b in zip(cut[1:], cut)]
x = np.cumsum(steps)
at = tuple(np.array(cut).T)
fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))
style = {'one run': dict(color='#257de0', marker='o'),
         'G from a second run': dict(color='#f47230', marker='s', mfc='none')}
for name, (sigma, sigma_dmft, chi) in results.items():
    for a, y, y0 in [(ax[0], sigma.real, sigma_dmft.real), (ax[1], sigma.imag, sigma_dmft.imag), (ax[2], chi, None)]:
        a.plot(x, y[at], lw=1.5, ms=4, markevery=2, label='dual fermions, ' + name, **style[name])
        if y0 is not None:
            a.axhline(y0, color=style[name]['color'], lw=1, ls=':', label='DMFT, ' + name)
ax[0].set_ylabel(r'Re $\Sigma(k, i\omega_0)\,/\,t$')
ax[1].set_ylabel(r'Im $\Sigma(k, i\omega_0)\,/\,t$')
ax[2].set_ylabel(r'$\chi_{\rm spin}(q, \Omega=0)\,t$')
ax[0].legend(frameon=False, fontsize=8)
ax[2].set_ylim(bottom=0)
for a in ax:
    a.set_xticks([x[0], x[h], x[2 * h], x[-1]], ['(0,0)', r'($\pi$,0)', r'($\pi$,$\pi$)', '(0,0)'])
    a.set_xlim(x[0], x[-1])
    a.grid(color='#e5e5e5', lw=0.8); a.set_axisbelow(True)
    for s in ['top', 'right']: a.spines[s].set_visible(False)
fig.suptitle(r'Square lattice, $U/t = 2$, $T/t = 1/3$, half filling', fontsize=11)
fig.tight_layout()
fig.savefig('opendf.png', dpi=150)
