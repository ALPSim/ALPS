# SPDX-License-Identifier: MIT
"""DCA-02: analysis of the 18-site AFM DCA runs of the 3D Hubbard model.

Reads the output of run.sh in the current directory. For each temperature
it computes the staggered magnetization m_s of every DCA iteration from the
spin densities S_z = n_up - n_dn that ctaux measures on the cluster sites,
prints the convergence history and m_s(T), averaged over up to half of the
iterations, the last ones, and writes the two panels to afm3d.png.
"""
import glob
import numpy as np
import h5py

NBLOCKS = 4  # blocks of iterations for the error of m_s(T)
NMIN = 16    # fewest iterations for an average: blocks of two


def staggered(path):
    """m_s = |sum_i (-1)^i S_z,i| / (2 N_c) and expansion order of one ctaux run."""
    with h5py.File(path, 'r') as f:
        r = f['simulation/results']
        sign = r['Sign/mean/value'][()]
        sz = r['Sz/mean/value'][()] / sign
        err = r['Sz/mean/error'][()] / sign
        order = r['order/mean/value'][()]
    eps = (-1.0) ** np.arange(len(sz))   # the two sublattices alternate in the AFM double cell
    m = abs(eps @ sz) / (2 * len(sz))
    e = np.sqrt((err**2).sum()) / (2 * len(sz))
    return m, e, order


def average(m):
    """Mean of m_s over the last iterations, its error, and their number.

    The iterations are the second half of the run, cut to equal blocks.

    Each iteration starts from the bath of the previous one, so consecutive
    values are correlated. The error is therefore that of the means of NBLOCKS
    blocks of consecutive iterations. It is still too small on average if the
    correlations are longer than a block, as happens near T_N.
    """
    length = len(m) // 2 // NBLOCKS
    blocks = m[-NBLOCKS * length:].reshape(NBLOCKS, length).mean(axis=1)
    return blocks.mean(), blocks.std(ddof=1) / np.sqrt(NBLOCKS), blocks.size * length


runs = {}
for d in sorted(glob.glob('T0.*'), key=lambda d: float(d[1:])):
    files = sorted(glob.glob(d + '/sim_*.h5'), key=lambda p: int(p.split('_')[-1][:-3]))
    if files:
        runs[float(d[1:])] = np.array([staggered(p) for p in files])

print('Staggered magnetization per DCA iteration, U = 0.67 W, Kent3D-18B')
print('  it ' + ''.join(f'  T={T:.3f}W' for T in runs))
for it in range(max(len(h) for h in runs.values())):
    print(f'  {it:2d} ' + ''.join(f'   {h[it, 0]:8.4f}' if it < len(h) else ' ' * 11 for h in runs.values()))

print(f'\nm_s, mean of the last iterations; error from {NBLOCKS} blocks, probably too small'
      '\nnear T_N, where the iterations are correlated for longer than a block')
print('  T/W     beta t   m_s                 last   order')
Ts, ms, es = [], [], []
for T, h in runs.items():
    if len(h) < NMIN:
        print(f'  {T:.3f}   {1/(12*T):6.3f}   no average: {len(h)} iterations, {NMIN} needed')
        continue
    m, e, n = average(h[:, 0])
    Ts.append(T); ms.append(m); es.append(e)
    print(f'  {T:.3f}   {1/(12*T):6.3f}   {m:.4f} +/- {e:.4f}   {n:4d}  {h[-1, 2]:6.1f}')

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(11, 4.6))
a = ax[0]
colors = plt.cm.viridis(np.linspace(0, 0.9, len(runs)))
for (T, h), c in zip(runs.items(), colors):
    a.errorbar(np.arange(len(h)), h[:, 0], h[:, 1], color=c, marker='o', ms=4, lw=1.5, label=f'T = {T:.3f} W')
a.set_xlabel('DCA iteration'); a.set_ylabel(r'$m_s$'); a.set_ylim(bottom=0)
a.set_title('convergence from the seed field', fontsize=10)
a.legend(frameon=False, fontsize=8, ncol=4, loc='upper center', bbox_to_anchor=(0.5, -0.17))
a = ax[1]
a.errorbar(Ts, ms, es, color='#257de0', marker='o', ms=6, lw=2, label='Kent3D-18B, this tutorial')
a.set_xlabel('T / W'); a.set_ylabel(r'$m_s$'); a.set_xlim(0.015, 0.045); a.set_ylim(0, 0.5)
a.set_title(r'3D Hubbard model, $U = 0.67\,W$, half filling', fontsize=10)
a.legend(frameon=False, fontsize=9)
for a in ax:
    a.grid(color='#e5e5e5', lw=0.8); a.set_axisbelow(True)
    for s in ['top', 'right']: a.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig('afm3d.png', dpi=150)
