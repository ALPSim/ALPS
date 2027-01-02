# SPDX-License-Identifier: MIT
"""DCA-01: analysis of the CT-AUX runs on the 2x2 DCA cluster.

Reads the output of run.sh in the current directory, prints the real-space
cluster Green's functions (Fig. 2, upper panel, of Gull, Werner, Parcollet
and Troyer, EPL 82, 57003 (2008)), the expansion order against beta and K
with eq. (22) (Fig. 3 and the inset of Fig. 1), and the average sign of the
frustrated plaquette at half filling (Fig. 5), and writes the three panels
to ctaux_dca.png.
"""
import numpy as np
import h5py

def result(path, name):
    """Mean and error of a ctaux measurement in sim.h5."""
    with h5py.File(path + '/sim.h5', 'r') as f:
        r = f['simulation/results/' + name + '/mean']
        return r['value'][()], r['error'][()]

def signed(path, name):
    """ctaux accumulates observable * sign; divide by <sign> for the expectation value."""
    return result(path, name)[0] / result(path, 'Sign')[0]

def eq22(path, K, beta, U):
    """Expansion order predicted by eq. (22): K - beta U sum_i <n_up n_dn - (n_up + n_dn)/2>."""
    d = signed(path, 'doubleoc')
    n = signed(path, 'density')
    return K - beta * U * np.sum(d - n / 2)

# --- Part 1: real-space Green's functions of the 2x2 cluster (Fig. 2, upper panel)
d = np.loadtxt('fig2/G_tau')
tau = d[:, 0]
G = d[:, 1:].reshape(len(tau), 4, 2).mean(axis=2)   # K = (0,0), (pi,pi), (0,pi), (pi,0); spin averaged
G_Gamma, G_M, G_Y, G_X = G.T
G_onsite = (G_Gamma + G_M + G_X + G_Y) / 4
G_nn     = (G_Gamma - G_M - G_X + G_Y) / 4   # r = (1,0)
G_nnn    = (G_Gamma + G_M - G_X - G_Y) / 4   # r = (1,1)
print('Part 1: real-space G(tau), U/t = 4, n = 0.9, beta t = 2.5')
print('  tau t   G_onsite     G_nn    G_nnn')
for i in range(0, len(tau), 20):
    print(f'  {tau[i]:5.2f}  {G_onsite[i]:9.4f} {G_nn[i]:8.4f} {G_nnn[i]:8.4f}')
print(f'  density per site: {signed("fig2", "density").mean():.4f}, sign: {result("fig2", "Sign")[0]:.3f}')

# --- Part 2: expansion order versus beta (Fig. 3) and versus K (Fig. 1, inset)
U, t = 2.0, 0.25
print('\nPart 2: expansion order versus beta, U = 2, t = 0.25, MU = -0.3757')
print('  beta*t   <n> CT-AUX     eq. (22)   sign')
for b in [4, 8, 16, 24, 32, 40]:
    p = f'fig3/beta{b}'
    o, e = result(p, 'order')
    print(f'  {b*t:5.1f}   {o:7.2f} +/- {e:4.2f}   {eq22(p, 1, b, U):7.2f}   {result(p, "Sign")[0]:.3f}')
print('\n  expansion order versus K at beta = 16')
print('  K     <n> CT-AUX     eq. (22)')
for K in [1, 5, 10, 20, 40]:
    p = f'fig3/K{K}'
    o, e = result(p, 'order')
    print(f'  {K:3d}   {o:7.2f} +/- {e:4.2f}   {eq22(p, K, 16, U):7.2f}')

# --- Part 3: average sign of the frustrated plaquette (Fig. 5)
print("\nPart 3: average sign at half filling, t'/t = 0.9, beta t = 10")
print('  U/t   sign             <n> CT-AUX   density')
for Uv in [3, 4, 5, 6, 7]:
    p = f'fig5/U{Uv}'
    s, se = result(p, 'Sign')
    o, _ = result(p, 'order')
    print(f'  {Uv}     {s:.3f} +/- {se:.3f}   {o:7.1f}     {signed(p, "density").mean():.3f}')

# --- Plots: the three panels compare to Figs. 2 (upper), 3 and 5 of Gull et al., EPL 82, 57003 (2008)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
blue, orange, aqua = '#257de0', '#f47230', '#00b894'
fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))

a = ax[0]
for g, c, m, lab in [(G_onsite, blue, 'o', 'on-site'), (G_nn, orange, 's', 'nearest neighbor'),
                     (G_nnn, aqua, 'D', 'next-nearest neighbor')]:
    a.plot(tau, g, color=c, lw=2, marker=m, ms=5, markevery=10, label=lab)
a.set_xlabel(r'$\tau t$'); a.set_ylabel(r'$G_{rs}(\tau)$')
a.set_title(r'2$\times$2 DCA, $U/t=4$, $n=0.9$, $\beta t=2.5$', fontsize=10)
a.legend(frameon=False, fontsize=9)

a = ax[1]
betas = np.array([4, 8, 16, 24, 32, 40])
orders = [result(f'fig3/beta{b}', 'order') for b in betas]
a.errorbar(betas * t, [o for o, e in orders], [e for o, e in orders], color=blue, lw=2,
           marker='o', ms=6, label='CT-AUX, measured')
a.plot(betas * t, [eq22(f'fig3/beta{b}', 1, b, U) for b in betas], color=aqua, ls='',
       marker='x', ms=8, mew=2, label='eq. (22)')
a.set_xlabel(r'$\beta t$'); a.set_ylabel('expansion order'); a.set_ylim(bottom=0)
a.set_title(r'2$\times$2 DCA, $U=2$, $t=0.25$, $\mu=-0.3757$', fontsize=10)
a.legend(frameon=False, fontsize=9, loc='lower right')
ins = a.inset_axes([0.12, 0.55, 0.3, 0.3])
Ks = [1, 5, 10, 20, 40]
oK = [result(f'fig3/K{K}', 'order')[0] for K in Ks]
ins.plot(Ks, oK, color=blue, marker='o', ms=4, lw=1.5)
ins.plot(Ks, [eq22(f'fig3/K{K}', K, 16, U) for K in Ks], color=aqua, ls='', marker='x', ms=6)
ins.set_xlabel('K', fontsize=8, labelpad=1); ins.set_title(r'order vs K, $\beta t=4$', fontsize=8); ins.tick_params(labelsize=7)

a = ax[2]
Us = [3, 4, 5, 6, 7]
signs = [result(f'fig5/U{u}', 'Sign') for u in Us]
a.errorbar(Us, [s for s, e in signs], [e for s, e in signs], color=blue, lw=2, marker='o', ms=6)
a.set_ylim(0, 1.05); a.set_xlabel(r'$U/t$'); a.set_ylabel(r'$\langle$sign$\rangle$')
a.set_title(r"frustrated plaquette, $n=1$, $t'/t=0.9$, $\beta t=10$", fontsize=10)
for a in ax:
    a.grid(color='#e5e5e5', lw=0.8); a.set_axisbelow(True)
    for s in ['top', 'right']: a.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig('ctaux_dca.png', dpi=150)
