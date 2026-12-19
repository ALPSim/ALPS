# SPDX-License-Identifier: MIT
"""Run four of the tutorial programs and plot their results.

Usage: python plot.py BUILD_DIRECTORY
"""
import os
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BLUE, ORANGE, INK = "#257de0", "#f47230", "#666666"
plt.rcParams.update({
    "figure.figsize": (6.4, 4), "figure.dpi": 150, "font.size": 11, "lines.linewidth": 2,
    "lines.markersize": 7, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": "#e7e7e7", "axes.axisbelow": True, "axes.edgecolor": INK,
    "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK, "ytick.color": INK,
    "legend.frameon": False})


def run(name):
    """The output of a program, one list of table rows for each block."""
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1")
    out = subprocess.run([os.path.join(sys.argv[1], name)], env=env, check=True,
                         capture_output=True, text=True).stdout
    blocks = []
    for block in out.split("\n\n"):
        rows = [[float(x) for x in line.split()] for line in block.splitlines()
                if line.strip() and not line.startswith("#")]
        if rows:
            blocks.append(rows)
    return blocks


def save(fig, name):
    fig.tight_layout()
    fig.savefig(name)
    print("wrote", name)


# IETL-01: central charge from strips at the critical point
critical = np.array(run("ising_strip")[0])
fig, ax = plt.subplots()
ax.plot(1 / critical[:, 0]**2, critical[:, 4], "o-", color=BLUE, label="power method")
ax.axhline(0.5, color=INK, linestyle="--", linewidth=1.2, label="exact, $c=1/2$")
ax.set(xlabel="$1/L^2$", ylabel="central charge estimate $c(L)$", xlim=(0, None))
ax.legend()
save(fig, "ietl01_central_charge.png")

# IETL-04: spin correlations
c, s = [np.array(block) for block in run("correlations")]
fig, (left, right) = plt.subplots(1, 2, figsize=(9, 3.8))
left.axhline(0, color=INK, linewidth=1)
left.plot(c[:, 0], c[:, 1], "o-", color=BLUE)
left.set(xlabel="distance $r$", ylabel=r"$C(r)=\langle S^z_iS^z_{i+r}\rangle$")
right.plot(s[:, 0], s[:, 1], "o-", color=BLUE)
right.set(xlabel=r"$q/\pi$", ylabel="structure factor $S(q)$")
save(fig, "ietl04_correlations.png")

# IETL-05: Fock-Darwin levels
rows = run("fock_darwin")[0]
computed = np.array([r for r in rows if len(r) == 6])
b = np.linspace(0, 3.2, 200)
levels = np.sort([(2 * n + abs(l) + 1) * np.sqrt(1 + b**2 / 4) - l * b / 2
                  for n in range(5) for l in range(-10, 30)], axis=0)[:4]
fig, ax = plt.subplots()
for i, level in enumerate(levels):
    ax.plot(b, level, color=ORANGE, linewidth=1.5, label="exact" if i == 0 else None)
ax.plot(np.repeat(computed[:, 0], 4), computed[:, 2:].ravel(), "o", color=BLUE,
        label="Lanczos, $63\\times63$ grid")
ax.set(xlabel=r"magnetic field $B$", ylabel=r"energy $E/\hbar\omega_0$", ylim=(0.8, 3.4))
ax.legend(loc="upper left", ncol=2)
save(fig, "ietl05_fock_darwin.png")

# IETL-08: relaxation rates
fig, ax = plt.subplots()
for block, color, label, constant, power in zip(
        run("tasep"), (BLUE, ORANGE), ("symmetric", "one direction only"),
        (2 * np.pi**2, 6.509189), (2, 1.5)):
    data = np.array([[r[0], r[3]] for r in block])
    size = np.linspace(6, 17, 100)
    ax.loglog(size, constant / size**power, "--", color=color, linewidth=1.2)
    ax.loglog(data[:, 0], data[:, 1], "o", color=color, label=label)
ax.plot([], [], "--", color=INK, linewidth=1.2, label="exact for large $L$")
ax.set_xticks([6, 8, 10, 12, 14, 16], [6, 8, 10, 12, 14, 16])
ax.minorticks_off()
ax.set_yticks([0.1, 0.2, 0.5], [0.1, 0.2, 0.5])
ax.set(xlabel="ring size $L$", ylabel="relaxation rate")
ax.legend()
save(fig, "ietl08_relaxation.png")
