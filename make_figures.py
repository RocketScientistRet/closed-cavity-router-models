"""Regenerate Figs. 2-4 of the paper as PDFs in ./figures."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import models as m

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.family": "serif",
                     "font.serif": ["Times New Roman", "Nimbus Roman", "DejaVu Serif"],
                     "font.size": 8, "axes.linewidth": 0.6, "lines.linewidth": 1.0,
                     "legend.fontsize": 7, "legend.frameon": False})

# Fig. 2: grating spectrum
dl = np.linspace(-1.2e-9, 1.2e-9, 20001)
R = m.reflectance(dl)
RdB = 10 * np.log10(R / R.max())
fig, ax = plt.subplots(figsize=(3.45, 2.1))
for c in (-0.8, 0.8):
    ax.axvspan((c - 0.1) * 1e3, (c + 0.1) * 1e3, color="0.85", lw=0)
ax.plot(dl * 1e12, RdB, "k", label="Single grating")
ax.plot(dl * 1e12, 2 * RdB, "k--", label="Two-stage cascade")
ax.set_xlim(-1200, 1200); ax.set_ylim(-60, 3)
ax.set_xlabel("Detuning (pm)"); ax.set_ylabel("Reflectance re peak (dB)")
ax.legend(loc="lower center", frameon=True, framealpha=1, edgecolor="none")
ax.grid(lw=0.3, color="0.8"); fig.tight_layout(pad=0.3)
fig.savefig(os.path.join(OUT, "fig_bragg.pdf"))

# Fig. 3: grating-induced OAM crosstalk vs charge and tilt
ls = np.arange(1, 8)
fig, ax = plt.subplots(figsize=(3.45, 2.7))
for t, mk in ((0.5, "o"), (2, "s"), (5, "^")):
    o = m.tilt_crosstalk(t, ells=tuple(ls))
    x1 = [10 * np.log10(max(o[l][1], o[l][-1])) for l in ls]
    x2 = [10 * np.log10(max(o[l][2], o[l][-2])) for l in ls]
    ax.plot(ls, x1, "k-", marker=mk, ms=3.5, mfc="white", label=f"{t}$^\\circ$, $|\\Delta\\ell|=1$")
    ax.plot(ls, x2, "k--", marker=mk, ms=3.5, mfc="k", label=f"{t}$^\\circ$, $|\\Delta\\ell|=2$")
ax.axhline(-30, color="k", ls=":", lw=0.8)
ax.set_xlabel("Incident charge $|\\ell|$"); ax.set_ylabel("Crosstalk (dB)")
ax.set_ylim(-75, 0); ax.set_xlim(0.7, 7.3)
ax.legend(ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.0), fontsize=6,
          columnspacing=0.8, handlelength=2.2)
ax.grid(lw=0.3, color="0.8"); fig.tight_layout(pad=0.3)
fig.savefig(os.path.join(OUT, "fig_joint.pdf"))

# Fig. 4: misalignment
a = np.linspace(0.005, 0.4, 60)
res = [m.misalignment_spectrum(v) for v in a]
fig, ax = plt.subplots(figsize=(3.45, 2.3))
for k, st in ((1, "-"), (2, "--"), (3, "-.")):
    ax.plot(a, [10 * np.log10(max(r[k], r[-k])) for r in res], "k" + st, label=f"$\\ell\\pm{k}$")
ax.plot(a, [10 * np.log10(r[0]) for r in res], "k:", lw=1.4, label="Own-mode loss")
ax.axhline(-30, color="0.5", lw=0.6); ax.axvline(0.1, color="0.5", lw=0.6)
ax.set_xlabel("$\\delta/w_0$ or $\\alpha/\\theta_0$"); ax.set_ylabel("Relative power (dB)")
ax.set_ylim(-80, 2); ax.set_xlim(0, 0.4)
ax.legend(loc="lower right"); ax.grid(lw=0.3, color="0.8"); fig.tight_layout(pad=0.3)
fig.savefig(os.path.join(OUT, "fig_misalign.pdf"))
print("Wrote figures to", OUT)
