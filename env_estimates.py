"""Mechanical and thermal estimates for Section 6 of
"Toward all-optical spacecraft nodes" (F. M. Matlovich), and Fig. 5.

Closed-form estimates only. Every assumption is a named constant below.
Run:  python env_estimates.py      (writes figures/fig_release.pdf)
"""
import os
import numpy as np

G = 9.80665                 # m/s^2
SIGMA = 5.670374e-8         # W/m^2/K^4

# ---- Reference bench and components (author's assumptions) -----------------
BENCH_L, BENCH_W = 0.5, 0.3     # bench length and width [m]
TILT_ALLOC = 49e-6              # beam-tilt allocation of Sec. 5.1 [rad]
RELEASE_SHARE = 0.5             # share of that allocation given to 1-g release
RHO_GLASS = 3000.0              # bounding density of silicate glass [kg/m^3]
BLOCK_H = 10e-3                 # grating block height normal to its bond [m]
BOND_A = 10e-3 * 8e-3           # bond face [m^2]
Q_AMP = 10.0                    # dynamic amplification at resonance
ADHESIVE_SHEAR = 3200 * 6894.76 # EC-2216 B/A gray lap shear, 24 C [Pa]
P_CH, N_CH = 1e-3, 320          # optical power per channel [W], channels
ALPHA_ABS = 1e-3 * 100          # PTR absorption upper bound, 1e-3 /cm -> /m
D_VBG = 8e-3                    # grating thickness [m]
K_GLASS = 1.0                   # glass thermal conductivity [W/m/K]
H_JOINT = 1000.0                # bench-to-plate joint conductance [W/m^2/K]
T0 = 293.0                      # K
LOSS_DB = 5.87                  # worst-path insertion loss, Table 4


def gevs_psd(f):
    """GSFC-STD-7000B component random-vibration qualification ASD [g^2/Hz]."""
    f = np.asarray(f, float)
    p = np.where(f < 50, 0.026 * (f / 20) ** 2,
                 np.where(f <= 800, 0.16, 0.16 * (800 / f) ** 2))
    return np.where((f >= 20) & (f <= 2000), p, 0.0)


def miles_grms(fn, q=Q_AMP):
    """Miles' equation: rms acceleration of a single-mode system [g]."""
    return np.sqrt(np.pi / 2 * fn * q * gevs_psd(fn))


def release(fn, length):
    """Sag [m] and worst beam-angle error [rad] when a bench aligned in 1 g
    is released to 0 g. Simply supported, uniformly loaded beam:
    sag = (5 pi^4 / 384) g / omega1^2, end slope = 3.2 sag / L; two elements
    may tilt oppositely (x2) and a reflecting element doubles the deviation."""
    w = 2 * np.pi * fn
    sag = 5 * np.pi ** 4 / 384 * G / w ** 2
    return sag, 4 * 3.2 * sag / length


def fn_required(length, alloc=RELEASE_SHARE * TILT_ALLOC):
    k = 4 * 3.2 * 5 * np.pi ** 4 / 384 * G / length
    return np.sqrt(k / alloc) / (2 * np.pi)


def main():
    ff = np.logspace(np.log10(20), np.log10(2000), 200001)
    print(f"GEVS overall: {np.sqrt(np.trapezoid(gevs_psd(ff), ff)):.2f} grms")
    for fn in (500, 1000):
        s, th = release(fn, BENCH_L)
        print(f"release @ {fn} Hz: sag {s*1e6:.2f} um, beam error {th*1e6:.1f} urad")
    for L in (0.3, 0.5, 0.8):
        print(f"L = {L} m: f1 >= {fn_required(L):.0f} Hz")
    fb = fn_required(BENCH_L)
    gb = miles_grms(fb)
    tau_g = RHO_GLASS * BLOCK_H * G
    print(f"bench @ {fb:.0f} Hz: {gb:.1f} grms, 3-sigma {3*gb:.0f} g; shear {tau_g:.0f} Pa/g")
    for fm in (500, 1000, 2000):
        s = 3 * miles_grms(fm) * tau_g
        print(f"mount @ {fm} Hz: 3-sigma shear {s/1e3:.1f} kPa, margin x{ADHESIVE_SHEAR/s:.0f}")
    s = 3 * gb * Q_AMP * tau_g
    print(f"stacked: {s/1e3:.0f} kPa, margin x{ADHESIVE_SHEAR/s:.0f}")
    p = P_CH * N_CH
    q = p * ALPHA_ABS * D_VBG
    print(f"absorbed per grating {q*1e6:.0f} uW, rise {q*BLOCK_H/(K_GLASS*BOND_A)*1e3:.0f} mK; "
          f"all loss as heat {p*(1-10**(-LOSS_DB/10))*1e3:.0f} mW")
    a = 2 * BENCH_L * BENCH_W
    gc = H_JOINT * BENCH_L * BENCH_W
    for eps in (0.05, 0.9):
        gr = 4 * SIGMA * eps * T0 ** 3 * a
        for dtw in (5, 40):
            print(f"eps {eps}, wall swing {dtw} K: G_rad {gr:.3f} W/K, "
                  f"bench offset {dtw*gr/(gr+gc)*1e3:.1f} mK (G_c {gc:.0f} W/K)")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
    os.makedirs(out, exist_ok=True)
    fns = np.logspace(np.log10(150), np.log10(2000), 300)
    fig, ax = plt.subplots(figsize=(3.4, 2.4))
    for L, ls in ((0.3, "-"), (0.5, "--"), (0.8, ":")):
        ax.loglog(fns, release(fns, L)[1] * 1e6, "k", ls=ls, lw=1.1, label=f"L = {L} m")
    ax.axhline(RELEASE_SHARE * TILT_ALLOC * 1e6, color="#6B6B6B", lw=0.8)
    ax.text(2000, 45, "allocation, 24.5 µrad", color="#6B6B6B", fontsize=8,
            va="bottom", ha="right")
    ax.legend(loc="lower left", fontsize=8, frameon=False, handlelength=2.4)
    ax.set_xlabel("Bench first bending frequency (Hz)")
    ax.set_ylabel("Beam-angle error (µrad)")
    ax.set_xlim(150, 2100); ax.set_ylim(0.8, 600)
    ax.set_xticks([200, 500, 1000, 2000]); ax.set_xticklabels(["200", "500", "1000", "2000"])
    ax.set_yticks([1, 10, 100]); ax.set_yticklabels(["1", "10", "100"])
    ax.minorticks_off()
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.savefig(os.path.join(out, "fig_release.pdf"), bbox_inches="tight")


if __name__ == "__main__":
    main()
