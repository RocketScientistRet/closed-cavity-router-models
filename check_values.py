"""Recompute every numerical claim in the paper and print claimed vs computed."""
import numpy as np
from scipy.optimize import brentq
import models as m

db = lambda x: 10 * np.log10(x)
rows = []
add = lambda item, claim, val: rows.append((item, claim, val))

s = m.spectrum_metrics()
add("nu", "3.24", f"{s['nu']:.3f}")
add("Peak reflectance", "0.994", f"{s['peak']:.4f}")
add("FWHM (pm)", "257", f"{s['fwhm']*1e12:.1f}")
add("Worst sidelobe, single (dB)", "-17.3", f"{s['sidelobe_dB']:.2f}")
add("Worst sidelobe, two-stage (dB)", "~-35", f"{2*s['sidelobe_dB']:.2f}")
s5 = m.spectrum_metrics(d=5e-3, dn=3e-4)
add("Sidelobe d=5 mm, dn=3e-4 (dB)", "-13.5", f"{s5['sidelobe_dB']:.2f}")
add("Out-of-band, 2 neighbours, two-stage (dB)", "-31.6", f"{db(2*10**(2*s['sidelobe_dB']/10)):.2f}")

for t in (2, 5):
    o = m.tilt_crosstalk(t)
    x1 = [db(max(o[l][1], o[l][-1])) for l in o]
    x2 = [db(max(o[l][2], o[l][-2])) for l in o]
    own = [-db(o[l][0]) for l in o]
    add(f"{t} deg: |dl|=1 range (dB)", "-15 to -21" if t == 2 else "-", f"{max(x1):.1f} to {min(x1):.1f}")
    add(f"{t} deg: |dl|=2 range (dB)", "-35 to -47" if t == 2 else "about -17 at |l|=7", f"{max(x2):.1f} to {min(x2):.1f}")
    add(f"{t} deg: |dl|=2 at |l|=7, summed (dB)", "-" if t == 2 else "-15.6", f"{db(o[7][2]+o[7][-2]):.1f}")
    add(f"{t} deg: max own-mode loss (dB)", "<=0.3" if t == 2 else "2.3", f"{max(own):.2f}")
lp, p = m.received_inband(2)
add("2 deg: worst total at one receiver (dB)", "-35.4 used in budget", f"{db(p):.1f} (rx l={lp})")

sp = lambda a, mode="offset": m.misalignment_spectrum(a, mode=mode)
f = lambda a, d: db(sp(a)[d] + sp(a)[-d]) + 30
add("-30 dB limit, |dl|=2 (summed)", "0.16", f"{brentq(f, 0.01, 0.4, args=(2,), xtol=1e-3):.3f}")
add("-30 dB limit, |dl|=1 (summed)", "0.02", f"{brentq(f, 0.005, 0.2, args=(1,), xtol=1e-4):.3f}")
P = sp(0.1)
add("Crosstalk at 0.1, |dl|=2 per neighbour (dB)", "-38.9", f"{db(max(P[2], P[-2])):.1f}")
Pt = sp(0.1, "tilt")
add("Offset vs tilt identical", "yes", f"max diff {max(abs(P[k]-Pt[k]) for k in P):.1e}")

lam = m.LAMBDA
add("Thermal drift (pm/K)", "7.8-15.5", f"{lam*5e-6*1e12:.2f}-{lam*1e-5*1e12:.2f}")
for name, refr, claim in (("air", 2.7e-4, "9.2"), ("He", 3.2e-5, "1.1")):
    add(f"Gas deflection {name} (urad)", claim, f"{refr/293*100*0.1*1e6:.2f}")
add("Loss total (dB)", "5.87", f"{0.5+1.0+39*0.03+0.35+0.35+1.5+1.0:.2f}")
add("In-band power sum (dB)", "-26.2", f"{db(sum(10**(x/10) for x in (-38.9,-35.4,-30,-30))):.2f}")
dev = 2 * np.arcsin(m.N_GLASS * np.sin(np.deg2rad(2)))
add("Distance for 8 mm separation (mm)", "~77", f"{8/np.tan(dev):.1f}")

w = max(len(r[0]) for r in rows)
print(f"{'Item':<{w}}  {'Paper':<22}  Computed")
for r in rows:
    print(f"{r[0]:<{w}}  {r[1]:<22}  {r[2]}")
