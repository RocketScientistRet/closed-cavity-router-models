"""Numerical models for "Toward All-Optical Spacecraft Nodes: A Systems Approach to
Closed-Cavity Holographic Routing for On-Orbit Computing and Inter-Satellite Links"
(F. M. Matlovich).

Three models are implemented:
  1. Kogelnik reflection-grating spectrum (Section IV-A, Fig. 2).
  2. Angular-spectrum model of a tilted volume Bragg grating acting on
     Laguerre-Gaussian (LG) modes (Section IV-B/C, Fig. 3).
  3. OAM spectrum of a laterally offset or tilted LG mode (Section V-A, Fig. 4).

All quantities are SI unless a name says otherwise.
"""
import numpy as np

# ---- Reference design point (Table II) -------------------------------------
LAMBDA = 1550e-9      # vacuum wavelength [m]
N_GLASS = 1.49        # PTR glass index
D_VBG = 8e-3          # grating thickness [m]
DN_VBG = 2e-4         # index modulation
W0 = 1e-3             # beam waist [m]
GRID_N = 512          # FFT grid size
GRID_L = 14e-3        # FFT window width [m]


# ---- 1. Kogelnik reflection grating -----------------------------------------
def kogelnik_r(nu, xi):
    """Amplitude reflection coefficient of a lossless unslanted reflection grating."""
    s = np.sqrt(nu**2 - xi**2 + 0j)
    return -1j * nu * np.sinh(s) / (s * np.cosh(s) + 1j * xi * np.sinh(s))


def coupling(d=D_VBG, dn=DN_VBG, lam=LAMBDA):
    return np.pi * dn * d / lam


def dephasing(dlam, d=D_VBG, n=N_GLASS, lam=LAMBDA):
    return 2 * np.pi * n * d / lam**2 * dlam


def reflectance(dlam, d=D_VBG, dn=DN_VBG, n=N_GLASS, lam=LAMBDA):
    return np.abs(kogelnik_r(coupling(d, dn, lam), dephasing(dlam, d, n, lam)))**2


def spectrum_metrics(d=D_VBG, dn=DN_VBG, n=N_GLASS, lam=LAMBDA,
                     spacing=0.8e-9, window=0.1e-9):
    """Peak reflectance, FWHM, and worst sidelobe within +/-window of the
    adjacent channel centres (relative to peak, dB)."""
    dl = np.linspace(-1.5 * spacing, 1.5 * spacing, 600001)
    R = reflectance(dl, d, dn, n, lam)
    pk = R.max()
    half = dl[R >= pk / 2]
    m = np.abs(np.abs(dl) - spacing) <= window
    return dict(nu=coupling(d, dn, lam), peak=pk, fwhm=half.max() - half.min(),
                sidelobe_dB=10 * np.log10(R[m].max() / pk))


# ---- Grid and LG modes ------------------------------------------------------
def make_grid(N=GRID_N, L=GRID_L):
    x = (np.arange(N) - N / 2) * L / N
    X, Y = np.meshgrid(x, x)
    f = np.fft.fftfreq(N, L / N)
    FX, FY = np.meshgrid(f, f)
    return X, Y, FX, FY


def lg_mode(X, Y, ell, w0=W0, x0=0.0, tilt_x=0.0, lam=LAMBDA):
    """Normalized LG_{p=0}^{ell} mode at its waist, optionally offset by x0 [m]
    and tilted by tilt_x [rad] about the y axis."""
    R = np.hypot(X - x0, Y)
    PH = np.arctan2(Y, X - x0)
    E = (np.sqrt(2) * R / w0)**abs(ell) * np.exp(-R**2 / w0**2) * np.exp(1j * ell * PH)
    if tilt_x:
        E = E * np.exp(1j * 2 * np.pi / lam * tilt_x * X)
    return E / np.sqrt(np.sum(np.abs(E)**2))


def overlap_power(a, b):
    return np.abs(np.vdot(a, b))**2


# ---- 2. Tilted VBG acting on LG modes ---------------------------------------
def tilted_vbg_transfer(tilt_deg, FX, FY, dlam0=0.0, lam=LAMBDA, n=N_GLASS,
                        d=D_VBG, dn=DN_VBG):
    """Reflection transfer function in the angular-spectrum domain, Eq. (5)-(6).
    Free-space angles are converted to internal angles by dividing by n."""
    tt = np.deg2rad(tilt_deg)
    tx = lam * FX / n
    ty = lam * FY / n
    dl_eff = dlam0 - lam * (tt * tx + 0.5 * (tx**2 + ty**2))
    return kogelnik_r(coupling(d, dn, lam), dephasing(dl_eff, d, n, lam))


def tilt_crosstalk(tilt_deg, ells=(1, 3, 5, 7), dells=(-2, -1, 0, 1, 2),
                   N=GRID_N, L=GRID_L, w0=W0):
    """Returns {ell: {dell: P(ell -> ell+dell)}} for the reflected beam."""
    X, Y, FX, FY = make_grid(N, L)
    H = tilted_vbg_transfer(tilt_deg, FX, FY)
    out = {}
    for ell in ells:
        Er = np.fft.ifft2(H * np.fft.fft2(lg_mode(X, Y, ell, w0)))
        out[ell] = {de: overlap_power(lg_mode(X, Y, ell + de, w0), Er) for de in dells}
    return out


def received_inband(tilt_deg, charges=(-7, -5, -3, -1, 1, 3, 5, 7),
                    N=GRID_N, L=GRID_L, w0=W0):
    """Worst-case total grating crosstalk at one receiver from all other sources."""
    X, Y, FX, FY = make_grid(N, L)
    H = tilted_vbg_transfer(tilt_deg, FX, FY)
    Er = {l: np.fft.ifft2(H * np.fft.fft2(lg_mode(X, Y, l, w0))) for l in charges}
    tot = {lp: sum(overlap_power(lg_mode(X, Y, lp, w0), Er[l]) for l in charges if l != lp)
           for lp in charges}
    lp = max(tot, key=tot.get)
    return lp, tot[lp]


# ---- 3. Misalignment --------------------------------------------------------
def misalignment_spectrum(a, ell=3, mode="offset", N=256, L=12e-3, w0=W0, lam=LAMBDA):
    """OAM spectrum {dell: power} for normalized misalignment a
    (offset a*w0, or tilt a*theta0 with theta0 = lam/(pi*w0))."""
    X, Y, _, _ = make_grid(N, L)
    if mode == "offset":
        E = lg_mode(X, Y, ell, w0, x0=a * w0)
    else:
        E = lg_mode(X, Y, ell, w0, tilt_x=a * lam / (np.pi * w0))
    return {de: overlap_power(lg_mode(X, Y, ell + de, w0), E) for de in range(-3, 4)}
