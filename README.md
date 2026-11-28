# Closed-Cavity Holographic Router: Numerical Models

Code for the paper *Toward All-Optical Spacecraft Nodes: A Systems Approach to Closed-Cavity Holographic Routing for On-Orbit Computing and Inter-Satellite Links* by F. Merrill Matlovich (ORCID 0009-0009-0504-9536).

It reproduces Figs. 2–4 and every computed number in the paper, so anyone can check or extend the analysis.

**Version:** 2.0, matching the manuscript submitted to IEEE Transactions on Aerospace and Electronic Systems (November 2026) and its drafts v2.0 and v2.1. Draft v2.1 changed only text and references; no computed values changed.

## Contents

| File | Purpose |
|---|---|
| `models.py` | The three models: Kogelnik reflection-grating spectrum (Sec. IV-A), angular-spectrum model of a tilted volume Bragg grating acting on Laguerre–Gaussian modes (Sec. IV-B/C), and OAM spectrum of an offset or tilted beam (Sec. V-A). |
| `check_values.py` | Recomputes each numerical claim and prints it beside the value in the paper. |
| `make_figures.py` | Regenerates `fig_bragg.pdf`, `fig_joint.pdf` and `fig_misalign.pdf` in `figures/`. |

## Running

Requires Python 3.9+ with NumPy, SciPy and Matplotlib.

```
pip install -r requirements.txt
python check_values.py
python make_figures.py
```

`check_values.py` takes a few minutes, mostly for the 512 × 512 tilted-grating runs.

## Conventions and assumptions

- Reference design (Table II): λ = 1550 nm, PTR glass n = 1.49, grating thickness 8 mm, index modulation 2 × 10⁻⁴, beam waist 1 mm, LG modes with radial index 0.
- Tilted-grating model: 512 × 512 grid over a 14-mm window; free-space angles are converted to internal angles by dividing by n; evaluated at the on-axis Bragg wavelength. Results are converged to within 0.1 dB for windows of 10–20 mm.
- Crosstalk into ℓ ± Δℓ is reported per neighbor (the larger of +Δℓ and −Δℓ) unless labeled "summed."
- Misalignment model: 256 × 256 grid over 12 mm, in the waist plane.
- The models omit radial LG modes, polarization dependence at oblique incidence, absorption and scatter, inter-grating coupling, and fabrication errors, as stated in the paper.

## Provenance

The code was written with the assistance of Claude (Anthropic), as disclosed in the paper's Acknowledgment. It is released so the results can be checked independently.

## License

MIT License. See `LICENSE`.
