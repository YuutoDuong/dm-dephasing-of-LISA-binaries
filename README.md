# Detection Is Not Attribution: dark-matter dephasing of LISA binaries

**If LISA sees that a black-hole binary is dephased by a dark-matter cloud, can it tell *which*
process did it?**

This repository holds the analysis code for

> N. K. Duong and A. Chaulagain, *Detection Is Not Attribution: Dynamical Friction in LISA
> Dephasing from Self-Interacting Scalar Dark-Matter Clouds* (2026), manuscript v3.3.
> arXiv identifier to be added.

The paper asks whether a LISA detection of a dark-matter dephasing can also confirm the
individual channels that a cloud model predicts. It focuses on dynamical friction versus
accretion in the self-interacting scalar-cloud model of Boudon, Brax, Valageas & Wong
(Phys. Rev. D **109**, 043504, 2024).

**Release 1.2.1, in the folder [`v1.2.1/`](v1.2.1), reproduces every figure, table and number
in the paper.** The other files are earlier versions, kept for the record.

<p align="center">
  <img src="v1.2.1/fig3_ellipse.png" width="430" alt="Joint error ellipse of the accretion and friction amplitudes">
  <br><em>Figure 3 of the paper: with both amplitudes free, the joint 1σ ellipse of accretion and
  friction collapses onto a line (semi-axes 0.71 and 90 in units of the single-channel errors).</em>
</p>

---

## Contents

- [Main results](#main-results)
- [Reproduce the paper](#reproduce-the-paper)
- [What each script produces](#what-each-script-produces)
- [Physics summary](#physics-summary)
- [Validation](#validation)
- [Repository structure](#repository-structure)
- [Version history](#version-history)
- [Limitations](#limitations)
- [How to cite](#how-to-cite)
- [References](#references)
- [Authors](#authors)
- [License](#license)

---

## Main results

- **The two channels have almost the same shape.** Friction and high-frequency accretion share
  the $f^{-16/3}$ dependence (effective $-5.5$PN) and differ only by a slowly varying Coulomb
  logarithm. With both amplitudes free, their correlation is $r_{AB}\simeq-0.9999$ for an
  intermediate mass-ratio inspiral (IMRI, $10^4+10\,M_\odot$) and an extreme one (EMRI,
  $10^5+10\,M_\odot$), an attribution penalty of 82 and 64. The exact likelihood, a 3.5PN phase
  and spins leave this intact. The joint error on friction does not depend on the cloud's sound
  speed at all.
- **At the fiducial sound speed, friction is far too small.** It is $10^{-11}$ (IMRI) and
  $10^{-17}$ (EMRI) of the signal. Measuring it would take densities $6\times10^{6}$ and
  $5\times10^{13}$ times beyond the point where the linearized model stops applying.
- **Fast-sounding clouds are the exception.** For a sound speed $c_s\approx(0.045$–$0.09)\,c$
  the primary accretes in its self-regulated regime, accretion no longer swamps friction, and
  the IMRI's friction becomes measurable at $\rho_0\approx6.5\times10^{-8}\,\mathrm{g\,cm^{-3}}$.
  It passes the exact-likelihood, modelling-error and spin tests. The EMRI's friction is not
  measurable at any sound speed.
- **A Fisher forecast is not enough at moderate mass ratios.** For a $10^4\,M_\odot$ primary at
  signal-to-noise ratio 30, friction is measurable for $q\approx12$–23 ($q\approx12$–30 with a
  resummed phase). For a $10^5\,M_\odot$ primary the Fisher window $q\approx11$–17 disappears
  under the exact likelihood and comes back only for louder signals.

<p align="center">
  <img src="v1.2.1/fig7_sound_speed.png" width="860" alt="Detection, validity and friction thresholds versus the cloud's sound speed">
  <br><em>Figure 7 of the paper: the density needed to measure friction (orange) drops below the
  model's validity limit (blue) only in fast-sounding clouds; the shaded band in (a) passes every test.</em>
</p>

## Reproduce the paper

You need Python 3 with `numpy`, `scipy` and `matplotlib`. The symbolic check also needs `sympy`
and `mpmath`, and the MCMC of Table 5 needs `emcee`.

```bash
pip install -r v1.2.1/requirements.txt
```

The four scripts must stay together in one folder, with exactly these names: they load each
other by file name. Run them from inside that folder:

```bash
cd v1.2.1
```

```bash
python3 dm_dephasing_complete.py
```

```bash
python3 robustness_checks.py
```

```bash
python3 extra_checks_v33.py
```

```bash
python3 derivation_check_sympy.py
```

Each script prints its results and writes its figures and CSV files into the folder it is run
from.

**Google Colab.** Upload the four `.py` files into the session with the folder icon on the left,
then run each one in a cell, for example `!python3 dm_dephasing_complete.py`. Colab already has
NumPy, SciPy, Matplotlib and SymPy; run `!pip install emcee` first if you switch on the MCMC.

## What each script produces

| Script | Run time | Paper content | Files written |
|---|---|---|---|
| `dm_dephasing_complete.py` | about 6 s with `RUN_REVISION = False`; a few minutes with the default `True` | Figs. 1–6; Tables 2–4 and 6–8; Table 5 with `RUN_MCMC = True` (adds about a minute and a half) | `fig1_noise_bands.png` … `fig6_friction_visibility.png`; `table4_comparison.csv` (Table 3), `results_systems.csv` (Table 4), `results_physical.csv` (Table 7), `window_scan.csv` (Table 8), `sweep_mass.csv` (Fig. 4), `sweep_fdfplus.csv` (Fig. 5). Tables 2, 5 and 6 are printed. |
| `robustness_checks.py` | one to two minutes; `--skip-exact` skips the slowest check | Sections 4.9–4.10: Fig. 7 and Tables 9–10 | `robustness_fig_sound_speed.png` (Fig. 7), `robustness_R*.csv` |
| `extra_checks_v33.py` | about half a minute; `--skip-exact` leaves a few seconds | The attribution penalty with a 3.5PN phase and spins (Secs. 4.10 and 5.3); the $c_s/c$ column of Table 10; the exact-likelihood scan across the moderate mass-ratio windows (Sec. 4.10) | printed only |
| `derivation_check_sympy.py` | a few seconds | A symbolic re-derivation of the phase terms, Eqs. (8) and (11)–(13), from the force laws of Boudon et al. | printed only |

Settings at the top of `dm_dephasing_complete.py`:

| Setting | Default | Effect |
|---|---|---|
| `RUN_MCMC` | `False` | `True` samples the exact likelihood with `emcee` (Table 5) |
| `RUN_REVISION` | `True` | Runs Part F, extra checks added in 1.2.0. Part F also writes `fig7_microphysics_scan.png`, `fig8_attributability_map.png` and `revision_*.csv`; these are **not** Figs. 7–8 of the paper. Set it to `False` to reproduce only the paper's Figs. 1–6 and tables. |
| `FIG6_PANEL_B` | `"validity"` | Panel (b) of Fig. 6 as in the paper; `"bias"` draws an alternative panel |
| `SHOW_FIGURES` | `True` | Shows the figures inline when run in a notebook |

The seven `fig*.png` files in [`v1.2.1/`](v1.2.1) are the figures exactly as they appear in the
paper. Running `dm_dephasing_complete.py` in that folder regenerates Figs. 1–6 under the same
names; `robustness_checks.py` writes Fig. 7 as `robustness_fig_sound_speed.png`.

## Physics summary

Every dark-matter phase term is transcribed from a single source, Boudon et al. (2024), so that
the channels being compared are defined compatibly:

| Channel | Phase term | Effective PN order | Boudon et al. |
|---|---|---|---|
| Vacuum (to 1PN) | $\Psi_{\rm gw}=\frac{3}{128}\,x^{-5/3}\left[1+\dots\right]$ | 0 | Eq. (4.16) |
| Cloud self-gravity | $\propto\rho_0\,x^{-11/3}$ | $-3$ | Eq. (4.18) |
| Accretion, low $f$ (subsonic) | $\propto\rho_a\,x^{-13/3}$ | $-4$ | Eq. (4.19) |
| Accretion, high $f$ (supersonic) | $\propto\rho_0\,x^{-16/3}$ | $-5.5$ | Eq. (4.19) |
| Dynamical friction | $\propto\rho_0\,x^{-16/3}\left[1+\frac{304}{105}\ln\frac{f}{f^{+}_{\rm df}}+\dots\right]$ | $-5.5$ | Eq. (4.20) |

Here $x=\pi G\mathcal{M}f/c^3$, and $\rho_a=y\rho_0$ with $y=c^2/c_s^2$. The detector model is the
analytic LISA sensitivity of Robson, Cornish & Liu (2019) in its low-frequency form, with the
four-year galactic foreground. Fisher matrices use the phase-only form of Boudon et al.
Eq. (5.3) and are inverted after normalization to unit diagonal.

## Validation

Before reporting anything, `dm_dephasing_complete.py` checks its inputs against published values:

| Check | This code | Reference |
|---|---|---|
| LISA noise floor $\sqrt{S_n}$ at 7 mHz | $1.18\times10^{-20}\,\mathrm{Hz^{-1/2}}$ | $\sim1.2\times10^{-20}$ (Robson et al.) |
| $\Psi_{\rm halo}/\Psi_{\rm gw}$ at 1 Hz | $2.45\times10^{-8}$ | $\sim2\times10^{-8}$ (Boudon et al., Eq. 4.21) |
| $\lvert\Psi_{\rm acc}\rvert/\Psi_{\rm gw}$ at 1 Hz, $q=10^3$ | $1.22\times10^{6}$ | $\sim1.0\times10^{6}$ (Boudon et al., Eq. 4.23) |
| The six LISA detection thresholds | all within a factor of 2, four within 20 % | Boudon et al., Table IV |
| $\sigma_{\rm joint}/\sigma_{\rm single}$ against $(1-r_{AB}^2)^{-1/2}$ | 63.8569 | 63.8569 (exact identity) |

## Repository structure

```
.
├── v1.2.1/                            current release; reproduces manuscript v3.3
│   ├── dm_dephasing_complete.py       main pipeline: Figs. 1–6, Tables 2–8
│   ├── robustness_checks.py           Secs. 4.9–4.10: Fig. 7, Tables 9–10
│   ├── extra_checks_v33.py            penalty with spins; c_s at window edges; q scan
│   ├── derivation_check_sympy.py      symbolic check of the phase terms
│   ├── requirements.txt               Python packages
│   └── fig1_noise_bands.png …         the seven figures as they appear in the paper
│       fig7_sound_speed.png
├── code_doc.pdf                       block-by-block code documentation (written for 1.0)
├── Theoretical_Report_Chaulagain.docx theory report (A. Chaulagain)
├── LICENSE.txt                        MIT License
│
│   Earlier versions, kept for the record and superseded by 1.2.1:
├── dm_dephasing_YD.py                 1.0 single-file version (shape analysis)
├── figures/                           figures of 1.0 (older numbering and style)
├── repo_update_v1.1.0/                1.1.0 scripts: physical amplitudes, validity, MCMC
└── v1.2.0.py                          the 1.1.0 code as one Colab file (tag 1.2.0)
```

## Version history

| Tag | What it contains |
|---|---|
| `1.2.1` | Current. Reproduces manuscript v3.3: all figures in one style, the whole range of sound speeds and the exact-likelihood, modelling-error and spin checks (Secs. 4.9–4.10), the symbolic check, a corrected friction-window flag ($\nu<0.16$) and a large-$q$ validation check. |
| `1.2.0` | `v1.2.0.py`, which is the 1.1.0 code in one file. Superseded by 1.2.1. |
| `1.1.1` | `repo_update_v1.1.0/`: physical amplitudes and the consistency test, the domain of validity, the moderate mass-ratio window scan, the MCMC check and the reproduction of Boudon et al.'s Table IV. |
| `1.0.1` | `dm_dephasing_YD.py` and `figures/`: the shape analysis (Figs. 1–5 of the first draft). |

## Limitations

- Circular orbits; dark-matter phase terms at Newtonian order; a static cloud that does not
  respond to the binary; non-relativistic accretion and friction laws.
- The phase is linearized in the density. A small fractional change in the frequency drift,
  $|\delta|<0.1$, is necessary but not sufficient for the friction test (Sec. 4.10);
  `robustness_checks.py` implements a resummed phase, $\Psi''=\Psi''_{\rm gw}/(1+\delta)$.
- The Fisher matrix can overstate attribution near a degeneracy: for a $10^5\,M_\odot$ primary at
  signal-to-noise ratio 30 it predicts a window that the exact likelihood removes.
- The exact-likelihood checks use a noise-free injection, a fixed amplitude and flat priors.

## How to cite

If you use this code, please cite the paper (the arXiv identifier will be added once it is
posted) and the code release:

```bibtex
@article{DuongChaulagain2026,
  author = {Duong, Ngoc Khoa and Chaulagain, Aaryan},
  title  = {Detection Is Not Attribution: Dynamical Friction in {LISA} Dephasing
            from Self-Interacting Scalar Dark-Matter Clouds},
  year   = {2026}
}

@misc{DuongCode2026,
  author       = {Duong, Ngoc Khoa and Chaulagain, Aaryan},
  title        = {Dark-Matter Dephasing of {LISA} Binaries: Fisher-matrix pipeline
                  for environmental mechanism attribution},
  howpublished = {\url{https://github.com/YuutoDuong/dm-dephasing-of-LISA-binaries}},
  note         = {Release 1.2.1},
  year         = {2026}
}
```

## References

1. A. Boudon, P. Brax, P. Valageas and L. K. Wong, "Gravitational waves from binary black holes
   in a self-interacting scalar dark matter cloud," *Phys. Rev. D* **109**, 043504 (2024).
   [arXiv:2305.18540](https://arxiv.org/abs/2305.18540)
2. T. Robson, N. J. Cornish and C. Liu, "The construction and use of LISA sensitivity curves,"
   *Class. Quantum Grav.* **36**, 105011 (2019). [arXiv:1803.01944](https://arxiv.org/abs/1803.01944)
3. C. Cutler and É. É. Flanagan, "Gravitational waves from merging compact binaries: How
   accurately can one extract the binary's parameters from the inspiral waveform?,"
   *Phys. Rev. D* **49**, 2658 (1994).
4. C. Cutler and M. Vallisneri, "LISA detections of massive black hole inspirals: Parameter
   extraction errors due to inaccurate template waveforms," *Phys. Rev. D* **76**, 104018 (2007).
5. D. Foreman-Mackey, D. W. Hogg, D. Lang and J. Goodman, "emcee: The MCMC Hammer,"
   *Publ. Astron. Soc. Pac.* **125**, 306 (2013).

## Authors

- **Duong Ngoc Khoa**, VNU University of Science, Hanoi, Vietnam. yuutoduong@gmail.com
- **Aaryan Chaulagain**, Xavier International College, Kathmandu, Nepal.
  chamlagainaaryan319@gmail.com

This work was carried out during an internship at the Phenikaa Institute for Advanced Study,
Phenikaa University, under the supervision of Assoc. Prof. Nguyen Quynh Lan. The robustness
checks, the 1.2.x revisions of the code and parts of the paper's revised text were prepared with
the assistance of an AI model (Claude, Anthropic); the authors take full responsibility for them.

## License

MIT License; see [`LICENSE.txt`](LICENSE.txt).
