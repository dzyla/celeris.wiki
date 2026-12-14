# Sharpen: B-factor, FSC weighting and local resolution

## In plain words

The map that comes out of a refinement is blurred, although the fine detail is in it. Movement, damage and small
errors have weakened the fine detail more than the coarse shape. **Sharpening** turns it back up, so that the side
chains of the protein become visible.

The program measures from the map how much was lost, and how fine a detail can still be trusted, and it stops there.
It also shows which regions of the map are sharper than others. Every refinement already sharpens its own map, so this
step is for when you want another mask or another strength. If the map looks grainy and full of small disconnected
dots, it has been sharpened too much.

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/sharpen.html#demo-sharpen) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). An 18 Å thick layer of a simulated map of beta-galactosidase (PDB 5A1A) from 200,000 particles, blurred with a B-factor of 150 Å². The plot shows how strong each detail size is, on a logarithmic scale, in your map and in the real protein. How much is noise can be told exactly here because the protein is known.


Three things to try:

1. **Sharpen slowly.** The blue curve lifts towards the dashed one and the chain becomes clearer. Soon the noise grows
   faster than the protein, because the finest waves hold nothing else.
2. **Tick the box.** The two half maps tell the program which detail is real ([[Resolution: the Fourier shell correlation|fsc]]). With the rest left out, the
   map can be sharpened by the full 150 Å² without drowning in noise. Celeris does this too.
3. **Go on to 400 Å².** Even with the box ticked the map breaks up into dots. This is what an oversharpened map looks
   like.

## The problem

A reconstruction's amplitudes fall with resolution much faster than the structure's: the image envelope, the detector,
beam-induced motion, alignment errors and flexibility all multiply the signal by something close to
$\exp(-B s^2/4)$. The map is then correct but blurred: the side chains are in the phases but invisible. Boosting the
high frequencies brings them out; the question is by how much. Too little leaves the map blurred, too much amplifies
noise into false detail, and past the resolution where the half maps stop agreeing there is only noise to boost. The
*Sharpen and local resolution* job (post-processing) turns two half maps into the map one looks at and the numbers one
reports: the resolution from the mask-corrected FSC ([[Resolution: the Fourier shell correlation|fsc]]), a B-factor from a Guinier plot, a map corrected for the
detector, sharpened and weighted shell by shell by its FSC, and a local-resolution map with a locally filtered map.
Every refinement already sharpens its own map with the same code; this job is for another mask, another B-factor, or a
map imported with its half maps.

## The idea in simple terms

Picture a photograph taken through frosted glass: the outlines are there, the fine texture is faded. Sharpening turns
the fine detail back up, by a factor that grows with how fine it is. The B-factor sets how fast the factor grows; it is
read from the map itself, from how fast its amplitudes fall off. A second factor, the FSC weight, turns each resolution
back down by how much of it is signal, so that the boost stops where the half maps stop agreeing. The page on
[[Masks, B-factors and sharpening|masks-sharpening]] explains B-factors, masks and local resolution in general; this page describes what the job
computes.

## The model

**Resolution.** The FSC of the masked half maps, corrected for the mask's own correlation by phase randomisation from
the shell where the unmasked FSC falls below 0.8 (Chen et al. 2013), crosses 0.143 at the reported resolution
([[Resolution: the Fourier shell correlation|fsc]] explains the correction and the threshold).

**B-factor (Guinier plot).** With $A(s)$ the amplitude of the shell at spatial frequency $s$ (Å⁻¹), the plot of
$\ln A$ against $s^2$ is close to a straight line at high resolution,

$$\ln A(s) = c - \frac{B}{4} s^2$$

and the applied B-factor is $b = -B$ (Å², negative: it sharpens). Two ways to measure $A$: *empirical* (the default),
the RMS amplitude of the masked map, fitted from `fit_from_a` (10 Å) to the measured resolution; *relion*, the mean
amplitude of the unmasked map, FSC-weighted, fitted from `fit_from_a` to Nyquist. The *relion* method uses RELION's
FSC-weighted amplitudes but not the fit range of RELION's automatic B-factor, so it is not the same procedure. Both
divide by the detector's MTF first. The fit is repeated on the two halves of its range: a curved plot (membrane
proteins, flexible parts) has two B-factors, $b_{lower}$ and $b_{upper}$.

**The filter.** Each Fourier coefficient of the average of the halves at $|k| = s$ is multiplied by

$$H(s) = \frac{1}{\mathrm{MTF}(s)}\; e^{-b s^2 / 4}\; \sqrt{\frac{2\,\mathrm{FSC}(s)}{1 + \mathrm{FSC}(s)}}\; L(s)$$

The square root is the expected correlation of the full map with the truth (Rosenthal and Henderson 2003), the
figure-of-merit weight that keeps noisy shells down (zero past the FSC's first zero); $L$ is a cosine low-pass at the
resolution over `edge_shells` shells. Without an MTF correction the B-factor also has to make up for the detector, and
the middle resolutions are over-weighted.

**Local resolution.** At grid points inside the mask, and outside it wherever the average of the halves low-passed to
15 Å stands above the solvent noise, both half maps are cut out in a cube of about 7 times the global resolution,
multiplied by a Hann sphere, and their FSC crosses 0.143 at the local resolution (a windowed FSC, Cardone et al. 2013).
The locally filtered map blends maps low-passed at a ladder of resolutions, choosing per voxel by its smoothed local
resolution, and never filters a voxel finer than the global resolution. [[Masks, B-factors and sharpening|masks-sharpening]] describes the method and
its limits.

## A worked example

With $b$ = −53.5 Å² (the B fitted for a Refine3D of beta-galactosidase, EMPIAR-10204), the factor
$e^{-b s^2/4}$ is $e^{53.5 / (4 \times 36)}$ = 1.45 at 6 Å and $e^{53.5 / (4 \times 9)}$ = 4.42 at 3 Å: detail at 3 Å
is raised three times as much as detail at 6 Å. At the resolution the FSC weight is
$\sqrt{2 \times 0.143 / 1.143}$ = 0.50, so the net gain there is about 2.2, and it falls to zero within `edge_shells`
shells past it.

Figure 1 shows the whole procedure on simulated half maps: the Guinier plot and its fit, the amplitudes after
sharpening, and the map at no B, at the fitted B and at twice it.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/sharpen-guinier.svg"><img src="figures/sharpen-guinier.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* Sharpening simulated half maps (box 64 at 1 Å per voxel, resolution 3.0 Å in a soft mask). Left: the Guinier plot of the masked average of the halves, its straight-line fit from 10 Å to the resolution (applied B = 4 × slope = −106 Å²), and the amplitudes after sharpening. Right: a 7 Å slab of the map filtered with the FSC weight at B = 0, at the fitted B, and at twice it. Computed with `celeris.sharpen.postprocess`.


## The algorithm

1. Read the half maps and take the mask: `auto`, the input job's own mask file (a refinement's is the mask its
   resolution is reported in, so the B is the one the refinement reported; an imported map's is the one imported with
   it), else, with a warning, as `halves`; `halves`, made from the half maps (low-passed to 15 Å, thresholded at
   5 noise standard deviations of the half difference, small pieces dropped, grown by 3 Å, with a soft edge of
   max(8 Å, 6 px)); `refine`, the input job's mask; or a MaskCreate job or an .mrc file. A helical refinement whose mask
   is on another grid than its half maps is refused with `auto`.
2. Find the last shell with data; compute the unmasked, masked, randomised and corrected FSCs; read the resolution.
3. Measure the shell amplitudes, divide by the MTF, fit the Guinier line, and take $b$ (or the given `b_factor`).
4. Build $H(s)$ and filter the average of the halves: `sharpened.mrc` (whole box) and `sharpened_masked.mrc`.
5. Check the share of the 15 Å low-passed density outside the mask, the randomised FSC at the resolution (the mask's
   own correlation), the quality and curvature of the Guinier fit, and single-shell FSC dips.
6. Local resolution and the locally filtered map, unless the corrected FSC never falls below 0.143 before Nyquist.
   Local values finer than 1.1 times Nyquist are reported as bounds (`at_bound`, their share of the mask).
7. With `local`: the locally sharpened map (`sharpened_local.mrc`, [Local sharpening](#local-sharpening)), from the
   local resolution of step 6 (measured for it alone when `local_res` is off).

## Local sharpening

**The problem.** One B-factor fits the average falloff of the whole mask. A well-ordered core falls more slowly than
the average and a flexible domain faster, so the global map over-sharpens the core's noise and leaves the flexible
domain blurred; its Guinier plot is then curved (the `b_lower` / `b_upper` warning). With `local` model_free or model,
the job also writes `sharpened_local.mrc`, in which each region is sharpened by its own falloff and cut at its own
local resolution, in the manner of LocScale (Jakobi et al. 2017) and its model-free mode (Bharadwaj et al. 2026).

**The model.** The average of the halves (divided by the MTF) is split into bands $y_j$ a quarter octave apart from
10 Å up (the partition of unity of [[Local regularisation of refinement references|localreg]]); the band below 10 Å is kept as it is. In each band the
local power $P_j(x)$ is $y_j^2$ averaged in a Gaussian window of 1.5 wavelengths of the band, the local noise $N_j(x)$
is the same average of the band of half the halves' difference, and the signal is $S_j = \max(P_j - N_j, 0)$. Each
voxel's falloff is a weighted straight-line fit of $\ln \sqrt{S_j / (n_j R_j^2)}$ against $s_j^2$ over the bands up
to its local resolution (weights $S_j / P_j$, $n_j$ the number of Fourier terms in band $j$), whose slope gives the
local B-factor $b(x)$ relative to the reference $R$. Model-free, $R$ is a generic atomic profile: the mean squared
electron scattering factor of randomly placed atoms of average protein composition (Wilson 1949; Peng et al. 1996;
Bharadwaj and Jakobi 2022 describe the profile of real proteins). Model-based, the reference is the model map's own
local band amplitude (one fit of $\ln \sqrt{S_j / P^{model}_j}$, so map and model share weights and bands), and each
region falls as the model map does there. The field
$b(x)$ is smoothed (a Gaussian of twice the global resolution). Only its differences are kept: each voxel's value
minus the median inside the mask, limited to $\pm 4 r^2 \ln 1.5$ Å² (14.6 Å² at $r$ = 3 Å: at the global
resolution $r$ a region's band is raised or lowered at most 1.5 times against the global B, less the part below the
10 Å anchor, so two regions differ by at most $1.5^2$), added to the global B of the Guinier fit
expressed against the same reference (model-free) or to that median (model-based). Fits that end at 5-6 Å read the
falloff steeper than a fit to the global resolution, because a protein's profile between 10 and 5 Å is not the
reference's; without the global centre a receptor-G protein complex (EMD-53561) read −382 Å² against the global
−133 Å² and its map-model FSC fell by 0.075 at 8-5.9 Å. The output is

$$\hat{\rho}(x) = y_0(x) + \sum_j e^{-b(x)(s_j^2 - s_0^2)/4}\, \sqrt{S_j(x) / P_j(x)}\, L_j(x)\, y_j(x)$$

with $\sqrt{S_j / P_j}$ the local figure-of-merit weight (Rosenthal and Henderson 2003 at the local SNR) and $L_j$ a
cosine edge from the voxel's local resolution to one band beyond it. The local resolution is the job's own
(localres.mrc), smoothed in log by a Gaussian of the global resolution and never finer than it.

**Measured** on eleven public data sets with models: five Celeris refinements used for development
(beta-galactosidase EMPIAR-10204, T20S EMPIAR-10025, HCN1 EMPIAR-10081, CB1 EMPIAR-10288 and INX-6 EMPIAR-10291, scored
against their fitted models) and six EMDB entries with deposited half maps and models (mask from the halves), chosen
before any result in two groups of three. The first group (EMD-42593, EMD-53561, a receptor-G protein complex, and
EMD-55132) was used while the method was developed (EMD-53561 is the failure case described above); the second (EMD-45780, EMD-64756, EMD-73503) was held out for the final version and run once. Scores against
the model: map-model FSC in the model mask averaged over 8 Å to 1.5 r (low), 1.5 r to 1.15 r (mid) and 1.15 r to r
(high), r the global resolution; Q-score (Pintilie et al. 2020); EMRinger (Barad et al. 2015); and the map-model
correlation over the quarter of the residues with the worst local resolution. Differences from the global map
(`sharpened.mrc`):

| Data set | r (Å) | map-model FSC low / mid / high | Q | EMRinger | CC, worst quarter | locally filtered: FSC high / Q | LocScale 2.0: FSC high / Q | Phenix: FSC high / Q |
|---|---|---|---|---|---|---|---|---|
| EMPIAR-10204 | 3.03 | +0.001 / +0.001 / +0.026 | +0.003 | -0.182 | +0.072 | +0.037 / +0.009 | -0.002 / -0.091 | +0.025 / -0.014 |
| EMPIAR-10025 | 2.96 | +0.002 / +0.002 / +0.031 | +0.009 | -0.179 | +0.066 | +0.037 / +0.010 | -0.024 / -0.066 | +0.005 / -0.010 |
| EMPIAR-10081 | 3.78 | -0.006 / +0.002 / +0.036 | +0.004 | +0.192 | +0.097 | +0.024 / +0.008 | +0.015 / -0.012 | -0.068 / -0.044 |
| EMPIAR-10288 | 3.81 | -0.003 / -0.001 / +0.022 | +0.005 | +0.087 | +0.056 | +0.022 / +0.008 | +0.010 / -0.013 | -0.061 / -0.048 |
| EMPIAR-10291 | 3.48 | -0.002 / +0.005 / +0.011 | +0.004 | -0.249 | +0.056 | +0.007 / +0.001 | +0.008 / -0.028 | +0.012 / -0.023 |
| EMD-42593 | 2.17 | -0.001 / -0.008 / -0.006 | +0.005 | +0.062 | +0.097 | +0.010 / +0.001 | -0.012 / -0.078 | +0.040 / +0.002 |
| EMD-53561 | 3.93 | +0.001 / +0.005 / +0.022 | +0.006 | +0.124 | +0.054 | +0.022 / +0.008 | -0.079 / -0.101 | +0.019 / -0.010 |
| EMD-55132 | 4.12 | -0.000 / -0.001 / +0.002 | -0.003 | +0.064 | +0.032 | +0.005 / +0.000 | +0.009 / +0.000 | +0.000 / -0.002 |
| EMD-45780 | 3.25 | -0.001 / +0.001 / +0.012 | -0.002 | +0.036 | +0.073 | +0.010 / +0.005 | +0.000 / -0.036 | +0.014 / +0.006 |
| EMD-64756 | 3.86 | -0.005 / -0.004 / +0.013 | -0.000 | +0.500 | +0.059 | +0.017 / +0.006 | -0.027 / -0.076 | -0.036 / -0.086 |
| EMD-73503 | 4.82 | +0.005 / -0.003 / +0.017 | +0.029 | -0.237 | +0.105 | +0.028 / +0.021 | -0.033 / +0.002 | -0.116 / +0.010 |

Local sharpening raised the high band on ten of eleven sets (EMD-42593 at 2.2 Å: −0.006) and the correlation in the
worst-resolved quarter on all eleven (+0.03 to +0.11); the low and mid bands moved by −0.008 to +0.005 and the Q-score
by −0.003 to +0.029. EMRinger rose on seven sets and fell on four (by up to 0.25). The locally filtered map
(`localres_filtered.mrc`, global B, each voxel low-passed to its local resolution) gained as much or more in the high
band on eight sets and more Q on eight; local sharpening gained more in the correlation. LocScale 2.0 (version 2.4.1,
its default model-free mode, which predicts the reference with a trained network; Bharadwaj et al. 2026) lost Q on
nine sets; its maps had the highest correlations (smoother). Phenix: map_sharpening 2.1 (the successor of
local_aniso_sharpen) with local_sharpen=True and the resolution given; without it, its own half-map estimate read 7.2
Å for EMD-55132 (4.1 Å) and the map lost its detail. It gained more than local sharpening on EMD-42593 (+0.040 in the
high band) and lost map-model FSC at every band on four sets (HCN1, CB1, EMD-64756, EMD-73503): on HCN1 and CB1 its
map, low-passed to 13-16 Å, correlated 0.55 and 0.44 with the input over the strongest 5 % of the density
(beta-galactosidase: 0.999). Model-based local sharpening (`local` model, the deposited or fitted model with its
B-factors) is not in the table: it used the model it is scored against. Each map takes 0.1-1 s on an RTX PRO 4000
after the local resolution; LocScale took 45-89 s on the same GPU, Phenix 1-20 minutes on 8 CPU cores. Because the
method is not better than the global map on every set and every score, `local` is off by default.

**Limits.** Wider local B ranges sharpened the poorly ordered regions of the two membrane proteins more and lowered
their map-model FSC (HCN1, 8 to 5.7 Å: 0.790 globally, 0.775 with no limit, 0.784 within 50 Å², 0.790 within 25 Å²,
before the global centre). A locally sharpened map is for interpretation, like the locally filtered one: its FSC is
not a resolution. Model-based local sharpening scales each region towards the model's map, so the map leans towards
that model where its density is weak: it shows the density the model expects, it cannot validate the model, and its
map-model scores are not independent (the job says so). Trained enhancers (LocScale 2.0's default network,
DeepEMhancer) are for viewing in the same way.

## In the code

The whole post-processing: look for `halves_content_end`, the call to the corrected FSC, `amplitude` (RMS or mean per
shell), the `np.polyfit` of the Guinier line, and the filter `weight` with the FSC term and the cosine edge.

<details><summary><code>celeris.sharpen.postprocess</code> · celeris/sharpen.py:336 · 175 lines</summary>

```python
def postprocess(h1: np.ndarray | torch.Tensor, h2: np.ndarray | torch.Tensor, mask: np.ndarray | torch.Tensor,
                apix: float, s: SharpenSettings, dev=None, mtf_path: str = "", *, statistics_only: bool = False,
                helical: bool = False) -> dict:
    """The sharpening of two half maps (n^3, same box) with a soft mask; returns maps, curves and numbers. mtf_path:
    the detector MTF file (resolved s.mtf), the map divided by it before the fit and the sharpening.
    statistics_only: return input FSC, resolution, amplitudes and the B-factor fit without generating filtered maps
    or output-map diagnostics. Device tensors stay on the device; only shell statistics are copied to the host.
    helical: the mask is a helical FSC mask (z = the helical axis) - the density outside it is counted against its
    cross-section (its maximum over z), since its taper beyond the central z_percentage is by design.
    This is the shared input analysis used by density modification, including its refinement-reference hook."""
    from .abinitio import corrected_masked_fsc
    from .mapfilter import finite_map, sharpening_gain
    dev = dev or gpu.default()
    t1, t2, m = (finite_map(torch.as_tensor(x, device=dev, dtype=torch.float32)) for x in (h1, h2, mask))
    if t1.ndim != 3 or len(set(t1.shape)) != 1 or t1.shape != t2.shape or t1.shape != m.shape or t1.shape[0] < 8:
        raise ValueError("half maps and mask must have the same cubic shape (at least 8 voxels per side)")
    vals = (apix, s.b_factor, s.resolution_a, s.fit_from_a, s.fit_to_a, s.mtf_apix, s.edge_shells)
    if not np.isfinite(vals).all() or apix <= 0 or s.fit_from_a <= 0 or s.edge_shells < 1 \
            or min(s.resolution_a, s.fit_to_a, s.mtf_apix) < 0:
        raise ValueError("invalid sharpening pixel size, B-factor, fit range, cutoff or edge width")
    if any(0 < v < 2 * apix * (1 - 1e-6) for v in (s.resolution_a, s.fit_to_a)):
        raise ValueError("low-pass and fit resolutions cannot be finer than Nyquist")
    if s.fit_to_a > s.fit_from_a or s.fit_method not in ("empirical", "relion"):
        raise ValueError("fit_to_a must be <= fit_from_a; fit_method must be empirical or relion")
    if bool(((m < 0) | (m > 1)).any()) or not bool((m > 0).any()):
        raise ValueError("mask must be nonempty and in [0, 1]")
    n = t1.shape[0]
    box_a = n * apix
    kk = kgrid3(n, dev)
    sh = torch.round(kk).long()
    nsh = n // 2 + 1
    k_end = halves_content_end(t1, t2, kk)   # a band-limited reconstruction holds nothing past its band: no FSC there
    f_c, f_m, f_r, f_un, k_r = corrected_masked_fsc(t1, t2, m, parts=True)   # the one the refinements use
    from .abinitio import fsc_info_of
    dip_info = fsc_info_of(f_c)                 # its bridge decision (maputil.bridge_dip): flagged / bridged dip
    f_un, f_m, f_r, f_c = (x[:nsh].cpu().numpy().copy() for x in (f_un, f_m, f_r, f_c))
    for c in (f_un, f_m, f_r, f_c):     # shells the half maps hold nothing in: no FSC (mask leakage only)
        c[k_end + 1:] = np.nan
    res = resolution_from_fsc(f_c, box_a, 0.143)
    fsc_out = dict(unmasked=f_un, masked=f_m, randomised=f_r, corrected=f_c)
    if (dip_info or {}).get("computed_curve"):  # rule 2 used the unmasked FSC: the masked corrected curve beside it
        cm_ = np.array([np.nan if x is None else x for x in dip_info["computed_curve"]], float)[:nsh]
        cm_[k_end + 1:] = np.nan
        fsc_out["corrected_masked"] = cm_
    # for the FSC 0.5 and the weights: no shells the mask correction cannot measure - unless the curve is already the
    # unmasked fallback (FSC bridge rule 2): its shells are measured, the failed mask's FSC_random says nothing of them
    f_cw = f_c.copy() if (dip_info or {}).get("source") == "unmasked" else conditioned(f_c, f_r, k_r)
    content_a = box_a / max(k_end, 1)
    applied = max(s.resolution_a or res, content_a)
    k_res = box_a / applied

    full = 0.5 * (t1 + t2)
    s_sh = np.arange(nsh) / box_a                                     # 1/A per shell
    mtf_sh = mtf_curve(mtf_path, s.mtf_apix or apix, s_sh) if mtf_path else np.ones(nsh)
    relion_fit = s.fit_method == "relion"
    Ffull = torch.fft.rfftn(full) if relion_fit or not statistics_only else None
    F = Ffull if relion_fit else torch.fft.rfftn(full * m)
    valid = sh.reshape(-1) < nsh
    shc = sh.reshape(-1)[valid]
    cnt = torch.bincount(shc, minlength=nsh).float()

    def amplitude(ft):
        a = ft.abs().reshape(-1)[valid]
        sums = torch.zeros(nsh, device=dev).index_add_(0, shc, a if relion_fit else a.square())
        avg = sums / cnt.clamp_min(1)
        return (avg if relion_fit else avg.sqrt()).cpu().numpy()

    amp = amplitude(F)
    amp_fit = amp / mtf_sh                                            # MTF-corrected
    if s.fit_weighted or (relion_fit and s.fsc_weight):
        fc_ = np.clip(np.nan_to_num(f_c, nan=0.0), 0, 1)
        if relion_fit:
            fc_ = relion_fit_fsc(fc_)
        amp_fit = amp_fit * np.sqrt(2 * fc_ / (1 + fc_))
    s2 = s_sh ** 2
    fit_to = max(s.fit_to_a or (2 * apix if relion_fit else res), content_a)
    sel = (s_sh >= 1 / s.fit_from_a) & (s_sh <= 1 / fit_to + 1e-12) & (amp_fit > 0) & np.isfinite(amp_fit)
    fit = dict(from_a=s.fit_from_a, to_a=float(fit_to), shells=int(sel.sum()), r2=float("nan"),
               mtf=bool(mtf_path), weighted=bool(s.fit_weighted or (relion_fit and s.fsc_weight)),
               method=s.fit_method, amplitude="mean" if relion_fit else "rms", masked=not relion_fit,
               mtf_floor=0.05 if mtf_path else None, mtf_extrapolation="constant" if mtf_path else None)
    if fit["shells"] >= 3:
        x, y = s2[sel], np.log(amp_fit[sel])
        slope, icpt = np.polyfit(x, y, 1)
        pred = slope * x + icpt
        fit.update(r2=float(1 - ((y - pred) ** 2).sum() / max(((y - y.mean()) ** 2).sum(), 1e-30)), slope=float(slope),
                   intercept=float(icpt))
        b_auto = 4 * slope                                            # ln A = c - B s^2 / 4: applied B = -B = 4 slope
        half = len(x) // 2                                            # the two halves of the range: a curved plot
        if half >= 3 and len(x) - half >= 3:                          # (membrane proteins, flexible parts) has two B
            fit.update(b_lower=float(4 * np.polyfit(x[:half], y[:half], 1)[0]),
                       b_upper=float(4 * np.polyfit(x[half:], y[half:], 1)[0]))
    else:
        b_auto = 0.0
    automatic = s.auto_b and not s.b_factor
    b = b_auto if automatic else s.b_factor
    if statistics_only:
        return dict(apix=apix, box_a=box_a, resolution_a=float(res), fsc_resolution_a=float(res),
                    fsc=fsc_out,
                    randomised_from_a=box_a / max(k_r, 1),
                    fsc_dip=dip_entry(dip_info, box_a, resolution_from_fsc(f_un, box_a, 0.143)),
                    amp=amp, amp_fit=amp_fit, mtf=mtf_sh, s2=s2, fit=fit, fit_to_a=float(fit_to),
                    b_factor=float(b), b_auto=float(b_auto), b_factor_mode="auto" if automatic else "manual",
                    content_to_a=round(content_a, 2))
    inv_mtf = torch.as_tensor(1.0 / mtf_sh, device=dev, dtype=torch.float32)[sh.clamp(max=nsh - 1)]
    s2v = (kk / box_a) ** 2
    dfsc = None
    aniso = bool(getattr(s, "anisotropic", False))
    if aniso:
        from .diagnostics import directional_fsc_3d
        dfsc = directional_fsc_3d(h1, h2, apix, mask=mask, n_cones=300, device=dev)
        from .diagnostics import anisotropy_candidate, isotropic_null
        if anisotropy_candidate(dfsc):
            dfsc["noise_null"] = isotropic_null(dfsc, mask, device=dev)
        # too few cones measured: no per-direction resolution to filter by - the isotropic filter instead (warned)
        aniso = dfsc.get("status") != "not measured"
    if aniso:
        filt = anisotropic_filter(dfsc, n, apix, b_factor=b, edge_shells=s.edge_shells, dev=dev,
                                  resolution_a=applied if s.resolution_a else content_a, fsc_weight=s.fsc_weight) * inv_mtf
    else:
        weight = inv_mtf
        if s.fsc_weight:
            fw = np.clip(np.nan_to_num(f_cw, nan=0.0), 0, 1)
            z = np.nonzero(f_cw[k_r:] <= 0)[0]              # past the first zero of the FSC it is noise around 0: its
            if len(z):                                      # positive values weight nothing (only matters for a low-pass
                fw[k_r + z[0]:] = 0                         # resolution_a finer than the FSC's; the default cuts there)
            fc = torch.as_tensor(fw, device=dev, dtype=torch.float32)
            weight = weight * torch.sqrt(2 * fc / (1 + fc))[sh.clamp(max=nsh - 1)]
        w = max(1, s.edge_shells)
        edge = torch.clamp((kk - k_res) / w + 0.5, 0, 1)
        weight = weight * 0.5 * (1 + torch.cos(np.pi * edge))
        filt = sharpening_gain(s2v, b, weight)
    sharp = finite_map(torch.fft.irfftn(Ffull * filt, s=full.shape))
    Fs = torch.fft.rfftn(sharp * m)
    amp_s = amplitude(torch.fft.rfftn(sharp) if relion_fit else Fs)

    # mask checks: the share of the (15 A low-passed) map's density outside the mask, and the mask's own correlation
    lp = torch.fft.irfftn(Ffull * (kk / box_a < 1 / 15.0), s=full.shape)
    dens = lp > 0.15 * lp.max()
    m_out = m.amax(dim=0, keepdim=True).expand_as(m) if helical else m      # (masking.density_outside's along_z)
    outside = float((dens & (m_out < 0.05)).sum() / dens.sum().clamp_min(1))     # beyond the soft edge
    i_res = min(int(round(box_a / res)), nsh - 1)
    fsc_dip = dip_entry(dip_info, box_a, resolution_from_fsc(f_un, box_a, 0.143))
    warnings = [dip_note(fsc_dip)] if fsc_dip else []
    if s.resolution_a and applied > s.resolution_a + 1e-6:
        warnings.append(f"requested low-pass {s.resolution_a:g} Å limited to the half maps' content at {content_a:.2f} Å")
    if f_r[i_res] > 0.2 and not fsc_dip:
        warnings.append(f"the mask alone correlates the randomised half maps (FSC {f_r[i_res]:.2f} at {res:.2f} Å): "
                        f"its edge is too tight or too sharp. The correction subtracts it, reliably only where that "
                        f"FSC is below 0.66; a softer mask is safer")
    if outside > 0.02:
        warnings.append(f"{outside * 100:.1f} % of the low-passed density lies outside the mask: it cuts the particle. "
                        f"Make the mask larger (MaskCreate: extend, a lower threshold)")
    if "b_lower" in fit and automatic and abs(fit["b_upper"] - fit["b_lower"]) > max(50.0, 0.3 * abs(b_auto)):
        warnings.append(curved_guinier_note(fit["b_lower"], fit["b_upper"], b_auto))
    if automatic and (fit["shells"] < 5 or not fit["r2"] > 0.8):
        warnings.append(f"Guinier fit on {fit['shells']} shells, r² {fit['r2']:.2f}: the B-factor is uncertain; "
                        f"set b_factor yourself")
    dips = _dips(f_un, box_a, i_res)
    if dips:
        warnings.append(f"single-shell drops of the unmasked FSC at {dips} A: a reconstruction artifact, not signal")
    if getattr(s, "anisotropic", False) and not aniso:
        warnings.append(f"anisotropic: the directional FSC is not measured ({dfsc.get('measured_share', 0) * 100:.0f} % "
                        f"of its cones measurable), so the isotropic filter was applied")
    return dict(sharp=sharp.cpu().numpy(), mask=m.cpu().numpy(), apix=apix, box_a=box_a,
                fsc_resolution_a=float(res),
                applied_lowpass_a=float(applied) if not aniso or s.resolution_a else None,
                filter_mode="directional" if aniso else "isotropic", fit_to_a=float(fit_to),
                b_factor_mode="auto" if automatic else "manual",
                directional=dfsc,
                fsc=fsc_out, randomised_from_a=box_a / max(k_r, 1),
                amp=amp, amp_fit=amp_fit, mtf=mtf_sh, amp_sharp=amp_s, s2=s2, fit=fit, b_factor=float(b), b_auto=float(b_auto), resolution_a=float(res),
                resolution_masked_a=resolution_from_fsc(f_m, box_a, 0.143), resolution_unmasked_a=resolution_from_fsc(f_un, box_a, 0.143),
                resolution_05_a=resolution_from_fsc(f_cw, box_a, 0.5), mask_fraction=float(m.mean()), density_outside_mask=outside,
                fsc_dips_a=dips, warnings=warnings, content_to_a=round(box_a / max(k_end, 1), 2), fsc_dip=fsc_dip)
```

</details>

[celeris/sharpen.py lines 336-510 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/sharpen.py#L336-L510)

The B-factor and the weights combined in log space:

<details><summary><code>celeris.mapfilter.sharpening_gain</code> · celeris/mapfilter.py:23 · 20 lines</summary>

```python
def sharpening_gain(s2: torch.Tensor, b: float, weight: torch.Tensor) -> torch.Tensor:
    """weight * exp(-B s²/4), evaluating the exponential only on nonzero support.

    Reject invalid weights and supported overflow, rather than silently clipping gain or
    hiding corrupt inputs. Large exponents outside the low-pass support are harmless.
    """
    if not math.isfinite(float(b)):
        raise ValueError("B-factor must be finite")
    if not bool((torch.isfinite(weight) & (weight >= 0)).all()):
        raise ValueError("filter weights must be finite and nonnegative")
    if b == 0:
        return weight
    supported = weight > 0
    # Combining in log space also handles a tiny taper compensating large B gain.
    log_weight = torch.log(torch.where(supported, weight, 1.0))
    exponent = torch.where(supported, -float(b) * s2 / 4 + log_weight, 0.0)
    gain = torch.where(supported, torch.exp(exponent), 0.0)
    if not bool(torch.isfinite(gain).all()):
        raise ValueError("sharpening gain overflows inside the passband; reduce |B| or use a coarser low-pass")
    return gain
```

</details>

[celeris/mapfilter.py lines 23-42 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/mapfilter.py#L23-L42)

The automatic mask from the two halves:

<details><summary><code>celeris.masks.auto_mask</code> · celeris/masks.py:25 · 14 lines</summary>

```python
def auto_mask(h1, h2, apix: float, lowpass_a: float = 15.0, sigma_level: float = 5.0, min_frac: float = 0.05,
              keep_frac: float = 0.05, dilate_a: float = 3.0, soft_a: float = 0.0, dev=None) -> tuple[np.ndarray, dict]:
    """soft_a 0: max(8 A, 6 px). The same mask as the refinements' dynamic one (masking.auto_mask, which builds it on
    a coarse grid and also takes user regions / segments), with these defaults."""
    from .masking import auto_mask as _auto
    dev = dev or gpu.default()
    t1 = torch.as_tensor(np.asarray(h1), dtype=torch.float32, device=dev)
    t2 = torch.as_tensor(np.asarray(h2), dtype=torch.float32, device=dev)
    soft_a = soft_a or max(8.0, 6 * apix)
    info = {}
    m = _auto(0.5 * (t1 + t2), apix, lowpass_a=lowpass_a, k_sigma=sigma_level, min_frac=min_frac, extend_a=dilate_a,
              soft_a=soft_a, keep_frac=keep_frac, halves=(t1, t2), info=info)
    info.update(dilate_a=dilate_a, soft_a=round(soft_a, 2), volume_fraction=round(float(m.mean()), 4))
    return m.cpu().numpy().astype(np.float32), info
```

</details>

[celeris/masks.py lines 25-38 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/masks.py#L25-L38)

Local sharpening, both passes (the falloff fit, then the gains):

<details><summary><code>celeris.localsharpen.local_sharpen</code> · celeris/localsharpen.py:92 · 197 lines</summary>

```python
def local_sharpen(h1, h2, lres, apix: float, res_a: float, *, mode: str = "model_free", model_map=None,
                  mtf: np.ndarray | None = None, lo_a: float = LO_A, window: float = WINDOW, ratio: float = RATIO,
                  ref_b: float = REF_B, b_min: float = B_MIN, b_max: float = B_MAX, b_smooth: float = B_SMOOTH,
                  b_span: float = 0.0, b_span_gain: float = SPAN_GAIN, b_shrink: float = 1.0,
                  b_global: float | None = None,
                  b_range: tuple | None = None,
                  fom: str = "local", reference: str = "atoms", fsc=None, mask=None, dev=None,
                  info: dict | None = None) -> torch.Tensor:
    """The locally scaled map of half maps h1, h2 (n^3 at apix), lres their local resolution (A per voxel; localres.py),
    res_a the global resolution (its floor). mode "model_free" (the generic reference) or "model" (model_map: the
    model's map on the halves' grid, its local falloff the reference). mtf: the detector MTF per Fourier shell of the
    box (divided out first, as the global sharpening). fom "local" (the windowed figure of merit) or "none" (the edge
    alone). b_global: the global B (A^2, applied; the Sharpen job's, fitted over b_range = (from, to) A) the local B
    field is centred on (model-free; None: the median local fit inside mask). Returns the map (device tensor); info
    gets the local B distribution and the bands."""
    from . import gpu
    from .localreg import _kk, band_centres, band_filter
    from .mapfilter import finite_map
    if mode not in ("model_free", "model"):
        raise ValueError("local sharpening mode must be model_free or model")
    if mode == "model" and model_map is None:
        raise ValueError("model-based local sharpening needs the model's map")
    if fom not in ("local", "global", "none"):
        raise ValueError("local sharpening fom must be local, global or none")
    if fom == "global" and fsc is None:
        raise ValueError("fom global needs the global corrected FSC")
    if reference not in ("atoms", "flat"):
        raise ValueError("local sharpening reference must be atoms or flat")
    dev = dev or gpu.default()
    t1, t2, lr = (finite_map(torch.as_tensor(np.asarray(x) if not torch.is_tensor(x) else x, dtype=torch.float32,
                                             device=dev)) for x in (h1, h2, lres))
    n = t1.shape[0]
    if t1.ndim != 3 or len(set(t1.shape)) != 1 or t2.shape != t1.shape or lr.shape != t1.shape:
        raise ValueError("half maps and local resolution map must have the same cubic shape")
    if not (apix > 0 and res_a > 0 and window > 0 and lo_a > res_a and ratio > 1 and b_min <= b_max):
        raise ValueError("invalid local sharpening pixel size, resolution, window, band ratio or B range")
    inside = None                                          # the voxels the median and the statistics are taken over
    if mask is not None:
        mk = torch.as_tensor(np.asarray(mask) if not torch.is_tensor(mask) else mask, dtype=torch.float32, device=dev)
        if mk.shape != t1.shape:
            raise ValueError("the mask must be on the half maps' grid")
        inside = mk.reshape(-1) > 0.5
        if not bool(inside.any()):                         # a soft mask that never reaches 0.5: where it is nonzero
            inside = mk.reshape(-1) > 0
        if not bool(inside.any()):
            inside = None
        del mk
    gen = gpu.generator(0)       # the subsample of a large mask: the same every run (and on every GPU model)

    def sample(v):
        v = v.reshape(-1) if inside is None else v.reshape(-1)[inside]
        return v[gpu.sample(len(v), 1_000_000, gen, dev)] if len(v) > 1_000_000 else v
    box_a = n * apix
    kk = _kk(n, dev)                                       # cycles per box
    F = torch.fft.rfftn(0.5 * (t1 + t2))
    D = torch.fft.rfftn(0.5 * (t1 - t2))
    if mtf is not None and np.any(np.asarray(mtf) != 1):
        inv = torch.as_tensor(1.0 / np.asarray(mtf, np.float64), device=dev, dtype=torch.float32)
        w = inv[torch.round(kk).long().clamp(max=len(inv) - 1)]
        F, D = F * w, D * w
    del t1, t2
    Fm = None
    if mode == "model":
        mm = torch.as_tensor(np.asarray(model_map) if not torch.is_tensor(model_map) else model_map,
                             dtype=torch.float32, device=dev)
        if mm.shape != (n, n, n):
            raise ValueError("the model map must be on the half maps' grid")
        Fm = torch.fft.rfftn(mm)
        del mm
    loc = local_field(lr, apix, res_a, kk)
    del lr
    k_loc = box_a / loc                                    # cycles per box per voxel
    k_top = min(n / 2, box_a / res_a * ratio)
    ks = band_centres(n, apix, k_top, lo_a, ratio)
    s2 = [(k / box_a) ** 2 for k in ks]
    R2 = reference_power(np.asarray(ks) / box_a, ref_b) if mode == "model_free" and reference == "atoms" \
        else np.ones(len(ks))
    if fom == "global":
        from .localres import interp_uniform
        f_glob = torch.as_tensor(np.nan_to_num(np.asarray(fsc, np.float64), nan=0.0), device=dev, dtype=torch.float32)
    tiny = 1e-30
    # a band's power is its mean squared amplitude times the number of Fourier terms it spans (~ k^3 for bands a fixed
    # ratio apart): divided out, so the fit sees the amplitude falloff (the full spectrum's terms: the rfft half counts
    # twice except its kx = 0 and Nyquist planes)
    hw = torch.full((n // 2 + 1,), 2.0, device=dev)
    hw[0] = 1.0
    if n % 2 == 0:
        hw[-1] = 1.0
    nb = [float((band_filter(kk, ks, j) ** 2 * hw).sum()) for j in range(len(ks))]

    def bands(j):
        phi = band_filter(kk, ks, j)
        y = torch.fft.irfftn(F * phi, s=(n, n, n))
        sig = window * n / ks[j]
        g = _gauss(kk, n, sig)
        P = torch.fft.irfftn(torch.fft.rfftn(y * y) * g, s=(n, n, n)).clamp_min(0)
        d = torch.fft.irfftn(D * phi, s=(n, n, n))
        N = torch.fft.irfftn(torch.fft.rfftn(d * d) * g, s=(n, n, n)).clamp_min(0)
        del d
        Pm = None
        if Fm is not None:
            ym = torch.fft.irfftn(Fm * phi, s=(n, n, n))
            Pm = torch.fft.irfftn(torch.fft.rfftn(ym * ym) * g, s=(n, n, n)).clamp_min(0)
            del ym
        return y, P, N, Pm

    def edge(j):
        # 1 up to the voxel's local resolution, a cosine to 0 one band beyond it (log |k|)
        u = (torch.log(torch.as_tensor(ks[j], device=dev)) - torch.log(k_loc)) / math.log(ratio)
        return 0.5 * (1 + torch.cos(math.pi * u.clamp(0, 1)))

    # pass 1: the local falloff (weighted least squares in s^2 over the bands within each voxel's resolution)
    acc = [torch.zeros((n, n, n), device=dev) for _ in range(5)]          # sw, swx, swxx, swy, swxy
    use = [j for j in range(1, len(ks)) if nb[j] > 0]      # (a band with no Fourier terms: a tiny box)
    for j in use:
        y, P, N, Pm = bands(j)
        del y
        S = (P - N).clamp_min(0)
        w = (S / P.clamp_min(tiny)) * (edge(j) >= 1.0 - 1e-6) * (S > 0)
        x = s2[j]
        # model-free: ln of the signal amplitude against the reference; model: against the model map's own amplitude
        # in the same band - one fit of the difference, so the map and the model share weights and bands
        ref = R2[j] * nb[j] if Pm is None else Pm
        if Pm is not None:
            w = w * (Pm > 0)
        yv = 0.5 * torch.log(S.clamp_min(tiny) / (ref if Pm is None else ref.clamp_min(tiny)))
        yv = torch.where(w > 0, yv, torch.zeros_like(yv))
        for a, v in zip(acc, (w, w * x, w * x * x, w * yv, w * x * yv)):
            a += v
        del P, N, S, w, yv, Pm, ref

    def slope(a):
        sw, swx, swxx, swy, swxy = a
        det = sw * swxx - swx * swx
        ok = det > 1e-12 * (sw * swxx).clamp_min(tiny)
        return torch.where(ok, (sw * swxy - swx * swy) / det.clamp_min(tiny), torch.zeros_like(det)), ok, sw

    Fm = None                                               # (pass 2 needs no model bands)
    sl, ok, sw = slope(acc)
    # applied B of the region relative to the reference (model: relative to the model map's falloff), within the guard
    b_loc = (4 * sl).clamp(b_min, b_max)
    # voxels with fewer than two usable bands: the mean of the fitted ones (weighted by their fit weight)
    wfit = torch.where(ok, sw, torch.zeros_like(sw))
    b_mean = float((b_loc * wfit).sum() / wfit.sum().clamp_min(tiny)) if bool(ok.any()) else 0.0
    b_loc = torch.where(ok, b_loc, torch.full_like(b_loc, b_mean))
    # smoothed, weighted by the fit's weight (a voxel's estimate counts by its bands' signal)
    gs = torch.exp(-2 * math.pi ** 2 * (kk / box_a * b_smooth * res_a) ** 2)
    wf = wfit + 1e-3 * float(wfit.mean())
    num = torch.fft.irfftn(torch.fft.rfftn(b_loc * wf) * gs, s=(n, n, n))
    den = torch.fft.irfftn(torch.fft.rfftn(wf) * gs, s=(n, n, n)).clamp_min(tiny)
    b_loc = num / den
    # the local fits keep only their differences: each voxel's B relative to the median fit inside the mask (fits over
    # 10 A to 5-6 A read the falloff steeper than one to the global resolution - the protein's own profile there is not
    # the reference's - and a mask with much micelle or flexible density moves their mean), limited to b_span, about
    # a centre: the global B (b_global, the Sharpen job's Guinier fit over b_range) brought to the reference, else that
    # median. Without a centre one GPCR complex (EMD-53561) read -382 against the global -133 and lost map-model FSC.
    b_ref = float(torch.quantile(sample(b_loc), 0.5))
    centre = b_ref
    if b_global is not None:
        if mode == "model_free" and reference == "atoms":
            lo, hi = b_range or (lo_a, res_a)
            if not (lo > 0 and hi > 0 and lo > hi * 1.01):  # (a fit range of one resolution: the default range)
                lo, hi = lo_a, res_a
            sh = np.linspace(1.0 / lo, 1.0 / hi, 32)
            # the reference's own Guinier slope over the global fit's range: the global B relative to the reference
            centre = float(b_global) - 4 * float(np.polyfit(sh ** 2, 0.5 * np.log(reference_power(sh, ref_b)), 1)[0])
        elif mode == "model_free":
            centre = float(b_global)
    d = b_loc - b_ref
    if b_shrink != 1.0:
        d = b_shrink * d
    if b_span <= 0 and b_span_gain > 1:     # (a b_span given wins) the span from the gain ratio it allows at r
        b_span = 4 * res_a ** 2 * math.log(b_span_gain)
    if b_span > 0:
        d = d.clamp(-b_span, b_span)
    b_loc = (centre + d).clamp(b_min, b_max)
    del acc, sl, ok, sw, wfit, wf, num, den
    # pass 2: the output
    out = torch.fft.irfftn(F * band_filter(kk, ks, 0), s=(n, n, n))
    for j in use:
        y, P, N, _ = bands(j)
        # (the exponent kept finite: exp of more than ~88 is inf in float32, and inf x a zero edge is NaN)
        g = torch.exp((-b_loc * (s2[j] - s2[0]) / 4).clamp(max=80.0)) * edge(j)
        if fom == "local":
            g = g * torch.sqrt((P - N).clamp_min(0) / P.clamp_min(tiny))
        elif fom == "global":
            # the global FSC moved to cross 0.143 at each voxel's resolution (localres.local_filter's weight)
            f = interp_uniform(ks[j] * loc / res_a, f_glob, 1.0).clamp(0, 1)      # (in shells of the box)
            g = g * torch.sqrt(2 * f / (1 + f))
        out += g * y
        del y, P, N, g
    if info is not None:
        q = torch.quantile(sample(b_loc), torch.tensor([0.05, 0.5, 0.95], device=dev))
        info.update(b_fit_median=round(b_ref, 1), b_centre=round(centre, 1), mode=mode, bands=len(ks), lo_a=lo_a, window=window, ref_b=ref_b if mode == "model_free" else None,
                    b_local_p05=round(float(q[0]), 1), b_local_median=round(float(q[1]), 1),
                    b_local_p95=round(float(q[2]), 1), b_local=b_loc)
    return finite_map(out)
```

</details>

[celeris/localsharpen.py lines 92-288 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/localsharpen.py#L92-L288)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `b_factor` | 0 | A given B-factor (Å², negative sharpens); 0 with `auto_b` fits it. |
| `auto_b` | on | Fit the B-factor when `b_factor` is 0; off allows a manual B of zero. |
| `fit_from_a` | 10 | The Guinier fit starts at this resolution (Å). |
| `fit_to_a` | 0 | The Guinier fit ends here (Å); 0 = the measured resolution (empirical) or Nyquist (relion). |
| `fit_method` | empirical | empirical: RMS amplitude of the masked map; relion: mean amplitude of the unmasked map, FSC-weighted. The B-factor agrees with relion_postprocess within about 10 Å² on beta-galactosidase (EMPIAR-10204) and INX-6 (EMPIAR-10291). |
| `fit_weighted` | off | Also weight the empirical fit by the FSC (relion's amplitudes already are when `fsc_weight` is on). |
| `resolution_a` | 0 | The low-pass (Å); 0 = the corrected FSC's 0.143 crossing. |
| `mask` | auto | auto, halves, refine, a MaskCreate job or an .mrc file (algorithm step 1). |
| `edge_shells` | 2 | The width of the low-pass's cosine edge (Fourier shells). |
| `fsc_weight` | on | Weight each shell by $\sqrt{2\,\mathrm{FSC}/(1 + \mathrm{FSC})}$. |
| `mtf` | (empty) | The detector MTF: a RELION .star file; auto = the detector from the movies' frame size, with RELION's curve when RELION is installed; ideal = an ideal counting detector's pixel MTF (an upper bound); empty = no correction. |
| `mtf_apix` | 0 | The pixel size (Å) the MTF refers to, the detector's before binning; 0 = the half maps' (auto / ideal: the movies' physical pixel). |
| `cls` | 0 | A job with classes: the class (1-based) to sharpen. |
| `local_res` | on | Compute local resolution: `localres.mrc`, `localres_filtered.mrc` and a figure. |
| `local_window_a` | 0 | The local-resolution window (Å); 0 = about 7 times the resolution. |
| `local_memory_mb` | 512 | The working-memory budget of the local resolution (MB), also limited by the free device memory. |
| `anisotropic` | off | Experimental: filter cone by cone from the directional FSC instead of one global curve. Against a known truth it was neutral to worse (normalised error 0.0110 to 0.0119 at B −100 Å²). |
| `local` | off | Also write `sharpened_local.mrc`: model_free (each region's falloff brought to a generic atomic profile) or model (to the falloff of the model's map, `local_model`), cut at each region's local resolution ([Local sharpening](#local-sharpening)). |
| `local_model` | (empty) | For `local` model: the atomic model in the half maps' frame, a job holding one (its number) or a .pdb / .cif file. |
| `pocs` | off | Experimental: fill a missing cone of the half maps by projection onto convex sets (mask support, positivity, symmetry). The halves share those constraints, so their FSC is no longer a valid resolution: on a simulated 30° missing cone it read 7.7 Å instead of 10.7 Å, while the map's agreement with the truth got slightly worse. |
| `pocs_iters` | 50 | Iterations of `pocs`. |
| `pocs_cone_angle` | 35 | The missing cone's half-angle (degrees) for `pocs`; 0 = estimated from the directional FSC. |

## Reading the results

- `resolution_a` is the corrected masked FSC at 0.143, with `resolution_masked_uncorrected_a`,
  `resolution_unmasked_a` and `resolution_fsc05_a` beside it. A large gap between masked and corrected means the mask
  creates correlation; a gap between unmasked and corrected is normal (solvent noise).
- `postprocess.png`: the FSC curves, the Guinier plot before and after sharpening with the fit range, and central
  slices with the mask outline. A straight Guinier plot with `r2` near 1 means the B-factor is well defined. A warning
  with `b_lower` / `b_upper` means the plot is curved: one B over-sharpens one range and under-sharpens the other. Use
  the locally filtered map, or a B between the two.
- `density_outside_mask` above 2 %: the mask cuts the particle; make it larger ([[MaskCreate: soft masks from a map|maskcreate]]). A randomised FSC above
  0.2 at the resolution: the mask's edge is too sharp.
- `sharpened_local.mrc` and `local_b.mrc` (with `local`): the locally sharpened map and its local B-factor (Å²,
  relative to the reference); the summary's `local_sharpen` gives the median and the 5-95 % range inside the mask.
- `localres.mrc` and `localres_filtered.mrc`: colour the sharpened map by the first, or look at the second. A local
  resolution at Nyquist over much of a map that is not near Nyquist warns of half maps that share noise.

## Pitfalls

- **Comparing runs by the sharpened map.** The sharpened map is for looking and model building; compare runs by the
  corrected FSC of the half maps, or against a model.
- **Over-sharpening.** A B-factor fitted over a curved Guinier plot, or a manual B that is too negative, turns noise
  into speckle. Check the map at a lower contour level and compare with the locally filtered map.
- **A mask that cuts density** both lowers the B-factor fit and inflates the FSC; grow or soften it.
- **No MTF.** Without the detector's MTF the B-factor absorbs it; set `mtf` to auto when the movies came from a known
  detector.

## References

1. Rosenthal PB, Henderson R (2003) Optimal Determination of Particle Orientation, Absolute Hand, and Contrast Loss in Single-particle Electron Cryomicroscopy. *Journal of Molecular Biology* 333:721-745. [doi:10.1016/j.jmb.2003.07.013](https://doi.org/10.1016/j.jmb.2003.07.013)
2. Chen S, McMullan G, Faruqi AR, Murshudov GN, Short JM, Scheres SHW, Henderson R (2013) High-resolution noise substitution to measure overfitting and validate resolution in 3D structure determination by single particle electron cryomicroscopy. *Ultramicroscopy* 135:24-35. [doi:10.1016/j.ultramic.2013.06.004](https://doi.org/10.1016/j.ultramic.2013.06.004)
3. Cardone G, Heymann JB, Steven AC (2013) One number does not fit all: Mapping local variations in resolution in cryo-EM reconstructions. *Journal of Structural Biology* 184:226-236. [doi:10.1016/j.jsb.2013.08.002](https://doi.org/10.1016/j.jsb.2013.08.002)
4. Jakobi AJ, Wilmanns M, Sachse C (2017) Model-based local density sharpening of cryo-EM maps. *eLife* 6:e27131. [doi:10.7554/eLife.27131](https://doi.org/10.7554/eLife.27131)
5. Bharadwaj A, de Bruin R, Jakobi AJ (2026) Confidence-guided cryo-EM map optimisation with LocScale-2.0. *Nature Communications* 17:8778. [doi:10.1038/s41467-026-75327-8](https://doi.org/10.1038/s41467-026-75327-8)
6. Bharadwaj A, Jakobi AJ (2022) Electron scattering properties of biological macromolecules and their use for cryo-EM map sharpening. *Faraday Discussions* 240:168-183. [doi:10.1039/d2fd00078d](https://doi.org/10.1039/d2fd00078d)
7. Wilson AJC (1949) The probability distribution of X-ray intensities. *Acta Crystallographica* 2:318-321. [doi:10.1107/S0365110X49000813](https://doi.org/10.1107/S0365110X49000813)
8. Peng LM, Ren G, Dudarev SL, Whelan MJ (1996) Robust Parameterization of Elastic and Absorptive Electron Atomic Scattering Factors. *Acta Crystallographica Section A* 52:257-276. [doi:10.1107/S0108767395014371](https://doi.org/10.1107/S0108767395014371)
9. Pintilie G, Zhang K, Su Z, Li S, Schmid MF, Chiu W (2020) Measurement of atom resolvability in cryo-EM maps with Q-scores. *Nature Methods* 17:328-334. [doi:10.1038/s41592-020-0731-1](https://doi.org/10.1038/s41592-020-0731-1)
10. Barad BA, Echols N, Wang RYR, Cheng Y, DiMaio F, Adams PD, Fraser JS (2015) EMRinger: side chain-directed model and map validation for 3D cryo-electron microscopy. *Nature Methods* 12:943-946. [doi:10.1038/nmeth.3541](https://doi.org/10.1038/nmeth.3541)
