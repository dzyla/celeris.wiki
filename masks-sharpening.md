# Masks, B-factors and sharpening

## In plain words

A fresh map has two flaws: it is surrounded by noise, and it looks blurred. Two simple operations deal with them. A
**mask** marks where the protein is, so that the empty space around it can be ignored. **Sharpening** strengthens the
fine detail that was weakened on the way from the protein to the map.

Both help you see what is there, and both can mislead when overdone. A mask that cuts too close makes the map look
better than it is, and too much sharpening turns noise into something that looks like detail. This page explains how
Celeris chooses each, and how to notice when it went too far.

## The problem

A reconstruction straight from the half maps looks blurred and sits in a box full of noise. Two operations turn it
into a map to interpret. A **solvent mask** separates the particle from the noise around it: for measuring the
resolution, for cleaner references during refinement, and for the final map. **Sharpening** restores the
high-frequency amplitudes that the imaging damped, by fitting and undoing an overall **B-factor**. This page explains
both as Celeris does them, how the resolution varies across a map (local resolution), and, in two sentences, density
modification.

## The idea in simple terms

A mask is a stencil laid over the map: inside, the particle is kept; outside, the solvent noise is cut away. Like any
stencil it must not cut into the object, and its edge must be soft: a hard edge is itself a fine detail, and both half
maps share it, so they agree on it whether or not they agree on the particle.

Sharpening is like turning up the treble on a muffled recording. Everything that blurs the particles damps fine detail
more than coarse detail, in a smooth and predictable way; measuring how fast the amplitudes fall with frequency and
undoing that fall brings the detail back. Turned up too far, the treble brings up the hiss as well. The picture
ignores that the blur differs across the map; local resolution and local filtering, below, deal with that.

## Solvent masks

Outside the particle a half map holds only noise. That noise lowers the FSC (the resolution measured is that of
particle plus solvent, [[Resolution: the Fourier shell correlation|fsc]]), it enters the references the particles are aligned against, and it is what sharpening
amplifies in the final map. A mask $m(r)$, 1 on the particle and 0 in the solvent, removes it. Two properties matter:

- **It must hold all the particle's density**, including weak, flexible parts; a mask that cuts density removes
  signal and makes the halves agree on the cut edge.
- **It must be soft.** A sharp edge has a spectrum that rings far out in frequency; multiplying both half maps by it
  convolves their spectra with that ringing, which makes them correlate at high frequency by itself. A cosine edge
  limits that, and phase randomisation measures and removes what is left ([[Resolution: the Fourier shell correlation|fsc]]).

The edge used everywhere is a raised cosine over the distance $d$ from the mask's core, after an extension $e$, over a
width $w$:

$$m(d) = \frac{1}{2}\left(1 + \cos\left(\pi\, \mathrm{clip}\left(\frac{d - e}{w}, 0, 1\right)\right)\right)$$

### What the edge does to the FSC

Figure 1 masks the simulated half maps of the [[Resolution: the Fourier shell correlation|fsc]] page (a small protein in a 64 Å box, 1 Å per voxel, an FSC of
the unmasked halves that crosses 0.143 at 3.50 Å) with one tight core, once with a sharp edge and once with a 6 Å
cosine edge. The sharp-edged mask alone makes randomised halves correlate 0.18 at 3.5 Å, and the masked FSC crosses
0.143 at 2.71 Å; the correction brings it to 2.88 Å. With the soft edge the mask's own correlation is 0.01 at 3.5 Å,
and the masked and corrected FSCs agree (2.89 Å). Both corrected numbers agree, as they should; but the correction is
only reliable while the mask's own correlation stays well below 1, so the soft mask is the safe one.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/mask-softness-fsc.svg"><img src="figures/mask-softness-fsc.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* A sharp and a soft edge on the same tight mask core (4 % of the box). Dashed: the FSC of the masked half maps; dotted: the FSC that the mask makes from halves whose phases were randomised past the shell where the unmasked FSC falls below 0.8; solid: the corrected FSC; grey: unmasked. Computed with `celeris.abinitio.corrected_masked_fsc` on the simulated half maps of [[Resolution: the Fourier shell correlation|fsc]].


### The automatic mask

The default mask of Refine3D, HeteroRefine and InitialModel (`mask` auto) is made from the current half maps, every
iteration once the map is better than 15 Å (a dynamic mask). LocalRefine's default is a static mask, made once.
`static` makes it once from the starting map; `none` refines in the particle sphere and measures the final resolution
in a mask made from the final map. The automatic mask is made in five steps:

1. Low-pass the map, on a coarse working grid of voxels about a quarter of the low-pass (a mask has no finer detail;
   this keeps it cheap enough to make every iteration). There are two rules. The alignment masks a refinement makes
   during its iterations use 1.5 × the resolution, at least 8 Å and at most 15 Å. The final and report masks, and
   the masks of coarse maps (tomography, subtomogram averaging), use 1.5 × the resolution, at least 8 Å and at most a
   quarter of the box, but that upper limit never below 15 Å. Both give 8 Å for a 4 Å map. For a 12 Å map in a box of
   at least 72 Å, the first gives 15 Å and the second 18 Å: a fixed 15 Å low-pass of a coarse map would let the noise
   between 15 Å and the map's resolution set the threshold, and only the brightest density would stay in the mask.
2. Threshold at $\mu + k \sigma$, where $\mu$ and $\sigma$ are the solvent level and noise. With half maps,
   $\mu = 0$ and $\sigma$ is the noise of $(h_1 - h_2)/2$ low-passed the same way (pure noise with the statistics of
   the average, measured over the whole box); otherwise the robust spread of the low-passed map outside the particle.
   The refinements and MaskCreate (`sigma_level`) use $k = 5$, and the threshold is at least 3 % of the way from
   $\mu$ to the peak.
3. Keep the connected pieces at least 5 % the size of the largest (specks of noise and detached blobs go).
4. Grow the core by $e$ = 3 Å and add a cosine edge of $w$ = 6 Å along the exact Euclidean distance from it, then
   interpolate to the map's grid in the working grid's own frame (a Fourier crop keeps voxel 0 in place: working
   voxel $j$ lies at $j$ times its voxel size from the box corner, as map voxel $i$ lies at $i$ times the pixel size).
5. Check that the mask does not cut the particle: the share of the strong density (the map low-passed to 15 Å, or to
   the low-pass of step 1 for a map coarser than 10 Å, above 15 % of its peak) where the mask is below 0.05 may be at
   most 2 %, and at most 1 % for a mask holding less than 8 % of the box or falling into five or more pieces. A mask
   that fails is made again with a wider low-pass, lower thresholds and a larger extension; if none passes, the
   resolution is measured in the soft sphere. The job's summary and warnings record the outcome. A mask the user gave
   is not replaced (sharpening warns when density lies outside it).

In a refinement these choices are the same at every resolution below 5.3 Å (the low-pass stays at 8 Å, the edges at 3
and 6 Å). The setting `mask_tighten` (off by default) of Refine3D, HeteroRefine and LocalRefine changes them with the
resolution $r$ of the previous iteration, linearly in $f = \mathrm{clip}((8 - r)/(8 - 3), 0, 1)$: *edges* takes $e$
from 3 to 1.5 Å and $w$ from 6 to 4.5 Å; *peak* is cryoSPARC's dynamic mask (a low-pass to $r$ itself, a threshold of
at least 20 % of the peak, $e$ = 6 Å, $w$ = 8 Å at every resolution), whose threshold rises against weak and
disordered density as the map sharpens; *peak_edges* is *peak* with $e$ from 6 to 3 Å and $w$ from 8 to 5 Å. Each
iteration's mask volume and settings are kept in the job's history; the measurements are on [[Refine3D: gold-standard 3D refinement|refine3d]].

MaskCreate ([[MaskCreate: soft masks from a map|maskcreate]]) makes the same kind of mask with your choices on top: a threshold, regions to keep or
exclude, segments, cuts at a domain's neck, holes filled. Its mask editor previews exactly the mask the job writes. The
loose and spherical masks of the FSC set ([[Resolution: the Fourier shell correlation|fsc]]) are made from the tight one.

## The B-factor

Everything that blurs the particles (motion within a frame, radiation damage, specimen flexibility, small errors in
the poses and the CTF, the detector) damps high frequencies roughly like a Gaussian. For the amplitudes $|F|$ of the map
at spatial frequency $s = 1/d$ (Å⁻¹):

$$|F_{obs}(s)| = |F_{true}(s)|\; e^{-B s^2 / 4}$$

$B$ (Å²) is the overall temperature factor. For a protein beyond about 10 Å the true amplitudes fall slowly and
smoothly, so a **Guinier plot**, $\ln |F(s)|$ against $s^2$, is close to a straight line of slope $-B/4$. Fitting that
line estimates $B$; multiplying the map by $e^{+B s^2/4}$ undoes the damping. Celeris writes the B as applied, so a
negative value sharpens; typical values for a 3 Å map are -50 to -150 Å².

### A worked example

Figure 2 sharpens the simulated half maps of Figure 1 with Sharpen's own code, in the soft mask. The signal was blurred
by a known amount: atoms of B 20 Å² drawn as Gaussians, then a further B of 60 Å². Between 10 Å and the resolution,
3.0 Å, the masked map's ln amplitude falls on a straight line of slope -26.4 Å², so the applied B is
$4 \times (-26.4) = -106$ Å². After sharpening the amplitudes are flat out to the resolution. The map at $B = 0$ is
blurred, at the fitted B its features are sharp, and at twice the fitted B the noise near the resolution limit is
lifted as much as the signal.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/sharpen-guinier.svg"><img src="figures/sharpen-guinier.light.svg" alt="Figure 2" width="100%"></picture>

*Figure 2.* Sharpening simulated half maps (box 64 at 1 Å per voxel, resolution 3.0 Å in a soft mask). Left: the Guinier plot of the masked average of the halves, its straight-line fit from 10 Å to the resolution, and the amplitudes after sharpening. Right: a 7 Å slab of the map filtered with the FSC weight at B = 0, at the fitted B, and at twice it. Computed with `celeris.sharpen.postprocess`.


## How Sharpen does it

[[Sharpen: B-factor, FSC weighting and local resolution|sharpen]], and the `sharpen` option of the refinement jobs (which runs the same code on their own half maps and
mask), follows the post-processing of RELION (Scheres 2012):

1. **The FSC** of the half maps in the mask, corrected by phase randomisation; its 0.143 crossing sets the resolution
   and the low-pass ([[Resolution: the Fourier shell correlation|fsc]]).
2. **The amplitudes**: `fit_method` empirical (the default) takes the masked map's RMS amplitude per shell; relion takes
   the mean amplitude of the unmasked map, weighted by the FSC. A detector MTF (`mtf`) is divided out first.
3. **The Guinier fit**: a straight line through ln amplitude against $s^2$ from `fit_from_a` (10 Å) to `fit_to_a` (by
   default the resolution; Nyquist for relion). The applied B is 4 times the slope. The fit is also made on each half
   of the range: if the two slopes differ by more than 50 Å² (or 30 %), the plot is curved and one B over- or
   under-sharpens part of the range, and a warning says which.
4. **The filter**:

$$f(s) = \frac{1}{\mathrm{MTF}(s)}\; e^{-B s^2 / 4}\; \sqrt{\frac{2\,\mathrm{FSC}(s)}{1 + \mathrm{FSC}(s)}}\; \mathrm{edge}(s)$$

   The FSC weight (Rosenthal and Henderson 2003) turns down shells with little signal, so that sharpening does not lift
   noise as much as signal; it is zero past the FSC's first zero. The edge is a cosine over `edge_shells` (2) shells at
   the resolution.
5. **Checks**: the share of the 15 Å low-passed density outside the mask (over 2 %: the mask cuts the particle); the
   phase-randomised FSC at the resolution (over 0.2: the mask alone correlates the halves); a Guinier fit on few shells
   or with $r^2$ below 0.8; single-shell dips in the unmasked FSC.

The automatic B agrees with RELION's relion_postprocess within about 10 Å² on beta-galactosidase (EMPIAR-10204) and
INX-6 (EMPIAR-10291).

## Local resolution

Resolution varies across a map: a rigid core is better resolved than flexible loops or a detergent belt. The local
resolution (Sharpen's `local_res`, after blocres, Cardone et al. 2013) is a windowed FSC. At the points of a grid inside
the mask, both half maps are cut out in a cube of `local_window_a` (about 7 times the global resolution, at least 20
pixels and 20 Å) times a smooth sphere, and the FSC of the two windows crosses 0.143 at the local resolution (linear
between shells). The crossing is counted from shell 2 and needs two shells in a row below 0.143: each window's mean is
removed, so its first shell (13 Fourier voxels of a 20-pixel window) is mostly noise and can fall below 0.143 in
well-resolved density. Each measured point then takes the median of its 3 × 3 × 3 neighbours on the grid, and the
grid is interpolated to every voxel (localres.mrc).

On synthetic maps whose resolution changes across the box, each region came within 6 % of its true value; a window of
5 times the resolution reads 5-7 % too fine, one of 6-7 times 2-3 %. Windows smaller than 6 times the global
resolution are not assessed. Three caveats: these are windowed FSCs without the phase-randomisation correction;
neighbouring windows overlap, so the map is smooth by construction; and a window centred on the edge of the density
also holds solvent noise, so the surface reads coarser than the interior (on a synthetic map whose core is 3.2 Å
everywhere: 5.5 Å within 2-4 voxels of the mask edge, 2.9 Å deeper than 9 voxels). A small, weak protrusion that reads a
few Å worse than the density around it is therefore not, by itself, evidence of a flexible part. Other estimators use
local statistical tests instead of windowed FSCs (ResMap; Kucukelbir et al. 2014).

The **locally filtered map** (localres_filtered.mrc) low-passes every voxel to its own local resolution, blending maps
filtered at a ladder of resolutions; sharpened with the global B, each level is also weighted by the FSC shape shifted
to its resolution, so that sharpening does not lift the noise inside each voxel's limit. The windows are measured
outside the mask too, wherever the average of the halves (low-passed to 15 Å) stands above the solvent's noise; the
solvent itself reads the window's size, so it is low-passed the most. A refinement's automatic mask often leaves out
the weakest, most flexible density, and this keeps that density from being sharpened at the resolution of the core.
Before the levels are chosen, the logarithm of the local resolution is smoothed with a Gaussian whose standard deviation
equals the global resolution, then clamped at it. Other programs sharpen locally from an atomic model (LocScale;
Jakobi et al. 2017) or with a trained network (DeepEMhancer; Sanchez-Garcia et al. 2021). A locally filtered or locally
sharpened map is for interpretation only: its FSC is not a resolution, and the half maps remain the evidence.

## Density modification

Sharpening uses one fact about proteins: their amplitudes fall smoothly. [[DensityModify: half-map density modification|densitymodify]] uses another, the
distribution of density values inside and outside the particle, to improve each half map alone, in the manner of the
maximum-likelihood density modification of Terwilliger et al. (2020); its page has the model and the measurements.

## In the code

How `mask_tighten` moves the edges and the low-pass with the resolution:

<details><summary><code>celeris.masking.tighten_settings</code> · celeris/masking.py:516 · 17 lines</summary>

```python
def tighten_settings(res_a: float, mode: str = "off") -> dict:
    """auto_mask's keyword arguments (k_sigma, and lowpass_a / min_frac / extend_a / soft_a where the mode sets them)
    for a refinement's dynamic mask of a map at resolution res_a (A) - see "mask tightening" above. "off" gives
    {"k_sigma": 5.0}: the refinements' mask as it always was."""
    m = tighten_mode(mode)
    if m == "off":
        return dict(k_sigma=5.0)
    f = min(1.0, max(0.0, (TIGHTEN_FROM_A - float(res_a)) / (TIGHTEN_FROM_A - TIGHTEN_TO_A)))

    def lerp(a, b):
        return round(a + f * (b - a), 3)

    if m == "edges":
        return dict(k_sigma=5.0, extend_a=lerp(EDGES_START[0], EDGES_TIGHT[0]),
                    soft_a=lerp(EDGES_START[1], EDGES_TIGHT[1]))
    near, soft = PEAK_START if m == "peak" else (lerp(PEAK_START[0], PEAK_TIGHT[0]), lerp(PEAK_START[1], PEAK_TIGHT[1]))
    return dict(k_sigma=5.0, min_frac=PEAK_FRAC, lowpass_a=float(res_a), extend_a=near, soft_a=soft)
```

</details>

[celeris/masking.py lines 516-532 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/masking.py#L516-L532)

The automatic mask: low-pass, threshold from the half-map noise, the connected pieces, the soft edge.

<details><summary><code>celeris.masking.auto_mask</code> · celeris/masking.py:248 · 36 lines</summary>

```python
def auto_mask(vmap: torch.Tensor, apix: float, res_a: float | None = None, lowpass_a: float | None = None,
              k_sigma: float = 6.0, min_frac: float = 0.03, extend_a: float = 3.0, soft_a: float = 6.0,
              keep_frac: float = 0.05, diameter_a: float | None = None, halves=None,
              info: dict | None = None, noise_sd: float | None = None) -> torch.Tensor:
    """Soft solvent mask of a real map (n^3, apix). res_a: the map's resolution (sets the low-pass to 1.5 x res_a,
    at least 8 A, at most a quarter of the box but never below 15 A: lowpass_for - maps finer than 10 A get the mask
    they always got; lowpass_a overrides). Threshold: k_sigma noise standard deviations above the solvent level, the
    noise from the half maps (halves=(h1, h2): their difference) or else from the solvent outside the particle; at
    least min_frac of the low-passed map's peak. noise_sd: that noise level already measured (noise_sigma of the same
    halves, grid and low-pass: two masks from one pair of halves measure it once). info (dict): filled with the
    numbers used."""
    n = vmap.shape[0]
    lp_a = lowpass_a or (lowpass_for(res_a, n * apix) if res_a else 12.0)
    nb, vox = _grid(n, apix, lp_a)
    v = _resize(vmap.float(), nb)
    lp = _lowpass(v, vox, lp_a)
    if noise_sd is not None:
        mu, sd = 0.0, float(noise_sd)
    elif halves is not None:        # (h1, h2), or (half difference, None)
        mu, sd = 0.0, noise_sigma(halves[0], halves[1], nb, vox, lp_a)
    else:
        mu, sd = solvent_stats(lp, vox, diameter_a)
    peak = float(lp.max())
    thr = max(mu + k_sigma * sd, mu + min_frac * (peak - mu))
    core = _components((lp > thr).cpu().numpy(), keep_frac, info)
    if gpu.is_gpu(vmap.device):     # the same edge on the GPU (_soften_near), ~10x faster than scipy's transform
        soft = _soften_near(torch.as_tensor(core, device=vmap.device), vox, extend_a, soft_a)
    else:
        soft = torch.as_tensor(_soften(core, vox, extend_a, soft_a), device=vmap.device)
    out = regrid(soft, n)
    if info is not None:
        info.update(lowpass_a=round(lp_a, 2), threshold=thr, threshold_sigma=round((thr - mu) / max(sd, 1e-12), 2),
                    threshold_of_peak=round((thr - mu) / max(peak - mu, 1e-12), 4),
                    threshold_frac_max=round(thr / max(peak, 1e-30), 4), extend_a=extend_a, soft_a=soft_a,
                    core_volume_a3=float(core.sum() * vox ** 3), working_grid=nb)
    return out.clamp(0, 1)
```

</details>

[celeris/masking.py lines 248-283 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/masking.py#L248-L283)

The cosine edge along the Euclidean distance:

<details><summary><code>celeris.masking._soften</code> · celeris/masking.py:165 · 11 lines</summary>

```python
def _soften(core: np.ndarray, vox: float, extend_a: float, soft_a: float, dist: bool = False):
    """Distance (A) from the binary core -> 1 within extend_a, cosine to 0 over soft_a beyond it. dist: also return
    that distance (the mask editor's margins)."""
    if not core.any():                  # scipy's transform of an image with no background measures from its corner
        d = np.full(core.shape, np.inf)
        out = np.zeros(core.shape, np.float32)
        return (out, d) if dist else out
    d = ndimage.distance_transform_edt(~core) * vox
    x = np.clip((d - extend_a) / max(soft_a, 1e-6), 0, 1)
    out = (0.5 * (1 + np.cos(np.pi * x))).astype(np.float32)
    return (out, d) if dist else out
```

</details>

[celeris/masking.py lines 165-175 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/masking.py#L165-L175)

The sharpening: in `postprocess`, `b_auto = 4 * slope` is the B as applied, the `fsc_weight` branch the FSC weight cut
at the FSC's first zero, and `edge` the cosine low-pass. `sharpening_gain` combines the B term and the weights in log
space, so that a large B never overflows where the weight is zero.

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

The locally filtered map:

<details><summary><code>celeris.localres.local_filter</code> · celeris/localres.py:438 · 79 lines</summary>

```python
def local_filter(v: torch.Tensor, lres: torch.Tensor, apix: float, n_levels: int = 16, b_factor: float = 0.0,
                 fsc: np.ndarray | None = None, res_global: float = 0.0, smooth_a: float = 0.0,
                 floor_a: float = 0.0) -> torch.Tensor:
    """Each voxel of v low-passed to its local resolution: maps low-passed at a ladder of resolutions (cosine edge),
    linearly blended between the two levels bracketing the voxel's value. With fsc (the global corrected FSC per shell
    of the box, crossing 0.143 at res_global) every level is also sharpened by b_factor and weighted by sqrt(2 F / (1 +
    F)) of that FSC curve shifted to cross 0.143 at the level's resolution (a conservative approximation, not measured
    local-FSC weighting): without it sharpening lifts noise inside each voxel's limit hundreds of times (INX-6,
    EMPIAR-10291, B -220 A^2: the map fell apart into fragments). smooth_a: the log of lres smoothed by a Gaussian of
    this sd (A) first; floor_a: then no value finer than this (the callers' global resolution).

    Measured on a synthetic flexible domain (PDB 6CVM chain A, domain 5 turned about its hinge by random axes, angle
    sd 12 deg, under a mask that cuts it; the target is the truth low-passed to each region's half-map FSC). smooth_a
    = the global resolution: correlation with the target in the domain 0.902 -> 0.918, in the core 0.898 -> 0.904,
    core map-model FSC 6-3 A 0.691 -> 0.705; 2 x it blurred the core (FSC 0.634). Tried, no gain: the shifted global
    FSC replaced or capped by the mean local (windowed) FSC curve of each level's points (domain 0.894 / 0.905), the
    B-factor faded or scaled down for coarser levels (0.906 / 0.908), 8 or 32 levels (0.900 / 0.902); no B at all
    raised the domain (0.923) but lost the core (0.860, FSC 0.676)."""
    b = v.shape[0]
    from .mapfilter import finite_map
    finite_map(v)
    finite_map(lres)
    if lres.shape != v.shape or bool((lres <= 0).any()) or apix <= 0 or not math.isfinite(apix) or n_levels < 2 \
            or not (math.isfinite(smooth_a) and math.isfinite(floor_a)) or smooth_a < 0 or floor_a < 0:
        raise ValueError("invalid local filter resolution map, pixel size, smoothing, floor or number of levels")
    dev = v.device
    k = torch.fft.fftfreq(b, device=dev)
    kz = torch.fft.rfftfreq(b, device=dev)
    # every level's filter is a function of |k| alone: built on its distinct values and read back by index (the same
    # numbers as building it on the whole half spectrum, ~1 % of the elementwise work); k[j]^2 == k[b - j]^2 exactly, so
    # the distinct values are those of frequencies 0..b/2 along z and y, read back at |j|
    h = b // 2 + 1
    k = k[:h].abs()
    kk = torch.sqrt(k[:, None, None] ** 2 + k[None, :, None] ** 2 + kz[None, None, :] ** 2) / apix   # 1/A
    kk, inv = torch.unique(kk, return_inverse=True)
    j = torch.arange(b, device=dev)
    fold = torch.minimum(j, b - j)
    inv = inv.int()[fold[:, None], fold[None, :]]                            # (b, b, b // 2 + 1)
    lr = torch.log(lres.clamp_min(1e-3))
    if smooth_a > 0:
        # the per-voxel choice of level from a smoother field (numbers in the docstring)
        g = torch.exp(-2 * math.pi ** 2 * (kk * smooth_a) ** 2)
        lr = torch.fft.irfftn(torch.fft.rfftn(lr) * g[inv], s=v.shape)
    if floor_a > 0:
        lr = lr.clamp_min(math.log(floor_a))
    Fv = torch.fft.rfftn(v)
    lo, hi = (math.exp(float(lr.min())), math.exp(float(lr.max()))) if smooth_a > 0 or floor_a > 0 else \
        (float(lres.min()), float(lres.max()))
    lo = max(lo, 2 * apix)                  # (from Nyquist; the end above it too - every value below Nyquist made a
    levels = np.geomspace(lo, max(hi, lo * 1.01), n_levels)     # falling ladder, ladder_weight's hats need it rising)
    out = torch.zeros_like(v)
    wsum = torch.zeros_like(v)
    if fsc is not None:
        f_glob = torch.as_tensor(np.nan_to_num(np.asarray(fsc, np.float64), nan=0.0), device=dev, dtype=torch.float32)

    def level_filter(kk, r):
        edge = 1 / r
        w = 0.5 + 0.5 * torch.cos(math.pi * ((kk - edge) / (0.15 * edge)).clamp(0, 1))
        w = torch.where(kk <= edge, torch.ones_like(kk), w)
        if fsc is not None and res_global:
            # the global FSC curve moved so it crosses 0.143 at r instead of res_global, read at every |k|
            f = interp_uniform(kk * r / res_global, f_glob, 1 / (b * apix)).clamp(0, 1)
            w = w * torch.sqrt(2 * f / (1 + f))
        from .mapfilter import sharpening_gain
        return sharpening_gain(kk.square(), b_factor, w)

    spec, lp = torch.empty_like(Fv), torch.empty_like(v)
    down, wt, below = torch.empty_like(v), torch.empty_like(v), torch.empty_like(v, dtype=torch.bool)
    for i, r in enumerate(levels):
        # (in pieces below torch's parallel grain: on a busy machine each multithreaded op on these ~50k values waited
        # longer for the CPU's thread pool than its work takes)
        w = torch.cat([level_filter(kk[a:a + 16384], r) for a in range(0, len(kk), 16384)])
        lp = torch.fft.irfftn(torch.mul(Fv, w[inv], out=spec), s=v.shape, out=lp)
        # hat weight of this level for each voxel (in log resolution); the same operations in place, in buffers kept
        # across levels (each new full-size array is fresh memory to fault in)
        ladder_weight(lr, levels, i, wt, down, below)
        out += lp.mul_(wt)
        wsum += wt
    return finite_map(out / wsum.clamp_min(1e-6))
```

</details>

[celeris/localres.py lines 438-516 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/localres.py#L438-L516)

## Settings

This page has no job of its own. The mask settings are on [[MaskCreate: soft masks from a map|maskcreate]] and the refinement pages ([[Refine3D: gold-standard 3D refinement|refine3d]]:
`mask`, `mask_tighten`); the sharpening and local-resolution settings (`b_factor`, `fit_method`, `fit_from_a`,
`fit_to_a`, `mtf`, `edge_shells`, `local_res`, `local_window_a`) are on [[Sharpen: B-factor, FSC weighting and local resolution|sharpen]].

## Reading the results

- **The Guinier plot** of a Sharpen job should be close to straight between 10 Å and the resolution; a curved plot gets
  a warning with the B of each half of the range.
- **The warnings on the mask**: density outside the mask (the mask cuts the particle), a high randomised-phase FSC at
  the resolution (the edge is too sharp or too tight).
- **The local-resolution map** shows which parts of the map can be read at which detail; the surface reads coarser
  than the interior by construction.

## Pitfalls

- **Over-sharpening**: a B that is too negative makes noise look like side chains (Figure 2, right). Compare with the
  locally filtered map, and do not trust density beyond the local resolution.
- **A mask cut to the map** at a high threshold removes weak density from the sharpened map and inflates the tight
  FSC; the corrected FSC protects the number, not the map.
- **The B-factor is not a quality score on its own**: it also depends on the mask, the fit range and the MTF
  correction. Without an MTF the fitted B also makes up for the detector, which over-weights the middle resolutions.
- **Compare maps at one B**: two maps sharpened with their own automatic B look different even when their signal is
  the same.

## References

1. Rosenthal PB, Henderson R (2003) Optimal Determination of Particle Orientation, Absolute Hand, and Contrast Loss in Single-particle Electron Cryomicroscopy. *Journal of Molecular Biology* 333:721-745. [doi:10.1016/j.jmb.2003.07.013](https://doi.org/10.1016/j.jmb.2003.07.013)
2. Chen S, McMullan G, Faruqi AR, Murshudov GN, Short JM, Scheres SHW, Henderson R (2013) High-resolution noise substitution to measure overfitting and validate resolution in 3D structure determination by single particle electron cryomicroscopy. *Ultramicroscopy* 135:24-35. [doi:10.1016/j.ultramic.2013.06.004](https://doi.org/10.1016/j.ultramic.2013.06.004)
3. Scheres SHW (2012) RELION: Implementation of a Bayesian approach to cryo-EM structure determination. *Journal of Structural Biology* 180:519-530. [doi:10.1016/j.jsb.2012.09.006](https://doi.org/10.1016/j.jsb.2012.09.006)
4. Cardone G, Heymann JB, Steven AC (2013) One number does not fit all: Mapping local variations in resolution in cryo-EM reconstructions. *Journal of Structural Biology* 184:226-236. [doi:10.1016/j.jsb.2013.08.002](https://doi.org/10.1016/j.jsb.2013.08.002)
5. Kucukelbir A, Sigworth FJ, Tagare HD (2014) Quantifying the local resolution of cryo-EM density maps. *Nature Methods* 11:63-65. [doi:10.1038/nmeth.2727](https://doi.org/10.1038/nmeth.2727)
6. Jakobi AJ, Wilmanns M, Sachse C (2017) Model-based local density sharpening of cryo-EM maps. *eLife* 6:e27131. [doi:10.7554/eLife.27131](https://doi.org/10.7554/eLife.27131)
7. Sanchez-Garcia R, Gomez-Blanco J, Cuervo A, Carazo JM, Sorzano COS, Vargas J (2021) DeepEMhancer: a deep learning solution for cryo-EM volume post-processing. *Communications Biology* 4:874. [doi:10.1038/s42003-021-02399-1](https://doi.org/10.1038/s42003-021-02399-1)
8. Terwilliger TC, Ludtke SJ, Read RJ, Adams PD, Afonine PV (2020) Improvement of cryo-EM maps by density modification. *Nature Methods* 17:923-927. [doi:10.1038/s41592-020-0914-9](https://doi.org/10.1038/s41592-020-0914-9)
