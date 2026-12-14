# Local regularisation of refinement references

## In plain words

Not every part of a protein map is equally good. The core is often sharp, while a loop at the surface or the detergent
around a membrane protein is vague. During a refinement the pictures are compared with the current map, and the noise
in its vague parts can pull them into the wrong position.

**Local regularisation** goes through the map region by region and keeps only as much detail as each region really
has. Sharp parts stay sharp and vague parts are smoothed. The pictures are then lined up by what is reliable, which
can give a better map from the same data.

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/localreg.html#demo-localreg) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). A simulated layer of a small protein (one chain of PDB 5A1A) in a belt that has only coarse detail, like the detergent around a membrane protein. Click anywhere in the pictures. The plot shows how much of each detail size is kept at that place. The steps are those of the job, in two dimensions and with its default settings; only half map 1 and the one curve of agreement between the halves are used, never the truth.


What it does, for one size of detail at a time:

1. **Measure.** How strong is detail of this size around each place in the map?
2. **Compare with the noise.** How strong would it be if there were only noise?
3. **Keep what stands out.** Where the detail is clearly stronger than noise, it is kept. Where it is not, it is
   removed.

Three things to try:

1. **Look at the belt, then at the core.** One filter keeps the same detail everywhere, so it fills the belt with
   noise. Region by region, the belt keeps its coarse shape and loses the noise, and the core keeps its detail.
2. **Compare the two middle pictures.** A refinement lines up its particles to such a map. Grain in the belt is
   something a particle can be lined up to by mistake.
3. **Add noise.** Less and less detail stands out, first in the weak places.

## The problem

A 3D refinement aligns each particle image against projections of a reference: the current half map of the particle's
half set, filtered. How that reference is filtered decides what the pose search fits. The **uniform reference** weights
every Fourier shell $k$ of a half map by one number, $\sqrt{2F(k)/(1+F(k))}$, with $F$ the FSC between the half maps
in the solvent mask ([[Resolution: the Fourier shell correlation|fsc]]). That weight is right where the map's signal-to-noise ratio (SNR) equals the mask's
average, and wrong elsewhere. In a membrane protein the ordered core holds signal to 3.5 Å while the detergent micelle
around it holds signal only to 10-15 Å: at 4 Å the uniform weight keeps the micelle's reconstruction noise at the
strength appropriate to the core, and the pose search partly aligns that noise.

**Local regularisation** weights each frequency band region by region, by a local SNR estimated from each half map
alone. It is applied to the references of [[Refine3D: gold-standard 3D refinement|refine3d]] (`local_reg`, on by default there), as an option to those of
[[LocalRefine: a focused refinement of one region|localrefine]], HeteroRefine and TomoRefine3D, and to the half maps of [[Reconstruct: a 3D map from images at known poses|reconstruct]].

## The idea in simple terms

Think of the half map as a photograph in which some regions are in focus and others are not. A single sharpening
setting for the whole picture either leaves the sharp regions soft or turns the blurred regions into grain. Local
regularisation measures, region by region and for each scale of detail, whether the detail stands above the noise
level, and keeps it only where it does.

The local SNR is not known, and it must be estimated from each half map alone: a reference regularised with
information from the other half would share that half's noise, and the two half maps would no longer be independent.
Only one curve, the global FSC, is shared between the halves.

## The model

Write a half map as $h = s + n$, structure plus reconstruction error. Split it into band-pass components with a
partition of unity in $\log |k|$ (raised-cosine bands a quarter octave apart; Burt and Adelson 1983):

$$h_j = \mathcal{F}^{-1}\left[\phi_j(k)\, \mathcal{F}h\right], \qquad \sum_j \phi_j(k) = 1$$

Within band $j$ the error is modelled as zero-mean Gaussian with one variance $N_j$ inside the mask, and the signal as
having a local power $S_j(x)$ that varies over the map. The local power of the band,

$$P_j(x) = (G_j * h_j^2)(x)$$

averaged over a normalised Gaussian window $G_j$ whose width is a fixed number of the band's wavelengths
(`local_reg_window`), has expectation $S_j(x) + N_j$. Its relative standard deviation under noise alone is
$\sqrt{2 / K_j}$, where $K_j$ is the effective number of independent samples in the window,

$$\frac{1}{K_j} = \sum_r (G_j * G_j)(r)\, \rho_j(r)^2$$

with $\rho_j$ the band's autocorrelation. Because the window scales with the wavelength, $K_j$ is the same in every
band, about 100 for a window of one wavelength.

**Noise level.** $N_j$ is the band's error power inside the mask, from the masked half map's band power and the noise
share $1 - F(k)$ of the global FSC:

$$N_j = \frac{\sum_x m(x)^2 \left(\mathcal{F}^{-1}\left[\phi_j \sqrt{1 - F}\, \mathcal{F}(m h)\right]\right)^2}{\sum_x m(x)^2}$$

The solvent outside the mask gives the reconstruction noise of the half map, but not its error inside the particle: on
HCN1 (EMPIAR-10081) at fixed poses, the half-map difference had 1.5-2.9 times more power per band (8 to 4.4 Å) in the
particle's region than in the solvent, since pose errors and particle-to-particle variability add error where the
density is. `local_reg_noise` solvent keeps the solvent estimate, $N_j = \mathrm{median}(h_j^2) / 0.4549$ over the
solvent, for comparison.

**Local SNR.** The method-of-moments estimate $P_j / N_j - 1$, less $\kappa$ standard errors of its fluctuation under
noise alone, and clipped at zero, so that noise alone gets an SNR of about 0:

$$s_j(x) = \max\left(\frac{P_j(x)}{N_j} - 1 - \kappa \sqrt{2 / K_j},\ 0\right)$$

This soft-thresholded moment estimate is related to, but not the same as, the positive-part shrinkage estimators of
Stein (1981) and Efron and Morris (1973), which scale an estimate by a data-dependent factor rather than subtract a
threshold.

**Gain.** A half map of SNR $s$ has FSC $s / (1+s)$; the average of the two halves has SNR $2s$ and the Wiener weight

$$q_j(x) = \frac{2 s_j(x)}{1 + 2 s_j(x)}, \qquad g_j(x) = q_j(x)^p$$

with $p$ = `local_reg_power` (1: the Wiener weight; 0.5: the form of the uniform reference's weight). This is the local
Wiener filter of image restoration with a known noise level (Lee 1980), applied band by band. `local_reg_gain` hard
instead keeps each band whole where $q \geq 0.5$ and drops it below 0.143.

**Reference.** $x_{ref}(x) = w_0 * h_0 + \sum_j g_j(x)\, h_j(x)$, with $h_0$ the band below 25 Å weighted by the global
FSC; then masked and low-passed at the alignment limit, as the uniform reference is.

**Density-modified references** (Refine3D's `ref_denmod`). The modified map $u$ has less noise than $h$, so by default
(`local_reg_stats` raw) the gains are measured on $h$, where the noise model holds, and its SNR is scaled by the
modification's per-shell gain $\rho_j = \mathrm{SNR}_{cv}(k_j) / \mathrm{SNR}(k_j)$ (the cross-validated FSC over the
images' FSC, at most `local_reg_rho_max`) before $g_j$ is applied to $u_j$. `local_reg_stats` modified measures the
gains on the modified map itself, its noise from its cross-validated FSC.

**Micelle weighting in the alignment** (`local_reg_mask_floor`). The micelle and other disordered parts also hold
low-resolution density that dominates the low shells of the alignment score. With a floor $f$ the reference is masked
by $m(x) [f + (1 - f)\, \sigma(x)]$, $\sigma(x)$ the mean gain of the bands between twice the resolution and the
resolution, smoothed: regions without signal in those bands are attenuated in the alignment, not removed.

In Refine3D, `membrane` auto (the default) decides this during the run: at the first iteration finer than 6 Å with a
solvent mask it measures the share of the mask where $\sigma(x) < 0.25$, and at 20 % or more the rest of the run takes
$f = 0.6$ and a wider alignment band (`align_res_factor` 2), the values of the **Membrane or flexible** preset, for each
setting the job left at its default. HCN1 (EMPIAR-10081), CB1 (EMPIAR-10288) and INX-6 (EMPIAR-10291) were detected;
beta-galactosidase (EMPIAR-10204) and the T20S proteasome (EMPIAR-10025) were not ([[Refine3D: gold-standard 3D refinement|refine3d]] has the numbers).

## A worked example

Figure 1 builds a phantom of the membrane-protein problem: the density of a small protein (the ordered core, with the
signal fall-off of the [[Resolution: the Fourier shell correlation|fsc]] page's simulation) inside a ring of density 10 Å thick that holds only signal coarser
than 15 Å (the belt), in a 64 Å box at 1 Å per voxel. Two half maps get independent white noise, so that the core's
FSC crosses 0.143 near 3.5 Å. The uniform reference keeps the noise in the belt at the strength the core supports; the
local reference removes it there and keeps the core's detail. Measured against the truth, the power of the error finer
than 8 Å falls 3.5-fold in the belt (0.054 to 0.015) and by a quarter in the core (0.091 to 0.070). The local
resolution map (the finest band whose gain is at least 0.5) reads 3.7 Å in the core's best 5 %, 6.3 Å as the median
and 8.8 Å in the worst 5 % of the mask.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/localreg-micelle.svg"><img src="figures/localreg-micelle.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* Local regularisation on a phantom of an ordered core in a disordered belt (box 64 at 1 Å per voxel). From left: 7 Å slabs of the truth, of half map 1, of the uniform reference (one FSC weight per shell) and of the locally regularised reference, both from half map 1 alone, inside the mask; then the local resolution map of the same slab. Computed with `celeris.localreg.local_regularise` at its defaults.


## The algorithm

Every refinement iteration below 15 Å (the dynamic mask's threshold), for each half set alone:

1. take the solved half map $h$ (and, with `ref_denmod`, its density-modified version $u$);
2. one forward FFT; per band, the band-passed map, its squared values smoothed by the band's window, the band's noise
   level in the mask, $s_j$, $g_j$, and the gain times the band of the map the reference is made from;
3. sum over the bands; mask (times the micelle weighting) and low-pass at the alignment limit to give the reference.

The cost is about 4 FFTs of the box per band and half (13-15 bands): 0.2-0.3 s per half and iteration at box 240-256 on
one GPU. It needs no extra back-projections, no cross-validation folds and no candidate filters. Other programs address
the same problem differently: non-uniform refinement (Punjani et al. 2020) chooses a low-pass filter for each region of
each half by cross-validation, and SIDESPLITTER (Ramlaul et al. 2020) filters the half maps during refinement by a local
signal-to-noise estimate.

## In the code

The whole regulariser: bands, local power, noise level, SNR, gain and the sum.

<details><summary><code>celeris.localreg.local_regularise</code> · celeris/localreg.py:261 · 149 lines</summary>

```python
def local_regularise(x: torch.Tensor, apix: float, res_a: float, h: torch.Tensor | None = None,
                     mask: torch.Tensor | None = None, fsc=None, weights=None, k_top: float | None = None,
                     diameter_a: float = 0.0, var_map: torch.Tensor | None = None, lo_a: float = LO_A,
                     ratio: float = BAND_RATIO, window: float = WINDOW, power: float = POWER, kappa: float = KAPPA,
                     rho_max: float = RHO_MAX, noise: str = NOISE, gain: str = "wiener",
                     info: dict | None = None, fsc_info: dict | None = None) -> torch.Tensor:
    """x (n^3, apix) regularised region by region from the statistics of half map h (default x; h is the raw half map
    when x is its density-modified version). mask: the solvent mask (its outside is h's noise region); fsc: the
    images' half-map FSC per shell (the low band's weight; with weights, the SNR the gains are scaled from); weights:
    x's own per-shell FSC (a density-modified map's cross-validated FSC); k_top: the highest frequency to regularise
    (cycles per box; default Nyquist - the caller low-passes after); var_map: the relative noise variance per voxel
    (1 / K(x)^2 of a gridding-corrected reconstruction; None: stationary). Returns the regularised map; info gets the
    noise per band, the effective samples, a local resolution map (A: the finest band whose gain is >= 0.5) and its
    distribution in the mask. fsc_info (default: the fsc tensor's own, abinitio.fsc_info_of): an fsc that is the
    unmasked fallback of a mask too tight for the mask correction (FSC bridge rule 2) does not set the noise inside
    the mask (its 1 - FSC is the whole box's noise share, not the masked half's): noise "fsc" then becomes the
    solvent estimator (info noise_from)."""
    n = x.shape[0]
    dev = x.device
    box_a = n * apix
    h = x if h is None else h
    kk = _kk(n, dev)
    k_top = n / 2 if k_top is None else float(k_top)
    ks = band_centres(n, apix, k_top, lo_a, ratio)
    Fh = torch.fft.rfftn(h.float())
    Fx = Fh if h is x else torch.fft.rfftn(x.float())
    region = noise_region(n, dev, mask, diameter_a / apix if diameter_a else 0.0)
    if int(region.sum()) < MIN_NOISE_VOXELS:          # a mask filling the box: the outer shell of the covered sphere
        region = noise_region(n, dev, None, 0.0)
    iv = None if var_map is None else 1.0 / var_map.to(dev).float().clamp_min(1e-6)
    if gain not in ("wiener", "hard"):
        raise ValueError("local_reg gain must be 'wiener' or 'hard'")
    sfrac, sw = None, 0.0           # the signal fraction: mean gain of the bands between 2 x res_a and res_a
    if noise not in ("solvent", "fsc"):
        raise ValueError("local_reg noise must be 'solvent' or 'fsc'")
    if noise == "fsc" and (mask is None or fsc is None):
        noise = "solvent"
    src_ = (fsc_info if fsc_info is not None else getattr(fsc, "fsc_info", None)) or {}
    if noise == "fsc" and src_.get("source") == "unmasked":
        noise = "solvent"
        if info is not None:
            info["noise_from"] = "solvent: the FSC is the unmasked fallback of a mask too tight for the mask correction"
    if noise == "fsc":
        mk = mask.to(dev).float()
        m2 = mk * mk
        Fm = torch.fft.rfftn(h.float() * mk)
        f_ = torch.as_tensor(fsc, device=dev).float().nan_to_num(0).clamp(0, 1)

        def _nshare(k_):
            i_ = k_.round().long().clamp(max=len(f_) - 1)
            return torch.where(k_ < len(f_) - 1, torch.sqrt(1 - f_[i_]), torch.ones_like(k_))
        nshare = _nshare(kk)
    # (CROP_BANDS) the bands below the top one on a cropped grid: what each needs there, cut once from the full spectra
    grids = {j: _band_grid(n, ks[j + 1]) for j in range(1, len(ks) - 1)} if CROP_BANDS and noise == "fsc" else {}
    grids = {j: m_ for j, m_ in grids.items() if m_ < n}
    if grids:
        m_max = max(grids.values())
        Fh_c, Fm_c = _crop(Fh, m_max), _crop(Fm, m_max)
        F2_c = _crop(torch.fft.rfftn(m2), m_max)                  # the mask's square (Parseval: the noise level)
        m2_mean = float(m2.mean())
        Fi_c = None if iv is None else _crop(torch.fft.rfftn(iv), m_max)
    # the low band: the global weight (every region holds signal there)
    phi0 = band_filter(kk, ks, 0)
    w0 = _shell_weight(kk, fsc) if fsc is not None else torch.ones_like(kk)
    if weights is not None:
        w0 = _shell_weight(kk, weights)
    out = torch.fft.irfftn(Fx * phi0 * w0, s=x.shape)
    del phi0, w0
    k_res = torch.full_like(out, ks[0])               # the finest band with gain >= 0.5 (cycles per box)
    bands = []
    for j in range(1, len(ks)):
        phi = band_filter(kk, ks, j)
        sig_px = window * n / ks[j]
        mj = grids.get(j, n)
        if mj < n:
            # band j is band-limited below ks[j + 1] and its square below twice that < mj / 2: its components, their
            # squares and the windowed power are exact on the mj^3 grid; P comes back by zero padding (the window's
            # spectrum at mj / 2 is negligible); N by Parseval with the mask's square cut to mj
            c_ = (mj / n) ** 3
            kc = _kk(mj, dev)
            phic = band_filter(kc, ks, j)
            ivc = None if Fi_c is None else _resample(Fi_c, n, mj)
            yh = torch.fft.irfftn(_crop(Fh_c, mj) * phic, s=(mj,) * 3) * c_
            e = yh * yh if ivc is None else yh * yh * ivc
            yn = torch.fft.irfftn(_crop(Fm_c, mj) * phic * _nshare(kc), s=(mj,) * 3) * c_
            yn2 = yn * yn if ivc is None else yn * yn * ivc
            N = float((yn2 * _resample(F2_c, n, mj)).mean()) / max(m2_mean, 1e-12)
            del yh, yn, yn2, ivc
            K = band_samples(phi, kk, ks, j, n, sig_px)
            if not N > 0:
                del e, phi
                continue
            P = torch.fft.irfftn(_pad(torch.fft.rfftn(e) * _gauss_spec(kc, mj, sig_px * mj / n), n), s=x.shape) / c_
            del e, kc, phic
        else:
            P = None
        if P is None:
            yh = torch.fft.irfftn(Fh * phi, s=x.shape)
            e = yh * yh if iv is None else yh * yh * iv
            del yh
        if P is None and noise == "fsc":
            # the noise inside the mask: the masked half map's band power times the noise share 1 - FSC per shell
            yn = torch.fft.irfftn(Fm * phi * nshare, s=x.shape)
            # (with a gridding-correction variance map the local power is in units of var: so is the noise)
            yn2 = yn * yn if iv is None else yn * yn * iv
            N = float((yn2 * m2).sum() / m2.sum().clamp_min(1e-12))
            del yn2
            del yn
        elif P is None:
            N = float(torch.median(e[region])) / CHI2_MEDIAN
        if P is None:
            K = band_samples(phi, kk, ks, j, n, sig_px)
            if not N > 0:
                del e, phi
                continue
            P = torch.fft.irfftn(torch.fft.rfftn(e) * _gauss_spec(kk, n, sig_px), s=x.shape)
            del e
        rho = _snr_ratio(weights, fsc, ks[j], rho_max)
        s = (P / N - 1.0 - kappa * math.sqrt(2.0 / K)).clamp_min(0) * rho
        del P
        q = 2 * s / (1 + 2 * s)       # the local FSC of the two halves' average this SNR implies
        if gain == "hard":            # kept whole where the local SNR supports it (q >= 0.5), dropped below q 0.143
            g = ((q - 0.143) / (0.5 - 0.143)).clamp(0, 1)
        else:
            g = q ** power
        del s, q
        if box_a / (2 * res_a) <= ks[j] <= box_a / res_a:
            sfrac = g.clone() if sfrac is None else sfrac + g
            sw += 1.0
        yx = torch.fft.irfftn(Fx * phi, s=x.shape)
        out += g * yx
        k_res = torch.where(g >= 0.5, torch.full_like(k_res, ks[j]), k_res)
        sel = mask > 0.5 if mask is not None and bool((mask > 0.5).any()) else None
        gm = float(g[sel].mean()) if sel is not None else float(g.mean())
        bands.append(dict(res_a=round(box_a / ks[j], 2), noise=N, samples=round(K, 1), rho=round(rho, 3),
                          gain_mask=round(gm, 3), gain_noise=round(float(g[region].mean()), 4)))
        del g, yx, phi
    if info is not None:
        res_map = box_a / k_res
        sel = res_map[mask > 0.5] if mask is not None and bool((mask > 0.5).any()) else res_map.reshape(-1)
        sel = sel[gpu.sample(len(sel), 1_000_000, 0, dev)]
        q = torch.quantile(sel, torch.tensor([0.05, 0.5, 0.95], device=dev))
        if sfrac is not None:
            info["signal_fraction"] = torch.fft.irfftn(torch.fft.rfftn(sfrac / sw) * _gauss_spec(
                kk, n, res_a / apix), s=x.shape).clamp(0, 1)
        info.update(res_map_a=res_map, res_p05_a=float(q[0]), res_median_a=float(q[1]), res_p95_a=float(q[2]),
                    bands=bands, noise_voxels=int(region.sum()), window=window, power=power, kappa=kappa,
                    lo_a=lo_a, ratio=ratio)
    return out
```

</details>

[celeris/localreg.py lines 261-409 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/localreg.py#L261-L409)

The effective number of samples of a band's window:

<details><summary><code>celeris.localreg.effective_samples</code> · celeris/localreg.py:111 · 9 lines</summary>

```python
def effective_samples(phi: torch.Tensor, n: int, sigma_px: float, kk: torch.Tensor) -> float:
    """K: the number of independent samples the window's local power of band-limited Gaussian noise rests on, so that
    var(P) / (E P)^2 = 2 / K. For y with autocorrelation rho (rho(0) = 1) and P = G * y^2, var P = 2 N^2 sum_r
    (G * G)(r) rho(r)^2."""
    rho = torch.fft.irfftn(phi * phi, s=(n, n, n))
    rho = rho / rho.reshape(-1)[0].clamp_min(1e-30)
    gg = torch.fft.irfftn(_gauss_spec(kk, n, sigma_px * math.sqrt(2.0)), s=(n, n, n))   # G * G (normalised)
    inv = float((gg * rho * rho).sum())
    return 1.0 / max(inv, 1e-12)
```

</details>

[celeris/localreg.py lines 111-119 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/localreg.py#L111-L119)

## Settings

These settings belong to Refine3D, LocalRefine and HeteroRefine. Reconstruct has `local_reg` and the first four options (window, kappa, power, noise); TomoRefine3D has `local_reg` only.

| Setting | Default | What it changes |
|---|---|---|
| `local_reg` | on in Refine3D; off in LocalRefine, HeteroRefine, Reconstruct | Local regularisation on or off. |
| `local_reg_window` | 1 | Window width (standard deviation) in wavelengths of each band. |
| `local_reg_kappa` | 3 | Standard errors of the local power removed before the SNR: noise alone gets a gain near 0. |
| `local_reg_power` | 1 | Exponent of the gain (1: the Wiener weight; 0.5: the form of the uniform weight). |
| `local_reg_noise` | fsc | fsc: the error inside the mask from the FSC; solvent: the half map outside the mask. LocalRefine always measures the noise outside the particle's sphere. |
| `local_reg_gain` | wiener | wiener: the gain above; hard: each band kept whole where the local SNR supports it, dropped where it does not (experimental). |
| `local_reg_stats` | raw | With `ref_denmod`: gains from the raw half, its SNR scaled by $\rho$ (raw), or from the modified map itself (modified). |
| `local_reg_rho_max` | 20 | With `ref_denmod`: the largest SNR gain credited to the modified map. |
| `local_reg_mask_floor` | 1 | Below 1: the micelle weighting in the alignment (1: off; the **Membrane or flexible** preset and Refine3D's `membrane` set 0.6). |

## Reading the results

The job summary's `local_reg` lists, for the last iteration, the 5, 50 and 95 % points of a local resolution map in the
mask (the finest band whose gain is at least 0.5) and the correlation of the two halves' maps (each made from its own
half: a value near 1 means the regions are real), and writes that map as local_reg_res.mrc. The measurements on HCN1,
CB1 and beta-galactosidase are in [the local regularisation benchmark](https://github.com/dzyla/celeris/blob/main/docs/local-regularisation.md).

The same regulariser, at its defaults, also gives every refinement's secondary *regularised halves* FSC: each final half
map regularised alone and the pair scored in the job's mask, for comparison with programs that report the FSC of
regularised half maps. It is not the resolution ([[Resolution: the Fourier shell correlation|fsc]], "The regularised-halves FSC").

## Pitfalls

- **Judge by a model, not by the half-map FSC.** Regularisation changes the references, and so the poses; its effect
  shows in the map's agreement with an independent model more than in the FSC.
- **A mask that leaves out real density** puts it in the noise region of `local_reg_noise` solvent, and its gain falls;
  the default fsc noise level is measured inside the mask.
- **The regularised-halves FSC is not a resolution**: report the corrected FSC of the raw halves.

## References

1. Burt PJ, Adelson EH (1983) The Laplacian pyramid as a compact image code. *IEEE Transactions on Communications* 31:532-540. [doi:10.1109/TCOM.1983.1095851](https://doi.org/10.1109/TCOM.1983.1095851)
2. Stein CM (1981) Estimation of the mean of a multivariate normal distribution. *The Annals of Statistics* 9:1135-1151. [doi:10.1214/aos/1176345632](https://doi.org/10.1214/aos/1176345632)
3. Efron B, Morris C (1973) Stein's estimation rule and its competitors - an empirical Bayes approach. *Journal of the American Statistical Association* 68:117-130. [doi:10.1080/01621459.1973.10481350](https://doi.org/10.1080/01621459.1973.10481350)
4. Lee JS (1980) Digital image enhancement and noise filtering by use of local statistics. *IEEE Transactions on Pattern Analysis and Machine Intelligence* PAMI-2:165-168. [doi:10.1109/TPAMI.1980.4766994](https://doi.org/10.1109/TPAMI.1980.4766994)
5. Punjani A, Zhang H, Fleet DJ (2020) Non-uniform refinement: adaptive regularization improves single-particle cryo-EM reconstruction. *Nature Methods* 17:1214-1221. [doi:10.1038/s41592-020-00990-8](https://doi.org/10.1038/s41592-020-00990-8)
6. Ramlaul K, Palmer CM, Nakane T, Aylett CHS (2020) Mitigating local over-fitting during single particle reconstruction with SIDESPLITTER. *Journal of Structural Biology* 211:107545. [doi:10.1016/j.jsb.2020.107545](https://doi.org/10.1016/j.jsb.2020.107545)
