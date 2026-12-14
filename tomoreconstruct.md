# Reconstruct tomograms: weighted back-projection

## In plain words

To see a piece of a cell in 3D, the microscope takes pictures of the same spot while the sample is tilted step by
step. From these pictures a 3D image is computed, a **tomogram**. It works like a CT scan in a hospital, with one
difference: the sample cannot be turned all the way round. At high tilt the ice becomes too thick for the beam, so the
pictures usually stop at about 60° to each side.

The directions that were never seen leave a gap in the data. Because of it, round things look stretched along the
beam, and flat membranes lying across the beam fade or disappear. The membranes are there in the cell; the microscope
could not see them. Keep this in mind when you look at any tomogram.

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/tomoreconstruct.html#demo-wedge) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). A drawn piece of a cell, 2D and without noise, cut open so that the beam comes from above: a vesicle with particles, a flat membrane lying across the beam at the bottom, and upright ones at the sides. Middle: the directions and detail sizes that the tilted pictures measure, blue where there is data. Right: the tomogram computed from them.


Three things to try:

1. **Look at the flat membrane at ±60°.** It is almost gone, while the upright ones are sharp. The top and the bottom
   of the vesicle are open for the same reason.
2. **Tilt up to 90°.** The gap closes and everything comes back. Real samples do not allow this.
3. **Take larger steps between the tilts.** The lines in the middle picture move apart, first at the rim, and streaks
   appear: fine detail needs many tilts.

## What the job does

*Reconstruct tomograms* (TomoReconstruct) computes a 3D tomogram of each aligned tilt series by weighted
back-projection (Radermacher 1988), and even and odd half tomograms from the even and odd frame sums. The tomograms are
for looking at, segmenting and picking; subtomogram averages are not cut from them but computed from the tilt images
directly ([[Extract tilt stacks: particles as stacks of 2D images|tomoextract]], [[Subtomogram reconstruction and refinement on tilt stacks|tomorefine]]). Optionally each tilt is phase-flipped or deconvolved for contrast at the
local defocus of the tilted specimen. Like every tomography job, TomoReconstruct is marked experimental in the
dashboard.

## The problem

Each tilt image is a projection of the specimen along one beam direction. By the central slice theorem
([[Projections and the central slice|projection]]) its 2D spectrum is one central plane of the specimen's 3D spectrum, perpendicular to that direction.
A tilt series fills a fan of planes that all contain the tilt axis. Putting the images back along their beams
(**simple back-projection**) adds those planes, but they overlap near the axis and spread apart further out: low
frequencies are counted many times, high ones few, and the tomogram comes out blurred. And the planes never reach
beyond the highest tilt: the unsampled region of Fourier space is the **missing wedge**, which stretches every object
along the beam and erases surfaces that lie parallel to the specimen plane. The job has to undo the uneven counting
without amplifying noise, and the reader has to know what the missing wedge does to the result.

## The idea in simple terms

Imagine reconstructing a city from its shadows: one photograph of its shadow for each position of the sun across the
sky. Smearing each shadow back across the ground along the sun's direction and adding them up gives a rough map, but
broad shapes are reinforced by every shadow and fine detail only by a few, so the map is blurred. Weighted
back-projection sharpens each shadow before smearing it back, boosting fine detail by exactly as much as it is
under-counted. That boost also boosts the noise; a gentler boost (the SIRT-like filter below) gives a smoother, more
contrasted tomogram at the cost of fine detail. And because the sun never stands below the horizon, shapes that only a
low sun would reveal stay unseen: that is the missing wedge.

## The model

The geometry is RELION 5's ([[Align tilt series: the geometry of every tilt|tomoalign]]): a voxel at $X$ (Å from the tomogram's centre, raised by `z_offset_a` in
$z$) is seen in tilt $t$ at

$$x_t(X) = \left[ A_t X \right]_{xy} + s_t \qquad A_t = R_z(\psi_t)\, R_y(\theta_t)\, R_x(0)$$

and the tomogram is the mean over the $T$ tilts of the filtered tilt images $\tilde{I}_t$ sampled there (bilinear):

$$V(X) = \frac{1}{T} \sum_t \tilde{I}_t(x_t(X))$$

**The ramp.** The planes' density in Fourier space falls as $1/|k_\perp|$, with $k_\perp$ the frequency perpendicular
to the tilt axis, so each tilt's spectrum is multiplied by a ramp in $|k_\perp|$, floored at the frequency spacing of
the slab so that the lowest frequencies are not lost:

$$w(k) = D\, \max\left(|k_\perp|,\ \frac{1}{D}\right) \qquad k_\perp = k_x \cos\psi_t + k_y \sin\psi_t$$

with $D$ the slab thickness (`thickness_a`, Å) and $k$ in Å⁻¹. A cosine roll-off from 0.8 to 1 times the highest
frequency kept (Nyquist of the voxel, or `lowpass_a`) follows. Each tilt is first Fourier-binned to about the voxel
size (exact downsampling, each axis's own pixel size kept) and its edges tapered, so that the ramp does not ring at the
border.

**The SIRT-like filter** (`weighting` sirt_like; Zeng 2012). The iterative method SIRT updates
$x \leftarrow x + \alpha_L A^T (p - A x)$ from $x = 0$, with $A$ the projection, $A^T$ the back-projection and $p$ the
tilt images. Where $A^T A$ is a convolution with the transfer $c / |k|$, the sum of $n$ iterations is one
back-projection of the tilts filtered by

$$H_n(k) = |k| \left[ 1 - \left( 1 - \frac{\alpha}{|k|} \right)^n \right] \qquad \alpha = c\, \alpha_L$$

with $n$ = `sirt_iterations`. Below about $n \alpha$ the filter equals the ramp: those frequencies have converged.
Above it, it tends to the constant $n \alpha$, so finer detail is weighted by $n \alpha / |k|$ of the ramp. The step
follows the usual SIRT normalisation (each ray's residual divided by its path length through the slab,
$D / \cos\theta_t$, each voxel's update by the number of tilts):

$$\alpha_t = \min\left(\frac{\cos\theta_t}{\Theta D},\ \frac{1}{D}\right)$$

with $\Theta$ the tilt range in radians (the number of tilts times the step). $|k_\perp|$ is floored at $1/D$ as for
the ramp. With a missing wedge $A^T A$ is not a convolution, and the filter matches SIRT only approximately. On a
simulated tomogram tilted from -60° to +60° in 3° steps, the one-pass filter's transfer relative to SIRT's varied by a
factor of 1.15 to 1.33 across bands from 400 to 25 Å for 2 to 20 iterations, against 1.26 to 1.91 for the ramp.

**Compared with deposited tomograms.** Eleven public tilt series from the CryoET Data Portal (lamellae, plunge-frozen
cells, a lysate and unroofed membranes; K2, K3, Falcon 4 and Falcon 4i detectors) were reconstructed at 10 Å from the
same tilt images under the deposited alignment (`scripts/tomo_recon_weighting.py`). With the ramp, the share of the
600-25 Å power that lies in 600-200 Å was 0.002 to 0.050, against 0.008 to 0.090 in the deposited tomograms (1.8 to 12
times less), and the median ribosome contrast-to-noise at the annotated particles was 1.2 to 4.0 times lower. The same
reconstructions under TomoAlign's alignment gave shares within 10 % and contrast-to-noise within 0.02 of these. A ramp
floored at 1 / 500 Å, on the three series where it was tried, raised the share from 0.0020-0.0032 to 0.0056-0.0078,
still 3.1 to 4.6 times below the deposited tomograms, and a CTF phase flip left it unchanged: the difference is the
ramp itself. Of the SIRT-like iteration counts tried (10, 30 and 100 on eight series; 5, 10 and 20 on three), the
closest to the deposited tomogram was the same by both measures on each series: 20 on three series, 30 on three and
100 on five. On five of them (the three where 20 was the largest count tried, and two at 100) the deposited values lay
between that count and the ramp, so more iterations would come closer.

**Picking on the two weightings.** Twelve public series with annotated ribosomes were reconstructed at 10 Å from the
deposited alignment with the ramp and with the SIRT-like filter, and picked by template matching (EMD-3228, or
EMD-11650 for the two bacterial series), the pretrained picker and blob picking; picks within 140 Å of an annotation
counted, one to one, and the F1 score is the best over the score threshold (`scripts/tomo_pick_weighting.py`). With 30
iterations the score changed from the ramp's by -0.007 to +0.105 for template matching (higher on 10 of 12 series),
-0.037 to +0.072 for the pretrained picker (9 of 12) and +0.034 to +0.240 for blob picking (12 of 12). The five lower
values lie within one binomial standard deviation of an F1 score over 72 to 451 annotations. Reconstruction and template matching
took the same time with either filter. The SIRT-like filter with 30 iterations is therefore the default. TomoExtract
cuts particles from the tilt images, so the filter does not change averages made from its stacks; TomoCropSubvolumes
cuts its cubes from the tomograms, which keep the filter (not measured for subtomogram averaging).

**Dose weighting between tilts.** Tilt $t$ was recorded after a pre-exposure $N_t$ (e/Å²); radiation damage has taken
its high-frequency signal. When the tilts carry their exposures, each tilt's spectrum is weighted by

$$q_t(k) = \frac{\exp(-N_t / 2N_e(k))}{\frac{1}{T} \sum_{t'} \exp(-N_{t'} / 2N_e(k))}$$

with $N_e(k)$ the critical exposure of Grant and Grigorieff (2015) ([[Tilt motion correction and CTF: from tilt movies to tilt images|tomo-preprocess]]). The weights average 1 over
the tilts at every frequency: the tomogram's overall spectrum stays as it was, but late tilts count less where they
have little signal left.

**CTF at the local defocus** (`ctf` flip or deconv). In a tilted image the specimen plane is closer to the lens on one
side of the tilt axis than on the other, so the defocus changes linearly across the image (Xiong et al. 2009;
[[Per-tilt CTF refinement and tilt polishing|tomoctfrefine]] has a figure). The specimen plane seen at image position $p$ (from the image centre, where the CTF was
fitted) lies at height $z(p) = A_{2,xy} A_{xy,xy}^{-1} p$, and in RELION's convention its defocus is
$\Delta f_0 + h\, z(p)$, with $h$ the hand. The image is filtered at a few defocus nodes spaced so that the CTF phase
changes by at most $\pi/4$ between neighbours at the highest frequency kept,

$$\Delta(\Delta f) = \frac{1}{4 \lambda k_{max}^2}$$

($\lambda$ the electron wavelength), and the filtered images are blended pixel by pixel with hat-function weights of
each pixel's own defocus. Flip multiplies by $\mathrm{sign}(c)$, with $c$ the CTF ([[The contrast transfer function|ctf]]). Deconv multiplies by
the Wiener-type filter of Tegunov and Cramer (2019), as also used by Liu et al. (2022):

$$\frac{c}{c^2 + 1/\mathrm{SNR}(k)} \qquad \mathrm{SNR}(k) = 10^{3s}\, e^{-100 f x / a} \left(1 - \cos(\pi \min(1, x/0.02))\right)$$

with $x$ the frequency as a fraction of Nyquist, $a$ the voxel size (Å), $s$ = `deconv_strength` and
$f$ = `deconv_falloff`.

**The missing wedge.** A series from $-\theta_{max}$ to $+\theta_{max}$ leaves a double wedge of half-angle
$90° - \theta_{max}$ around the beam axis unsampled. Its effect on a small round object is an elongation along $z$ by
the factor (Radermacher 1988)

$$e = \sqrt{\frac{\theta_{max} + \sin\theta_{max} \cos\theta_{max}}{\theta_{max} - \sin\theta_{max} \cos\theta_{max}}}$$

($\theta_{max}$ in radians), and surfaces parallel to the specimen plane, whose spectra lie along $k_z$, vanish.
[[Fill the missing wedge: learned wedge filling of tomograms|tomodewedge]] fills the wedge with a learned prior; this job does not.

## A worked example

A tilt series from -60° to +60° in 3° steps (41 tilts), a 3000 Å slab at 10 Å voxels.

- **Missing wedge.** $\theta_{max}$ = 60° leaves a wedge of half-angle 30°, a third of every plane through the tilt
  axis (Figure 1, centre left). The elongation factor is $e$ = 1.55: a 100 Å particle looks 155 Å tall. In Figure 1
  the particles are stretched along $z$ (3), and the top and bottom of the vesicle (1) and the flat sheet (2) are lost.
- **The ramp.** Towards the voxel's Nyquist frequency, 1/20 Å⁻¹, the ramp alone would reach $3000 / 20$ = 150 times
  its value at the floor $1/D$: fine detail is boosted over a hundredfold against the coarsest, and so is its noise.
  The cosine roll-off from 25 Å then brings every weighting to zero at 20 Å (Figure 2); the ramp peaks at about 120
  near 25 Å.
- **The SIRT-like filter.** $\Theta$ = 41 × 3° = 2.15 rad gives $\alpha$ = 1 / (2.15 × 3000 Å) = 1 / 6,440 Å⁻¹ for the
  untilted image. With 10 iterations the filter follows the ramp down to about $1/(n\alpha)$ = 644 Å and levels off
  at $n \alpha D$ = 4.7 above that frequency: at 25 Å, before the roll-off, it weights detail at 4.7 / 120, about 4 % of
  the ramp. At tilt $\theta$ the step is smaller by the factor $\cos\theta$, so a tilted image's filter levels off lower. The
  tomogram has more contrast at the scale of whole particles and much less fine-grained noise (Figure 3).

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/tomo-missing-wedge.png"><img src="figures/tomo-missing-wedge.light.png" alt="Figure 1" width="100%"></picture>

*Figure 1.* Left: the beam directions of a single-axis tilt series at five tilts, seen along the tilt axis, and the central sections in Fourier space that 41 tilts from −60° to +60° sample, with the missing wedge. Right: an object constant along the tilt axis (a vesicle, two 100 Å particles and a sheet parallel to the specimen plane) and its weighted back-projection at 10 Å voxels, without noise: (1) the vesicle's top and bottom and (2) the sheet are lost, (3) the particles are elongated along z. Computed with `celeris.tomo_reconstruct.project_volume` and `reconstruct`.


<picture><source media="(prefers-color-scheme: dark)" srcset="figures/tomo-wbp-filters.svg"><img src="figures/tomo-wbp-filters.light.svg" alt="Figure 2" width="100%"></picture>

*Figure 2.* The weight applied to the untilted image's spectrum across the tilt axis at 10 Å voxels: none (simple back-projection), the ramp of weighted back-projection floored at 1 / thickness, and the SIRT-like filter for 10 and 3 iterations, each times the cosine roll-off from 25 Å to Nyquist (20 Å), at TomoReconstruct's default thickness of 3000 Å and 41 tilts from −60° to +60°. For a tilted image the SIRT-like step $\alpha$ is smaller by the factor $\cos\theta$. Computed with `celeris.tomo_reconstruct.sirt_like_filter`, `sirt_alpha` and `filter_tilt`'s roll-off.


<picture><source media="(prefers-color-scheme: dark)" srcset="figures/tomo-wbp-slices.png"><img src="figures/tomo-wbp-slices.light.png" alt="Figure 3" width="100%"></picture>

*Figure 3.* The object of Figure 1, its tilt series with Gaussian noise added, reconstructed at 10 Å voxels with `weighting` none, ramp and sirt_like (10 iterations). Each slice is scaled from its median to its 99.5th percentile.


## Which tilt series it takes

The `tilts` input takes any job that holds a tilt series: TomoAlign, a TomoImport or TomoMotionCtf whose series carry
an alignment (a RELION 5 import), and the corrected series that [[Per-tilt CTF refinement and tilt polishing|tomoctfrefine]] (TomoCtfRefine, TomoPolish) writes
from a subtomogram refinement. A corrected series keeps its values in the same columns and files as any other, so the
reconstruction is the same and uses all of them:

- the per-tilt shifts $s_t$ (the image warp's mean included) and, where fitted, the tilt rotations in $A_t$;
- the image warp $d_t$ of each tilt, which moves the sampling point, $x_t(X) = [A_t X]_{xy} + s_t + d_t([A_t X]_{xy}
  + s_t)$: the same displacement that [[Extract tilt stacks: particles as stacks of 2D images|tomoextract]] adds to each particle's position in that tilt;
- the refined defocus and astigmatism, with the extraction's hand, for `ctf` flip or deconv;
- the tilts the series leaves out, and tilt images summed again by frame-motion correction.

A tomogram made from such a series therefore has the geometry and CTF that an extraction from the same series uses,
and picks made in it are cut at matching positions. Per-tilt amplitude scales and B-factors (`ctf_scale`,
`ctf_bfactor`) weight particles in subtomogram averaging and are not applied to a tomogram; per-particle motion moves
particles, not tilt images, and is not in it either. The job's log and its summary (`tilt_corrections`) list the
corrections the series records (its own and those of the corrections it descends from) and which were applied. On a simulated series with shifts 30 Å rms off in the base alignment and a 2 × 2 warp per tilt (40 Å control
values), the correlation of the 25 Å low-passed tomogram with the phantom was 0.65 from the base series, 0.82 from the
corrected shifts alone and 0.86 from the corrected shifts and warp.

## The algorithm

For each aligned series (series in `exclude_series` and those the alignment could not align are passed on without a
tomogram):

1. With `erase_gold` auto (where [[Align tilt series: the geometry of every tilt|tomoalign]]'s gold check passes) or on: find the gold beads in 3D and fill their
   disks in every tilt (below).
2. Set the tomogram's shape: `thickness_a` / `apix` voxels in $z$, the tilt images' field of view (or `size_a`) in
   $x$ and $y$.
3. Per tilt: read the image, taper its edges, Fourier-bin it to the voxel size, multiply by the ramp (or the
   SIRT-like filter), the roll-off, the dose weight (whenever the tilts' pre-exposures differ) and, with `ctf` flip or
   deconv, the local-defocus CTF filter; transform back.
4. Back-project on the GPU slab by slab in $z$: every voxel projected into every filtered tilt, sampled (zero outside
   the image), summed and divided by the number of tilts. A tilt's image warp from [[Align tilt series: the geometry of every tilt|tomoalign]] or
   [[Per-tilt CTF refinement and tilt polishing|tomoctfrefine]], when there is one, moves the sampling point.
5. With `halves`: the same from the even and the odd frame sums (`half_split` frames), or from the even and odd tilts
   in angle order (`half_split` tilts, for series without frames).
6. Correlate the half tomograms between 60 and 20 Å in the central 70 % of the volume (`half_cc_20_60`).
7. Write the tomograms (`dtype`) and a RELION 5 `relion/tilt_series.star` that also holds the tomogram columns.

**Gold erasure.** A colloidal gold bead scatters far more than the specimen; back-projected, its dark disk leaves
streaks along every tilt's beam. A bead is a sphere, so it is the same dark, round disk in every tilt, at the
projection of one 3D point; texture, ice and lamella edges are not. Candidates are minima of a band-pass of each tilt
(Gaussians of 0.25 and 0.75 bead diameters); along each candidate's line of sight, the depth is found whose projections
meet candidates in the most other tilts. A 3D blob is gold when it is dark in the tilts it is seen in, round, of
half-depth radius 0.25 to 0.6 bead diameters, and takes away at least 10 % of the beam,

$$c = \frac{\ell - m}{\bar I + \ell}$$

with $m$ the mean within 0.2 diameters of its centre, $\ell$ the median of the ring 0.8 to 1.2 diameters out and
$\bar I$ the tilt's mean intensity. For the 10 nm gold of EMPIAR-10164, $c$ is 0.28 to 0.66; a protein of that size
takes a few percent. A series with fewer than three such blobs has none. Each disk is filled with noise of the power
spectrum of the ring around it, seeded by the tilt and image kind, so that every job erasing the same file gets the
same pixels and the even and odd images independent noise. The recorded tilts are kept; the marks go with the tilt
series, and [[Extract tilt stacks: particles as stacks of 2D images|tomoextract]] can erase the same pixels.

## In the code

One tilt's weighting: `kp` is the frequency across the axis, `w` the ramp or SIRT-like filter, then the roll-off and,
at the end, the local-defocus branch (`nodes`, the hat weights `b`).

<details><summary><code>celeris.tomo_reconstruct.filter_tilt</code> · celeris/tomo_reconstruct.py:230 · 63 lines</summary>

```python
def filter_tilt(img: torch.Tensor, apix: float, apix_out: float, z_rot_deg: float, f: TiltFilter,
                ctf: tuple | None = None, optics: Optics | None = None, slope=None,
                weight: torch.Tensor | None = None,
                sirt_alpha_a: float | None = None) -> tuple[torch.Tensor, tuple[float, float]]:
    """One tilt image binned to about apix_out and weighted for back-projection: (ny, nx) real image and its pixel
    size (y, x). ctf = (defocus_u, defocus_v, angle) for f.ctf != none, at the image centre; slope (2,) the defocus
    change per Å of image position (defocus_slope) for f.local_defocus: the image is filtered at the defocus of
    nodes spaced so that the CTF phase changes by at most pi / 4 between neighbours at the highest frequency kept,
    and the filtered images blended linearly by each pixel's defocus. weight: an extra frequency weight (dose).
    f.weighting sirt_like: the ramp times Zeng's window for f.sirt_iterations (sirt_like_filter) at sirt_alpha_a
    (1/Å, at most 1 / thickness; default 1 / thickness), on the ramp's scale (1 at its floor)."""
    ft, (py, px) = bin_image(taper(img.float()), apix, apix_out)
    ny = ft.shape[0]
    nx = 2 * (ft.shape[1] - 1)
    ky, kx = freq_grid(ny, nx, py, px, ft.device)
    k = torch.sqrt(ky ** 2 + kx ** 2)
    w = torch.ones_like(k)
    if f.weighting not in ("ramp", "none", "sirt_like"):
        raise ValueError(f"weighting: ramp, none or sirt_like, not {f.weighting!r}")
    if f.weighting in ("ramp", "sirt_like"):
        a = math.radians(z_rot_deg)                  # image direction perpendicular to the tilt axis: Rz(ZRot) x
        kp = (kx * math.cos(a) + ky * math.sin(a)).abs()
        th = max(f.thickness_a, 1.0)
        kp = kp.clamp_min(1.0 / th)
        if f.weighting == "sirt_like":
            al = min(float(sirt_alpha_a), 1.0 / th) if sirt_alpha_a else 1.0 / th
            w = sirt_like_filter(kp, al, max(1, int(f.sirt_iterations))) * th
        else:
            w = kp * th                              # 1 at the floor
    nyq = 0.5 / max(py, px)
    hi = 1.0 / f.lowpass_a if f.lowpass_a > 0 else nyq
    lo = 0.8 * hi
    roll = torch.where(k <= lo, torch.ones_like(k), 0.5 * (1 + torch.cos(math.pi * ((k - lo) / (hi - lo)).clamp(0, 1))))
    w = w * roll
    if weight is not None:
        w = w * weight
    w[0, 0] = 0.0                                    # the mean is set by taper() (0): no constant offset
    if f.ctf == "none" or ctf is None or optics is None:
        return torch.fft.irfft2(ft * w, s=(ny, nx), norm="forward"), (py, px)
    if f.ctf not in ("flip", "deconv"):
        raise ValueError(f"ctf: none, flip or deconv, not {f.ctf!r}")

    def ctf_filter(ddf):
        c = ctf_image(ky, kx, ctf[0] + ddf, ctf[1] + ddf, ctf[2], optics)
        return torch.sign(c) if f.ctf == "flip" else deconv_filter(k, c, max(py, px), f.deconv_strength,
                                                                    f.deconv_falloff)
    if not f.local_defocus or slope is None or not np.any(slope):
        return torch.fft.irfft2(ft * w * ctf_filter(0.0), s=(ny, nx), norm="forward"), (py, px)
    ys = (torch.arange(ny, device=ft.device, dtype=torch.float32) - ny // 2) * py
    xs = (torch.arange(nx, device=ft.device, dtype=torch.float32) - nx // 2) * px
    d = float(slope[0]) * xs[None, :] + float(slope[1]) * ys[:, None]            # defocus offset of every pixel
    d0, d1 = float(d.min()), float(d.max())
    step = 1.0 / (4 * optics.wavelength * hi * hi)   # pi lambda step k^2 = pi / 4 at the highest frequency
    n = int(min(64, max(1, math.ceil((d1 - d0) / step))))
    if n == 1:
        return torch.fft.irfft2(ft * w * ctf_filter(0.5 * (d0 + d1)), s=(ny, nx), norm="forward"), (py, px)
    nodes = np.linspace(d0, d1, n + 1)
    h = nodes[1] - nodes[0]
    out = torch.zeros((ny, nx), device=ft.device)
    for dn in nodes:                                 # partition of unity: hat functions of the pixel's defocus
        b = (1 - (d - float(dn)).abs() / h).clamp_min(0)
        out += b * torch.fft.irfft2(ft * w * ctf_filter(float(dn)), s=(ny, nx), norm="forward")
    return out, (py, px)
```

</details>

[celeris/tomo_reconstruct.py lines 230-292 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_reconstruct.py#L230-L292)

The SIRT-like filter and its step from the slab thickness and the tilt range:

<details><summary><code>celeris.tomo_reconstruct.sirt_like_filter</code> · celeris/tomo_reconstruct.py:176 · 12 lines</summary>

```python
def sirt_like_filter(nu, alpha: float, k: int):
    """Zeng (2012)'s windowed ramp: one filtered back-projection with this filter along each projection line equals
    k Landweber (SIRT-type) iterations x <- x + alpha_L A^T (p - A x) from x = 0, where A^T A has the transfer
    c / |nu| and alpha = c alpha_L: H_k(nu) = |nu| [1 - (1 - alpha / |nu|)^k], the sum of the iterations' geometric
    series (Zeng's Eq. 5 with the 1 / r point response of A^T A; IMOD's tilt FakeSIRTiterations documents the same
    form). One iteration is a plain back-projection (H = alpha), many tend to the ramp. The series diverges where
    |nu| < alpha / 2 (|1 - alpha / |nu|| > 1): |nu| is floored at alpha (there 1 - alpha / |nu| = 0, H = alpha), so H
    is finite everywhere, rises with |nu| and never exceeds the ramp. The equivalence holds where A^T A is
    shift-invariant, 1 / |nu|: with a missing wedge only inside the measured region (Zeng names limited angles as
    outside the method), so approximately (tests/test_tomo_sirt.py: 2D Landweber; scripts/sirt_eval.py: 3D SIRT)."""
    nu = torch.as_tensor(nu).abs().clamp_min(alpha)
    return nu * (1.0 - (1.0 - alpha / nu) ** int(k))
```

</details>

[celeris/tomo_reconstruct.py lines 176-187 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_reconstruct.py#L176-L187)

<details><summary><code>celeris.tomo_reconstruct.sirt_alpha</code> · celeris/tomo_reconstruct.py:190 · 8 lines</summary>

```python
def sirt_alpha(thickness_a: float, cos_tilt: float = 1.0, range_rad: float = 1.0) -> float:
    """The window's alpha (1/Å) of one tilt for the usual SIRT normalisation (ASTRA, TomoPy: each ray's residual divided
    by its length through the slab, thickness / cos(tilt), each voxel's update by the number of tilts N): the
    normalised A^T A has the transfer cos(tilt) / (range x thickness x |k|) inside the measured region, range = N x the
    tilt step (radians), so alpha = cos(tilt) / (range x thickness); at most 1 / thickness (the ramp's floor converges
    in one iteration, and the window is stable down to that floor)."""
    t = max(float(thickness_a), 1.0)
    return min(1.0 / t, abs(float(cos_tilt)) / (max(float(range_rad), 1e-3) * t))
```

</details>

[celeris/tomo_reconstruct.py lines 190-197 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_reconstruct.py#L190-L197)

The defocus gradient of a tilted plane, from the tilt matrix and the hand, and the dose weights, normalised to mean 1
at every frequency:

<details><summary><code>celeris.tomo_reconstruct.defocus_slope</code> · celeris/tomo_reconstruct.py:145 · 7 lines</summary>

```python
def defocus_slope(A: np.ndarray, hand: float) -> np.ndarray:
    """Defocus change (Å per Å of image position, (T, 2) for x, y from the image centre) across tilt images of tilt
    matrices A (T, 3, 3): the specimen plane z = 0 seen at image position p has camera height
    z(p) = A[2, :2] A[:2, :2]^-1 p (p from the image centre: the CTF fits are of the image centre), and RELION's
    defocus there is the central defocus + hand x z (RELION 5's convention, Burt et al. 2024; rlnTomoHand)."""
    A = np.asarray(A, np.float64).reshape(-1, 3, 3)
    return float(hand) * np.einsum("ti,tij->tj", A[:, 2, :2], np.linalg.inv(A[:, :2, :2]))
```

</details>

[celeris/tomo_reconstruct.py lines 145-151 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_reconstruct.py#L145-L151)

<details><summary><code>celeris.tomo_reconstruct.dose_filter</code> · celeris/tomo_reconstruct.py:163 · 11 lines</summary>

```python
def dose_filter(k: torch.Tensor, exposure: np.ndarray, kv: float = 300.0) -> torch.Tensor:
    """Per-tilt frequency weights (T, *k.shape) exp(-N_t / 2 Ne(k)) for exposures N_t (e/Å^2, each tilt's pre-exposure as
    RELION and the particles; a dose common to all tilts cancels in the scaling), scaled so that they average 1 over the
    tilts at every frequency: high-exposure tilts weigh less where radiation damage has taken their signal, the
    overall spectrum of the tomogram stays as it was."""
    ne = critical_exposure(k, kv)
    e = np.asarray(exposure, np.float64)
    e = torch.as_tensor(e - e.min(), dtype=torch.float32, device=k.device).view(-1, *[1] * k.dim())
    # (relative: the same weights, without exp underflowing at high exposure; subtracted in float64 on the host)
    q = torch.exp(-e / (2 * ne[None]))
    return q / q.mean(0, keepdim=True).clamp_min(1e-12)
```

</details>

[celeris/tomo_reconstruct.py lines 163-173 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_reconstruct.py#L163-L173)

The back-projection itself: each slab of voxels projected into each tilt, sampled and summed.

<details><summary><code>celeris.tomo_reconstruct.backproject</code> · celeris/tomo_reconstruct.py:318 · 49 lines</summary>

```python
def backproject(images: list[torch.Tensor], pix: list[tuple[float, float]], A: np.ndarray, shifts_a: np.ndarray,
                shape: tuple[int, int, int], apix: float, device=None, offset_a=(0.0, 0.0, 0.0),
                log=None, warps=None) -> np.ndarray:
    """Sum over tilts of the (filtered) images sampled at every voxel's projection: (nz, ny, nx) float32 on the host,
    divided by the number of tilts. images[t] (h, w) of pix[t] = (py, px) Å; A (T, 3, 3) tilt matrices; shifts_a
    (T, 2) Å; voxel (iz, iy, ix) at X = ((ix - nx/2), (iy - ny/2), (iz - nz/2)) apix + offset_a (x, y, z) Å.
    warps: (maps, extent) of warp_maps: each tilt's image position moved by its warp, [A X]_xy + s + d([A X]_xy + s)."""
    dev = device or gpu.default()
    nz, ny, nx = shape
    T = len(images)
    out = np.zeros(shape, np.float32)
    xs = (torch.arange(nx, device=dev, dtype=torch.float32) - nx // 2) * apix + float(offset_a[0])
    ys = (torch.arange(ny, device=dev, dtype=torch.float32) - ny // 2) * apix + float(offset_a[1])
    Y, X = torch.meshgrid(ys, xs, indexing="ij")
    At = torch.as_tensor(np.asarray(A, np.float32), device=dev)
    st = torch.as_tensor(np.asarray(shifts_a, np.float32), device=dev)
    ims = [im.to(dev, torch.float32)[None, None] for im in images]
    per = ny * nx * 4 * 5                            # grid (2) + output + accumulator + temporaries per slice
    slab = max(1, min(nz, int(0.5 * gpu_free(dev) / per) if gpu.is_gpu(dev) else 16))
    for z0 in range(0, nz, slab):
        z1 = min(nz, z0 + slab)
        Z = ((torch.arange(z0, z1, device=dev, dtype=torch.float32) - nz // 2) * apix + float(offset_a[2]))
        acc = torch.zeros((z1 - z0, ny, nx), device=dev)
        for t in range(T):
            h, w = ims[t].shape[-2:]
            py, px = pix[t]
            a = At[t]
            qx = (a[0, 0] * X + a[0, 1] * Y + st[t, 0])[None] + a[0, 2] * Z[:, None, None]
            qy = (a[1, 0] * X + a[1, 1] * Y + st[t, 1])[None] + a[1, 2] * Z[:, None, None]
            if warps is not None and warps[0][t] is not None:
                hx, hy, ox, oy = warps[1]
                gq = torch.stack([(qx + ox) / hx, (qy + oy) / hy], -1).reshape(1, -1, nx, 2)
                d = torch.nn.functional.grid_sample(warps[0][t], gq, mode="bilinear", padding_mode="border",
                                                    align_corners=True).reshape(2, *qx.shape)
                qx, qy = qx + d[0], qy + d[1]
                del gq, d
            u = qx / px + w // 2
            v = qy / py + h // 2
            g = torch.stack([2 * u / (w - 1) - 1, 2 * v / (h - 1) - 1], -1).reshape(1, -1, nx, 2)
            acc += torch.nn.functional.grid_sample(ims[t], g, mode="bilinear", padding_mode="zeros",
                                                   align_corners=True).reshape(z1 - z0, ny, nx)
            del u, v, g, qx, qy
        out[z0:z1] = (acc / T).cpu().numpy()
        del acc
        if log is not None and nz > slab:
            from .multigpu import unit_progress
            if not unit_progress(log, z1 / nz, f"{nz} slices", "[tomo]"):
                log(f"[tomo] slices {z0}-{z1} of {nz}")
    return out
```

</details>

[celeris/tomo_reconstruct.py lines 318-366 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_reconstruct.py#L318-L366)

The gold test of a 3D blob:

<details><summary><code>celeris.goldmask.is_gold</code> · celeris/goldmask.py:323 · 5 lines</summary>

```python
def is_gold(z: float, r_half: float, rnd: float, diameter_a: float, con: float = float("nan")) -> bool:
    """A 3D blob is a gold bead: dark enough in the tilts it is seen in, of the bead's size, round, and taking away
    at least CONTRAST_MIN of the beam (where the images have an intensity scale)."""
    return bool(z >= BEAD_Z and SIZE_RANGE[0] * diameter_a <= r_half <= SIZE_RANGE[1] * diameter_a
                and rnd >= BEAD_ROUND and not con < CONTRAST_MIN)
```

</details>

[celeris/goldmask.py lines 323-327 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/goldmask.py#L323-L327)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `apix` | 10.0 | Voxel size (Å). Tomograms for looking and picking are binned; memory grows as the cube of 1 / voxel. |
| `thickness_a` | 3000 | Slab thickness (Å), centred on the alignment's centre (the landmarks' mean height). Thicker than the ice wastes memory; thinner cuts the specimen off. Also the ramp's floor $1/D$. |
| `size_a` | (empty) | Extent (Å) in $x$ and $y$; empty: the tilt images' field of view. |
| `field` | axis | With `size_a` empty: axis lays the tilt images' extents out in the tomogram's frame, in which the tilt axis runs along $y$ (width and height are swapped when the axis lies nearer the images' $x$); image takes the images' $x$ and $y$ as they are (jobs made before the setting). |
| `z_offset_a` | 0 | Moves the slab's centre in $z$ (Å). |
| `halves` | on | Also the even and odd half tomograms, for denoising and a quality check. |
| `half_split` | frames | frames: halves from the even and odd frame sums; tilts: from the even and odd tilts in angle order. Tilt halves have the same missing wedge but share signal only at low resolution, roughly below 1 / (thickness × twice the tilt step); beyond it they hold different planes, not one signal with independent noise. |
| `ctf` | none | none, flip (phase flip at each tilt's local defocus) or deconv (Wiener-type deconvolution, more contrast for looking and picking). Particles are not averaged from these tomograms, so this changes what is seen and what [Pick in tomograms: template matching, spheres, filaments and a learned picker](tomopick) matches against. |
| `deconv_strength` | 1.0 | Deconv: the low-resolution SNR assumed, $10^{3s}$. Higher: more low-resolution contrast. |
| `deconv_falloff` | 1.0 | Deconv: how fast the assumed SNR falls with resolution. Higher: smoother. |
| `lowpass_a` | 0 | An extra low-pass (Å) on top of the roll-off to Nyquist; 0: none. |
| `weighting` | sirt_like | sirt_like (the filter of `sirt_iterations` SIRT iterations: more contrast, less noise), ramp (weighted back-projection) or none (simple back-projection). On 12 public series with annotated ribosomes, the best F1 of template matching, the pretrained picker and blob picking was higher with sirt_like (30 iterations) than with the ramp on 31 of 36 series and pickers, the other 5 lower by at most 0.037 (below). |
| `sirt_iterations` | 30 | sirt_like: the iterations the filter stands for; more come closer to the ramp. 30 is the middle of the range the deposited tomograms of the same series matched (20 to 100). |
| `dtype` | float16 | Tomograms on disk: float16 (half the space) or float32. |
| `exclude_series` | (none) | Whole series left out, by name or pattern (`TS_046`, `NAV_*`); passed on as not aligned. |
| `gpus` | auto | auto: one free GPU; "all", "any:n" or a list share the series among GPUs, one series at a time on each. |
| `erase_gold` | off | Gold beads erased before back-projection: off, auto (where the alignment's gold check passes) or on. |
| `gold_nm` | 10.0 | Gold bead diameter (nm). |

`erase_gold` is off by default because no gain was measured downstream. On three series of EMPIAR-10164, template
matching scored RELION's particles the same with and without erasure (median ratio 0.997 to 1.000) and picked nothing
within a bead diameter of a bead either way, and the job took 1.8 times as long with half tomograms.

## Reading the results

- **The tomogram figure** shows central slices. Dense matter is dark in a tomogram of untreated micrographs
  ([[Pick in tomograms: template matching, spheres, filaments and a learned picker|tomopick]]'s `invert` assumes so). Objects look elongated along $z$: that is the missing wedge, not a fault.
- **`half_cc_20_60`**: the correlation of the even and odd half tomograms between 60 and 20 Å. Shot noise is
  independent between them, so it measures the signal at those scales. Use it to compare alignments or settings of
  the same series; its absolute value depends on the specimen and the ice. On EMPIAR-10164 TS_01 at 10 Å voxels, the
  dose weighting raised the half tomograms' correlation between 25 and 20 Å from 0.125 to 0.145.
- **Gold** (summary `gold`: series erased, beads, disks; the *gold* switch of the *Tilt series* view draws the disks).
  On the five tutorial series of EMPIAR-10164, the 180 beads [[Align tilt series: the geometry of every tilt|tomoalign]] tracked were marked in 99.9 % of their 7,290
  positions; on the gold-free lamellae of EMPIAR-10988 and EMPIAR-11983 nothing was marked. `half_cc_20_60` is lower
  on erased half tomograms (0.256 against 0.357 on three EMPIAR-10164 series), because the beads and their streaks are
  the same in both halves and the noise filling the disks is not: compare it only between jobs with the same
  `erase_gold`.
- **Local defocus.** On one simulated 60° tilt 768 Å wide, filtering at each strip's defocus raised the correlation
  with the truth beyond 8 Å from 0.74 to 0.86 (0.40 with the wrong hand). On EMPIAR-10164 TS_01 at 5 and 10 Å voxels
  the gain is under 0.002: its high tilts carry little high-resolution signal. It matters for fine-voxel tomograms of
  thin specimens.

## Pitfalls

- **A slab off centre or too thick.** A side view with an empty band at one end means the slab is too thick or off
  centre: change `thickness_a` or `z_offset_a`.
- **Streaks from the edges** come from tilts whose field of view ends inside the volume; they are worst at the corners
  of the tomogram and are not a reconstruction error.
- **Comparing half-tomogram correlations across settings** that change the halves (`erase_gold`, `half_split`) is
  meaningless: compare like with like.
- **Expecting a better average from a better-looking tomogram.** `weighting`, `ctf` and `erase_gold` change the
  tomogram, not the subtomogram averages, which [[Extract tilt stacks: particles as stacks of 2D images|tomoextract]] computes from the tilt images.
- **Thresholds that depend on the weighting.** Template-matching scores differ between ramp and sirt_like tomograms;
  [[Pick in tomograms: template matching, spheres, filaments and a learned picker|tomopick]]'s automatic cut-off on a sirt_like tomogram therefore comes from a search on a phase-randomised copy.

## References

1. Radermacher M (1988) Three-Dimensional reconstruction of single particles from random and nonrandom tilt series. *Journal of Electron Microscopy Technique* 9:359-394. [doi:10.1002/jemt.1060090405](https://doi.org/10.1002/jemt.1060090405)
2. Zeng GL (2012) A filtered backprojection algorithm with characteristics of the iterative Landweber algorithm. *Medical Physics* 39:603-607. [doi:10.1118/1.3673956](https://doi.org/10.1118/1.3673956)
3. Grant T, Grigorieff N (2015) Measuring the optimal exposure for single particle cryo-EM using a 2.6 Å reconstruction of rotavirus VP6. *eLife* 4:e06980. [doi:10.7554/eLife.06980](https://doi.org/10.7554/eLife.06980)
4. Xiong Q, Morphew MK, Schwartz CL, Hoenger AH, Mastronarde DN (2009) CTF determination and correction for low dose tomographic tilt series. *Journal of Structural Biology* 168:378-387. [doi:10.1016/j.jsb.2009.08.016](https://doi.org/10.1016/j.jsb.2009.08.016)
5. Tegunov D, Cramer P (2019) Real-time cryo-electron microscopy data preprocessing with Warp. *Nature Methods* 16:1146-1152. [doi:10.1038/s41592-019-0580-y](https://doi.org/10.1038/s41592-019-0580-y)
6. Liu YT, Zhang H, Wang H, Tao CL, Bi GQ, Zhou ZH (2022) Isotropic reconstruction for electron tomography with deep learning. *Nature Communications* 13:6482. [doi:10.1038/s41467-022-33957-8](https://doi.org/10.1038/s41467-022-33957-8)
7. Burt A, Toader B, Warshamanage R, von Kügelgen A, Pyle E, Zivanov J, Kimanius D, Bharat TAM, Scheres SHW (2024) An image processing pipeline for electron cryo-tomography in RELION-5. *FEBS Open Bio* 14:1788-1804. [doi:10.1002/2211-5463.13873](https://doi.org/10.1002/2211-5463.13873)
