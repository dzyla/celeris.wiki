# Align tilt series: the geometry of every tilt

## In plain words

To see a piece of a cell in three dimensions, the microscope photographs it many times while tilting it. The sample
never turns perfectly: it shifts, drifts and sometimes jumps. Before the pictures can be combined, the program must
know exactly how each was taken.

Imagine walking around a sculpture and taking photographs. If you find the same few spots on the sculpture in all of
them, you can work out where you stood each time. Here the spots are tiny gold beads in the sample or, if there are
none, small patches of its texture. Small errors matter, because they blur everything that follows.

## The problem

*Align tilt series* (TomoAlign) finds, for every image of a tilt series, how a point of the specimen maps onto it: the
direction of the tilt axis, the tilt angle and the image shift. It follows gold beads, or patches of image texture
where there is no gold, through the series and solves their 3D positions together with the geometry. The result is
written in RELION 5's convention (Burt et al. 2024), so that RELION reads it as it is. Like every tomography job,
TomoAlign is marked experimental in the dashboard.

A tilt series is a set of projections of one specimen, recorded while the stage turns from about -60° to +60°. The
stage does not turn about a perfect axis, the specimen drifts between exposures, and the stage can jump by hundreds or
thousands of Å when it tilts. Before a tomogram can be computed ([[Reconstruct tomograms: weighted back-projection|tomoreconstruct]]), every image has to be placed in
one common frame. What can be measured is where recognisable features appear in each image; what is wanted is the one
geometry that explains all those positions at once. An error of a few Å per tilt blurs every later step: picking,
subtomogram averaging and the resolution of the final map.

## The idea in simple terms

Think of photographing a sculpture while walking around it. If you mark a few distinctive spots on the sculpture and
find them in every photograph, the positions of those spots tell you, for each photograph, where the camera stood and
how it was turned. Each spot is seen many times, so its 3D position and the camera positions can be solved together,
and a spot misplaced in one photograph is outvoted by the others. In a tilt series the spots are gold beads or small
patches of texture, the photographs are the tilt images, and the joint solution is called a **bundle adjustment**.

Two things make tomography harder than this picture. Some motions cannot be measured at all: moving the whole volume,
or turning it slightly about the tilt axis, moves every spot consistently, so the data cannot distinguish them from
the true geometry. And without gold, the texture patches are not rigid points: in a thick specimen a patch seen at
-50° and at +50° is not the same piece of material. The sections below deal with both.

## The model

A landmark at 3D position $P_m$ (Å, from the tomogram's centre) is seen in tilt $t$ at the image position

$$u_{mt} = \left[ R_z(\psi_t)\, R_y(\theta_t)\, P_m \right]_{xy} + s_t$$

with $\psi_t$ the tilt-axis angle (degrees; the axis runs along $R_z(\psi_t)\, e_y = (-\sin\psi_t, \cos\psi_t)$ in the
image, so $\psi_t$ = 0 puts it along the image $y$ axis), $\theta_t$ the tilt angle, $s_t$ the tilt's shift
(Å from the image centre, the pixel of index $n/2$ rounded down, as in RELION 5; an odd-sized image is
moved half a pixel when it is binned so that this holds) and $[\cdot]_{xy}$ the first two coordinates. This is RELION 5's geometry,
$x = [R_z(\mathrm{ZRot})\, R_y(\mathrm{YTilt})\, R_x(\mathrm{XTilt})\, X]_{xy} + \mathrm{shift}$, with XTilt = 0.
Figure 1 (left) shows the beam directions of such a series.

With the angles fixed, $u$ is linear in the unknowns $(P_m, s_t)$, and the bundle adjustment is a weighted linear
least-squares problem, nested inside a one-dimensional search for the tilt-axis angle $\psi$:

$$\min_{P, s} \sum_{m,t} w_{mt} \left| A_t^{xy} P_m + s_t - u_{mt} \right|^2$$

$A_t^{xy}$ is the top two rows of $R_z(\psi) R_y(\theta_t)$. The weights are Huber weights,
$w = \min(1, 1.5\,\sigma / r)$, from the residual distance $r$ and its robust spread $\sigma$ (1.4826 times the median
residual); observations beyond $4\sigma$ are dropped.

**The gauge.** A 3D shift $d$ of the whole volume changes every shift by $-A_t^{xy} d$ and leaves every residual
unchanged; a common offset of all tilt angles is a rotation of the volume. These undetermined directions are fixed by
convention: the landmarks' mean height is the tomogram's centre ($z = 0$), and the shift of the tilt nearest 0° is
zero. Two alignments of the same series can only be compared after this gauge is taken out.

**Per-tilt angles.** A real stage turns the image slightly as it tilts. After the global solution, each tilt gets its
own corrections $\delta\psi_t$ and $\delta\theta_t$ by Gauss-Newton steps with the landmarks fixed and a Gaussian prior
of $\sigma_0$ = 0.25° on both:

$$\min \sum_{m,t} \frac{w_{mt}}{\hat{\sigma}^2} \left| u^{model}_{mt}(\delta\psi_t, \delta\theta_t) - u_{mt} \right|^2 + \sum_t \frac{\delta\psi_t^2 + \delta\theta_t^2}{\sigma_0^2}$$

$\hat{\sigma}$ is the observations' own scatter. The $\delta\theta_t$ are kept at zero mean, and the mean of the
$\delta\psi_t$ goes into $\psi$. Tilts with fewer than 6 landmarks keep the global angles.

**Coarse shifts.** Before any landmark can be followed, the large stage jumps are found by correlating each tilt with
its neighbours in angle, after stretching it perpendicular to the tilt axis so that points at height 0 coincide:

$$S = R_z(\psi)\, \mathrm{diag}\left(\frac{\cos\theta_{to}}{\cos\theta_{from}},\ 1\right) R_z(-\psi)$$

The correlation is normalised over the area the two images share at each shift (masked registration, Padfield 2012).

## A worked example

Take a series from -60° to +60° in 3° steps (41 tilts), aligned at 8 Å per pixel with 60 landmarks.

- **Why stretch.** A feature at height 0, 2000 Å from the tilt axis, appears 2000 cos 57° = 1089 Å from the axis at 57°
  and 2000 cos 60° = 1000 Å at 60°: 89 Å, or 11 pixels, apart in two neighbouring images. Without the stretch a
  correlation of the two images would be smeared by that amount at the edges of the field.
- **How well the bundle is determined.** The unknowns are 2 shifts per tilt, 3 coordinates per landmark and the axis:
  $2 \cdot 41 + 3 \cdot 60 + 1$ = 263. A landmark seen in every tilt gives $2 \cdot 41$ = 82 numbers, so 60 such
  landmarks give 4,920 observations, about 19 per unknown. The job fails a series with fewer than 1.5 observations per
  unknown, or with more than a quarter of its tilts seen by fewer than 3 landmarks: a small residual means nothing when
  the geometry is fitted exactly by too few points.
- **What the gauge hides.** Moving the volume 100 Å up ($d$ = (0, 0, 100) Å) shifts the 60° image by
  $-100 \sin 60°$ = -87 Å across the tilt axis (along $x$ for $\psi$ = 0) and the 0° image not at all. Two alignments that differ in exactly this way are the
  same alignment.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/tomo-missing-wedge.png"><img src="figures/tomo-missing-wedge.light.png" alt="Figure 1" width="100%"></picture>

*Figure 1.* Left: the beam directions of a single-axis tilt series at five of its tilts, seen along the tilt axis, and the central sections in Fourier space that the 41 tilts from −60° to +60° sample. Right: an object constant along the tilt axis, and its weighted back-projection from those 41 tilts (computed with `celeris.tomo_reconstruct.project_volume` and `reconstruct`). The alignment's job is to make every tilt's projection consistent with this geometry.


## The algorithm

For each series (tilts beyond `max_tilt_deg` and those in `exclude` left out):

1. **Tilt axis from the images** (`axis_search`). The tilt nearest 0° is correlated with up to 8 tilts between 15° and
   48°, each stretched for a candidate axis, at 24 Å per pixel, on a 2° grid over the half circle refined to 0.1°. When
   the nominal axis is more than `psi_range_deg` off and clearly worse, the alignment starts from the axis found. Of
   $\psi$ and $\psi$ + 180°, the defocus gradients measured by [[Tilt motion correction and CTF: from tilt movies to tilt images|tomo-preprocess]] choose the one that agrees with the
   hand.
2. **Gold or not** (`find_beads`). On the tilt nearest 0°, gold is accepted when at least 6 dark blobs of the bead
   diameter stand out (robust z above 8) and look alike (median correlation with their mean of at least 0.8).
   Otherwise the series is aligned as one without fiducials, with a warning. On the RELION 5 tutorial data
   (EMPIAR-10164) TS_01 has 59 such blobs agreeing at 0.96; the *S. pombe* lamellae of EMPIAR-10988 have 4 at 0.64.
3. **Coarse shifts.** Every tilt is binned to `apix` and band-passed, then correlated with the next 4 tilts in angle
   by the stretched, masked correlation, weighted by the square root of the shared area. A peak is a link when it
   stands at least 8 robust standard deviations above the map, or at least 5 when a triangle of links closes on it.
   The tilts are placed outwards from the tilt nearest 0° and the shifts solved by weighted least squares over every
   agreeing link; a tilt without a link is reported as *unlinked*.
4. **Seed landmarks** on the tilt nearest 0°. Beads: a Laplacian-of-Gaussian filter at the bead size, minima at least
   a diameter apart, refined against their mean image. Patches (`tracker` contours): one per cell of a grid of about
   1.5 × `n_landmarks` cells, at the cell's highest corner score (Shi and Tomasi 1994), the smaller eigenvalue of the
   structure tensor. It is high where the image varies in two directions and low along an edge, where a match would
   slide.
5. **Track** outwards on both sides. Each landmark's position is predicted from the model fitted so far and searched
   within `search_a` by normalised cross-correlation: beads against the mean bead, patches against their own latest
   patch stretched to this tilt. Matches below `min_ncc` are not observations. A patch must also match back to within
   1.5 pixels of where it started, and is given up after 2 tilts in a row without a match. Where fewer than three
   quarters of `n_landmarks` patches are still followed, new ones are seeded in the empty cells. Each followed patch is
   cut into pieces of `contour_len` tilts overlapping by `contour_overlap`, each piece a landmark of its own: in a thick
   specimen a patch is not one rigid point over a hundred degrees of tilt. Gold beads found on a grid
   (`bead_seeds_nm`) are followed too, each as one whole landmark.
6. **Bundle adjustment** of $\psi$, shifts and points, outliers dropped; then again with the per-tilt angles.
7. **Measure again** (beads): every landmark is re-measured at the model's prediction in a smaller window and the
   bundle adjusted again. A narrower search that loses most landmarks is not taken.
8. **Landmark halves** (patches): the followed patches are split at random into two halves, each adjusted alone, and
   the two solutions' shifts compared after the gauge. Their rms distance is about twice the alignment's own error
   where the landmarks determine it; above 6 Å the job warns.
9. **Quality checks**, as in the worked example. Tilts without landmarks get their coarse shift plus the correction
   of their neighbours.
10. **Projection matching** when there are too few patches (or with `patch_method` projection): each tilt's shift
    against the reprojection of the tomogram made without it, low tilts first, at 32 Å then 16 Å.
11. Optional, both off by default: a **local warp** per tilt (`warp_grid`, below) and **reprojection rounds**
    (`reproject_rounds`): each tilt's shift measured patch by patch at 16 Å against the reprojection of the tomogram
    made without it.
12. **Jumps.** The views of the $z = 0$ plane of consecutive tilts are cross-correlated; a tilt out of line with its
    two neighbours by more than 50 Å is reported.
13. **Tilts that do not follow** (`reject_tilts` auto). A tilt is left out and the series aligned again, for at most
    3 rounds, when it is unlinked in step 3, when it shows less than `reject_coverage` of the area a reference tilt
    shows (of the 5 tilts nearest 0°, the one whose field the others share most), or when its jump exceeds
    `reject_jump_a` and is the largest among it and its two neighbours. When more than `reject_max_share` of the tilts
    would be left out, the series is reported as not aligned. Each tilt left out is listed with its reason in the run
    log, the summary and the *Tilt series* page. When leaving tilts out only moves the large jumps elsewhere, the round
    with the smallest largest jump is kept.

**Local warp** (`warp_grid` 2 or 3; -1 chooses by held-out patches). Each tilt gets a smooth image displacement, a
natural cubic spline through $n \times n$ control values $c_{tj}$ over the image, solved together with the landmarks:

$$u_{mt} = \left[ A_t P_m \right]_{xy} + s_t + \sum_j w_j(u_{mt})\, c_{tj}$$

The model stays linear in $(P, s, c)$; a Gaussian prior of 15 Å on every control value keeps a smooth deformation of
the whole volume out of the warp. Reconstruct tomograms and Extract tilt stacks apply the warp. It is off by default:
on EMPIAR-10988 TS_026 and TS_027, ribosome subtomogram averages agreed equally well with and without a 2 × 2 warp.

## Engines and the referee

The route above is one **engine**. With `engine` auto the job runs several and keeps the one a **referee** scores
best; every engine's scores are in the job's summary and on the page (*Alignment engines*). A residual cannot be the
referee: each engine minimises its own residual, and a poorly determined alignment can have a small one. On the thick
lamella EMPIAR-10988 TS_027, tracked patches had a residual of 1.0 Å yet lay 20 Å from IMOD's alignment (Mastronarde
and Held 2017), whose subtomogram average was clearly better.

The referee uses three measures.

**(a) Feature hold-out.** Compact dense features of the alignment's own tomogram (local maxima of the 60 to 300 Å band
energy at 20 Å, inside the specimen slab, at least half a box apart) are each reconstructed in a box of 32 voxels at
10 Å from every tilt but $k$, masked by a sphere, and projected into tilt $k$:

$$\hat{I}_{nk} = \mathcal{P}_k \left( S \cdot \sum_{t \neq k} \mathcal{B}_t\, W I_t \right)$$

with $W$ the ramp filter, $\mathcal{B}_t$ back-projection into the box, $S$ the sphere and $\mathcal{P}_k$ the
projection along tilt $k$'s beam. $\hat{I}_{nk}$ is correlated with tilt $k$'s image at the feature; the score is the
mean over features and tilts in the 80 to 40 Å band. Why compact features: a tilt image is a central section in Fourier
space, and an object of thickness $D$ couples sections within about $1/(Dk)$ radians. For a lamella of 1600 Å at 40 Å
that is 1.4°, so a reconstruction of the whole slab predicts tilt $k$ from its immediate neighbours and cannot see an
error the neighbours share. A feature of 256 Å couples sections within about 9°, and its reconstruction from the other
tilts is sharp only where they agree on one 3D position.

**(b) Landmark halves** (step 8), for engines with landmarks.

**(c) Common line.** With parallel projections about one axis, every image row along the axis integrates the same
plane of the specimen in every tilt (the epipolar consistency of Aichert et al. 2015). The profile along the axis of
each aligned image, summed across it over the specimen's extent, is compared with the mean of the others in three
strips. It checks the shifts along the axis and the axis angle without a reconstruction; it cannot see shifts across
the axis.

The highest (a), scored on features none of the engines aligned by, wins. The engines:

| Engine | What it does |
|---|---|
| gold | Beads tracked against their mean image, bundle adjustment (the route above with fiducials). |
| contours | Texture patches followed from tilt to tilt, cut into pieces, bundle adjustment. |
| xcorr | The coarse alignment alone: neighbouring tilts cross-correlated after stretching, chained from 0° outwards (the idea of IMOD's cumulative correlation, Mastronarde and Held 2017); a second start for sharpness. |
| grouped | The landmarks adjusted again by a robust bundle in the manner of IMOD's tiltalign: Tukey weights, rotation, tilt offset, magnification, stretch and skew solved at nodes every few views and interpolated between them, then local alignments on a 3 × 3 grid. The grouping (15, 8 or 4 views, one value, or rigid) is chosen by (a) on every second feature. |
| features | Compact features measured in every tilt as in (a), against the reconstruction of the other tilts, and bundle-adjusted as landmarks of known depth; repeated from the new geometry (at most 4 rounds). |
| sharpness | Each tilt moved by its offset in (a), measured against the reconstruction of the other tilts with those within 8° left out, round after round while (a) on the other half of the features rises; then per-tilt angles the same way. The criterion follows the entropy-focus idea of Atkinson et al. (1997) for motion correction in MRI. |
| bundle | The landmarks adjusted with a per-tilt linear image term (magnification, skew, rotation) and a deformation smooth over the image and the accumulated dose; the regularisation is chosen from six settings by held-out landmarks. |
| reproject | contours, then rounds of patch-wise matching against whole-slab reprojections, the number of rounds chosen by (a). |
| projection | Each tilt against the reprojection of the tomogram without it. |
| input | The input series' own alignment (an imported one, or Tilt alignment polishing's particle-refined shifts and warp). |
| progressive | Projection matching after AreTomo (Zheng et al. 2022): from the coarse shifts, two passes of leave-one-out matching at 16 Å; the specimen's thickness estimated from that tomogram (or `specimen_thickness_a`); then passes outwards from 0° in which each tilt is matched against the reprojection of the already placed tilts within 20.5° of it (at most 10), back-projected into the specimen slab; passes repeat as `prog_control` says (aretomo: the first pass kept, stop under 2 pixels, a pass whose largest move grew undone; settle: until the largest move is under half a pixel, at most 10), and with `prog_reslab` the slab is measured again after the first pass. Tilt axis from the landmarks, nominal tilt angles. The slab volumes are built a few planes at a time when they do not fit in the GPU's free memory (the same result); if it still runs out of memory, the job warns that the engine was skipped. |
| classic | The single route that `fiducial_nm` and `patch_method` choose, without engines or referee. |

`engine` auto runs gold (when beads are found), contours, xcorr, grouped, features, sharpness, bundle and input, and
on a series without gold beads also progressive (`auto_progressive`); `auto_engines` narrows the list. With `engine`
progressive its alignment is the result. Progressive never runs on a series with gold beads, whichever engines are
asked for (`bead_gate`): the auto engines run instead. Whether a series has beads is decided once per job by the bead
check at `fiducial_nm` (at `bead_seeds_nm` when `fiducial_nm` is 0) on the three tilts nearest 0°: beads on two of them
make the series gold, and it stays gold when tilts are left out and it is aligned again. One blank or noisy image near
0° therefore neither hides beads nor makes them; if two of the three images are blank, very noisy or show no beads in
their field, a gold series is taken as bead-free. Jobs made before these settings (settings version 3 and earlier)
keep auto without progressive, `prog_control` settle and `prog_reslab` off.

**Measured on gold-free lamellae.** On the 47 FIB-milled *E. coli* lamella series of EMPIAR-11983 (Powell et al. 2025)
at 5.47 Å per pixel, each series was aligned on one fold of stripes across the tilt axis and scored by the feature
hold-out (a) on the other fold. AreTomo2 (Zheng et al. 2022), given each lamella's thickness, scored above the engines
of auto on 43 of 47 series (median 0.0485 against 0.0424; Wilcoxon signed-rank p $2 \cdot 10^{-7}$). The progressive
engine and AreTomo2 were not distinguishable: median 0.0494 against 0.0485, better on 24 of 47 series (p 0.42). On such
series auto without progressive was not the best choice the job offered.

**Progressive as a candidate of auto.** On EMPIAR-10988 TS_027, a lamella about 160 nm thick, 617 ribosomes were
refined at bin 2 from template-matching picks made once in the tomogram of the deposited IMOD alignment and placed in
each alignment's frame. With progressive among the candidates the referee chose it, and the average reached 23.1 Å
(band-mean FSC 60–20 Å 0.50), against 22.3 Å (0.55) with IMOD's alignment and 30.8 Å (0.20) without progressive. On the
thinner TS_026 the referee kept sharpness (21.6 Å, 0.39; IMOD 28.1 Å, 0.26); progressive as the only choice there gave
28.1 Å (0.28). On the 47 EMPIAR-11983 series, auto with the candidate scored above auto without it on 28 series and
below on 3 (median 0.0454 against 0.0430, Wilcoxon p $1 \cdot 10^{-5}$), and on none lower on both folds by more than
two standard errors. The gold series of the RELION tutorial (TS_01, TS_03) do not run it and keep their alignment. The
cost is time: 2.9 and 3.5 times as long on TS_026 and TS_027 (58 against 170 s, 70 against 242 s; medians of three runs
on one idle RTX PRO 6000 Blackwell).

**Speed and reproducibility of progressive.** Each tilt is matched against tilts already placed, so an error in one
match is passed on to the tilts after it. The matches' correlation peaks are broad (a standard deviation of about 6
pixels across the tilt axis and 10 along it) and tilted; their sub-pixel position is taken from a quadratic in both
directions fitted to the 3 x 3 pixels around the maximum. A parabola through the maximum's row and column instead is
biased by up to 0.15 pixel and jumps by 0.1–0.3 pixel when the maximum moves to another row or column; with it, a start
moved by 0.01 pixel changed the final shifts of an EMPIAR-13735 series by up to 1.1 Å, and the last pass still
moved tilts by 0.3–2.0 pixels (median 0.85 over 14 series). With the quadratic the same perturbation moves them by
0.0045 Å, and the last pass moves tilts by 0.05–0.34 pixel on 13 of the 14 series. The slab back-projections and
reprojections run as fused GPU kernels; on the 14 series (RTX 4500 Ada, 5.4 Å per pixel) TomoAlign took 2,929 s
instead of 17,146 s, the referee chose the same engines on all 14, and the alignments of 12 series agreed within
0.009 Å. On the remaining series progressive's passes do not settle (largest move of the last pass 0.6 and 2.4 pixels)
and the two alignments differ by up to 6 Å; such a last-pass move is a sign that the alignment of that series is not
reproducible to better than a few Å.

**Particles** (`picks`, a Pick in tomograms job on a tomogram of the same tilts): the referee measures (a) at half of
the particles, placed in each engine's frame, and the other half move the features and sharpness engines. On
EMPIAR-10988 TS_027 (635 ribosome picks, 14 alignments refined from the same start), the rank correlation of (a) with
the subtomogram averages' FSC was 0.90 when (a) was measured at the ribosomes and 0.08 at automatically found features:
the densest objects of a lamella are not its ribosomes.

A limitation of the referee: the features of the engines that align by features are left out of its scoring, but the
landmarks of gold, contours, grouped and bundle are 2D patches, not 3D positions, and are not; where the referee's
features coincide with tracked patches, those engines are scored partly on their own data.

## In the code

The corner score that seeds the patches:

<details><summary><code>celeris.tomo_align.corner_score</code> · celeris/tomo_align.py:1127 · 8 lines</summary>

```python
def corner_score(img: torch.Tensor, patch: int) -> torch.Tensor:
    """Smaller eigenvalue of the structure tensor averaged over half a patch (Shi & Tomasi): high where the image
    varies in two directions, low on edges (along which a match slides) and in flat areas."""
    gy, gx = torch.gradient(img)
    k = max(3, (patch // 2) | 1)
    pool = lambda x: Fn.avg_pool2d(x[None, None], k, stride=1, padding=k // 2, count_include_pad=False)[0, 0]
    jxx, jyy, jxy = pool(gx * gx), pool(gy * gy), pool(gx * gy)
    return (jxx + jyy) / 2 - torch.sqrt(((jxx - jyy) / 2) ** 2 + jxy ** 2)
```

</details>

[celeris/tomo_align.py lines 1127-1134 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_align.py#L1127-L1134)

The masked correlation of a pair of tilts, scored over the area they share, and the coarse link graph built from it:
`stretch_matrix` maps the later tilt onto the earlier one, and a link reads $s_j = M (s_i + \tau)$.

<details><summary><code>celeris.tomo_align.masked_ncc</code> · celeris/tomo_align.py:183 · 18 lines</summary>

```python
def masked_ncc(a: torch.Tensor, ma: torch.Tensor, b: torch.Tensor, mb: torch.Tensor, min_overlap: float):
    """Normalised cross-correlation of b against a over their common masked area for every shift (Padfield 2012;
    zero-padded, so no wrap-around): maps (2h, 2w), fftshifted (shift 0 at the centre), of the NCC and of the overlap
    as a share of a's mask, both 0 where the overlap is below min_overlap. Peak at +t when b(x) = a(x - t)."""
    h, w = a.shape
    H, W = 2 * h, 2 * w
    F = lambda x: torch.fft.rfft2(x, s=(H, W))
    C = lambda A, B: torch.fft.fftshift(torch.fft.irfft2(A.conj() * B, s=(H, W)))
    fa, fma, fb, fmb = F(a * ma), F(ma), F(b * mb), F(mb)
    ov = C(fma, fmb)
    sa, sb = C(fma, fb), C(fa, fmb)
    o = ov.clamp_min(1.0)
    num = C(fa, fb) - sa * sb / o
    va = (C(F(a * a * ma), fmb) - sb * sb / o).clamp_min(1e-6)
    vb = (C(fma, F(b * b * mb)) - sa * sa / o).clamp_min(1e-6)
    r = num / (torch.sqrt(va) * torch.sqrt(vb))
    keep = ov >= min_overlap * float(ma.sum())
    return torch.where(keep, r, torch.zeros_like(r)), torch.where(keep, ov / float(ma.sum()), torch.zeros_like(ov))
```

</details>

[celeris/tomo_align.py lines 183-200 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_align.py#L183-L200)

<details><summary><code>celeris.tomo_align.coarse_shifts</code> · celeris/tomo_align.py:217 · 141 lines</summary>

```python
def coarse_shifts(images: list[torch.Tensor], tilt_deg: np.ndarray, psi_deg: float, apix: float,
                  masks: list[torch.Tensor] | None = None, info: dict | None = None, k_next: int = COARSE_K,
                  min_z: float = COARSE_MIN_Z) -> np.ndarray:
    """Shifts (T, 2) Å of each tilt relative to the tilt nearest 0 deg, from links between tilts near in angle (the
    higher tilt stretched by cos(theta_i) / cos(theta_j) onto the lower one: points at height 0 coincide): masked NCC
    over the whole overlap, k_next tilts on either side. Placed from 0 deg outwards, each tilt where most of its links
    to tilts placed before it agree (weighted by their z), then every agreeing link adjusted together (least squares).
    A link: a peak of z >= min_z, or of z >= COARSE_WEAK_Z that a triangle of links closes on. A tilt with no link to
    the tilts placed before it is unlinked: its shift is its neighbour's, and info["unlinked"] lists it.
    info (optional dict) receives unlinked, anchor, links (i, j, z, residual Å, used, tau) and per-tilt best z."""
    T = len(images)
    tilt_deg = np.asarray(tilt_deg, np.float64)
    order = np.argsort(tilt_deg, kind="stable")
    i0 = int(order[np.argmin(np.abs(tilt_deg[order]))])
    pos = int(np.flatnonzero(order == i0)[0])
    h, w = images[0].shape
    dev = images[0].device
    masks = masks if masks is not None else [None] * T
    win = soft_window(h, w, 0.05, dev)
    ys = (torch.arange(h, device=dev, dtype=torch.float32) - h // 2) * apix
    xs = (torch.arange(w, device=dev, dtype=torch.float32) - w // 2) * apix
    Y, X = torch.meshgrid(ys, xs, indexing="ij")
    mk = [win if m is None else win * m for m in masks]
    links = {}                                         # (i, j): (M_ij, tau, ncc, z) with s_j = M_ij (s_i + tau)
    for k in range(T):
        i = int(order[k])
        for d in range(1, k_next + 1):
            if k + d >= T:
                break
            j = int(order[k + d])
            M = stretch_matrix(psi_deg, tilt_deg[i], tilt_deg[j])
            q = torch.stack([M[0, 0] * X + M[0, 1] * Y, M[1, 0] * X + M[1, 1] * Y], -1)
            b, mb = _sample(images[j], q, apix), _sample(mk[j], q, apix)
            tau, v, z = _pair_link(images[i], mk[i], b, mb, apix, COARSE_MIN_OVERLAP)
            links[(i, j)] = (M, tau, v, z)
    tol = max(COARSE_TOL_A, 10 * apix)

    def edge(a, b):
        """(M, c) of the link a -> b in either direction: s_b = M s_a + c."""
        if (a, b) in links:
            M, tau = links[(a, b)][:2]
            return M, M @ tau
        M, tau = links[(b, a)][:2]
        return np.linalg.inv(M), -tau
    weak = {e for e, v in links.items() if v[3] >= COARSE_WEAK_Z}
    rank = {int(t): k for k, t in enumerate(order)}
    ok = {e for e in weak if links[e][3] >= min_z}
    for (i, j) in weak - ok:                           # a weaker link a triangle of links closes on
        for t in range(T):
            if t in (i, j) or abs(rank[t] - rank[i]) > k_next or abs(rank[t] - rank[j]) > k_next:
                continue
            if (min(i, t, key=rank.get), max(i, t, key=rank.get)) not in weak or \
                    (min(t, j, key=rank.get), max(t, j, key=rank.get)) not in weak:
                continue
            M1, c1 = edge(i, t)
            M2, c2 = edge(t, j)
            _, c3 = edge(i, j)
            if np.linalg.norm(M2 @ c1 + c2 - c3) <= tol + COARSE_TOL_FRAC * np.linalg.norm(c3):
                ok.add((i, j))
                break
    best = np.zeros(T)
    for (i, j) in ok:
        z = links[(i, j)][3]
        best[i], best[j] = max(best[i], z), max(best[j], z)
    if best[i0] == 0 and best.any():                   # the tilt nearest 0 deg matches nothing: anchored on the next one
        good = np.flatnonzero(best > 0)
        i0 = int(good[np.argmin(np.abs(tilt_deg[good]) + 1e-6 * np.abs(good - i0))])
        pos = int(np.flatnonzero(order == i0)[0])

    def predict(i, j):
        """Position of j from placed i (either direction of the link)."""
        if (i, j) in links:
            M, tau, _, z = links[(i, j)]
            return M @ (s[i] + tau), z
        M, tau, _, z = links[(j, i)]
        return np.linalg.solve(M, s[i]) - tau, z

    s = np.zeros((T, 2))
    placed = np.zeros(T, bool)
    placed[i0] = True
    unlinked = []
    for side in (range(pos + 1, T), range(pos - 1, -1, -1)):
        for k in side:
            j = int(order[k])
            cand = []
            for d in range(1, k_next + 1):
                kk = k - d if k > pos else k + d          # tilts before it, toward 0 deg
                if not 0 <= kk < T:
                    continue
                i = int(order[kk])
                if placed[i] and ((i, j) in ok or (j, i) in ok):
                    cand.append(predict(i, j))
            if not cand:
                unlinked.append(j)
                continue
            P = np.array([c[0] for c in cand])
            Z = np.array([c[1] for c in cand])
            support = [(Z * (np.linalg.norm(P - P[a], axis=1) <= tol)).sum() for a in range(len(P))]
            a = int(np.argmax(support))
            agree = np.linalg.norm(P - P[a], axis=1) <= tol
            s[j] = (P[agree] * Z[agree, None]).sum(0) / Z[agree].sum()
            placed[j] = True
    # every link between placed tilts that agrees with the placement, adjusted together (s_i0 = 0)
    idx = {t: n for n, t in enumerate(np.flatnonzero(placed & (np.arange(T) != i0)))}
    rows, rhs, wts, used = [], [], [], []
    for (i, j), (M, tau, v, z) in links.items():
        if not (placed[i] and placed[j]) or (i, j) not in ok:
            continue
        e = s[j] - M @ (s[i] + tau)
        if np.linalg.norm(e) > tol:
            continue
        used.append((i, j))
        for c in range(2):
            row = np.zeros(2 * len(idx))
            if j in idx:
                row[2 * idx[j] + c] = 1.0
            if i in idx:
                row[2 * idx[i]:2 * idx[i] + 2] -= M[c]
            rows.append(row)
            rhs.append((M @ tau)[c])
            wts.append(min(z, 20.0))
    if idx and rows:
        A_ = np.array(rows) * np.sqrt(wts)[:, None]
        sol = np.linalg.lstsq(A_, np.array(rhs) * np.sqrt(wts), rcond=None)[0]
        for t, n in idx.items():
            if np.abs(A_[:, 2 * n:2 * n + 2]).sum() > 0:
                s[t] = sol[2 * n:2 * n + 2]
    for j in unlinked:                                 # the nearest placed tilt toward 0 deg (the old chain's start)
        k = int(np.flatnonzero(order == j)[0])
        step = -1 if k > pos else 1
        kk = k + step
        while 0 <= kk < T and not placed[order[kk]]:
            kk += step
        if 0 <= kk < T:
            s[j] = stretch_matrix(psi_deg, tilt_deg[order[kk]], tilt_deg[j]) @ s[order[kk]]
    if info is not None:
        info.update(unlinked=sorted(int(t) for t in unlinked), best_z=best, anchor=i0, shifts=s.copy(),
                    links=[(int(i), int(j), round(float(links[(i, j)][3]), 1),
                            round(float(np.linalg.norm(s[j] - links[(i, j)][0] @ (s[i] + links[(i, j)][1]))), 1),
                            (i, j) in ok, links[(i, j)][1].round(0).tolist()) for (i, j) in links])
    return s
```

</details>

[celeris/tomo_align.py lines 217-357 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_align.py#L217-L357)

The linear least squares for points and shifts at fixed angles, each landmark's three unknowns eliminated first (a
3 × 3 block each, the Schur complement), leaving a $2T \times 2T$ system for the shifts:

<details><summary><code>celeris.tomo_align.solve_linear</code> · celeris/tomo_align.py:677 · 35 lines</summary>

```python
def solve_linear(A2: np.ndarray, obs: np.ndarray, w: np.ndarray, M: int, T: int, ridge: float = 1e-6):
    """Weighted least squares for points (M, 3) and shifts (T, 2) given projection rows A2 (T, 2, 3) and observations
    obs (n, 4) = (m, t, u_x, u_y), the points eliminated (Schur complement: a 3 x 3 block per landmark, then a 2T x 2T
    system for the shifts); a small ridge fixes the gauge (minimum norm). Returns P, s and each residual (Å)."""
    m, t = obs[:, 0].astype(int), obs[:, 1].astype(int)
    u = obs[:, 2:4]
    J = A2[t]                                                            # (n, 2, 3) d u / d P
    wJ = w[:, None, None] * J
    Hpp = _sum_at(m, np.einsum("nai,naj->nij", wJ, J), M) + ridge * np.eye(3)
    gp = _sum_at(m, np.einsum("nai,na->ni", wJ, u), M)
    hs = np.bincount(t, weights=w, minlength=T) + ridge                  # Hss = hs I (2 x 2 per tilt)
    gs = _sum_at(t, w[:, None] * u, T)
    Hinv = np.linalg.inv(Hpp)                                            # (M, 3, 3), batched: no threading
    S = np.zeros((T, 2, T, 2))
    S[np.arange(T), :, np.arange(T), :] = hs[:, None, None] * np.eye(2)
    # S -= Hsp Hpp^-1 Hps = sum over landmarks k of E_k F_k^T, E_k / F_k (2T, 3) = the rows B = wJ Hpp^-1 / wJ of its
    # observations added at their tilts: one product for all landmarks (a loop over landmarks with a (n_k, n_k)
    # block each took 0.07 s per solve at 270 landmarks x 55 tilts, ~100 solves per bundle adjustment)
    B = np.einsum("nai,nij->naj", wJ, Hinv[m])                           # (n, 2, 3)
    li = m * T + t

    def at_tilts(X):                                                     # (n, 2, 3) -> (2T, 3M), rows (t, a), cols (m, i)
        E = np.stack([np.bincount(li, weights=X[:, a, i], minlength=M * T) for a in range(2) for i in range(3)], -1)
        return E.reshape(M, T, 2, 3).transpose(1, 2, 0, 3).reshape(2 * T, 3 * M)
    S -= (at_tilts(B) @ at_tilts(wJ).T).reshape(T, 2, T, 2)
    bg = np.einsum("naj,nj->na", B, gp[m])                               # (n, 2): B gp of each observation's landmark
    rhs = gs - _sum_at(t, bg, T)
    # torch on the CPU: numpy's multi-threaded solve of a system this small took 0.9 s instead of 0.1 ms on a busy
    # machine (thread oversubscription)
    sv = torch.linalg.solve(torch.as_tensor(S.reshape(2 * T, 2 * T)), torch.as_tensor(rhs.reshape(-1))).numpy()
    sv = sv.reshape(T, 2)
    gq = gp - _sum_at(m, np.einsum("nai,na->ni", wJ, sv[t]), M)
    P = np.einsum("mij,mj->mi", Hinv, gq)
    r = np.einsum("nij,nj->ni", J, P[m]) + sv[t] - u
    return P, sv, np.linalg.norm(r, axis=1)
```

</details>

[celeris/tomo_align.py lines 677-711 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_align.py#L677-L711)

The bundle adjustment around it: a golden-section search on $\psi$ in three narrowing brackets, Huber reweighting,
outliers dropped, then the per-tilt angles and the gauge.

<details><summary><code>celeris.tomo_align.bundle_adjust</code> · celeris/tomo_align.py:794 · 60 lines</summary>

```python
def bundle_adjust(obs: np.ndarray, tilt_deg: np.ndarray, psi0: float, M: int, ref: int, psi_range: float = 4.0,
                  fit_psi: bool = True, n_irls: int = 6, outlier_sigma: float = 4.0, huber: float = 1.5,
                  angle_sigma_deg: float = 0.0) -> Solution:
    """psi (golden-section search within psi0 +- psi_range), shifts and points from observations obs (n, 4) =
    (landmark, tilt, u_x, u_y) Å; Huber reweighting, observations beyond outlier_sigma robust sigmas dropped.
    angle_sigma_deg > 0: then per-tilt angles about the solution (refine_tilt_angles, that prior)."""
    T = len(tilt_deg)
    zeros = np.zeros(T)
    used = np.ones(len(obs), bool)
    w = np.ones(len(obs))
    hist = []

    def cost(psi, w, used):
        A2 = tilt_matrices(zeros, tilt_deg, np.full(T, psi))[:, :2]
        P, s, r = solve_linear(A2, obs[used], w[used], M, T)
        return float((w[used] * r * r).sum() / w[used].sum()), (A2, P, s, r)

    psi = psi0
    for it in range(3):
        if fit_psi:
            lo, hi = psi - psi_range / (1 + 2 * it), psi + psi_range / (1 + 2 * it)
            g = (math.sqrt(5) - 1) / 2
            a, b = hi - g * (hi - lo), lo + g * (hi - lo)
            fa, fb = cost(a, w, used)[0], cost(b, w, used)[0]
            for _ in range(28):
                if fa < fb:
                    hi, b, fb = b, a, fa
                    a = hi - g * (hi - lo)
                    fa = cost(a, w, used)[0]
                else:
                    lo, a, fa = a, b, fb
                    b = lo + g * (hi - lo)
                    fb = cost(b, w, used)[0]
            psi = 0.5 * (lo + hi)
        for _ in range(n_irls):
            c, (A2, P, s, r) = cost(psi, w, used)
            sig = _robust_sigma(r, obs[used, 1].astype(int), T)
            w[used] = np.minimum(1.0, huber * sig / np.maximum(r, 1e-9))
        r_all = np.full(len(obs), np.inf)
        r_all[used] = r
        bad = used & (r_all > outlier_sigma * sig)
        hist.append(dict(psi=psi, rms=float(np.sqrt(np.mean(r ** 2))), mean=float(np.mean(r)), dropped=int(bad.sum())))
        if not bad.any() and it > 0:
            break
        used &= ~bad
    c, (A2, P, s, r) = cost(psi, w, used)
    dpsi = dth = None
    if angle_sigma_deg > 0:
        psi, dpsi, dth, P, s = refine_tilt_angles(obs[used], w[used], tilt_deg, psi, M, angle_sigma_deg)
        A2 = tilt_matrices(zeros, tilt_deg + dth, psi + dpsi)[:, :2]
    has = np.zeros(M, bool)
    has[np.unique(obs[used, 0].astype(int))] = True
    P, s = regauge(P, s, A2, ref, has)
    rr = np.full(len(obs), np.nan)
    pred = np.einsum("nij,nj->ni", A2[obs[:, 1].astype(int)], P[obs[:, 0].astype(int)]) + s[obs[:, 1].astype(int)]
    rr[:] = np.linalg.norm(pred - obs[:, 2:4], axis=1)
    if dpsi is not None:
        hist.append(dict(psi=psi, rms=float(np.sqrt(np.mean(rr[used] ** 2))), mean=float(np.mean(rr[used])),
                         dpsi_rms=float(np.sqrt(np.mean(dpsi ** 2))), dtheta_rms=float(np.sqrt(np.mean(dth ** 2)))))
    return Solution(psi, s, P, rr, used, hist, dpsi, dth)
```

</details>

[celeris/tomo_align.py lines 794-853 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_align.py#L794-L853)

The gauge, and the landmark halves:

<details><summary><code>celeris.tomo_align.regauge</code> · celeris/tomo_align.py:714 · 9 lines</summary>

```python
def regauge(P: np.ndarray, s: np.ndarray, A2: np.ndarray, ref: int, has: np.ndarray):
    """Gauge: mean landmark height 0 and zero shift at tilt `ref` (moves the points by d and the shifts by -A2 d)."""
    d = np.zeros(3)
    d[2] = -P[has, 2].mean() if has.any() else 0.0
    s = s - np.einsum("tij,j->ti", A2, d)
    # x, y: choose d so that s[ref] = 0 with d_z fixed: A2[ref][:, :2] d_xy = s[ref]
    dxy = np.linalg.lstsq(A2[ref][:, :2], s[ref], rcond=None)[0]
    d2 = np.array([dxy[0], dxy[1], 0.0])
    return P + d + d2, s - np.einsum("tij,j->ti", A2, d2)
```

</details>

[celeris/tomo_align.py lines 714-722 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_align.py#L714-L722)

<details><summary><code>celeris.tomo_align.halves_check</code> · celeris/tomo_align.py:1624 · 27 lines</summary>

```python
def halves_check(obs: np.ndarray, groups: np.ndarray, tilt_deg: np.ndarray, psi: float, M: int, ref: int,
                 fit_psi: bool, angle_sigma_deg: float, seed: int = 0) -> dict:
    """How well the landmarks determine the alignment, without a reference: the landmarks split at random into two
    halves by `groups` (M,) (pieces of one followed patch share images: they go to the same half), each half adjusted
    alone, and the two solutions' shifts compared after the gauge (gauge_difference with the first half's angles).
    The rms difference is about twice the full solution's error (each half has half the landmarks). EMPIAR-10988
    TS_027 (thick lamella): halves 60+ Å apart where TS_026 agreed within 5 Å - a poorly determined alignment shows
    here, however small its residual."""
    T = len(tilt_deg)
    g = np.unique(groups)
    pick = np.random.default_rng(seed).permutation(len(g))
    half = np.zeros(M, int)
    half[np.isin(groups, g[pick[::2]])] = 1
    sols = []
    for h in (0, 1):
        keep = half[obs[:, 0].astype(int)] == h
        o = obs[keep, :4].copy()
        ids, inv = np.unique(o[:, 0], return_inverse=True)
        o[:, 0] = inv
        if len(ids) < 3 or (np.bincount(o[:, 1].astype(int), minlength=T) < MIN_TILT_OBS).sum() > T / 4:
            return dict(rms_a=None, why="too few landmarks in a half")
        sols.append(bundle_adjust(o, tilt_deg, psi, len(ids), ref, 1.0, fit_psi, angle_sigma_deg=angle_sigma_deg))
    _, diff = gauge_difference(sols[0].matrices(tilt_deg), sols[0].shifts, sols[1].shifts)
    e = np.hypot(diff[:, 0], diff[:, 1])
    return dict(rms_a=round(float(np.sqrt(np.mean(e ** 2))), 2), p90_a=round(float(np.percentile(e, 90)), 2),
                max_a=round(float(e.max()), 2), max_tilt=float(tilt_deg[int(np.argmax(e))]),
                psi=[round(float(x.psi), 2) for x in sols], per_tilt_a=[round(float(x), 1) for x in e])
```

</details>

[celeris/tomo_align.py lines 1624-1650 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_align.py#L1624-L1650)

The rule that leaves tilts out:

<details><summary><code>celeris.tomo_align.reject_candidates</code> · celeris/tomo_align.py:2398 · 26 lines</summary>

```python
def reject_candidates(tilt_deg: np.ndarray, jump_a: np.ndarray, coverage: np.ndarray, unlinked, s,
                      ref: int | None = None) -> dict:
    """Tilts (index: why) that do not follow the series (reject_tilts): matched by none of their neighbours in the
    coarse correlation, showing less than s.reject_coverage of the reference tilt's area, or out of line with their
    neighbours by more than s.reject_jump_a - only where the jump is the largest of the tilt and its two neighbours in
    angle (one tilt moved by e reads e there and about e / 2 at its neighbours). The reference tilt (default: the one
    nearest 0 deg) is kept unless it matches nothing."""
    T = len(tilt_deg)
    ref = int(np.argmin(np.abs(tilt_deg))) if ref is None else int(ref)
    out = {}
    for t in unlinked or ():
        out[int(t)] = "matches none of its neighbours (coarse correlation)"
    for t in np.flatnonzero(np.asarray(coverage) < s.reject_coverage):
        if t != ref:
            out.setdefault(int(t), f"shows {100 * coverage[t]:.0f} % of the area of the {tilt_deg[ref]:+.0f}° tilt (moved "
                                   "out of the field)")
    j = np.nan_to_num(np.asarray(jump_a, np.float64), nan=0.0)
    o = np.argsort(tilt_deg)
    for k in range(T):
        t = int(o[k])
        if t == ref or j[t] <= s.reject_jump_a:
            continue
        if all(j[t] >= j[o[kk]] for kk in (k - 1, k + 1) if 0 <= kk < T):   # (a neighbour left out now may be the
                                                                            # cause: the next round measures again)
            out.setdefault(t, f"{JUMP_WHY} by {j[t]:.0f} Å")
    return out
```

</details>

[celeris/tomo_align.py lines 2398-2423 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_align.py#L2398-L2423)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `engine` | auto | auto (several engines and the referee), one engine by name (gold, contours, xcorr, grouped, features, sharpness, bundle, reproject, projection, input, progressive), or classic. |
| `auto_engines` | (empty) | With auto: the engines run and compared; empty means gold, contours, xcorr, grouped, features, sharpness, bundle and input. |
| `auto_progressive` | on | With auto: on a series without gold beads, progressive is one more candidate of the referee. |
| `bead_gate` | on | Progressive never runs on a series where the bead check finds gold (two of the three tilts nearest 0°), whether it is auto's candidate, listed in `auto_engines` or chosen as `engine`. |
| `apix` | 8.0 | Pixel size (Å) of the images the alignment works on; a 10 nm bead is then 12 pixels. A bead should be at least about 8 pixels across. |
| `fiducial_nm` | 10.0 | Gold bead diameter (nm); 0: no fiducials, texture patches are tracked. |
| `find_beads` | on | Check the 0° tilt for gold first; with none found (lamellae, cells) the series is aligned without fiducials. On EMPIAR-10988 lamellae tracked as if they had beads, the alignment was 10 and 29 Å from IMOD's; patches were 3.5 Å from it on TS_026. |
| `n_landmarks` | 60 | Landmarks seeded on the tilt nearest 0° (at most). |
| `patch_a` | 0 | Landmark patch size (Å); 0: 2.5 bead diameters, or 640 Å for texture patches. |
| `search_a` | 160 | Search radius (Å) around a landmark's predicted position. Raise it for series with large jumps. |
| `patch_method` | landmarks | Without fiducials: tracked patches (too few: projection matching instead), or projection matching. Read by the classic engine only; the automatic engine's candidates set their own. |
| `tracker` | contours | Patches: followed with a forward-backward check, seeded again where they thin out and cut into pieces (contours), or seeded once on the 0° tilt and followed to the ends (seeded). Read by the classic engine without fiducials and by projection matching's tilt-axis landmarks (engine projection, or the automatic engine's projection candidate, with `fit_psi`); the automatic engine's classic candidate always uses contours. |
| `contour_len` | 16 | Tilts per landmark piece; 0: a followed patch is one landmark. |
| `contour_overlap` | 4 | Tilts shared by consecutive pieces of one patch. |
| `bead_seeds_nm` | 10.0 | Contours: gold beads of this diameter found on the 0° tilt are followed too, each as one landmark; 0: patches only. |
| `reproject_rounds` | 0 | Rounds of patch-wise matching against reprojections after the landmarks. Read where `tracker` is; the automatic engine's classic candidate uses none. |
| `warp_grid` | 0 | Local warp per tilt: 2 or 3 (grid size), -1 (chosen by held-out patches), 0 (none). |
| `thickness_a` | 3000 | Projection matching: the thickness (Å) of the volume reprojected. |
| `specimen_thickness_a` | 0 | Progressive engine: the specimen's thickness (Å); 0: estimated from a 16 Å tomogram. |
| `prog_control` | aretomo | Progressive engine: aretomo (AreTomo2's pass control, peaks searched over the whole image) or settle (passes until the largest move is under half a pixel, peaks within 200 Å). |
| `prog_reslab` | on | Progressive engine: measure the slab's centre and thickness again after the first pass. |
| `landmark_angles` | off | Projection matching: also fit each tilt's axis and tilt angle from patches tracked from the matched shifts. |
| `fit_psi` | on | Solve the tilt-axis angle; off keeps the nominal one. |
| `axis_search` | on | Look for the tilt axis in the images over the half circle (movies stored turned or mirrored against the .mdoc). |
| `psi_range_deg` | 5.0 | How far around the nominal axis it is refined. |
| `axis_consensus` | off | Treat the tilt axis as the microscope's, one per session: series whose own axis stayed at the nominal, or lies far from the median of the fitted ones, are aligned again from that median. |
| `min_ncc` | 0.25 | Weakest match counted as an observation. |
| `min_ncc_retry` | 0 | Above 0: patch tracking that leaves too few landmarks is tried once more with matches down to this value before projection matching. |
| `min_fraction` | 0.5 | Seeded tracker: landmarks seen in fewer of the tilts are dropped. |
| `exclude` | (none) | Tilts left out, as "TS_01:39" (series:ZValue) or a ZValue for every series. |
| `max_tilt_deg` | 0 | Tilts beyond this angle left out (0: none). |
| `exclude_series` | (none) | Whole series left out, by name or pattern (`TS_046`, `NAV_*`); they are passed on as not aligned. |
| `reject_tilts` | auto | Leave out tilts that do not follow the series (step 13); off keeps every tilt and only warns. |
| `reject_jump_a` | 150 | A tilt further out of line with its neighbours (Å) is left out. Good series reach at most 85 Å (EMPIAR-10164 TS_01 in IMOD's alignment: 54 Å). |
| `reject_coverage` | 0.5 | A tilt showing less than this share of the reference tilt's area is left out. |
| `reject_max_share` | 0.5 | More tilts than this share to leave out: the series is not aligned. |
| `gpus` | auto | auto: one free GPU; "all", "any:n" or a list share the series among GPUs, one series at a time on each. |

## Reading the results

- **Residual** (`resid_mean_a`): the mean distance between where the model puts the landmarks and where they were
  found. With gold, 2 to 4 Å at 8 Å pixels is good. It means something only with enough observations per unknown.
  A series aligned without landmarks (projection matching, an input alignment) has no residual: its page shows the
  held-out correlation (`held_out_cc`: each tilt against the reprojection of the others) and the figure the last
  pass's shift update per tilt (`last_move_a`), which says how far the passes had settled and nothing of the fit.
- **Against an independent alignment.** On EMPIAR-10164 TS_01 (gold), the shifts were 1.8 Å rms from IMOD's after the
  gauge and the tilt axis 85.12° against IMOD's 85.25°; the per-tilt angles lowered the residual of held-out landmarks
  from 3.22 to 2.63 Å. Without gold, tracked patches were 3.6, 2.2 and 1.1 Å rms from an independent alignment
  (EMPIAR-10988 TS_026 against IMOD's patch alignment; EMPIAR-10164 TS_01 and TS_03 against IMOD's fiducial
  alignment, with the beads treated as texture); projection matching was 25, 73 and 84 Å off.
- **The alignment figure**: shifts per tilt (coarse and final), residual per tilt and the landmarks' 3D positions. A
  smooth shift curve with a few hundred Å of travel is normal; a tilt with a residual far above the others, or listed
  as jumping, is a candidate for `exclude`.
- **Alignment engines**: each engine's (a), (b) and (c), and which was kept.
- **Warnings** to act on: "no gold beads found" (expected on lamellae); tilts with fewer than 3 landmarks (their
  shifts are interpolated); landmark halves more than 6 Å apart (the alignment is poorly determined); "the nominal
  tilt axis is far from the one the images show" (check the movies' orientation against the .mdoc).
- The alignment shows best downstream: in the half tomograms' correlation ([[Reconstruct tomograms: weighted back-projection|tomoreconstruct]]) and in the
  subtomogram resolution, where [[Per-tilt CTF refinement and tilt polishing|tomoctfrefine]] (Tilt alignment polishing) corrects what is left per tilt from the
  particles.

## Pitfalls

- **Trusting a small residual.** On EMPIAR-10988 TS_027 tracked patches fitted to 1.0 Å, yet the landmark halves were
  8.3 Å apart and IMOD's alignment gave the better ribosome average (half-set agreement 0.506 against 0.409). Read the
  landmark halves and, for thick specimens, give the job particle picks (`picks`) so that the referee scores the
  alignment where it matters.
- **Choosing an engine for gold-free series.** auto compares engines on features of the tomogram itself; on thin
  specimens it ranks alignments reliably, on thick lamellae only with picks. On the lamellae of EMPIAR-11983 AreTomo2
  scored above auto's engines without progressive on 43 of 47 series; progressive, a candidate of auto on gold-free
  series since settings version 4 (`auto_progressive`), was indistinguishable from AreTomo2 (better on 24 of 47, p 0.42)
  and raised auto above auto without it on 28 series (above, *Measured on gold-free lamellae*). A job made with version
  3 or earlier runs auto without it; on thick lamellae, compare alignments through the subtomogram average or the half
  tomograms' correlation.
- **Large stage jumps.** A series whose stage moved by kÅ between tilts can put tilts on wrong correlation peaks.
  `reject_tilts` auto leaves out what does not follow; raise `search_a` when many landmarks are lost.
- **A turned or mirrored camera frame.** `axis_search` finds the axis in the images; when the job warns that the
  nominal axis is far off, check the movies' orientation rather than the alignment.
- **Refinement from the particles is a later step.** M's multi-particle refinement (Tegunov et al. 2021) and RELION 5's
  frame alignment correspond here to [[Per-tilt CTF refinement and tilt polishing|tomoctfrefine]] (Tilt alignment polishing), run after subtomogram averaging.

## References

1. Burt A, Toader B, Warshamanage R, von Kügelgen A, Pyle E, Zivanov J, Kimanius D, Bharat TAM, Scheres SHW (2024) An image processing pipeline for electron cryo-tomography in RELION-5. *FEBS Open Bio* 14:1788-1804. [doi:10.1002/2211-5463.13873](https://doi.org/10.1002/2211-5463.13873)
2. Powell BM, Brant TS, Davis JH, Mosalaganti S (2025) Rapid structural analysis of bacterial ribosomes in situ. *Communications Biology* 8:131. [doi:10.1038/s42003-025-07586-y](https://doi.org/10.1038/s42003-025-07586-y)
3. Mastronarde DN, Held SR (2017) Automated tilt series alignment and tomographic reconstruction in IMOD. *Journal of Structural Biology* 197:102-113. [doi:10.1016/j.jsb.2016.07.011](https://doi.org/10.1016/j.jsb.2016.07.011)
4. Padfield D (2012) Masked Object Registration in the Fourier Domain. *IEEE Transactions on Image Processing* 21:2706-2718. [doi:10.1109/TIP.2011.2181402](https://doi.org/10.1109/TIP.2011.2181402)
5. Shi J, Tomasi C (1994) Good features to track. *Proceedings of IEEE Conference on Computer Vision and Pattern Recognition CVPR-94*, 593-600. [doi:10.1109/CVPR.1994.323794](https://doi.org/10.1109/CVPR.1994.323794)
6. Aichert A, Berger M, Wang J, Maass N, Doerfler A, Hornegger J, Maier AK (2015) Epipolar Consistency in Transmission Imaging. *IEEE Transactions on Medical Imaging* 34:2205-2219. [doi:10.1109/TMI.2015.2426417](https://doi.org/10.1109/TMI.2015.2426417)
7. Atkinson D, Hill DLG, Stoyle PNR, Summers PE, Keevil SF (1997) Automatic correction of motion artifacts in magnetic resonance images using an entropy focus criterion. *IEEE Transactions on Medical Imaging* 16:903-910. [doi:10.1109/42.650886](https://doi.org/10.1109/42.650886)
8. Zheng S, Wolff G, Greenan G, Chen Z, Faas FGA, Bárcena M, Koster AJ, Cheng Y, Agard DA (2022) AreTomo: an integrated software package for automated marker-free, motion-corrected cryo-electron tomographic alignment and reconstruction. *Journal of Structural Biology: X* 6:100068. [doi:10.1016/j.yjsbx.2022.100068](https://doi.org/10.1016/j.yjsbx.2022.100068)
9. Tegunov D, Xue L, Dienemann C, Cramer P, Mahamid J (2021) Multi-particle cryo-EM refinement with M visualizes ribosome-antibiotic complex at 3.5 Å in cells. *Nature Methods* 18:186-193. [doi:10.1038/s41592-020-01054-7](https://doi.org/10.1038/s41592-020-01054-7)
