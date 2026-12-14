# Tilt motion correction and CTF: from tilt movies to tilt images

## In plain words

To see a piece of a cell in three dimensions, the microscope photographs it many times while tilting it step by step.
Each photograph is a short film with very little light, because all of them together must not destroy the sample.

This step turns each film into one sharper picture by lining up its frames and adding them. It also measures how far
out of focus each picture is. That is harder here than for a flat sample: when the sample is tilted, one side is
closer to the lens than the other. Every later step builds on these pictures and numbers.

## The problem

*Tilt motion correction & CTF* (TomoMotionCtf) turns each tilt movie of a tilt series into one tilt image: the frames
aligned and summed with dose weighting, an even and an odd frame sum beside it (for half tomograms), and the CTF of
the tilt fitted. It uses the single-particle movie code ([[MotionCtf: from movies to micrographs with a fitted CTF|motionctf]]) as it is; what is particular to tomography is
the dose (each tilt has a little of it, and all the tilts before it have already damaged the specimen) and the tilt
itself, which changes the defocus across the image. The job also checks that the tilt axis written in the .mdoc files
is the one the images actually show. Like every tomography job it is marked experimental in the dashboard.

A tilt series is 30 - 60 short movies of the same area, one per stage tilt, recorded in a dose-symmetric order. Each
movie has ~3 e/Å² in a few frames: enough to follow the whole frame's drift, too little for the local patches
single-particle movies use. Every later step needs, per tilt:

- one sum of the frames, weighted so that frequencies already destroyed by radiation damage count less;
- the defocus, to correct the CTF later (extraction, reconstruction);
- a correct tilt-axis direction, without which the alignment cannot start.

Two things make the CTF harder than on a flat micrograph. The signal is weak (little dose per tilt, high tilts see
through more ice), so the Thon rings fade early and a ring alias can fit as well as the true defocus. And the specimen
plane is tilted: across a 0.5 µm field of view at 60°, one side is ~0.87 µm (8,700 Å) further from focus than the
other, so a power spectrum of the whole image averages rings of very different defoci into a blur.

## The idea in simple terms

Each tilt movie is a short, dim film of the same scene; aligning and adding its frames gives one sharper picture, with
the late frames, already damaged by the beam, counting less at fine detail. The CTF's rings in that picture tell its
defocus, but on a tilted specimen the rings drift from one side of the image to the other, because one side is closer to
the lens. Measuring the rings only in a narrow strip along the tilt axis, where the height barely changes, gives a clean
fit; the change of defocus across the image, measured separately, checks the whole tilt geometry. The picture leaves out
the radiation damage between tilts, which the later jobs weight by each tilt's pre-exposure.

## The model

**Dose weighting.** Frame $i$ of tilt $t$ has received the exposure $N = N_t + i\,\Delta N$, with $N_t$ the tilt's
pre-exposure (all the tilts recorded before it) and $\Delta N$ the dose per frame. Following Grant and Grigorieff (2015),
the signal at spatial frequency $k$ (1/Å) decays as $\exp(-N / 2N_e(k))$ with the critical exposure

$$N_e(k) = 0.245\, k^{-1.665} + 2.81$$

(measured at 300 kV; Grant and Grigorieff expect it to be about 25 % lower at 200 kV). Celeris scales it to other
voltages by the ratio $\beta^2(V) / \beta^2(300\ \mathrm{kV})$, which is 0.80 at 200 kV and 0.57 at 120 kV ($\beta$ the
electrons' speed relative to light: 0.78 at 300 kV, 0.70 at 200 kV, 0.59 at 120 kV), an extrapolation of that remark. The weights are normalised
so that $\sum_i q_i(k)^2 = n$ at every frequency: the dose-weighted sum keeps the noise level of a plain sum. Within
one tilt the pre-exposure multiplies every weight at a frequency by the same factor and cancels in that
normalisation; it matters between tilts, where the reconstruction and the extraction use it.

**Defocus across a tilted image.** In RELION 5's convention (Burt et al. 2024), which Celeris follows, the defocus at image position $p$
is the central defocus plus the hand times the height of the specimen plane there:

$$\Delta f(p) = \Delta f_0 + h\, z(p) \qquad z(p) \approx p_\perp \tan\theta$$

with $p_\perp$ the distance from the tilt axis, $\theta$ the tilt and $h = \pm 1$ (rlnTomoHand). The CTF is fitted on
a **strip** along the tilt axis, the micrograph resampled with the axis vertical, whose width $W$ keeps the defocus
spread small (Xiong et al. 2009 and Tegunov and Cramer 2019 handle the tilted plane by strips or tiles in the same way):

$$W = \frac{s}{\tan\theta}$$

with $s$ = `strip_spread_a` (at least one 512-pixel tile). The fitted defocus is then that of the axis, the image
centre. The strip is the image turned by the tilt-axis angle $\psi$ (its columns run along $R_z(\psi)\,\hat x$, a
rotation without mirror), so an astigmatism angle $\alpha_s$ fitted on it is $\alpha = \alpha_s + \psi$ (mod 180°)
in the image, the frame every later job reads. A series that holds strip-frame angles $\alpha_s$ carries
no `ctf_angle_model` record (or record 1), and the jobs that read it turn those angles by $\psi$ (the tilts that were
fitted on a strip are found by the width rule above). Tilt-series stars note the frame of their angles in a header
comment; TomoImport's `ctf_angle_frame` auto follows the note, and in a star without it turns the tilts whose tilt
images and astigmatism are those of a job that stored $\alpha_s$ (strip_frame_turns of that job). An angle is followed to the job that last changed it: an astigmatism equal to its input's
as a CTF (the angle modulo 180°, or $U$ and $V$ swapped with the angle $\pm 90°$) was carried. Because the defocus plane and
the thickness fit start from that angle, their slopes, and with them the hand vote of the tilt-axis check, use the
image-frame astigmatism too. A defocus plane through 3 × 3 regions of each tilt above 10° measures the slope perpendicular to the axis;
regressed on $\tan\theta$ it should be about $\pm 1$, with the sign of the hand (positive for hand $-1$). That
regression, `slope_vs_tan`, is a check of the whole geometry.

**Whole-series fit** (`ctf_method` series). Instead of one strip per tilt, every half-overlapping tile of every tilt
is used: tiles are grouped into strips parallel to the axis (300 Å of defocus each at most), and each strip's mean
spectrum is fitted at the defocus the geometry gives it, $\Delta f_t - h \tan(\theta_t + \delta)\, p_\perp$, with one
smooth background and envelope per tilt. A specimen of thickness $t$ and a tile or strip of width $w$ average
$CTF^2$ over a range of defocus; with uniform ranges

$$\langle CTF^2 \rangle = \frac{1}{2}\left[1 - \cos 2\chi \; \mathrm{sinc}\left(\frac{\pi \lambda k^2 t}{\cos\theta}\right) \mathrm{sinc}(\pi \lambda k^2 |g| w)\right]$$

(McMullan et al. 2015; the thickness model CTFFIND5 fits, Elferich et al. 2024), $g$ the defocus gradient. The series
shares the astigmatism (the objective lens', fixed in the camera frame), the specimen's tilt offset $\delta$ and its
thickness (fitted on the tilts from 30°); each tilt's defocus is the maximum a posteriori under a broad prior (500 Å)
around the series' trend $a + b \sin\theta$ fitted to the tilts within 30°, so a noisy high tilt keeps the series'
defocus unless its rings say otherwise. The fit band ends at `res_hi_a` $/ \sqrt{\cos\theta}$: past it the rings of
steep tilts are too faint and biased the fit. The gradient's sign is the set's hand (the tilt-axis check below).

**Tilt axis from the images.** The .mdoc's tilt axis belongs to the camera frame SerialEM displayed; frames saved to
disk can be stored turned or mirrored against it (EMPIAR-10988's TIFFs: the axis at ~5° in the images, 79° from the
.mdoc's 84.7°). Two tilts at angles $\theta_a$, $\theta_b$ show points at height 0 at the same place once one is
stretched perpendicular to the true axis by $\cos\theta_a / \cos\theta_b$; the right axis line maximises their
correlation ([[Align tilt series: the geometry of every tilt|tomoalign]] has the function).

**One axis for the set.** A session stores its movies one way, so the true axis of every series is one of the eight
turns and mirrors of its nominal one, $\psi = s\,\psi_\mathrm{mdoc} + c$ with $s = \pm 1$ and
$c \in \{0, 90, 180, 270\}$ (EMPIAR-11983, FIB-milled *E. coli*: $-\psi_\mathrm{mdoc}$; EMPIAR-10988: $-90 - \psi_\mathrm{mdoc}$). Each
series gives two votes: a **line vote**, the candidate line (the turns' lines, 0 and 90° from the nominal one) that leads
the others in its stretch-correlation scores by at least 0.1 of the peak's height above the median of all directions,
weighted by that lead; and a **hand vote**, the defocus gradient across the axis as a $z$ score,

$$z = \frac{\hat{k}}{\mathrm{se}(\hat{k})}, \qquad \hat{k} = \frac{\sum_i \tan\theta_i\, (\mathbf{g}_i \cdot \mathbf{u}_\perp)}{\sum_i \tan^2\theta_i},$$

with $\mathbf{g}_i$ tilt $i$'s fitted defocus plane gradient and $\mathbf{u}_\perp$ the direction across the axis,
signed so that $z > 0$ agrees with the hand. The turn chosen has the largest summed line vote, then the largest summed
$z$ (each clipped at 10, only $|z| \geq 3$ counted), then the angle nearer the nominal one. The clipping keeps one series
with a steep, well-fitted gradient from outvoting the others, and the thresholds leave out votes within the noise. It is adopted for every
later series once two more series agree than disagree on the line and on the hand, and decided again from all series
at the end. The same gradient also tells the axis line from the line turned by 90° (the axis is perpendicular to
it): when $|z|$ along one of the two is at least 3 and twice that along the other, the line across which it rises
gains 1 in the summed line score (not in the counts that adopt a turn), and a series' own rule keeps its nominal line
against an image line 90° from it that its gradient contradicts. On a simulated series at 1.5 µm defocus the image
vote alone chose the turned line (0.220 against 0.185, median 0.178; gradient $z$ -0.3 across it) and the alignment
failed.

**Frame convention and hand.** A tilt series stored as the mirror image of the .mdoc's camera frame can be aligned
with the mirrored tilt axis, $\psi \to -\psi$, and then fits every image and every defocus plane: with $M$ the mirror
of $y$ in the image and in the specimen,

$$M\,[R_z(\psi) R_y(\theta) \mathbf{x}]_{xy} = [R_z(-\psi) R_y(\theta)\, M\mathbf{x}]_{xy},$$

and each point keeps its depth. The reconstruction is then the mirror image of the specimen, and neither the axis
search nor the hand vote (the defocus gradient) can tell; only a chiral reference can, for example template matching
with a template and with its mirror. SerialEM stores TIFF rows top-down while its MRC files and the .mdoc's tilt axis run bottom-up, and RELION reads
TIFF movies y-flipped; `flip_y` automatic does the same. Template matching with a template and with its mirror image
shows which hand a tomogram has: on EMPIAR-10988 TS_026 with the ribosome template EMD-14408, the mirrored template won
at 94 % of the high-scoring positions with the TIFF movies read as stored, and at 7 % with them read y-flipped, as for
the depositors' own tomograms; about 50 % would be expected for achiral density. When the set's axis is a mirror of the .mdoc's, the job
warns that its tomograms will be mirrored.

## The algorithm

For each tilt series, tilt by tilt:

1. Read the movie, mirror it in y when `flip_y` says so (automatic: TIFF movies, as RELION reads them; see *Frame
   convention and hand* above), find the gain's orientation once per job, Fourier-bin by `bin`.
2. Motion correction and dose weighting (`preprocess.motion_correct`): defects replaced (sparse counting movies, 93 %
   zero pixels, use their own hot-pixel rule: mean + 20 standard deviations), frames aligned (whole frame unless
   `patches` > 0), summed with the dose weights from the tilt's pre-exposure; even and odd frame sums written too.
   A tilt without a movie keeps an imported micrograph (a RELION MotionCorr star), or a slice of the .mdoc's image
   stack; with neither it is left out.
3. CTF (`ctf` fit): the strip along the axis, the defocus searched within `df_search_a` of the .mdoc's nominal
   defocus (when it has one; the window may extend above `df_max_a`), the fit band `res_lo_a` - `res_hi_a`; a fit in
   that window that cannot be trusted (defocus at the window's bound, no Thon ring agreeing, or no ring window
   holding against decoy defoci) is repeated over the whole range and replaced when the new fit can be trusted; above
   10°, the 3 x 3 defocus plane.
4. Tilt-axis check (`axis_search`): the tilts within 50° are kept in memory at 24 Å while the series is processed;
   from them and the defocus planes, the series' votes. Before the set's axis is adopted, a series follows its own
   evidence (a clearly better line, the direction from its gradient, else nearer the nominal one); after it, the set's.
   A series keeps its own axis only when the set's line scores no better than the median direction in its images
   (with a clear peak), or its gradient says the other direction at $|z| \geq 6$. When the axis line changes, the CTF
   strips are fitted again along it from the written micrographs; when only the direction changes (180°), the fit
   stays and only the axis and the slopes across it are turned. At the end, the same for the series fitted before
   the decision. With an earlier TomoMotionCtf job as input, steps 1 and 2 are skipped: its tilt images are read as
   they are and only the CTF is fitted (along the set's axis, or `tilt_axis_deg`).
5. Consistency pass (`df_consistency_a`): the median defocus of the tilts within 30°; a tilt further from it is fitted
   again within that distance of the median. A tilt still far off and fitted only to low resolution (coarser than
   1.5 x the median fit resolution, at least 15 Å) gets the series' median defocus and the flag `ctf_from_series`, to
   be corrected later by [[Per-tilt CTF refinement and tilt polishing|tomoctfrefine]].
6. Write the tilt images (float16 by default), the per-tilt table (defocus, fit resolution, drift, slopes) and the
   figures; the summary gets the geometry check.
A job run again on a grown input keeps every series of its previous output whose input is unchanged and processes
only the new or changed ones; in a Live session, tilts are also corrected and fitted as their movies arrive, and only
the steps that need the whole series (the axis check and the consistency pass) wait for the series to be complete.

## A worked example

At the default `strip_spread_a` of 1200 Å, the strip at 60° is $1200 / \tan 60°$ = 693 Å wide, about one 512-pixel
tile at 1.35 Å per pixel; at 10° it is 6,800 Å, most of the image. Across a 6000 Å field at 60° the defocus changes by
$6000 \tan 60°$ = 10,400 Å (Figure 1, left), and the CTFs of the two edges are in opposite phase near 14 Å (right): a
fit over the whole image would average those rings away. On the RELION 5 tutorial data (EMPIAR-10164) the slope of the
defocus planes regressed on $\tan\theta$ for TS_01 (hand -1) is $+0.60 \pm 0.06$: the right sign, diluted by the
noise of the 3 × 3 regions' fits.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/tomo-ctf-tilt.svg"><img src="figures/tomo-ctf-tilt.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* Left: the defocus across a tilt image 6000 Å wide, with 3.0 µm at the tilt axis, at tilts of 0°, 30° and 60° (from `celeris.tomo_reconstruct.defocus_slope`). Right: the CTF at 60° tilt at the tilt axis and at the two edges of the image, 300 kV, $C_s$ 2.7 mm, amplitude contrast 0.1 (from `celeris.engine.ctf_2d`); the edges are in opposite phase near 14 Å.


## In the code

The strip: the micrograph resampled along the tilt axis, its width from the allowed defocus spread.

<details><summary><code>celeris.tomo_preprocess.strip</code> · celeris/tomo_preprocess.py:154 · 19 lines</summary>

```python
def strip(mic: torch.Tensor, apix: float, axis_deg: float, width_a: float, tile: int = 512) -> torch.Tensor:
    """The micrograph resampled into a strip along the tilt axis (axis vertical): (L, w) pixels, w = width_a / apix
    (at least `tile`), L the axis chord inside the image less a margin."""
    ny, nx = mic.shape
    a = math.radians(axis_deg)
    ea = (-math.sin(a), math.cos(a))                 # tilt axis in the image (x, y)
    ep = (math.cos(a), math.sin(a))                  # perpendicular
    w = int(max(tile, min(width_a / apix, min(nx, ny))))
    half = min(0.5 * nx / max(abs(ea[0]), 1e-6), 0.5 * ny / max(abs(ea[1]), 1e-6))
    half -= 0.5 * w * (abs(ep[0]) * abs(ea[1]) + abs(ep[1]) * abs(ea[0])) + 2
    L = int(max(tile, 2 * half))
    r = torch.arange(L, device=mic.device, dtype=torch.float32) - L // 2
    c = torch.arange(w, device=mic.device, dtype=torch.float32) - w // 2
    R, C = torch.meshgrid(r, c, indexing="ij")
    x = C * ep[0] + R * ea[0] + nx // 2
    y = C * ep[1] + R * ea[1] + ny // 2
    g = torch.stack([2 * x / (nx - 1) - 1, 2 * y / (ny - 1) - 1], -1)
    return torch.nn.functional.grid_sample(mic[None, None].float(), g[None], align_corners=True,
                                           padding_mode="reflection")[0, 0]
```

</details>

[celeris/tomo_preprocess.py lines 154-172 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_preprocess.py#L154-L172)

The CTF of one tilt on that strip, using the single-particle CTF fit unchanged:

<details><summary><code>celeris.tomo_preprocess.tilt_ctf</code> · celeris/tomo_preprocess.py:175 · 15 lines</summary>

```python
def tilt_ctf(mic: torch.Tensor, apix: float, optics: Optics, tilt_deg: float, axis_deg: float,
             s: TomoMotionCtfSettings, df_range=None) -> pp.CTFFit:
    """Defocus at the tilt axis of a tilted image (estimate_ctf on a strip along the axis). The astigmatism angle is
    the image's (from its x axis, as every reader of defocus_angle takes it): a strip's columns run along Rz(axis) x,
    a proper rotation, so its angle + axis_deg. Before CTF_ANGLE_MODEL 2 the strip's angle was stored as it was: on
    the tube set the strip-fitted tilts' angles sat ~85 deg from the reference's per-series ones (2.7 deg median once
    the axis is added), the whole-image ones at 1 deg (tomo_io.CTF_ANGLE_MODEL; older jobs' angles are turned when
    read: tomo_io.image_frame_angles). Which tilts go on a strip: tomo_io.strip_fitted."""
    on_strip = strip_fitted(tilt_deg, min(mic.shape) * apix, s.strip_spread_a)
    img = strip(mic, apix, axis_deg, s.strip_spread_a / abs(math.tan(math.radians(tilt_deg)))) if on_strip else mic
    fit = pp.estimate_ctf(img, apix, optics, res_lo=s.res_lo_a, res_hi=s.res_hi_a,
                          df_range=df_range or (s.df_min_a, s.df_max_a))
    if on_strip:
        fit = replace(fit, angle=float((fit.angle + axis_deg) % 180.0))
    return fit
```

</details>

[celeris/tomo_preprocess.py lines 175-189 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_preprocess.py#L175-L189)

The defocus plane on tilts above 10°: look for `slope_perp`, the plane's gradient projected on the direction
perpendicular to the axis.

<details><summary><code>celeris.tomo_preprocess.fit_tilt</code> · celeris/tomo_preprocess.py:192 · 51 lines</summary>

```python
def fit_tilt(img: torch.Tensor, apix: float, optics: Optics, tilt: float, axis: float, s: TomoMotionCtfSettings,
             df_range=None, log=None, retry_wide: bool = True) -> dict:
    """CTF of one tilt (tilt_ctf) and, above 10 deg, the defocus slope perpendicular to the tilt axis
    (patch_defocus: plane through 3 x 3 regions). A fit in a nominal window (_df_range) that cannot be trusted
    (pipeline.ctf_fit_failed: no Thon ring agrees, no ring window holds against decoy defoci, or the defocus sits at
    the window's bound - the true one outside it)
    is fitted again over the whole range (_wide_range) and that fit kept when it can be trusted (not with
    retry_wide off: the series-consistency refit near the series' median)."""
    fit = tilt_ctf(img, apix, optics, tilt, axis, s, df_range)
    wide = _wide_range(s, df_range) if retry_wide else None
    if wide is not None:
        from .pipeline import ctf_fit_failed
        why = ctf_fit_failed(fit, s.res_lo_a, df_range)
        if why:
            f2 = tilt_ctf(img, apix, optics, tilt, axis, s, wide)
            ok = not ctf_fit_failed(f2, s.res_lo_a, wide)
            if log:
                log(f"tilt {tilt:+.1f}°: fit in {df_range[0]:.0f}-{df_range[1]:.0f} Å untrusted ({why}); over "
                    f"{wide[0]:.0f}-{wide[1]:.0f} Å: {0.5 * (f2.defocus_u + f2.defocus_v):.0f} Å, fit "
                    f"{f2.fit_res_a:.1f} Å" + (" - kept" if ok else " - not trusted either: the window's fit kept"))
            if ok:
                fit = f2
    out = dict(defocus_u=fit.defocus_u, defocus_v=fit.defocus_v, defocus_angle=fit.angle, ctf_fit_res_a=fit.fit_res_a,
               ctf_score=fit.score)
    if getattr(s, "sample_tilt", False):
        try:
            from . import ctfthick
            m = ctfthick.measure(img, apix, optics, fit, res_lo=20.0, res_hi=max(4.0, 2.1 * apix))
            nan = float("nan")
            out.update(thickness_max_a=m["thickness_normal_a"] if m["measured"] else nan,
                       sample_tilt_deg=m["tilt_deg"] if m["tilt_deg"] is not None else nan,
                       sample_axis_deg=m["axis_deg"] if m["axis_deg"] is not None else nan)
            if ctfthick.research():                  # (CELERIS_THICKNESS_FIT: the fit itself, a research reading)
                out.update(thickness_fit_a=m["thickness_normal_a"] if m["measured"] else nan,
                           thickness_node_seen=1.0 if m["node_seen"] else 0.0)
        except Exception as e:                       # a sample-tilt measurement never fails a job
            if log:
                log(f"sample tilt skipped at {tilt:+.1f}° ({e!r})")
    if s.measure_gradient and abs(tilt) >= 10:
        try:
            pz = pp.patch_defocus(img, apix, optics, fit, grid=3, res_lo=s.res_lo_a, res_hi=max(s.res_hi_a, 8.0),
                                  span_a=6000.0, step_a=50.0)
            a = math.radians(axis)
            _, bx, by = pz["plane"]
            se = pz["plane_se"]
            out.update(slope_perp=bx * math.cos(a) + by * math.sin(a),
                       slope_perp_se=math.hypot(se[1] * math.cos(a), se[2] * math.sin(a)), slope_x=bx, slope_y=by)
        except Exception as e:                       # a geometry check never fails a job
            if log:
                log(f"defocus plane skipped at {tilt:+.1f}° ({e!r})")
    return out
```

</details>

[celeris/tomo_preprocess.py lines 192-242 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_preprocess.py#L192-L242)

The geometry check: a weighted regression of those slopes on $\tan\theta$; `hand_from_ctf` is only set when the slope
is more than 3 standard errors from zero.

<details><summary><code>celeris.tomo_preprocess.gradient_check</code> · celeris/tomo_preprocess.py:1262 · 17 lines</summary>

```python
def gradient_check(ts_set: TiltSeriesSet) -> dict:
    """Regression of the measured defocus slope perpendicular to the tilt axis on tan(tilt): slope_vs_tan (about +1
    or -1 when the geometry and the defocus agree; its sign follows the hand) and its standard error."""
    t = np.radians(ts_set.tilts["tilt_deg"].astype(np.float64))
    y = ts_set.column("slope_perp").astype(np.float64)
    se = ts_set.column("slope_perp_se").astype(np.float64)
    ok = np.isfinite(y) & np.isfinite(se) & (se > 0) & np.asarray(ts_set.tilts["enabled"], bool)
    if ok.sum() < 4:
        return {}
    x, w = np.tan(t[ok]), 1 / se[ok] ** 2
    k = float((w * x * y[ok]).sum() / (w * x * x).sum())
    r = y[ok] - k * x
    s2 = float((w * r * r).sum() / max(1, ok.sum() - 1))
    se_k = math.sqrt(s2 / (w * x * x).sum())
    # RELION: defocus = central defocus + hand x depth (camera z), so a slope along +tan(tilt) means hand -1
    hand = (-1 if k > 0 else 1) if abs(k) > 3 * se_k else None
    return dict(slope_vs_tan=round(k, 3), slope_vs_tan_se=round(se_k, 3), hand_from_ctf=hand, tilts_used=int(ok.sum()))
```

</details>

[celeris/tomo_preprocess.py lines 1262-1278 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_preprocess.py#L1262-L1278)

The dose weights of the frames (shared with MotionCtf): the critical exposure, then the normalisation $\sum q^2 = n$
computed as a geometric series.

<details><summary><code>celeris.preprocess.dose_weights</code> · celeris/preprocess.py:628 · 27 lines</summary>

```python
def dose_weights(n: int, dose_per_frame: float, k: torch.Tensor, pre_dose: float = 0.0,
                 kv: float = 300.0, frames: range | None = None, model: int = DOSE_MODEL) -> torch.Tensor:
    """Grant & Grigorieff (2015) exposure filter per frame, (n, *k.shape), scaled so that sum_i w_i^2 = n at
    every frequency (the dose-weighted sum keeps the noise level of a plain sum). The critical exposure was measured
    at 300 kV; other voltages scale it by exposure_voltage_factor (0.802 at 200 kV). frames: only these frames
    (len(frames), *k.shape), normalised over all n (for full-size micrographs, where all n at once is half a frame
    stack)."""
    ne = 0.245 * k.clamp_min(1e-4).pow(-1.665) + 2.81                 # critical exposure (e/A^2) at 300 kV
    f = exposure_voltage_factor(kv, model)
    if f != 1.0:
        ne = f * ne
    if n < 1 or not math.isfinite(dose_per_frame) or dose_per_frame < 0:
        raise ValueError("dose weights need at least one frame and a finite, non-negative dose per frame")
    # The pre-exposure and half-frame dose multiply every weight at a frequency by the same number, which
    # cancels in the noise normalisation. Remove it before exponentiating to avoid underflow at large pre-dose.
    # sum q_i^2 is a geometric series: calculating it once per requested chunk would take n full-image
    # exponentials, making a pair-at-a-time sum quadratic in the movie's frame count.
    a = dose_per_frame / ne
    den = -torch.expm1(-a)
    q2 = torch.where(a > 0, -torch.expm1(-n * a) / den.clamp_min(torch.finfo(a.dtype).tiny),
                     torch.full_like(a, n))
    del ne, den
    ids = torch.arange(n, device=k.device, dtype=torch.float32)
    if frames is not None:
        ids = ids[list(frames)]
    q = torch.exp(-ids.view(-1, *[1] * k.dim()) * a[None] / 2)
    return q * torch.sqrt(n / q2)[None]
```

</details>

[celeris/preprocess.py lines 628-654 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/preprocess.py#L628-L654)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `bin` | 1 | Fourier binning of the frames; 2 turns super-resolution movies into physical pixels. |
| `gain` | (none) | Gain reference; its orientation is found automatically. |
| `flip_y` | auto | Mirror the frames in y: auto flips TIFF movies (RELION's convention) and reads MRC and EER as stored. The wrong value gives mirrored tomograms. |
| `patches` | 0 | Local motion grid; 0 (whole frame) suits tilt movies, which have too little dose for patches. |
| `use_movies` | on | Off: use tilt images imported from a RELION star as they are. |
| `ctf` | fit | fit every tilt, keep an imported RELION CTF where there is one, or none (the alignment does not need it; reconstruction with CTF correction and extraction do). |
| `res_lo_a` | 50 | Coarse end of the CTF fit band (Å). |
| `res_hi_a` | 6.0 | Fine end of the CTF fit band (Å): tilt images have little dose, their rings fade early. |
| `df_min_a`, `df_max_a` | 5000, 60000 | Defocus search range (Å). |
| `df_search_a` | 15000 | With a nominal defocus in the .mdoc, only ± this around it (Å), above `df_max_a` too; an untrusted fit is repeated over the whole range. |
| `df_consistency_a` | 5000 | How far a tilt may be from the series' median before it is fitted again near it (Å; 0: no second pass). |
| `strip_spread_a` | 1200 | Defocus spread allowed across the CTF strip (Å): smaller is a narrower, sharper but noisier strip. |
| `ctf_method` | strip | strip: each tilt on a strip along the axis; series: the whole series in one fit (above). |
| `measure_gradient` | on | The 3 × 3 defocus planes and the `slope_vs_tan` check. |
| `axis_search` | on | Compare the .mdoc's tilt axis with the images and the defocus gradient; one turn or mirror of it for the set. |
| `tilt_axis_deg` | (empty) | The nominal axis of every series instead of the input's (still checked with `axis_search`). |
| `dtype` | float16 | Tilt images on disk: float16 or float32. |
| `gpus` | auto | The GPU the queue runs it on. |

## Reading the results

- **Defocus per tilt** (the ctf figure of each series): in a dose-symmetric series the defocus should vary smoothly
  and stay near the target. Isolated jumps of several µm are ring aliases; the consistency pass catches most of them,
  and `ctf_from_series` counts the tilts given the median instead.
- **Fit resolution**: worse at high tilts and late in the series (thicker ice in projection, more dose). That is
  expected; the extraction and the refinement weight those tilts down anyway.
- **`slope_vs_tan`**: about $+1$ for hand $-1$, $-1$ for hand $+1$; its size is diluted by the 3 x 3 regions' noisy fits
  (EMPIAR-10164 TS_01, hand $-1$: $+0.60 \pm 0.06$). A clearly wrong sign means the hand or the axis direction is
  off by 180°: the defocus at a particle's depth will then be wrong in extraction.
- **Tilt axis** (one line on the page, `axis` in the summary): the set's axis, how it relates to the .mdoc's (for
  example "mirrored: psi = -mdoc"), the series voting for and against its line and hand, after how many series it
  was adopted, and the series refitted, turned or keeping their own axis. A series named as keeping its own axis
  disagreed clearly with the rest; look at its tilts before aligning it. "Decided per series" means that no turn or
  mirror of the nominal axis explains the images: the nominal angle itself is off, so check the .mdoc.
- **Frames** (`frames` in the summary): whether the frames were read y-flipped. A warning that the tilt images are
  mirrored against the .mdoc's frame means the tomograms will have the wrong hand: run the job again with the other
  `flip_y`, or check the hand of the picks with a template and its mirror.
- **Drift** per tilt: a few Å is normal; tens of Å on one tilt usually mean a stage that had not settled.

## Pitfalls

- **Mirrored tomograms.** A wrong `flip_y` gives tomograms of the wrong hand, and neither the axis search nor the defocus
  gradient can tell. Check with a chiral template and its mirror, or a known map, before averaging.
- **Ring aliases.** With little dose a ring alias can fit as well as the true defocus; keep `df_search_a` around the
  nominal defocus and the consistency pass on.
- **Patches on tilt movies.** A few e/Å² per tilt cannot support local patches; keep `patches` 0.
- **A series that keeps its own axis** disagreed clearly with the rest of the session; look at its tilts before aligning
  it.

## References

1. Grant T, Grigorieff N (2015) Measuring the optimal exposure for single particle cryo-EM using a 2.6 Å reconstruction of rotavirus VP6. *eLife* 4:e06980. [doi:10.7554/eLife.06980](https://doi.org/10.7554/eLife.06980)
2. Xiong Q, Morphew MK, Schwartz CL, Hoenger AH, Mastronarde DN (2009) CTF determination and correction for low dose tomographic tilt series. *Journal of Structural Biology* 168:378-387. [doi:10.1016/j.jsb.2009.08.016](https://doi.org/10.1016/j.jsb.2009.08.016)
3. Tegunov D, Cramer P (2019) Real-time cryo-electron microscopy data preprocessing with Warp. *Nature Methods* 16:1146-1152. [doi:10.1038/s41592-019-0580-y](https://doi.org/10.1038/s41592-019-0580-y)
4. Burt A, Toader B, Warshamanage R, von Kügelgen A, Pyle E, Zivanov J, Kimanius D, Bharat TAM, Scheres SHW (2024) An image processing pipeline for electron cryo-tomography in RELION-5. *FEBS Open Bio* 14:1788-1804. [doi:10.1002/2211-5463.13873](https://doi.org/10.1002/2211-5463.13873)
