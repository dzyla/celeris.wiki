# MotionCtf: from movies to micrographs with a fitted CTF

## In plain words

The microscope does not take single photographs. It records a short movie of each spot, because the sample moves a
little when the electron beam hits it. Added up as they are, the frames of the movie would give a smeared picture.

This step goes through every movie, finds out how the sample moved, shifts the frames back into place and adds them up
to one sharp picture, a **micrograph**. The beam also damages the protein as it goes on, so the later frames are used
for the coarse shape and hardly at all for the fine detail. Finally it measures how far out of focus the picture was
taken, which all later steps need ([[The contrast transfer function|ctf]]). It is the first step for every data set, and its numbers are the first
sign of whether the data are good.

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/motionctf.html#demo-motion) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). A simulated movie of 24 frames, 512 Å wide, with copies of beta-galactosidase (PDB 5A1A). The sample moves fast at first and then slower. The path is drawn five times larger than it is: dark, how the sample really moved; yellow, what was found from the noisy frames. The plot shows how much of each detail size is left after adding the frames. Here the whole picture moves as one; Celeris also follows how its parts move differently.


Three things to try:

1. **Play the movie.** In a single frame there is almost nothing to see. The program finds the path all the same, by
   sliding each frame over the sum of the others until they match best.
2. **Let the sample move further.** The plain sum becomes smeared and its fine detail is gone, while the corrected sum
   stays as it was.
3. **Set the movement to zero.** Both sums look the same, yet the blue curve is slightly lower at the finest detail: a
   path found from noisy frames is never quite exact.

## The problem

The detector records each exposure as a movie of tens of frames. The electron beam moves and warps the specimen while
it is imaged: the whole field drifts (stage, charging), and regions of the ice bend and swell differently
(beam-induced motion), most in the first frames. Summing the frames as they are blurs the image by that motion, and
the blur removes high frequencies first. At the same time every electron damages the specimen: the first frames hold
the finest detail, later ones only low-resolution signal on top of the same shot noise. And the microscope does not
record the object itself but a phase-contrast image modulated by the contrast transfer function ([[The contrast transfer function|ctf]]), which
depends on the defocus at that place. *Motion correction & CTF* (MotionCtf) turns each movie into one micrograph and
measures that micrograph's CTF. Per movie it applies the gain reference, replaces defective pixels, measures how the
specimen moved (whole frames, then a smooth local field), adds the frames back in register, weights each frame by how
much high-resolution signal radiation damage has left in it, fits defocus and astigmatism to the Thon rings of the
power spectrum, and records how thick the ice is likely to be. Everything after it (picking, extraction, every
reconstruction) reads these micrographs and this CTF, so its numbers are the first quality check of a data set.

## The idea in simple terms

Think of a long-exposure photograph taken from a boat: each short frame is sharp but dim, and the boat rocks between
them. Lining the frames up before adding them gives a bright, sharp picture. Motion correction finds how far each frame
moved by sliding it against the others until they agree best. Dose weighting then adds the frames unequally: for fine
detail the first frames count most, because later frames have lost that detail to radiation damage; for coarse detail
every frame counts. The CTF fit reads the defocus from the rings in the micrograph's power spectrum, as a lens maker
reads a lens from its interference rings.

The picture leaves out two things the model adds: the ice does not move as one piece (each region gets its own smooth
motion), and the detector itself imprints a fixed pattern that must be removed before frames can be compared.

## The model

**Detector and gain.** A frame is counts times the gain reference $g$, the inverse of each pixel's sensitivity. A gain
in the wrong orientation prints its fixed pattern into the sum instead of removing it, so MotionCtf finds the
orientation itself, among the 8 flips and rotations of the gain, each also inverted (some files hold the reciprocal).
On the job's first movie its frames are dealt into three parts by frame number. The first part chooses: the
orientation whose relative pixel deviations (from a 33-pixel local mean) correlate most negatively with the part's,
since a gain that flattens the frames is the reciprocal of the detector's sensitivity. The other two parts judge: their
counting noise is independent, so the covariance of their relative deviations is the movie's fixed pattern, measured
once without the gain and once with it. The gain is applied only when it lowers that fixed-pattern variance by at least
5 standard errors, and by at least 5 standard errors more than every other distinct orientation would. Otherwise it is
not applied, and the job records the orientation as *unmatched*: the file is another detector's gain, the frames are
gain-corrected already, the gain adds more pattern than it removes, or one movie's pattern is too weak to judge. The
run log, the summary and the gain card say so.

Defective pixels are replaced by the mean of the good ones: hot pixels have more counts over the movie than the
Poisson spread allows ($n > \mu + 10\sqrt{\mu} + 10$), dead pixels and columns far fewer than their own neighbourhood
($n \leq \mu_{loc} - 10\sqrt{\mu_{loc}}$, judged against the local mean so that a grid bar stays), plus the gain's own
defects: zero or non-finite pixels, pixels more than 100 times above or below the gain's median, and pixels far from
the mean of their neighbourhood.

**Motion.** Frame $i$ is the specimen shifted by $s_i(x, y)$. In Fourier space a shift is a phase ramp ([[Fourier transforms, sampling and filters|fourier]]),
so the aligned sum is

$$S(\mathbf{k}) = \sum_i F_i(\mathbf{k})\, e^{2\pi i\, \mathbf{k} \cdot s_i}$$

The whole-frame shift $s_i$ is found by cross-correlating each frame with the sum of all *other* frames (leave-one-out:
a frame's own shot noise would otherwise pull it towards zero shift), low-passed by a B-factor filter
$e^{-B k^2 / 4}$ ($B$ = 1,500 Å² on a copy binned to about 4 Å per pixel; the peak found to sub-pixel accuracy by a
parabola). The shifts are kept zero-mean over the frames: positions refer to the frame average. (RELION anchors frame
1 instead, so positions differ from RELION's by the mean drift.)

Local motion is then measured on a grid of patches (`patches` per side, 5 by default) of the globally aligned frames,
the same way ($B$ = 500 Å², at about 2.6 Å per pixel, within 40 Å). The residual shifts are fitted by a smooth
polynomial model, as in MotionCor2 (Zheng et al. 2017), which RELION also implements (Zivanov et al. 2018); Warp fits
a spatio-temporal grid of shifts instead (Tegunov and Cramer 2019). With $(x, y)$ the position scaled to $-1 \ldots 1$
and $t$ the frame time scaled to $0 \ldots 1$, per axis

$$s(x, y, t) = \sum_{p=1}^{6} \sum_{j=0}^{3} c_{pj}\, \phi_p(x, y)\, t^j \qquad \phi = (1, x, y, x^2, xy, y^2)$$

24 coefficients per axis, solved by least squares in float64, twice, the second time without the patch shifts beyond 3
robust standard deviations of the first fit. The model is made exactly zero-mean over the frames at every position.
The sums are then built from overlapping 512-pixel tiles (half-tile steps, $\sin^2$ weights that add up to 1), every
frame of a tile shifted by the global shift plus the model at the tile's centre.

**Dose weighting.** Grant and Grigorieff (2015) measured how fast the signal at spatial frequency $k$ (Å⁻¹) fades
with exposure: amplitudes fall as $e^{-N / 2N_e(k)}$ with the critical exposure

$$N_e(k) = 0.245\, k^{-1.665} + 2.81 \quad \mathrm{e^-/\AA^2} \qquad (300\ \mathrm{kV})$$

For other voltages MotionCtf scales $N_e$ by $\beta^2(V) / \beta^2(300\ \mathrm{kV})$, on the assumption that damage
follows the scattering cross-section: 0.802 at 200 kV, 0.571 at 120 kV. This is an extrapolation, not a measurement;
Grant and Grigorieff expect the critical exposure to be about 25 % lower at 200 kV. Frame $i$, which starts after
$N_i = i\, D_f$ of exposure ($D_f$ the dose per frame), gets the weight

$$w_i(k) = e^{-N_i / 2 N_e(k)} \sqrt{\frac{n}{\sum_j e^{-N_j / N_e(k)}}}$$

normalised so that $\sum_i w_i^2 = n$ at every frequency: the dose-weighted sum has the noise level of a plain sum,
only its signal is reweighted. A pre-exposure (frames left out with `first_frame`) multiplies every weight at a
frequency by the same number and cancels in that normalisation. Two sums are written: the plain aligned sum (used to
fit the CTF: dose weighting would flatten the Thon rings it fits) and the dose-weighted sum (the micrograph every later
job reads). The dose-weighted sums of the even and of the odd frames are kept too: they share the signal but not the
noise, so their Fourier ring correlation measures how well the frames were aligned.

**CTF.** The amplitude spectrum is modelled as a smooth background plus a smooth envelope times the squared CTF, the
polynomials solved exactly for each candidate defocus and the candidates searched on grids ([[The contrast transfer function|ctf]] gives the model,
the search and a simulated example). The fit band is `ctf_res_lo_a` to `ctf_res_hi_a` (30 to 4.2 Å), and sharp peaks
(layer lines, crystalline-ice spots) are left out.

**Fit resolution** says how far out the fitted CTF really matches rings. The background-subtracted spectrum is
correlated with $\sin^2 \chi$ in windows of two rings (following the fitted, astigmatic phase at every pixel), and the
fit resolution is where two consecutive windows stop being significant: their correlation is below $3/\sqrt{N}$ ($N$
pixels in the window) or below 3 times the correlation that eight *decoy* CTFs (defocus times 0.55 to 2) find in what
the fit leaves over. Structure the fit misses (filament layer lines, the edge of the ice ring) correlates with any ring
pattern; after a right fit only noise is left. The estimate also stops where the fitted envelope stops behaving like
one (falls below 1 % of its low-resolution value, or rises again).

**When a fit is not trusted.** A fit is marked failed for one of four reasons: no ring agrees with it (its fit
resolution is the band's low end); its defocus lies within 3 % of a bound of the search range; no ring window holds
against the decoys; or two halves of the micrograph do not reproduce it. Fewer than 2 Thon rings in the band (data close
to focus) is a warning: the smooth background can then absorb the broad CTF hump. [[Curate: which micrographs go on to picking|curate]] leaves out the first two
kinds by default and keeps the other two as warnings.

**Local defocus.** The micrograph is cut into $3 \times 3$ regions (`patch_ctf_grid`), each region's spectrum scored
for defocus offsets within ±2,000 Å of the global fit, and a plane $\delta(x, y) = a + b_x x + b_y y$ fitted to the
offsets, weighted by each region's score (Mindell and Grigorieff 2003). Its tilt is $\arctan \sqrt{b_x^2 + b_y^2}$; it
is *significant* when the slope exceeds 3 standard errors. With `patch_ctf` auto the particles get the plane when it
is significant and its tilt is between 5° and 30°. The 5° limit comes from HCN1 (EMPIAR-10081, 300 micrographs), whose
micrographs hold both: against CtfRefine's per-particle defocus, the planes of 5° or more cut the rms difference from
180 to 71 Å, while significant planes under 5° made it worse (60 to 66 Å without the plane, 74 to 93 Å with it).

A plane steeper than 30° is not believed on its own. Its significance $z = |b| / \sigma_b$ measures how well the
regions agree on a plane, not that its tilt is right, and with few regions its null distribution has a heavy tail: on
pure noise $P(z > 12)$ is 8.4 % with 4 regions, 1.5 % with 5, 0.3 % with 6 and 0.1 % with 7. Untilted data read up to
$z$ = 7.2 (tobacco mosaic virus, EMPIAR-13339). With `steep_planes` tilted (the default) a steep plane is used only when
the collection itself is tilted: at least 10 micrographs, and at least half of the micrographs measured on 7 or more
regions, read a plane between 30° and 65° at $z \geq 12$, and 80 % of these lie within 6° of their median tilt and 20°
of their mean direction. A micrograph's own steep plane is then used when it meets the same limits. The verdict is
taken again as micrographs arrive; when it changes, an Extract job re-extracts its earlier micrographs with their
planes at the same picks (the particles keep their ids). On EMPIAR-10097 (influenza haemagglutinin on grids tilted by
40°, 100 micrographs), 85 micrographs got a steep plane (median 42°); reconstructed at the poses of one refinement, the
map went from 4.72 to 4.59 Å, and its map-model FSC at 0.5 against PDB 6WXB from 8.53 to 7.66 Å.

The verdict holds for the whole job. A session that collects untilted and tilted micrographs together is read as
tilted only while at least half of its measured micrographs are steep; below that its tilted micrographs get their
central defocus. When the verdict is lost after particles were cut with steep planes, those particles are left as they
are, and the Extract summary and the Live card warn; a new Extract job on the same picks gives them the central
defocus. For such sessions a separate MotionCtf job per tilt keeps each verdict apart.

**Ice.** Two indices, neither needing a vacuum image. Electrons scattered outside the objective aperture or the energy
filter's slit are lost, $I = I_0 e^{-t / \Lambda}$, so relative to the brightest micrographs of the job (the 98th
percentile of the recorded counts per Å², $I_{ref}$)

$$t - t_{ref} = \Lambda \ln \frac{I_{ref}}{I}$$

with $\Lambda$ = `ice_mfp_a` = 1,770 Å by default. Rice et al. (2018) measured two coefficients on a Titan Krios at
300 kV: 395 nm, the inelastic mean free path for an energy-filter slit of 15 eV, and 322 nm for the intensity lost
outside a 100 µm objective aperture on that energy-filtered instrument. The default combines the two as
$1/\Lambda = 1/(3950\ \mathrm{\AA}) + 1/(3220\ \mathrm{\AA})$. The paper gives no such combination: it is this
program's assumption, and the result is a relative thickness for comparing the micrographs of one data set, not a
calibrated one. Without an energy filter only scattering outside the aperture removes electrons, and the coefficient
Rice et al. measured there is far longer (3,329 nm with a 100 µm aperture). With the default constant such data read
too thin by a factor of about 19; set `ice_mfp_a` to the value for the instrument. The second index is the water
ring: vitreous ice scatters into a diffuse ring at 3.7 Å, and its excess over the background (in %) grows with
thickness, but also with how well 3.7 Å is transferred, so it too is a relative index within one data set.

**The detector's fixed pattern.** Pixel $p$ records $s_p I_p$ electrons on average, with a sensitivity $s_p$ that is
the same in every frame of every movie; the gain reference is $g_p = 1 / s_p$. Over a set of movies $M$ the per-pixel
sum is

$$S_p = \sum_{m \in M} n_{mp} \approx s_p\, b_p \sum_m c_{mp} + \epsilon_p$$

with $b_p$ the beam's smooth profile, $c_{mp}$ the specimen (different in every movie) and $\epsilon_p$ counting
noise. Dividing $S_p$ by its mean $\bar S_p$ over a box around $p$ removes the beam; the relative deviation
$d_p = S_p / \bar S_p - 1$ holds the pattern $\delta_p = s_p / \bar s_p - 1$ plus noise. With two independent halves
$A$ and $B$ of the movies (alternate movies),

$$\mathrm{cov}(d^A, d^B) = \mathrm{var}(\delta) + \mathrm{cov}(\epsilon^A, \epsilon^B) = \mathrm{var}(\delta)$$

since the halves' noise is independent: the fixed pattern's rms $\sqrt{\mathrm{cov}(d^A, d^B)}$ needs no noise model.
The check multiplies the sums by the job's gain first: what remains is the pattern the gain leaves. Its standard error
comes from a jackknife over 16 strips of the frame.

**Estimating the gain** (`gain` *estimate*). The same sums estimate $s$. Split $d$ into column means $c_x$, row means
$r_y$ and the rest $e_{xy}$, and do the same for the halves. For each part the halves give its signal variance
$\sigma_s^2 = \mathrm{cov}(A, B)$ and the noise variance of the full sum $\sigma_n^2 = \mathrm{var}(A - B) / 4$; the
posterior mean under a Gaussian pattern weights the part by $w = \sigma_s^2 / (\sigma_s^2 + \sigma_n^2)$:

$$\hat s_{xy} = 1 + w_c\, c_x + w_r\, r_y + w_e\, e_{xy}, \qquad \hat g = 1 / \hat s$$

scaled to a mean of 1 (Afanasyev et al. 2015 estimate a gain from the images in a related way). An estimate from few
movies is weighted towards no gain and is never worse than none in expectation. A detector that changes during the
session shows in the time-ordered chunks of the sample: across a change the chunks' deviations correlate less than
within either side. With $\bar C_{LR}$ the mean covariance of chunk pairs across a boundary and $\bar C_{LL}$,
$\bar C_{RR}$ those within the left and the right side,

$$\rho = \frac{\bar C_{LR}}{\sqrt{\bar C_{LL}\, \bar C_{RR}}}$$

is about 1 for one pattern. The boundary with the lowest $\rho$ is a change point when $\rho$ is below 0.9 and five
jackknife standard errors below 1; one gain is written per segment, and each movie near the change is put on the side
its own deviation map matches.

**Sample tilt (lamellae).** With `sample_tilt` on, the tilt of the sample is measured as CTFFIND5 does (Elferich et
al. 2024): the defocus plane of $4 \times 4$ regions (as for the local defocus) gives the tilt angle, $\arctan$ of its
slope, and the tilt axis, perpendicular to its gradient. On 25 tilt images of lamellae (EMPIAR-11854, ER-HoxB8 cells,
2.087 Å/px) the tilt angle differed from CTFFIND5's by 2.8° on average and the axis by 3.5° (median, 18 images tilted
more than 8°).

The same option gives an upper bound on the sample's thickness. A sample of thickness $t$ holds scatterers at every
defocus from $\Delta f - t/2$ to $\Delta f + t/2$, so its power spectrum is the thin-sample $\mathrm{CTF}^2$ averaged
over that range (McMullan et al. 2015):

$$\mathrm{CTF}_t^2(k) = \frac{1}{2} \left[1 - \mathrm{sinc}(\xi)\, \cos 2\chi(k)\right], \quad \xi = \pi \lambda t k^2$$

with $\chi$ the CTF's phase and $\mathrm{sinc}(x) = \sin x / x$. The Thon rings fade towards the first node,
$|k|^2 = 1 / (\lambda t)$ (for 200 nm at 300 kV: 6.3 Å). Each tile's spectrum is read at
$k \sqrt{\Delta f / \Delta f_{tile}}$ so that its rings fall on those of the mean defocus (the tilt-corrected spectrum),
and $t$ is fitted to it with the CTF fit's model, the envelope linear in $|k|$ so that the fading of the rings places
the node. Rings also fade for other reasons (a low exposure, motion), and then before the node; the node therefore
lies at or beyond where it was placed, and the sample is at most that thick. This bound (the beam's path, and times the
cosine of the tilt the thickness normal to the sample) is what is reported; on the 28 images above it lay above the
thickness measured in the series' tomograms on every image. Reading the fitted thickness as a measurement is a research
option (environment `CELERIS_THICKNESS_FIT=1`, off by default) until a data set with a known thickness validates it.

## A worked example

Figure 1 is a simulated 40-frame movie. The whole frame drifts 22 Å (path length over the 40 frames), fast in the first frames and then steadily; the
shifts are drawn relative to the frame average, the convention MotionCtf uses. On a $5 \times 5$ patch grid the ice
also domes outward by up to 2 Å after the global drift is removed, and each patch's measured shift carries 0.35 Å of
noise per axis. The smooth model, 24 coefficients per axis, follows the doming and leaves a residual of 0.50 Å rms,
the noise that was added.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/motion-drift.svg"><img src="figures/motion-drift.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* Left: the whole-frame drift of a simulated 40-frame movie, relative to the frame average, coloured from the first frame (dark) to the last. Right: local motion on a 5 × 5 patch grid after the global drift is removed (magnified; scale bar 2 Å): measured shifts with 0.35 Å of noise per axis (grey points, every fourth frame) and the smooth model fitted by `celeris.preprocess.MotionModel` (lines, ending at the last frame).


Figure 2 is dose weighting for a movie of 50 e⁻/Å² in 40 frames. At 20 Å the critical exposure is 39 e⁻/Å² and the
weights fall only from 1.3 to 0.7 over the movie. At 3 Å it is 4.3 e⁻/Å²: the first frame gets a weight of 3.2, the tenth 0.9, and the
last frames almost nothing, because their 3 Å signal is gone while their noise is not.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/dose-weights.svg"><img src="figures/dose-weights.light.svg" alt="Figure 2" width="100%"></picture>

*Figure 2.* Left: the critical exposure $N_e$ of Grant and Grigorieff (2015) at 300 kV against resolution; an amplitude halves after an exposure of $2 N_e \ln 2$. Right: the weights of the 40 frames of a 50 e⁻/Å² movie at 20, 6 and 3 Å, from `celeris.preprocess.dose_weights`; at every frequency the squared weights add up to the number of frames.


## The algorithm

For each movie (several movies at once on several GPUs, decoding in worker processes):

1. Read the frames (TIFF, MRC, or EER fractions of `eer_grouping` hardware frames), keep `first_frame` to
   `last_frame`, mirror in y with `flip_y`. A movie with fewer frames than the job's first is refused as truncated.
   On a spinning disk (`movie_read`) one thread reads the files one after another, whole, and the decoding processes
   decode the bytes from memory, so that the disk head does not alternate between files.
2. Find the gain's orientation on the first movie, and the defective pixels (with `gain` *none*: neither, and no
   fixed-pattern check). With `gain` *estimate*, before the first
   movie: read the sample (`gain_movies`, evenly over the session), group it by frame size, look for change points,
   write one gain per segment. Every movie's raw frame sum also goes into the fixed-pattern check, evaluated at 6
   movies, at every doubling and every 200 movies.
3. Correct each frame (gain, defects) and Fourier-crop it by `bin` (2 for super-resolution frames to physical
   pixels: exact Fourier binning, [[Fourier transforms, sampling and filters|fourier]]).
4. Whole-frame shifts on a copy cropped to about 4 Å per pixel: up to 10 rounds of leave-one-out correlation, stopping
   when no frame moves by more than 0.05 pixel.
5. With `patches` > 0: residual shifts of the patches, the smooth model fitted to them, the plain, dose-weighted, even
   and odd sums built tile by tile. Without: the sums from the whole-frame shifts.
6. CTF of the plain sum in the fit band, sharp peaks left out: a log-spaced scan of 400 defoci without astigmatism,
   then astigmatism, then small steps in $\Delta f_U$, $\Delta f_V$, $\alpha$; the fit resolution and the checks.
7. A fit that is not trusted is flagged; with `ctf` flip such a micrograph is not phase-flipped at all (defocus stored
   as 0), because flipping by a wrong defocus inverts whole bands of every particle on it.
8. Local defocus plane, ice indices, exposure; the dose-weighted sum written (float16 by default), its statistics and
   CTF into the catalog.

**Refit CTF (keep motion correction)** (RefitCtf) runs steps 6 to 8 again on the micrographs of an existing MotionCtf
job, with new CTF settings and the same fitting code, and keeps the source's motion values. The plain sum of step 5 is
not kept, so a refit fits the dose-weighted sum. Dose weighting keeps the zero frequency and damps the high
frequencies, so the defocus agrees with the source's to tens of Å and the ice-ring index reads a few percent lower:
compare ice values within one job.

## In the code

Frame alignment: the leave-one-out correlation (`tot - fi`), the B-factor filter, the zero-mean shifts. The same
function aligns all patches of a micrograph in one batch.

<details><summary><code>celeris.preprocess.align_frames</code> · celeris/preprocess.py:682 · 56 lines</summary>

```python
def align_frames(F: torch.Tensor, apix: float, bfactor: float = 1500.0, n_iter: int = 10,
                 max_shift_a: float = 150.0, chunk: int = 8, bfactor_final: float = 1.0, group: int | None = None,
                 device=None) -> torch.Tensor:
    """Rigid shift (x, y) in A per frame that aligns frame spectra F (n, ny, nx//2+1) to the sum of the other
    frames (leave-one-out, so a frame's own noise does not pull it to zero shift). Correlations are B-factor
    filtered (low-pass) and searched within max_shift_a of the current shift. F may carry a batch dimension
    (B, n, ny, nx//2+1), e.g. all patches of a micrograph at once: shifts (B, n, 2), one GPU pass for all.
    bfactor_final < 1: the B-factor steps down over the first iterations to bfactor x bfactor_final (B, sqrt(B B_f),
    B_f, then B_f until the shifts settle).
    group: batch entries aligned together (default all; motion_correct's memory plan, _motion_plan, gives fewer when
    all do not fit beside the frame stack); every iteration still covers all of them and the stop test is over all,
    so each batch entry gets the same iterations either way. device: where the work runs (default F's: F may stay in
    host memory, each group's spectra then go to the device once per iteration)."""
    single = F.dim() == 3
    if single:
        F = F[None]
    B, n, ny, nh = F.shape
    nx = 2 * (nh - 1)
    dev = F.device if device is None else torch.device(device)
    g = B if not group else max(1, min(B, int(group)))
    ky, kx = _grid(ny, nx, apix, dev)
    k2 = ky ** 2 + kx ** 2
    sched = [bfactor] if bfactor_final >= 1 else [bfactor, bfactor * math.sqrt(bfactor_final), bfactor * bfactor_final]
    sh = torch.zeros(B, n, 2, device=dev)                                # (x, y) A
    rad = int(min(ny, nx) // 2 - 2)
    lim = min(rad, int(max_shift_a / apix) + 2)
    for it in range(n_iter + len(sched) - 1):
        filt = torch.exp(-sched[min(it, len(sched) - 1)] * k2 / 4)
        upd = torch.zeros_like(sh)
        for b0 in range(0, B, g):
            b1 = min(B, b0 + g)
            Fg, Bg = F[b0:b1].to(dev), b1 - b0
            # the shifted spectra, one chunk of frames at a time (the phase ramps of one chunk, not of the whole stack
            # beside it and its shifted copy: the same products, element by element)
            Fs = torch.empty_like(Fg)
            for i in range(0, n, chunk):
                j = min(n, i + chunk)
                Fs[:, i:j] = Fg[:, i:j] * _shift_phase(ky, kx, sh[b0:b1, i:j, 1].reshape(-1),
                                                       sh[b0:b1, i:j, 0].reshape(-1)).view(Bg, j - i, ny, nh)
            del Fg
            tot = Fs.sum(1, keepdim=True)
            for i in range(0, n, chunk):
                fi = Fs[:, i:i + chunk]
                cc = torch.fft.irfft2((tot - fi) * fi.conj() * filt, s=(ny, nx))
                cc = torch.fft.fftshift(cc, dim=(-2, -1))
                c = cc[..., ny // 2 - lim: ny // 2 + lim + 1, nx // 2 - lim: nx // 2 + lim + 1]
                k = c.shape[1]
                dy, dx = _peak(c.reshape(Bg * k, *c.shape[-2:]))
                upd[b0:b1, i:i + k, 0], upd[b0:b1, i:i + k, 1] = (dx * apix).view(Bg, k), (dy * apix).view(Bg, k)
            # (fi, cc and c are views of Fs: dropped too, or Fs lived on into the next iteration beside its successor)
            del Fs, tot, fi, cc, c
        sh = sh + upd
        sh = sh - sh.mean(1, keepdim=True)
        if it >= len(sched) - 1 and float(upd.abs().max()) < 0.05 * apix:
            break
    return sh[0] if single else sh
```

</details>

[celeris/preprocess.py lines 682-737 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/preprocess.py#L682-L737)

The local motion model: the basis $\phi_p(x, y)\, t^j$, the two rounds with outliers dropped, and the zero-mean
correction of the $t^0$ terms.

<details><summary><code>celeris.preprocess.MotionModel</code> · celeris/preprocess.py:740 · 44 lines</summary>

```python
class MotionModel:
    """Smooth local motion (a polynomial in space and time, as in Zheng et al. 2017): the shift of the frame at time t (0..1) at position (x, y) (-1..1
    over the micrograph) is sum_ij c_ij * s_i(x, y) * t^j with s = 1, x, y, x^2, xy, y^2 and j = 0..3, per axis,
    fitted by least squares (two rounds, outliers beyond 3 MAD dropped) to shifts measured on patches."""
    SPACE = 6
    TIME = 4

    def __init__(self, xy: torch.Tensor, t: torch.Tensor, r: torch.Tensor):
        """xy (P, 2) patch centres in -1..1, t (n,) frame times in 0..1, r (P, n, 2) measured shifts (A)."""
        X = self._basis(xy, t).reshape(-1, self.SPACE * self.TIME)                   # (P*n, 24)
        y = r.reshape(-1, 2)
        keep = torch.ones(len(y), dtype=torch.bool, device=y.device)
        # float64 normal equations with a tiny ridge (solve_ex: no host sync), not float32 lstsq: the same answer on
        # the CPU and GPU, also when the basis is rank deficient (2 x 2 patches, patches dropped as outliers), where
        # the GPU's lstsq (gels) returned shifts of ~1e6 A and the CPU's (gelsy) another solution
        Xd, yd = _f64(X, y)
        for _ in range(2):
            w = keep.to(Xd.device).to(Xd.dtype)[:, None]      # (move first: MPS takes no float64 copy)
            G = Xd.T @ (Xd * w)
            G = G + torch.eye(len(G), dtype=G.dtype, device=G.device) * (1e-10 * G.diagonal().mean() + 1e-30)
            self.c = torch.linalg.solve_ex(G, Xd.T @ (yd * w))[0].to(y.device, torch.float32)   # (24, 2)
            res = (X @ self.c - y).norm(dim=1)
            mad = res[keep].median() * 1.4826 + 1e-6
            keep = res < 3 * mad + 0.5
        # the shifts are relative to the frame average (patch and whole-frame shifts have zero mean over the frames):
        # so is the model at every position, exactly. A fit without the dropped outliers has a small time-independent
        # part (a static warp of the micrograph; up to 0.8 A at the corners with 3 of 25 patches off in a test), which
        # the t^0 terms take out here. Anchoring at a frame instead (zero shift at t = 0) would change the convention
        # (RELION's: frame 1), moving positions by the drift
        mt = torch.stack([(t ** j).mean() for j in range(self.TIME)])                # (4,) frame means of t^j
        c = self.c.view(self.SPACE, self.TIME, 2)
        c[:, 0] -= (c * mt[None, :, None]).sum(1)
        self.rms = float((X[keep] @ self.c - y[keep]).pow(2).sum(1).mean().sqrt())
        self.n_used = int(keep.sum())

    def _basis(self, xy, t):
        x, y = xy[:, 0], xy[:, 1]
        sp = torch.stack([torch.ones_like(x), x, y, x * x, x * y, y * y], 1)          # (P, 6)
        tm = torch.stack([t ** j for j in range(self.TIME)], 1)                       # (n, 4)
        return sp[:, None, :, None] * tm[None, :, None, :]                            # (P, n, 6, 4)

    def __call__(self, xy: torch.Tensor, t: torch.Tensor) -> torch.Tensor:
        """Shifts (P, n, 2) at positions xy (P, 2) and times t (n,)."""
        return self._basis(xy, t).reshape(len(xy), len(t), -1) @ self.c
```

</details>

[celeris/preprocess.py lines 740-783 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/preprocess.py#L740-L783)

The exposure filter and its normalisation (the closed-form geometric series `q2` is $\sum_j e^{-N_j / N_e}$):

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

The CTF model's least squares and the search over defocus, astigmatism and angle:

<details><summary><code>celeris.preprocess._fit_score</code> · celeris/preprocess.py:1872 · 35 lines</summary>

```python
def _fit_score(y, c2, B, de: int | None = None):
    """y (P,) data, c2 (m, P) candidate CTF^2, B (P, d) smooth basis. Fits y ~ B a + (B e) * c2 by least squares
    (background and envelope smooth in k) and returns the explained fraction of variance (m,).
    Normal equations in float64, built from GEMMs over P without forming the design matrices X = [B, B c2]
    (m, P, 2d): X^T X = [[B^T B, B^T C B], [B^T C B, B^T C^2 B]] with C = diag(c2), the products from c2 @ (B_a B_b)
    (P, d^2), and the residual from y^T y - sol^T X^T y; solve_ex: no host sync. Same optima as the float32 batched
    lstsq it replaces on the GPU (8 beta-gal micrographs: identical defocus, astigmatism, angle, fit resolution and
    score, patch tilt within 0.001 deg), estimate_ctf + patch_defocus 2.4 -> 0.4 s per micrograph. On the CPU that
    lstsq (gelsy, rcond eps * P) dropped basis columns and found other optima (defocus 4.6 instead of 10.9 um). Float32
    normal equations moved the optima. de: the envelope takes B's first de columns (a lower degree than the
    background's; default all)."""
    dev = y.device
    yd, cd, Bd = _f64(y, c2, B)
    m, d = len(cd), Bd.shape[1]
    de = d if de is None else min(d, int(de))
    BB = (Bd[:, :, None] * Bd[:, None, :]).reshape(len(Bd), d * d)                       # (P, d^2)
    mm = gpu.long_mm                                                                     # (rocBLAS: split K by hand)
    cB = mm(cd, BB).view(m, d, d)[:, :, :de]                                             # B^T C Be
    G = torch.cat([torch.cat([mm(Bd.T, Bd).expand(m, d, d), cB], 2),
                   torch.cat([cB.transpose(1, 2), mm(cd * cd, BB).view(m, d, d)[:, :de, :de]], 2)], 1)
    r = torch.cat([mm(Bd.T, yd[:, None])[:, 0].expand(m, d), mm(cd, Bd[:, :de] * yd[:, None])], 1)  # X^T y
    sol = torch.linalg.solve_ex(G, r[..., None])[0][..., 0]
    rss = yd @ yd - (sol * r).sum(1)
    sc = 1 - rss / len(yd) / yd.var()
    sc = torch.where(torch.isfinite(sc), sc, torch.zeros_like(sc))   # (a singular candidate explains nothing: NaN
    #                                                                   would win _search_ctf's `<= best` test)
    if CTF_ENVELOPE != "free":                       # the Thon-ring amplitude (Be e) is never negative
        e = sol[:, d:]
        if CTF_ENVELOPE == "mean":
            ok = e @ Bd[:, :de].mean(0) > 0
        else:                                          # "min": on 32 points across the band (B's kn: 0 .. 1)
            g = _basis(torch.linspace(0, 1, 32, device=Bd.device, dtype=Bd.dtype), de - 1)
            ok = (e @ g.T).amin(1) >= 0
        sc = torch.where(ok, sc, torch.zeros_like(sc))
    return sc.float().to(dev)
```

</details>

[celeris/preprocess.py lines 1872-1906 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/preprocess.py#L1872-L1906)

<details><summary><code>celeris.preprocess.estimate_ctf</code> · celeris/preprocess.py:1948 · 81 lines</summary>

```python
def estimate_ctf(mic: torch.Tensor, apix: float, optics: Optics, res_lo: float = 30.0, res_hi: float = 4.2,
                 df_range=(1000.0, 50000.0), tile: int = 512, deg: int = 4, spot_z: float = 6.0,
                 ice: torch.Tensor | None = None, search_deg: int | None = None,
                 env_deg: int | None = None, phase=None) -> CTFFit:
    """Per-micrograph defocus and astigmatism. The tile power spectrum (sqrt, so Thon-ring amplitude does not
    vanish under the background) is modelled as background(k) + envelope(k) * CTF^2(k, theta) with background and
    envelope low-order polynomials in |k| solved by least squares for every candidate CTF (variable projection);
    the CTF maximising the explained variance between res_lo and res_hi wins: a 1D defocus scan on circular rings,
    then astigmatism (magnitude x angle grid), then a local grid refinement. Sharp spectrum peaks (spot_mask: filament
    layer lines, ice spots) are left out. res_hi 4.2 A, just short of the 3.7 A ice ring: close to focus 30-5 A holds
    only 3-4 rings (TMV, EMPIAR-13339, 0.35-0.85 um); against CtfRefine with a +-4.5 um search, right within 300 A
    40 % -> 53 % (spot mask) -> 73 % (and 4.2 A) of 187 micrographs; HCN1 and another set (100 micrographs each): unchanged (32 / 29 ->
    33 A median). ice (h, w): P(ice) over the micrograph (junk masking: tiles mostly not ice left out, tile_keep);
    the fit's ice_share says how many were used. deg: the background degree of the ring-window test
    (_fit_resolution, deg + 2); the search's degrees are CTF_SEARCH_DEGS (search_deg: one degree only, no retry) and
    CTF_ENV_DEG (env_deg). A fit with < CTF_MIN_RINGS rings is searched again at the higher degrees (~3x the time
    for such micrographs) and replaced only when more of the retry's decoy-tested ring windows hold (lead).
    phase (lo, hi) deg: a phase plate's shift is fitted with the defocus (_search_ctf: PHASE_STEP_DEG grid in the defocus
    scan, then refined; CTFFit.phase_shift), None: no phase shift (the fit as without this argument, value for value)."""
    check_ctf_search(df_range, res_lo, res_hi)
    if phase is not None:
        phase = check_phase_range(phase)
    dev = mic.device
    keep, share = tile_keep(ice, mic.shape, tile)
    ps = power_spectrum(mic, apix, tile, keep)
    ice = ice_ring(ps, apix)
    ps = ps.sqrt()
    fy, fx = freqs(tile, dev)
    box_a = tile * apix
    k = torch.sqrt((fy[:, None] / box_a) ** 2 + (fx[None, :] / box_a) ** 2)
    ed = CTF_ENV_DEG if env_deg is None else env_deg
    rhi = max(res_hi, 2 * apix)
    from .pipeline import BOUND_RATIO
    degs = CTF_SEARCH_DEGS if search_deg is None else (search_deg,)

    def fitted(sd):                                  # search at background degree sd, then its ring windows
        starts = [] if phase is not None else None
        r = _search_ctf(ps, k, fy, fx, box_a, optics, res_lo, res_hi, df_range, sd, spot_z, ed, phase=phase,
                        starts=starts)
        out = (sd, r) + _fit_resolution(ps, k, r[1], r[2], r[3], optics, fy, fx, box_a, res_lo, deg, keep=~r[4],
                                        ph=r[5])
        if starts is None:
            return out
        # phase plate: the start whose rings hold best (PHASE_CHOICE), those inside the defocus range first (a start
        # walked out of it fails at a bound however many windows it holds)
        inside = lambda a: df_range[0] * BOUND_RATIO < 0.5 * (a[1] + a[2]) < df_range[1] / BOUND_RATIO
        rank = lambda o: (inside(o[1]), o[3]["lead"])
        for a in starts[1:]:
            if _same_start(a, r):
                continue
            alt = (sd, a) + _fit_resolution(ps, k, a[1], a[2], a[3], optics, fy, fx, box_a, res_lo, deg, keep=~a[4],
                                            ph=a[5])
            if rank(alt) > rank(out):
                out = alt
        return out
    best = fitted(degs[0])
    lead0 = best[3]["lead"]
    if phase is not None and len(degs) > 1 and lead0 < NULL_SKIP_WINDOWS:
        # a phase plate: every other degree when the first fit's rings do not hold far (PHASE_DEGREES)
        for sd in degs[1:]:
            alt = fitted(sd)
            m = 0.5 * (alt[1][1] + alt[1][2])
            if df_range[0] * BOUND_RATIO < m < df_range[1] / BOUND_RATIO and alt[3]["lead"] >= NULL_WINDOWS \
                    and alt[3]["lead"] > best[3]["lead"]:
                best = alt
    elif len(degs) > 1 and ctf_rings(0.5 * (best[1][1] + best[1][2]), optics, res_lo, rhi) < CTF_MIN_RINGS:
        for sd in degs[1:]:
            alt = fitted(sd)
            m = 0.5 * (alt[1][1] + alt[1][2])
            if not df_range[0] * BOUND_RATIO < m < df_range[1] / BOUND_RATIO:
                continue                             # at a bound: no evidence
            # the same test for both defoci (_fit_resolution: one degree-(deg + 2) background, decoy-tested ring
            # windows from res_lo): the retry wins only when more of its rings hold, and at least NULL_WINDOWS
            if alt[3]["lead"] >= NULL_WINDOWS and alt[3]["lead"] > lead0:
                best = alt
                break
    sd, (sc, du, dv, an, spots, ph), fit_res, prof = best
    prof["lead_first"] = lead0                       # the first degree's fit's lead (the retry compared against it)
    return CTFFit(du, dv, an, fit_res, sc, prof, ice_ring=ice, ice_share=share,
                  rings=ctf_rings(0.5 * (du + dv), optics, res_lo, rhi), search_deg=sd, phase_shift=ph,
                  phase_range=None if phase is None else tuple(phase))
```

</details>

[celeris/preprocess.py lines 1948-2028 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/preprocess.py#L1948-L2028)

When a fit is not trusted:

<details><summary><code>celeris.pipeline_movie.ctf_fit_failed</code> · celeris/pipeline_movie.py:578 · 40 lines</summary>

```python
def ctf_fit_failed(fit: pp.CTFFit, res_lo: float, df_range) -> str:
    """Why a micrograph's CTF fit cannot be trusted, "" if it can: no Thon ring agrees with it (its fit resolution
    is the band's low end, where estimate_ctf reports a fit without rings), its defocus sits at a bound of the search
    range (the true one is outside it, or there is nothing to fit) or two halves of the micrograph do not reproduce it
    (preprocess.ctf_null, fit.null). Too few Thon rings in the band is a warning only (ctf_warning)."""
    if fit is None or fit.score is None:
        return ""
    if fit.fit_res_a is not None and fit.fit_res_a >= 0.99 * float(res_lo):
        return f"no Thon rings agree with the fit (fit resolution {fit.fit_res_a:.0f} A = the fit band's low end)"
    lo, hi = (float(x) for x in df_range)
    d = 0.5 * (fit.defocus_u + fit.defocus_v)
    # within 3 % (a ratio: estimate_ctf scans defocus on a log grid, steps of ~1 % for the default range) of a bound.
    # A margin of 2 % of the range (980 A of 1000 - 50000 A) flagged right fits at 1,500 / 1,900 A on simulated
    # micrographs as untrusted (and left them unflipped with ctf flip)
    if d <= lo * BOUND_RATIO or d >= hi / BOUND_RATIO:
        return f"defocus {d:.0f} A at a bound of the search range ({lo:.0f}-{hi:.0f} A)"
    # a phase plate's shift at the end of a window narrower than a half period (pp.PHASE_WINDOW: steps clamped there)
    # wanted to go further: the true one is outside it. (A full window folds its end to its start: no end there.) The
    # start is a bound only when moved from 0 (0: no shift, a physical value)
    win, ph = getattr(fit, "phase_range", None), getattr(fit, "phase_shift", None)
    if win is not None and ph is not None and (
            (win[1] - win[0] < 180.0 - 1e-6 and ph >= win[1] - PHASE_EDGE_DEG)
            or (win[0] > 0 and ph <= win[0] + PHASE_EDGE_DEG)):
        return f"phase shift {ph:.1f} deg at a bound of the search range ({win[0]:g}-{win[1]:g} deg)"
    # no decoy-tested ring window holds (_fit_resolution's lead 0; its fit resolution is then the first window's centre,
    # ~20 A, not the band's low end, so the test above cannot see it). With the envelope kept positive a search range
    # without the true defocus fits a multiple of it in range (2 x: its CTF^2 is zero at every zero of the true one),
    # where the free envelope's fit had run into the bound. Wrong more often than right (deposited defoci: EMPIAR-10526
    # 21 of 25, 27 other entries 9 of 12), but not always (near focus, < 2 rings; 3 of 12 at 15 - 22,000 A), so
    # Curate keeps these (code "no_window", not in FAILED_DROPPED): a warning, as "halves"
    prof = getattr(fit, "profile", None)
    if isinstance(prof, dict) and prof.get("lead") == 0:
        return (f"no Thon ring window of the fit ({d:.0f} A) holds against decoy defoci: the defocus may be wrong "
                "(a multiple of the true one when the search range leaves the true one out)")
    nl = getattr(fit, "null", None)
    if nl is not None and not nl.get("passed", True):
        da, db = nl["defocus"]
        return (f"not reproduced by two halves of the micrograph (defocus {da:.0f} vs {db:.0f} A; neither half's CTF "
                "agrees with the other half's rings): no better than a fit to noise")
    return ""
```

</details>

[celeris/pipeline_movie.py lines 578-617 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/pipeline_movie.py#L578-L617)

The ice thickness from the counts:

<details><summary><code>celeris.preprocess.relative_thickness</code> · celeris/preprocess.py:1749 · 12 lines</summary>

```python
def relative_thickness(exposures, mfp_a: float = ICE_MFP_A) -> np.ndarray:
    """Ice thickness (A) above the job's thinnest ice from each micrograph's exposure (counts / A^2; NaN where
    unknown): mfp ln(I_ref / I), I_ref the 98th percentile (the brightest micrographs; the largest with fewer than
    10). NaN for all without at least 2 exposures or with mfp 0."""
    e = np.asarray(exposures, float)
    out = np.full(len(e), np.nan)
    ok = np.isfinite(e) & (e > 0)
    ref = ice_reference(e)
    if ref is None or not mfp_a:
        return out
    out[ok] = mfp_a * np.log(ref / e[ok])
    return out
```

</details>

[celeris/preprocess.py lines 1749-1760 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/preprocess.py#L1749-L1760)

The fixed-pattern statistic of two halves, the verdicts, one segment's gain and the change points:

<details><summary><code>celeris.gainest.pattern_stats</code> · celeris/gainest.py:205 · 21 lines</summary>

```python
def pattern_stats(A: torch.Tensor, B: torch.Tensor, good: torch.Tensor, counts_a: float | None = None,
                  counts_b: float | None = None, win: int = SMOOTH_PX) -> dict:
    """The fixed pattern of two independent sums A, B of the same detector (each a per-pixel sum over its movies):
    rms_pct = 100 sqrt(cov(dev A, dev B)), the halves' correlation r and its z; noise_pct = the rms of one half's own
    (non-reproducing) part; counts_a / counts_b: the electrons per pixel each half holds (from the dose) - with them
    the noise in units of counting noise (noise_vs_poisson: ~1 for Poisson counts, < 1 for counting detectors with
    coincidence loss, any value for rescaled data)."""
    keep = good & interior(good.shape, dev=good.device)
    dA, dB = rel_dev(A, good, win), rel_dev(B, good, win)
    st = pair_stats(dA, dB, keep)
    del dA, dB
    cov = st["cov"]
    out = dict(rms_pct=round(100 * math.sqrt(max(cov, 0.0)), 4), r=round(st["r"], 5), z=round(st["z"], 1),
               noise_pct=round(100 * math.sqrt(max(0.5 * (st["var_a"] + st["var_b"]) - cov, 0.0)), 4),
               pixels=st["pixels"])
    if counts_a and counts_b and counts_a > 0 and counts_b > 0:
        exp = 0.5 * (1 / counts_a + 1 / counts_b)
        out["poisson_pct"] = round(100 * math.sqrt(exp), 4)
        out["noise_vs_poisson"] = round(max(0.5 * (st["var_a"] + st["var_b"]) - cov, 0.0) / exp, 3)
        out["counts_per_pixel"] = round(counts_a + counts_b, 1)
    return out
```

</details>

[celeris/gainest.py lines 205-225 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/gainest.py#L205-L225)

<details><summary><code>celeris.gainest.verdict</code> · celeris/gainest.py:271 · 58 lines</summary>

```python
def verdict(raw: dict | None, corrected: dict | None, gain: str, expected_pct: float | None = None) -> tuple[str, str]:
    """(verdict, a sentence) from the raw and the gain-corrected pattern (pattern_stats; corrected None without a
    gain). gain: "" / a file / ESTIMATE; expected_pct: an estimated gain's own expected residual (its precision).
    A given gain whose record holds gain_terms is judged by them: "adds" (it does not describe the
    movies' pattern and makes it stronger), "residual" (it leaves the movies' own pattern), "noisy_gain" (it describes
    it, the rest is the gain's own pattern - a warning only when that adds NOISY_GAIN of a micrograph's noise); older
    records by the corrected rms alone (EMPIAR-10025's right gain read "adds" there)."""
    if raw is None:
        return "unknown", ""
    rr = float(raw["rms_pct"])
    if not gain:
        if significant(raw) and rr >= UNCORRECTED_PCT:
            return "uncorrected", (
                f"no gain reference was given, but the movies carry a fixed detector pattern ({rr:.2g} % rms per pixel, "
                f"reproduced between two halves of the movies: r {raw['r']:.2g}): they are probably not gain-corrected. "
                f"Give their gain reference, or set the gain to estimate (from the movies)")
        return "corrected", ""
    if corrected is None:             # (an estimate from all the movies there are: none independent of it)
        return ("estimated" if gain == ESTIMATE else "unknown"), ""
    cr = float(corrected["rms_pct"])
    if gain == ESTIMATE:              # (a warning only when it leaves clearly more than its precision says)
        limit = 0.5 * rr if expected_pct is None else max(0.5 * rr, 1.5 * float(expected_pct) + 1.0)
        if significant(corrected) and cr >= RESIDUAL_PCT and cr > limit:
            return "estimated", (f"the estimated gain leaves a fixed pattern of {cr:.2g} % rms (without it {rr:.2g} %"
                                 + (f", expected from its precision {float(expected_pct):.2g} %" if expected_pct else "")
                                 + "): the detector may have changed in a way the estimate did not follow - check the "
                                   "gain card")
        return "estimated", ""
    a = corrected.get("match")
    if a is not None and significant(corrected) and cr >= RESIDUAL_PCT:     # (the gain's terms: gain_terms)
        a, left, own = float(a), float(corrected.get("left_pct") or 0), float(corrected.get("own_pct") or 0)
        ratio = corrected.get("own_vs_noise")
        if a < MATCH_MIN and cr >= ADDS_FACTOR * rr:
            return "adds", (f"the gain reference makes the movies' fixed pattern stronger ({cr:.2g} % rms per pixel with "
                            f"it, {rr:.2g} % without) and does not describe the movies' own pattern (it matches "
                            f"{max(0.0, 100 * a):.0f} % of it): it is in the wrong orientation, another detector's gain, or the "
                            f"movies are gain-corrected already - check the gain, or leave it out")
        if a < MATCH_MIN or left >= RESIDUAL_PCT:
            return "residual", (f"the gain reference leaves {left:.2g} % rms of the movies' fixed pattern (it describes "
                                f"{max(0.0, 100 * a):.0f} % of their {rr:.2g} %; {cr:.2g} % with the gain): a stale gain (another "
                                f"session) or the wrong one. A MotionCtf job with gain estimate and this gain as "
                                f"gain_base estimates a correction from the movies (the gain card)")
        if ratio is not None and float(ratio) >= NOISY_GAIN:
            return "noisy_gain", (f"the gain reference describes the movies' fixed pattern ({max(0.0, 100 * a):.0f} % of it) but "
                                  f"carries {own:.2g} % rms of its own that the movies do not have (its own counting "
                                  f"noise, or a pattern of another time): it adds {100 * float(ratio):.0f} % to each "
                                  f"micrograph's noise variance. A gain estimated from the movies (gain estimate, "
                                  f"with this gain as gain_base) does not carry it")
        return "noisy_gain", ""
    if significant(corrected) and cr >= max(RESIDUAL_PCT, ADDS_FACTOR * rr):
        return "adds", (f"the gain reference makes the movies' fixed pattern stronger ({cr:.2g} % rms per pixel with it, "
                        f"{rr:.2g} % without): it is in the wrong orientation, another detector's gain, or the movies are "
                        f"gain-corrected already - check the gain, or leave it out")
    if significant(corrected) and cr >= RESIDUAL_PCT:
        return "residual", (f"the gain reference leaves a residual fixed pattern ({cr:.2g} % rms per pixel; without it "
                            f"{rr:.2g} %): a stale gain (another session) or the wrong one. A MotionCtf job with gain "
                            f"estimate and this gain as gain_base estimates a correction from the movies (the gain card)")
    return "corrected", ""
```

</details>

[celeris/gainest.py lines 271-328 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/gainest.py#L271-L328)

<details><summary><code>celeris.gainest.segment_gain</code> · celeris/gainest.py:843 · 66 lines</summary>

```python
def segment_gain(chunks: list[np.ndarray], bad: np.ndarray, base: np.ndarray | None = None,
                 counts_per_movie: float | None = None, n_movies: int = 0, dev=None, win: int = GAIN_SMOOTH_PX) -> tuple:
    """The gain (multiplicative, mean 1, defects 0; float32 (ny, nx)) of one segment's chunk sums, and its numbers:
    pattern rms and per-pixel noise of the unshrunk estimate (%), the shrinkage weights of columns / rows / pixels, the
    expected residual rms after shrinkage (%), counts per pixel. base: a gain the movies were multiplied by (a
    correction estimated on top of it; the result is base x correction)."""
    from . import preprocess as pp
    dev = gpu.exact_device(dev) if dev is not None else _compute_dev()     # (float64 work: the host for MPS)
    K = len(chunks)
    A = torch.zeros(chunks[0].shape, dtype=torch.float64, device=dev)
    B = torch.zeros_like(A)
    for k, c in enumerate(chunks):
        (A if k % 2 == 0 else B).add_(_on(c, dev).to(torch.float64))
    bt = _on(bad, dev)
    if base is not None:
        bg = _on(base, dev).to(torch.float64)
        bt = bt | ~torch.isfinite(bg) | (bg <= 0)
        A *= torch.nan_to_num(bg, 0.0)
        B *= torch.nan_to_num(bg, 0.0)
    good = ~bt & (A > 0) & (B > 0) & torch.isfinite(A) & torch.isfinite(B)
    if int(good.sum()) < 0.5 * good.numel():
        raise ValueError(f"a gain estimate needs counts in both halves of its movies on most pixels "
                         f"({int(good.sum()):,} of {good.numel():,} here)")
    sa = float(A[good].sum()) / max(float(A[good].sum() + B[good].sum()), 1e-30)
    S = A + B
    d = rel_dev(S, good, win)
    dA, dB = rel_dev(A, good, win), rel_dev(B, good, win)
    keep = good & interior(good.shape, dev=dev)
    info = dict(chunks=K)
    if K >= 2:
        cA, rA, eA = _components(dA, good)
        cB, rB, eB = _components(dB, good)
        del dA, dB
        colm = keep.any(0)
        rowm = keep.any(1)
        wc, sc, nc = _shrink(cA, cB, colm, sa)
        wr, sr, nr = _shrink(rA, rB, rowm, sa)
        we, se, ne = _shrink(eA, eB, keep, sa)
        del eA, eB
    else:
        wc = wr = we = 1.0
        sc = sr = se = nc = nr = ne = float("nan")
    c, r, e = _components(d, good)
    s = 1.0 + wc * c[None, :] + wr * r[:, None] + we * e
    del c, r, e, d
    s = torch.where(good, s, torch.ones_like(s))
    g = torch.where(good & (s > 0.05), 1.0 / s.clamp_min(0.05), torch.zeros_like(s))
    if base is not None:
        g = g * torch.nan_to_num(_on(base, dev).to(torch.float64), 0.0)
    m = float(g[good].mean()) if bool(good.any()) else 1.0
    g = (g / m).to(torch.float32)
    out_def = pp.gain_defects(g, model=1)      # (the pixel rule, as before: lines are found where the estimate is
                                                # applied - frame_defects with the job's gain_defect_model)
    g = torch.where(out_def, torch.zeros_like(g), g)
    res2 = (wc * nc + wr * nr + we * ne) if K >= 2 else float("nan")
    info.update(pattern_pct=round(100 * math.sqrt(max(sc + sr + se, 0)), 4) if K >= 2 else None,
                pixel_noise_pct=round(100 * math.sqrt(ne), 4) if K >= 2 else None,
                residual_pct=round(100 * math.sqrt(max(res2, 0)), 4) if K >= 2 else None,
                weights=dict(columns=round(wc, 4), rows=round(wr, 4), pixels=round(we, 4)),
                defects=int(out_def.sum()), defect_share=round(float(out_def.float().mean()), 7))
    if counts_per_movie and n_movies:
        info["counts_per_pixel"] = round(counts_per_movie * n_movies, 1)
        info["poisson_pct"] = round(100 / math.sqrt(counts_per_movie * n_movies), 4)
    g = g.cpu().numpy()
    del A, B, S, s, good, keep
    return g, info
```

</details>

[celeris/gainest.py lines 843-908 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/gainest.py#L843-L908)

<details><summary><code>celeris.gainest.change_points</code> · celeris/gainest.py:725 · 65 lines</summary>

```python
def change_points(devs: list[torch.Tensor], keep: torch.Tensor, lo: int = 0, hi: int | None = None) -> list[dict]:
    """Change points between time-ordered chunk deviation maps devs[lo:hi]: for each boundary, the mean covariance
    across it over the root of the mean covariances within each side (off-diagonal: counting noise drops out; a side of
    one chunk - a re-gain in the session's first or last chunk - takes the other side's; only at the session's ends: a
    lone chunk beside a change found already is the one the change runs through, part of each pattern) - ~1 for one
    pattern, less for two. The lowest one counts when below CHANGE_RATIO and CHANGE_Z
    jackknife standard errors below 1 (and the pattern within each side is itself significant); each side is searched
    again. Returns [{after_chunk, ratio, z}] in time order."""
    hi = len(devs) if hi is None else hi
    K = hi - lo
    if K < 4:
        return []
    H = keep.shape[0]
    rows = torch.arange(H, device=keep.device)[:, None].expand_as(keep)
    strip = (rows * STRIPS // H)[keep]
    X = torch.stack([d[keep] for d in devs[lo:hi]])                 # (K, P)
    for v in X:
        s = _robust_sd(v)
        if s > 0:
            v.clamp_(-CLIP_SD * s, CLIP_SD * s)
    X -= X.mean(1, keepdim=True)
    n = torch.bincount(strip, minlength=STRIPS).to(torch.float64)
    P = torch.zeros(STRIPS, K, K, dtype=torch.float64, device=X.device)
    for s in range(STRIPS):
        m = strip == s
        if m.any():
            Y = X[:, m]
            P[s] = Y @ Y.T
    del X

    def ratios(C):
        out = {}
        for b in range(1 if lo == 0 else 2, K if hi == len(devs) else K - 1):
            L, R = range(0, b), range(b, K)
            wl = [C[i, j] for i in L for j in L if i < j]
            wr = [C[i, j] for i in R for j in R if i < j]
            ac = [C[i, j] for i in L for j in R]
            x = float(np.mean(ac))
            vl = float(np.mean(wl)) if wl else None
            vr = float(np.mean(wr)) if wr else None
            vl = vr if vl is None else vl                # a first / last chunk alone: no pair within it - its pattern
            vr = vl if vr is None else vr                # taken as strong as the other side's (one detector, ~one rms)
            out[b] = (x / math.sqrt(vl * vr) if vl > 0 and vr > 0 else float("nan"), vl, vr)
        return out

    full = ratios((P.sum(0) / n.sum()).cpu().numpy())
    jk = []
    for s in range(STRIPS):
        if n[s] > 0:
            jk.append(ratios(((P.sum(0) - P[s]) / (n.sum() - n[s])).cpu().numpy()))
    best, bz = None, None
    for b, (r, vl, vr) in full.items():
        if not math.isfinite(r):
            continue
        v = np.asarray([j[b][0] for j in jk if math.isfinite(j[b][0])])
        k = len(v)
        se = math.sqrt((k - 1) / k * ((v - v.mean()) ** 2).sum()) if k > 1 else float("inf")
        z = (1 - r) / se if se > 0 else 0.0
        if best is None or r < full[best][0]:
            best, bz = b, z
    if best is None or not (full[best][0] < CHANGE_RATIO and bz >= CHANGE_Z):
        return []
    left = change_points(devs, keep, lo, lo + best)
    right = change_points(devs, keep, lo + best, hi)
    return left + [dict(after_chunk=lo + best - 1, ratio=round(full[best][0], 4), z=round(bz, 1))] + right
```

</details>

[celeris/gainest.py lines 725-789 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/gainest.py#L725-L789)

The refit of one micrograph:

<details><summary><code>celeris.pipeline_movie.process_movie_refit</code> · celeris/pipeline_movie.py:1125 · 65 lines</summary>

```python
def process_movie_refit(project: Project, job: Job, mv: dict, frames: np.ndarray | None = None, log=print,
                        figures: ThreadPoolExecutor | None = None, io: ThreadPoolExecutor | None = None):
    """The CTF of one micrograph of a refit job (MotionCtf with params refit_from, ctfrefit.py): the source job's
    micrograph read where it is, fitted by _fit_ctf (MotionCtf's own CTF code) with this job's settings; its Stats json
    = the source's motion values with the CTF values replaced; the catalog row names the source's file and movie."""
    from . import ctfrefit as cr
    movie_id = int(mv["id"])
    s, mic, row, sst, t_read = _refit_mic(project, job, mv, frames)
    t = dict(read=t_read)
    t0 = time.time()
    fit = _fit_ctf(project, job, s, mv, mic, True, log)
    gpu.synchronize()
    t["ctf"] = time.time() - t0
    new = dict(_ctf_stats(fit, mic), seconds={k: round(v, 2) for k, v in t.items()},
               refit_from=cr.source_of(project, job).name)
    stats, st = cr.merged_stats(json.loads(row.get("meta") or "{}") or {}, sst, new)
    shape = (int(row["ny"]), int(row["nx"]))
    mpath, m_apix = project.abs(row["path"]), float(row["apix"])
    rm = mic.regions
    _mem.clear()
    if tuple(mic.sum_dw.shape) == shape:             # (an odd-sized imported file: later jobs read the file itself)
        _mem[movie_id] = (mic.sum_dw, mic.apix, fit)
    _mem_regions.clear()
    if rm is not None:
        _mem_regions[(job.id, movie_id)] = rm
    fitted = fit.score is not None                   # ctf none: no defocus shown (the catalog keeps 0 for particles)

    def write():                                     # files first, then the catalog entry that says they exist
        if rm is not None:
            save_regions(job.per_movie("Regions", mv, ".npz"), rm.compact(full=True, dark=not s.stain))
        out = dict(st, micrograph=project.rel(mpath), apix=m_apix, shape=list(shape),
                   defocus_u=fit.defocus_u if fitted else None, defocus_v=fit.defocus_v if fitted else None,
                   angle=fit.angle if fitted else None, fit_res_a=fit.fit_res_a, ctf=ctf_mode(job.params))
        stats_path = job.per_movie("Stats", mv, ".json")
        tmp = f"{stats_path}.tmp{os.getpid()}_{threading.get_ident()}"
        with open(tmp, "w", encoding="utf-8") as fh:
            json.dump(out, fh)
        pathmap.replace(tmp, stats_path)
        project.add_micrograph(job, movie_id, mpath, m_apix, shape, fit, meta=stats)
        curate.forget_pending(job.id, movie_id)      # (after the commit: a reader takes the pending rows first)
    with _lock:                                      # (the oldest half: another worker's movie keeps its entry)
        if len(_mem_ctf) > 4096:
            for k in list(_mem_ctf)[:2048]:
                _mem_ctf.pop(k, None)
    _mem_ctf[_phase_key(job.root, job.id, movie_id)] = (fit.defocus_u, fit.defocus_v, fit.angle, fit.patch)
    _note_phase(job, movie_id, fit)
    curate.note_pending(job.id, movie_id, mv["stem"], fit, stats)
    _mem_write.clear()
    fut = _io(io, write)
    if fut is not None:
        _mem_write[(job.id, movie_id)] = fut
    if _live_figure(job, s.figures):
        from .plots_preprocess import movie_figure
        args = (job.figure(mv), _cpu(mic), fit)
        figures.submit(movie_figure, *args, title=mv["stem"]) if figures else movie_figure(*args, title=mv["stem"])
    du, dv = row.get("defocus_u"), row.get("defocus_v")
    old = (f" (was {0.5 * (float(du) + float(dv)):.0f})" if du is not None and dv is not None
           and float(du) + float(dv) > 0 else "")
    log(f"[{job.name}] {mv['stem']}: "
        + ("no CTF; " if fit.score is None else f"defocus {(fit.defocus_u + fit.defocus_v) / 2:.0f} A{old}, "
                                                f"{_phase_text(fit)}{_fit_res_text(fit)}; ")
        + (f"CTF FIT FAILED: {fit.failed}{' - not phase-flipped' if fit.failed_fit else ''}; " if fit.failed else "")
        + (f"CTF warning: {stats['ctf_warning']}; " if stats.get("ctf_warning") else "")
        + ", ".join(f"{k} {v:.2f} s" for k, v in t.items()))
    return stats
```

</details>

[celeris/pipeline_movie.py lines 1125-1189 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/pipeline_movie.py#L1125-L1189)

## Settings

MotionCtf:

| Setting | Default | What it changes |
|---|---|---|
| `apix`, `bin` | required, 1 | The movie's pixel size (Å) and the Fourier binning; the micrographs are at `apix` times `bin`. Super-resolution movies: the super-resolution pixel size and `bin` 2. |
| `dose_total` | 0 | Exposure over all frames (e⁻/Å²); it sets every dose weight. 0 only for single images; movies need it. Too high cuts high resolution early. |
| `kv`, `cs_mm`, `amp_contrast` | 300, 2.7, 0.1 | The optics of the CTF model, and the voltage of the dose model. |
| `gain` | empty | Gain reference file (empty: the movies are gain-corrected already); *estimate*: estimated from the movies; *none*: no gain at all, a quick run (no gain applied, no orientation search, no fixed-pattern check and no gain defect report; the summary says the gain was off). Its orientation is found on the first movie; when no orientation clearly removes fixed pattern, the gain is not applied and a warning says so. |
| `gain_movies` | 200 | With *estimate*: movies read, evenly over the session. On EMPIAR-10288, 200 movies left 0.45 % of fixed pattern, and maps at fixed poses gained nothing further from 285. |
| `gain_base` | empty | With *estimate*: a gain the estimate corrects (the gain used is it times the correction). |
| `patches` | 5 | Local motion grid per side (0: whole frames only). On T20S (EMPIAR-10025), same particles and poses: whole-frame 3.47 Å, 5 × 5 patches 3.27 Å; cryoSPARC's patch motion micrographs 3.43 Å. |
| `align_bfactor_final` | 1 | Below 1, the alignment B-factors step down over the first iterations. On beta-galactosidase (EMPIAR-10204, 24 movies) 1, 0.5 and 0.3 gave 3.010, 3.012 and 3.014 Å: no measurable difference. |
| `mode` | default | default (Fourier binning); laptop (real-space binning, local motion); screen (real-space binning, whole frames only, fastest). Real-space binning aliases signal above the new Nyquist ([Fourier transforms, sampling and filters](fourier)): use default for final processing. |
| `first_frame`, `last_frame` | 0, 0 | Frames kept, from 0 (`last_frame` 0: to the end); the dropped first frames count as pre-exposure, which leaves the normalised dose weights unchanged. |
| `ctf` | fit | fit (cryo-EM), flip (phase-flip only: negative stain, low resolution), none (CTF = 1 everywhere). |
| `ctf_res_lo_a`, `ctf_res_hi_a` | 30, 4.2 | The CTF fit band (Å). On TMV close to focus, ending at 4.2 Å and masking spots raised the micrographs fitted within 300 Å of CtfRefine from 40 % to 73 % ([The contrast transfer function](ctf)). Negative stain: end it at 10 to 15 Å. |
| `defocus_min_a`, `defocus_max_a` | 1,000, 50,000 | The defocus search range (Å); a fit at a bound is marked failed. |
| `phase_plate` | off | fit: a phase plate's shift $\varphi$ is fitted per micrograph with the defocus ([The contrast transfer function](ctf)) and given to its particles; off: no phase shift. |
| `phase_min_deg`, `phase_max_deg` | 0, 180 | The phase-shift search range (degrees), at most 180° wide: $\mathrm{CTF}^2$ repeats every 180° while the CTF changes sign, so the range decides between a shift and that shift plus 180° (opposite contrast). 0 to 180 holds a Volta plate's shift. |
| `patch_ctf` | auto | auto: the local defocus plane is given to the particles only when it is significant and tilted 5° or more; apply; measure (recorded only); off. On flat ice (INX-6, EMPIAR-10291; beta-galactosidase) every plane was worse than the central value against CtfRefine (rms 43 to 52 Å, 32 to 34 Å). |
| `patch_ctf_grid` | 3 | Regions per side for the local defocus. |
| `sample_tilt` | off | Also measure each micrograph's sample tilt and an upper bound on its thickness (above): lamellae; a few seconds per micrograph. |
| `steep_planes` | tilted | Planes steeper than 30° are used only when the whole collection is tilted (above); off: never. |
| `junk_mask` | auto | map: a region map of each micrograph (ice, film, thick ice, edge, contamination) for Pick's region filter and Extract's junk columns; on: also leave junk out of the CTF fit's spectrum and the ice indices; off: neither. auto: map on cryo-EM, off on negative stain. |
| `ice_mfp_a` | 1,770 | The mean free path behind the relative ice thickness (Å; 0: not shown). |
| `stain` | off | A negative-stain sample: the jobs after this one start from stain defaults (bright particles, no CTF-fit limit in Curate, no automatic class choice). |
| `flip_y` | off | Mirror the frames in y, as RELION reads TIFF movies: needed to match RELION's coordinates, astigmatism angles and map hand. |
| `eer_grouping`, `eer_upsampling` | 40, 1 | EER movies: hardware frames summed into one fraction; 1 physical pixels, 2 the sub-pixel grid (then give that grid's pixel size and `bin` 2). |
| `movie_read` | auto | How the movie files are read (the frames are identical either way): sequential (one file at a time, whole), parallel (each decoding process reads its own file), auto (sequential on a spinning disk). |
| `keep_halves` | 64 | The dose-weighted even and odd sums of the first this many micrographs are kept, at 2 Å per pixel, for [Denoise: micrographs and tomograms for the eye](denoise) to train on (-1: all; 0: none). |
| `dtype` | float16 | Micrographs on disk: float16 (half the space) or float32. |
| `figures` | sample | Control figures: sample (micrographs 1, 2, 5, 10, 20, 50, then every 100th, plus outliers), all, outliers, none, or a number. |
| `gpus` | auto | GPUs: one worker per GPU, the movies shared among them. |

RefitCtf takes `ctf`, `ctf_res_lo_a`, `ctf_res_hi_a`, `defocus_min_a`, `defocus_max_a`, `kv`, `cs_mm`, `amp_contrast`,
`phase_plate`, `phase_min_deg`, `phase_max_deg`, `patch_ctf`, `patch_ctf_grid`, `junk_mask` and `ice_mfp_a` as above, each empty by default (the source's value), and
`figures` (sample) and `gpus` (auto).

## Reading the results

- **Drift** (total path length of the whole-frame shifts) and **local motion residual** (rms of the patch shifts about
  the smooth model). Large drift is not bad in itself if it was corrected; the CTF fit resolution tells whether it cost
  resolution. A large local residual means the model could not follow the motion (cracks, very thin ice).
- **CTF fit resolution** is the most useful number per micrograph: good ice and focus give 3 to 5 Å, thick ice, drift
  or carbon 6 to 10 Å and worse. A micrograph flagged "CTF FIT FAILED" had no rings the fit could trust.
- **The 1D fit** on the micrograph panel shows the spectrum averaged along equal CTF phase against the fitted model:
  the rings should line up out to the fit resolution. Rings that line up only in the inner region, with a wrong
  defocus, are the typical failure close to focus.
- **The even/odd FRC** (in the per-movie figure) stays high to high resolution when the frames are well aligned; it
  measures alignment and dose, not the specimen.
- **Ice**: the relative thickness is in Å above the job's thinnest micrographs, which are often empty or broken holes;
  with counts normalised elsewhere (imported micrographs) it is not available, and the water ring stands in.
- **The gain card**: the fixed pattern per window of movies, as read and with the gain (rms in % of the mean at the
  micrographs' pixel size), and the counting noise expected from the dose. As read, the uncorrected counting
  detector of RELION's beta-galactosidase tutorial (EMPIAR-10204) carried 6.7 %; matching gains left about 2 %. A
  pattern above 4 % without a gain, or above 3 % left by a gain, is flagged.
- **Sample tilt** (`sample_tilt`): the tilt angle and axis per micrograph, and the thickness bound in nm, labelled
  *upper bound*: the sample is at most that thick.
- Next: [[Curate: which micrographs go on to picking|curate]] to set limits on these numbers, then [[Pick and ManualPick: finding particles on micrographs|pick]].

## Pitfalls

- **A wrong `dose_total`** weights every frame wrongly: too high, and high resolution is cut early; too low, and late
  frames add noise. Take it from the microscope session, not from the file.
- **The gain's orientation** is found automatically; an *unmatched* gain (warning) means the file does not fit the
  movies. Do not force it: check that it belongs to the same detector and session.
- **TIFF movies and RELION.** Without `flip_y`, coordinates, astigmatism angles and the map's hand differ from
  RELION's for the same movies; set it before picking if you will exchange particles with RELION.
- **Super-resolution movies** need the super-resolution pixel size in `apix` and `bin` 2; the physical pixel size with
  `bin` 1 gives micrographs at the wrong scale.
- **The thickness bound is not a thickness.** It says how thick the sample can be at most; take the thickness from a
  tomogram.
- **Ice thickness without an energy filter** reads too thin with the default `ice_mfp_a`; compare micrographs within
  one job only.

## References

1. Zheng SQ, Palovcak E, Armache JP, Verba KA, Cheng Y, Agard DA (2017) MotionCor2: anisotropic correction of beam-induced motion for improved cryo-electron microscopy. *Nature Methods* 14:331-332. [doi:10.1038/nmeth.4193](https://doi.org/10.1038/nmeth.4193)
2. Zivanov J, Nakane T, Forsberg BO, Kimanius D, Hagen WJ, Lindahl E, Scheres SH (2018) New tools for automated high-resolution cryo-EM structure determination in RELION-3. *eLife* 7:e42166. [doi:10.7554/eLife.42166](https://doi.org/10.7554/eLife.42166)
3. Tegunov D, Cramer P (2019) Real-time cryo-electron microscopy data preprocessing with Warp. *Nature Methods* 16:1146-1152. [doi:10.1038/s41592-019-0580-y](https://doi.org/10.1038/s41592-019-0580-y)
4. Grant T, Grigorieff N (2015) Measuring the optimal exposure for single particle cryo-EM using a 2.6 Å reconstruction of rotavirus VP6. *eLife* 4:e06980. [doi:10.7554/eLife.06980](https://doi.org/10.7554/eLife.06980)
5. Rohou A, Grigorieff N (2015) CTFFIND4: Fast and accurate defocus estimation from electron micrographs. *Journal of Structural Biology* 192:216-221. [doi:10.1016/j.jsb.2015.08.008](https://doi.org/10.1016/j.jsb.2015.08.008)
6. Mindell JA, Grigorieff N (2003) Accurate determination of local defocus and specimen tilt in electron microscopy. *Journal of Structural Biology* 142:334-347. [doi:10.1016/S1047-8477(03)00069-8](https://doi.org/10.1016/S1047-8477(03)00069-8)
7. Rice WJ, Cheng A, Noble AJ, Eng ET, Kim LY, Carragher B, Potter CS (2018) Routine determination of ice thickness for cryo-EM grids. *Journal of Structural Biology* 204:38-44. [doi:10.1016/j.jsb.2018.06.007](https://doi.org/10.1016/j.jsb.2018.06.007)
8. Afanasyev P, Ravelli RBG, Matadeen R, De Carlo S, van Duinen G, Alewijnse B, Peters PJ, Abrahams JP, Portugal RV, Schatz M, van Heel M (2015) A posteriori correction of camera characteristics from large image data sets. *Scientific Reports* 5:10317. [doi:10.1038/srep10317](https://doi.org/10.1038/srep10317)
9. Elferich J, Kong L, Zottig X, Grigorieff N (2024) CTFFIND5 provides improved insight into quality, tilt, and thickness of TEM samples. *eLife* 13:RP97227. [doi:10.7554/eLife.97227](https://doi.org/10.7554/eLife.97227)
10. McMullan G, Vinothkumar KR, Henderson R (2015) Thon rings from amorphous ice and implications of beam-induced Brownian motion in single particle electron cryo-microscopy. *Ultramicroscopy* 158:26-32. [doi:10.1016/j.ultramic.2015.05.017](https://doi.org/10.1016/j.ultramic.2015.05.017)
