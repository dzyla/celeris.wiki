# The contrast transfer function

## In plain words

A protein in ice is like a piece of clear glass in water: nearly everything passes straight through it, and a picture
in perfect focus shows almost nothing. Microscopists therefore take the picture slightly **out of focus**. This makes
the protein visible, but it also scrambles the picture in a regular way. Details of some sizes come through well,
others come through with bright and dark swapped, and some do not come through at all.

The scrambling follows a known recipe, and its main ingredient is one number: how far out of focus the picture was
taken. That number can be read from the picture itself, because it leaves a fingerprint of rings. Once it is known, the
swapped details can be swapped back, and the details missing from one picture are filled in from others that were
taken at a different focus. Without this step, thousands of pictures of the same protein would partly cancel each
other, and the fine detail would be gone.

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/ctf.html#demo-ctf) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). A simulated image of beta-galactosidase (PDB 5A1A). Move the defocus and watch the three views change together: the image, the rings, and the curve that says how much of each detail size gets through. Point at the curve or at the rings to read a value. The grey scale of the recorded image is the same at every defocus, so a fainter picture means a fainter protein. The lower curve gives the contrast of one picture without noise: how strong the image of the protein is, compared with an image in which every detail came through whole. It counts detail coarser than 20 Å, which is what the eye sees in a noisy image. Protein is shown bright; $C_s$ is 2.7 mm and the amplitude contrast 0.1.


Five things to try:

1. **Move the defocus to "in focus".** The protein almost disappears: only about 10 % of its contrast is left.
   Electrons pass through a protein nearly unchanged, so a sharp image of it shows next to nothing. Add noise, as in a
   real image, and it is gone.
2. **Move the defocus slowly up, and watch the lower curve.** The contrast rises, and at 2.5 µm and 300 kV it has reached
   about 24 %. With the same noise, the protein can be seen again. This is the reason for taking images out of focus.
3. **Remove the noise and look at the price.** The protein is surrounded by ripples, the rings crowd together, and the
   red parts of the upper curve are details with bright and dark swapped. More defocus makes particles easier to find
   and fine detail harder to recover.
4. **Choose "Swaps undone".** The red parts of the curve turn blue, and the image looks more like the protein. The
   gaps between the rings stay black: a detail that was not recorded cannot be brought back from one image.
5. **Choose "Ten images combined".** Each image has its gaps in other places, so together they cover nearly every
   detail. This is why a data set is collected over a range of defocus.

## The problem

A protein in a thin layer of vitreous ice is almost transparent to 300 kV electrons. It barely absorbs them; it
shifts the phase of the electron wave by a small amount, and a detector records intensity, not phase. A perfectly
focused image of such a **weak phase object** would show almost no contrast. Cryo-EM images have contrast because
they are recorded out of focus: defocus, together with the spherical aberration of the objective lens, turns the
phase shift into intensity. The price is that the conversion depends on spatial frequency and oscillates in sign.
That frequency-dependent factor is the **contrast transfer function** (CTF). It must be known for every micrograph
(and refined for every particle) before images can be averaged, and every particle job in Celeris uses it. This page
gives the formula exactly as Celeris computes it, shows how it is fitted to a micrograph, and explains the two ways of
correcting for it.

## The idea in simple terms

Think of the microscope as a filter that passes each spatial frequency (each "level of detail") with a gain between
-1 and +1. Coarse features pass with a small positive gain, a band of finer features passes well, the next band passes
with its contrast inverted, the next with normal contrast again, and so on; at the borders between bands nothing
passes at all. Defocus sets where those bands lie: more defocus gives more contrast at low resolution and more,
narrower bands at high resolution. In the power spectrum of a micrograph the bands are visible as concentric rings,
the **Thon rings**. Fitting the CTF means finding the defocus that reproduces the rings; correcting for it means
undoing the sign flips and, where possible, the loss of amplitude.

The picture leaves out two things that the formulas below include: the image also contains noise, which the
correction must not amplify, and the lens can be astigmatic, so that the defocus, and with it the rings, depend on
direction.

## The model

In Fourier space the image of a weak phase object is the projected potential multiplied by the CTF, plus noise. For
a spatial frequency $s = (s_x, s_y)$ in Å⁻¹, at angle $\alpha$ from the $x$ axis, Celeris computes (the RELION
convention):

$$\Delta f(\alpha) = \frac{\Delta f_U + \Delta f_V}{2} + \frac{\Delta f_U - \Delta f_V}{2} \cos 2(\alpha - \alpha_{ast})$$

$$\chi(s) = \pi \lambda\, \Delta f(\alpha)\, s^2 - \frac{\pi}{2} C_s \lambda^3 s^4 + \arctan\frac{Q_0}{\sqrt{1 - Q_0^2}} + \varphi$$

$$\mathrm{CTF}(s) = a\, \sin\chi(s)\; e^{-B s^2 / 4}$$

The symbols, per particle (one row of six numbers in the particle table):

- $\Delta f_U, \Delta f_V$ (Å): the defocus along the two axes of the astigmatism ellipse, **positive for underfocus**,
  with $\Delta f_U \geq \Delta f_V$; $\alpha_{ast}$ (degrees): the angle of the $U$ axis from $x$. Without
  astigmatism $\Delta f_U = \Delta f_V = \Delta f$.
- $\varphi$: an additional phase shift, from a phase plate (degrees in the table; 0 without one).
- $B$ (Å²): an envelope that damps high frequencies. It is read from imported tables (RELION `rlnCtfBfactor`,
  cryoSPARC) and is usually 0; when every particle has 0 the exponential is skipped. The fall-off of real images is
  handled elsewhere (dose weighting, sharpening).
- $a$: a scale, normally 1.

Per optics group:

- $\lambda$ (Å): the relativistic electron wavelength at accelerating voltage $V$ (volts),
  $\lambda = 12.2643247 / \sqrt{V (1 + 0.978466 \cdot 10^{-6} V)}$; 0.0197 Å at 300 kV.
- $C_s$: the spherical aberration of the objective lens (mm in the settings, 10⁷ Å per mm in the formula).
- $Q_0$: the amplitude contrast, the small part of the contrast that does not depend on defocus (0.07 to 0.1 for
  protein in ice, more in negative stain). It enters as a constant phase, so that, with
  $\chi_0 = \chi - \arctan(Q_0/\sqrt{1-Q_0^2})$, the CTF is $\sqrt{1-Q_0^2}\,\sin\chi_0 + Q_0 \cos\chi_0$.

Units check: $\lambda\, \Delta f\, s^2$ is Å · Å · Å⁻² and $C_s \lambda^3 s^4$ is Å · Å³ · Å⁻⁴, both pure numbers.

**The simplification behind the formula.** The CTF is linear image formation: it assumes a weak phase object (a phase
shift much smaller than 1 radian, no multiple scattering), a thin specimen (one defocus through the whole particle)
and a perfectly coherent beam. Thick particles break the thin-specimen assumption ([[Reconstruct: a 3D map from images at known poses|reconstruct]], Ewald sphere);
partial coherence and drift are lumped into the envelope.

## A worked example

At 300 kV with $C_s$ = 2.7 mm, the defocus term dominates at moderate resolution. Ignoring $C_s$ and $Q_0$,
$\chi \approx \pi\lambda\Delta f s^2$, and the zeros of the CTF sit where $\chi = n\pi$:

$$s_n \approx \sqrt{\frac{n}{\lambda\, \Delta f}}, \qquad d_1 = \frac{1}{s_1} \approx \sqrt{\lambda\, \Delta f}$$

At $\Delta f$ = 1.0 µm, $d_1 \approx \sqrt{0.0197 \cdot 10000}$ = 14.0 Å; the exact formula, with amplitude contrast
0.1, puts the first zero at 14.2 Å (Figure 1). At 2.5 µm the first zero moves out to 22.5 Å, and there are 30 zeros out to 4 Å
instead of 11. The spacing between neighbouring zeros shrinks as $1/s$: the rings crowd at
high resolution, which is why the CTF must be known precisely there.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/ctf-curve.svg"><img src="figures/ctf-curve.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* The CTF at 300 kV, $C_s$ 2.7 mm and amplitude contrast 0.1 (MotionCtf's defaults), without astigmatism or envelope, at 1.0 µm (top) and 2.5 µm (bottom) defocus. Ticks on the zero line mark the CTF zeros. At zero frequency the CTF equals the amplitude contrast. Computed with `celeris.engine.ctf_2d`.


## What the CTF does to an image

- **Zeros lose information.** At a zero a frequency is not transferred at all. Micrographs taken at different defocus
  have their zeros at different places, so a data set spread over a range of defocus covers every frequency; a single
  defocus would leave rings of missing data (Figure 3, right).
- **Sign flips invert the contrast**, band by band. An average of uncorrected images at different defocus cancels
  itself.
- **Signal is delocalised.** The phase gradient moves the signal of frequency $s$ sideways by $\lambda\,\Delta f\, s$
  (the gradient of $\chi$ divided by $2\pi$). At 2 µm and 3 Å, a point's signal is spread
  $0.0197 \cdot 20000 / 3 \approx$ 130 Å from it. A box that cuts this spread off cuts off high-resolution signal.

The last point sets the particle box. Extract's automatic box holds the particle plus the spread on both sides at
20,000 Å defocus up to `box_res_a` (5 Å by default), and is at least 1.5 times the particle: for a 150 Å particle,
$150 + 2 \cdot 0.0197 \cdot 20000 / 5 \approx$ 308 Å. For the same reason the 3D jobs reconstruct from images that are
not masked to the particle (only a soft window at the box edge). On HCN1 (EMPIAR-10081), at the poses of a cryoSPARC
refinement, masking the images at the particle's edge gave 4.16 Å against 3.74 Å without the mask. On
beta-galactosidase (EMPIAR-10204) a box of 283 Å instead of 212 Å gave 2.99 Å instead of 3.03 Å. On crowded
micrographs a larger box also takes in neighbours: on INX-6 (EMPIAR-10291) 394 Å instead of 296 Å was neutral to
worse.

## Fitting the CTF of a micrograph

MotionCtf fits $\Delta f_U$, $\Delta f_V$ and $\alpha_{ast}$ of every micrograph (`celeris.preprocess.estimate_ctf`).
The approach follows CTFFIND4 (Rohou and Grigorieff 2015), which fits the Thon rings of the averaged power spectrum;
Celeris fits the background and the envelope together with the CTF instead of subtracting the background first. The
model of the spectrum's square root $y$ at frequency $k$ is

$$y(k) \approx \mathrm{bg}(|k|) + \mathrm{env}(|k|)\; \mathrm{CTF}^2(k)$$

with $\mathrm{bg}$ and $\mathrm{env}$ polynomials in $|k|$. For a given CTF the polynomials enter linearly, so they are
solved by least squares, and a candidate CTF is scored by the fraction of the spectrum's variance the best fit
explains. The search then only has to try defocus values (variable projection).

1. **Power spectrum.** The micrograph is cut into half-overlapping 512-pixel tiles; each tile is mean-subtracted and
   tapered at its edges, and the tiles' $|FT|^2$ are averaged. The square root is fitted, so the rings are not lost
   under the background.
2. **Band.** Only frequencies between `ctf_res_lo_a` (30 Å) and `ctf_res_hi_a` (4.2 Å) are fitted. The upper limit
   stops short of the 3.7 Å ring of crystalline ice.
3. **Sharp peaks are left out.** Pixels more than 6 robust standard deviations above the median of their ring of
   equal $|k|$ (filament layer lines, crystalline-ice spots, detector artefacts) are masked; Thon rings raise the whole
   ring and stay in.
4. **Search.** 400 log-spaced defocus values between `defocus_min_a` and `defocus_max_a` (1,000 to 50,000 Å) without
   astigmatism; then a grid of astigmatism magnitude and angle around the best, twice, each finer; then a local grid
   in $\Delta f_U$, $\Delta f_V$ and $\alpha_{ast}$. $U$ and $V$ are swapped when needed so that
   $\Delta f_U \geq \Delta f_V$. The background polynomial has degree 4; a fit with fewer than 3 Thon rings in the
   band is searched again with degrees 6 and 8, and the retry is kept only when more of its rings agree with the data.
5. **Fit resolution.** How far out the fitted rings still agree with the spectrum, tested ring window by ring window
   against decoy CTFs at other defoci.
6. **Checks.** A fit is marked failed when no ring agrees with it (the fit resolution is the band's low end), when its
   defocus sits at a bound of the search range, when no ring window holds against the decoys, or when two halves of
   the micrograph do not reproduce it. Fewer than 2 rings in the band (data close to focus) is a warning: the smooth
   background can then absorb the broad CTF hump, and the defocus is not constrained. [[MotionCtf: from movies to micrographs with a fitted CTF|motionctf]] describes these
   checks and the local defocus plane.

**Phase plates.** With `phase_plate` fit, $\varphi$ is a fitted parameter of each micrograph. The defocus scan of
step 4 runs on a grid of phases 10° apart between `phase_min_deg` and `phase_max_deg`; the astigmatism grid is searched
at the best phase, and the local refinement alternates steps in $\Delta f_U$, $\Delta f_V$ and $\alpha_{ast}$ with
joint steps in the mean defocus and $\varphi$ (3°, 1°, then 0.25°), repeated while the score rises. The joint steps
matter close to focus, where an error in defocus and an error in phase move the few rings in the band in nearly the
same way, and the scan's maxima there score almost alike: the 12 best are first walked along that ridge, the 3 best
lying at least 20 % apart in defocus (and the best with three rings or more in the band) are refined, and the one whose
decoy-tested ring windows hold furthest wins. When fewer than six windows hold, the search is repeated with the
higher background degrees and the fit with the most windows is kept. The ring windows and
decoys of step 5 use the fitted $\varphi$, and the windows' ring index counts the CTF's zeros with the
amplitude-contrast phase and $\varphi$ included, past the $C_s$ turnover too. $\mathrm{CTF}^2$ depends on $\varphi$ only
modulo 180°, while the CTF changes sign: a shift and that shift plus 180° give the same Thon rings and opposite
contrast. The range is therefore at most 180° wide, so the range states the sign. The search does not wrap from the
range's start to its end (a shift of 2° does not become 178°); in the full 0 to 180° range a step past 180° folds back
to 0° (a shift grows from 0), and a fit at the end of a narrower range is marked failed, at a bound; a Volta plate's shift is positive and below 180°, which the default 0 to 180° holds. On 40 simulated micrographs (300 kV, $C_s$ 0.01 or 2.7 mm, 1.053 Å per pixel, 0.3 to 1.5 µm,
shifts of 0 to 120°) none failed, the defocus came out within 22 Å (median 3 Å at $C_s$ 0.01 mm, 7 Å at 2.7 mm) and the shift
within 2.3° (median 0.25° and 0.5°). Fitted without a phase shift, 23 of the 32 with a shift failed and the other 9 were 280 to 1,130 Å off. Near focus a phase-plate spectrum has few
rings in the band; such a fit is not warned about for its ring count when its decoy-tested ring windows hold.

Figure 2 shows the fit on a simulated micrograph: a thin amorphous object imaged at 16,000 / 14,500 Å defocus with
the astigmatism axis at 35°, an envelope of $B$ = 60 Å² and detector noise. The fit recovers 15,997 / 14,516 Å and
35°, with Thon rings that agree with the data to 3.4 Å.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/ctf-thon-rings.png"><img src="figures/ctf-thon-rings.light.png" alt="Figure 2" width="100%"></picture>

*Figure 2.* Fitting the CTF of a simulated micrograph (2048 × 2048 pixels at 1.0 Å, 300 kV). Left: the averaged power spectrum with its fitted background removed (left half) beside the fitted model, envelope × CTF² (right half); the slight ellipticity of the rings is the astigmatism. Right: both averaged along lines of equal CTF phase, which removes the astigmatism, against resolution. Computed with `celeris.preprocess.estimate_ctf`.


A micrograph has one defocus for the whole field, but the ice can be tilted. MotionCtf also fits a plane of local
defocus from a grid of regions (`patch_ctf`; tilt fitting as in CTFTILT, Mindell and Grigorieff 2003, and Gctf,
Zhang 2016). With `patch_ctf` auto the plane is given to the particles only when the tilt is significant and at least
5°; planes steeper than 30° only when most micrographs of the collection agree on a steep tilt (`steep_planes`).
Per-particle defocus is refined later by [[CtfRefine: per-particle defocus and the microscope's optics|ctfrefine]], which compares each particle with projections of a map.

## Correcting for the CTF

### Phase flipping

Multiplying each image's spectrum by $\mathrm{sign}(\mathrm{CTF})$ makes every band positive again (Figure 3, left).
Phase flipping restores the sign but not the amplitudes: frequencies near the zeros stay weak, and the noise there is
not weighted down. Celeris phase-flips in two places:

- **Picking**: the micrograph is binned and phase-flipped with its fitted CTF, so that particles appear as blobs of
  one contrast for the blob and template correlations.
- **MotionCtf with `ctf` flip** (negative stain, low resolution, or a fit trusted only for its zeros): every particle
  job then uses $a\,\mathrm{sign}(\mathrm{CTF})$ as its CTF. A micrograph whose fit failed gets defocus 0 and is left
  unflipped. `ctf` none sets the CTF to 1 everywhere, for data without usable Thon rings.

### The CTF in the model (Wiener filtering)

For cryo data (`ctf` fit) Celeris never corrects the images themselves; the CTF goes into the model instead. A particle
is compared with the CTF times the projection or class ([[Maximum likelihood and expectation-maximisation|likelihood]]), and averages are regularised least-squares
solutions. Suppose $N$ aligned images $X_i = c_i S + n_i$ of one signal $S$, with CTFs $c_i$ and white noise of
variance $\sigma^2$. The estimate that minimises $\sum_i |X_i - c_i S|^2$ is $\sum_i c_i X_i / \sum_i c_i^2$. With a
Gaussian prior of power $\tau^2$ on the signal, the most probable (Wiener) estimate is

$$\hat{S}(k) = \frac{\sum_i c_i(k)\, X_i(k)}{\sum_i c_i(k)^2 + \sigma^2(k) / \tau^2(k)}$$

The numerator weights each image's frequencies by how well they were transferred, sign included; the denominator
divides that weighting out. The term $\sigma^2/\tau^2$, noise power over signal power per shell, keeps the division
from amplifying noise where all CTFs are near zero. The fraction of the signal the estimate keeps is
$\sum_i c_i^2 / (\sum_i c_i^2 + \sigma^2/\tau^2)$. Figure 3 (right) plots it for 200 images: at one defocus it is 0.91
on the CTF maxima and 0 at every zero; spread over 0.8 to 2.5 µm it stays between 0.80 and 0.85 at every resolution
finer than 15 Å. At lower resolution every CTF is small, and so is the share kept: 0.09 at zero frequency and 0.29
at 100 Å.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/ctf-correction.svg"><img src="figures/ctf-correction.light.svg" alt="Figure 3" width="100%"></picture>

*Figure 3.* Left: the CTF of one image at 1.5 µm defocus and its phase-flipped version, which restores the sign but not the amplitude near the zeros. Right: the share of the signal a Wiener average of 200 images keeps, $\sum c_i^2 / (\sum c_i^2 + \sigma^2/\tau^2)$ with $\sigma^2/\tau^2$ = 20 per image, for 200 images at one defocus and for 200 images spread evenly over 0.8 to 2.5 µm. 300 kV, $C_s$ 2.7 mm, amplitude contrast 0.1.


This is how the 2D classes are made (each class Wiener-filtered with a signal power per shell measured from the
agreement of its odd and even particles) and how every 3D reconstruction is made ([[Reconstruct: a 3D map from images at known poses|reconstruct]]: numerator and
weight grids, with a regulariser per shell).

## In the code

<details><summary><code>celeris.engine.ctf_2d</code> · celeris/engine.py:682 · 46 lines</summary>

```python
def ctf_2d(p: torch.Tensor, optics: Optics, fy: torch.Tensor, fx: torch.Tensor, box_a: float,
           ang_offset_deg: torch.Tensor | None = None, intact_first_peak: bool = False,
           bfactor: bool | None = None) -> torch.Tensor:
    """RELION-convention CTF on a half-plane grid.

    p: (n, 6) = defocusU, defocusV [A], defocus angle [deg], phase shift [deg], B-factor, scale.
    ang_offset_deg: (n,) rotation of the CTF frame (used to express a particle's CTF in a
    rotated class frame: astig angle -> angle - offset).
    intact_first_peak: 1 (times the scale and envelope) up to the first peak (RELION --ctf_intact_first_peak).
    bfactor: whether any row of p has a B-factor (has_bfactor of the table p comes from; None: tested here).
    """
    if optics.no_ctf:
        return torch.ones((p.shape[0], len(fy), len(fx)), device=p.device)
    lam, cs = optics.wavelength, optics.cs_mm * 1e7
    k3 = math.atan(optics.q0 / math.sqrt(1 - optics.q0 ** 2))
    sy = (fy / box_a)[:, None]
    sx = (fx / box_a)[None, :]
    s2 = sx * sx + sy * sy
    ang = torch.atan2(sy.expand_as(s2), sx.expand_as(s2))
    du, dv, da, ph, bf, sc = (p[:, i, None, None] for i in range(6))
    da = torch.deg2rad(da if ang_offset_deg is None else da - ang_offset_deg[:, None, None])
    df = 0.5 * (du + dv) + 0.5 * (du - dv) * torch.cos(2 * (ang - da))
    if optics.even_u4 or optics.ctf_mag:    # (a frame turned by ang_offset as the astigmatism: the CTF at ang + offset)
        off = None if ang_offset_deg is None else torch.deg2rad(ang_offset_deg)[:, None, None]
        chi = math.pi * lam * df * s2 + quartic_phase(optics, sx, sy, off) + k3 + torch.deg2rad(ph)
    else:
        chi = math.pi * lam * df * s2 - 0.5 * math.pi * cs * lam ** 3 * s2 * s2 + k3 + torch.deg2rad(ph)
    if optics.refocus:                      # (Params.refocus_a: images CTF-multiplied before the compact cut)
        m, v = refocus_mv(torch.sin(chi), df, torch.sqrt(s2), optics)
        out = sc * m * torch.rsqrt(v)
        if bool(torch.any(bf != 0)) if bfactor is None else bfactor:
            out = out * torch.exp(-bf * s2 / 4)
        return out
    if optics.phase_flip:                   # defocus 0: a micrograph whose CTF fit failed (pipeline._distrust) - not flipped
        return sc * torch.where(du + dv > 0, torch.sign(torch.sin(chi)), torch.ones_like(chi))
    if optics.premultiplied:                # (tomo_class2d: images already multiplied by their CTF x dose weight)
        out = sc * torch.sin(chi) ** 2
        if bool(torch.any(bf != 0)) if bfactor is None else bfactor:
            out = out * torch.exp(-bf * s2 / 4)
        return out
    out = sc * torch.sin(chi)
    if intact_first_peak:
        out = torch.where(chi.abs() < 0.5 * math.pi, sc.expand_as(out), out)   # |chi|: overfocused rows too
    if bool(torch.any(bf != 0)) if bfactor is None else bfactor:
        out = out * torch.exp(-bf * s2 / 4)
    return out
```

</details>

[celeris/engine.py lines 682-727 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/engine.py#L682-L727)

The grid is in cycles per box, divided by `box_a` to give Å⁻¹; the defocus ellipse is evaluated at every frequency's
angle. `ang_offset_deg` turns the astigmatism when a particle's CTF is needed in a rotated frame (the 2D classifier
rotates each particle into its class's frame, so its CTF turns with it). `phase_flip` returns only the sign. When
CtfRefine's fitted optics are applied, the $s^4$ term is replaced by `quartic_phase`, which adds the fitted even
aberrations and evaluates them at the corrected magnification ([[CtfRefine: per-particle defocus and the microscope's optics|ctfrefine]]).

<details><summary><code>celeris.engine.Optics</code> · celeris/engine.py:447 · 27 lines</summary>

```python
@dataclass
class Optics:
    voltage_kv: float
    cs_mm: float
    q0: float
    no_ctf: bool = False   # images without CTF information: CTF == 1 everywhere
    even_u4: tuple = ()    # even aberrations in the CTF phase (CtfRefine with the optics applied on the fly): the u^4
                           # terms of optics.EVEN - spherical, 4th-order astigmatism x / y, tetrafoil x / y - rad at
                           # u = s / even_s_max = 1; () none
    even_s_max: float = 0.0
    ctf_mag: tuple = ()    # (N00, N01, N10, N11): the k^4 terms of the CTF (spherical aberration, even_u4) at N k, for
                           # images resampled by optics.correct_images (on the fly: export.job_source) - their CTF is
                           # the detector's at N k, N = M^-1; the defocus term is exact already (transform_defocus)
    phase_flip: bool = False   # phase flipping only: CTF -> sign(CTF) x scale (no amplitude weighting, no Wiener
                               # terms from |CTF|: negative stain / low resolution, MotionCtf ctf "flip")
    premultiplied: bool = False   # the images were multiplied by their CTF once already (RELION 5 / TomoExtract tilt
                                  # stacks: x = w^2 P + w n): CTF -> scale x CTF^2 x exp(-B s^2 / 4), never negative - a
                                  # classification of such images then averages sum(w^2 x) / sum(w^4), not a CTF^2-filtered
                                  # average (tomo_class2d.TomoSource: scale = w's squared scale, B = its dose weight^2)
    refocus: tuple = ()    # EXPERIMENTAL (Params.refocus_a): the loaded images were multiplied by their CTF on the
                           # extracted box and then cut to a compact box and whitened (refocus_images); (table step A,
                           # g, gW): ctf_2d returns the matching transfer m / sqrt(v) (refocus_mv)

    @property
    def wavelength(self) -> float:
        v = self.voltage_kv * 1e3
        return 12.2643247 / math.sqrt(v * (1 + v * 0.978466e-6))
```

</details>

[celeris/engine.py lines 447-473 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/engine.py#L447-L473)

The power spectrum of step 1, and the least-squares score of every candidate CTF (normal equations in float64,
because single precision moves the optimum):

<details><summary><code>celeris.preprocess.power_spectrum</code> · celeris/preprocess.py:1818 · 23 lines</summary>

```python
def power_spectrum(mic: torch.Tensor, apix: float, tile: int = 512, keep: torch.Tensor | None = None) -> torch.Tensor:
    """Mean |FT|^2 of half-overlapping, mean-subtracted, edge-tapered tiles: (tile, tile//2+1).
    Keep the overlapping tiles as a view; only a batch is copied and tapered (at most 64 tiles in memory).
    keep: (rows * cols,) bool - only these tiles (junk masking: tile_keep).
    """
    st = tile // 2
    tiles = mic.unfold(0, tile, st).unfold(1, tile, st)
    nrows, ncols = tiles.shape[:2]
    r = torch.arange(tile, device=mic.device, dtype=torch.float32)
    edge = torch.clamp(torch.minimum(r, tile - 1 - r) / (tile * 0.05), max=1.0)
    win = (torch.sin(0.5 * math.pi * edge) ** 2)
    ps = torch.zeros(tile, tile // 2 + 1, device=mic.device)
    use = (torch.arange(nrows * ncols, device=mic.device) if keep is None
           else keep.to(mic.device).nonzero()[:, 0])
    for i in range(0, len(use), 64):
        idx = use[i:i + 64]
        t = tiles[idx // ncols, idx % ncols]
        t -= t.mean((1, 2), keepdim=True)
        t = t.to(torch.promote_types(t.dtype, win.dtype))  # preserve float32 tapering of float16 micrographs
        t *= win[None, :, None]
        t *= win[None, None, :]
        ps += torch.fft.rfft2(t).abs().pow(2).sum(0)
    return ps / max(1, len(use))
```

</details>

[celeris/preprocess.py lines 1818-1840 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/preprocess.py#L1818-L1840)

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

The sign used for phase flipping when picking, and the plain Wiener average of any grouping of particles at their
stored poses (a fixed 10 % of the mean weight as the regulariser). In the average the squared CTF is accumulated
rotated with the image (`ang_offset_deg=ps`): the astigmatism ellipse turns with the particle.

<details><summary><code>celeris.picking.ctf_sign</code> · celeris/picking.py:67 · 4 lines</summary>

```python
def ctf_sign(ny: int, nx: int, apix: float, du: float, dv: float, ang_deg: float, optics, dev,
             phase_deg: float = 0.0) -> torch.Tensor:
    """sign(CTF) on an rfft2 grid (ny, nx//2+1), RELION convention (as engine.ctf_2d)."""
    return torch.sign(ctf_value(ny, nx, apix, du, dv, ang_deg, optics, dev, phase_deg))
```

</details>

[celeris/picking.py lines 67-70 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/picking.py#L67-L70)

<details><summary><code>celeris.engine.Classifier2D.average</code> · celeris/engine.py:3759 · 28 lines</summary>

```python
    def average(self, idx, labels, n_groups, psi=None, offsets=None, wiener=0.1, batch=512) -> np.ndarray:
        """CTF-Wiener averages of particles `idx` grouped by `labels` (0..n_groups-1), using the given
        in-plane angles / shifts (default: the stored ones). Any subset, no re-classification."""
        dev, bm = self.dev, self.bmax
        idx = torch.as_tensor(np.asarray(idx), dtype=torch.long)
        lab = torch.as_tensor(np.asarray(labels), dtype=torch.long)
        psi = _take(self.psi, idx) if psi is None else torch.as_tensor(np.asarray(psi), dtype=torch.float32)
        off = _take(self.offsets, idx) if offsets is None else torch.as_tensor(np.asarray(offsets), dtype=torch.float32)
        self._wait_loaded(self.N)
        fy, fx = freqs(bm, dev)
        ph = TWO_PI / self.box_a
        num = torch.zeros((n_groups, bm, bm), device=dev)
        den = torch.zeros((n_groups, bm, bm // 2 + 1), device=dev)
        batch = average_batch(batch, bm, gpu_free(dev) if gpu.is_gpu(dev) else None)
        for i in range(0, len(idx), batch):
            j = idx[i:i + batch]
            ps, t, g = psi[i:i + batch].to(dev), off[i:i + batch].to(dev), lab[i:i + batch].to(dev)
            ctfp = _take(self.ctf_p, j).to(dev)
            c = self._ctf(ctfp, fy, fx, self.box_a)
            y = c * self._fetch(j, dev, bm) * torch.exp(1j * ph * (fx[None, None, :] * t[:, 0, None, None]
                                                                    + fy[None, :, None] * t[:, 1, None, None]))
            al = F.grid_sample(upsample2(y, bm)[:, None], rot_grid(-ps, bm, 2 * bm), align_corners=False)[:, 0]
            _iadd(num, 0, g, al)
            _iadd(den, 0, g, self._ctf(ctfp, fy, fx, self.box_a, ang_offset_deg=ps) ** 2)
        ft = torch.fft.rfft2(num, norm="forward") / (den + wiener * den.mean((1, 2), keepdim=True).clamp_min(1e-12))
        img = torch.fft.irfft2(ft, s=(bm, bm), norm="forward")
        img = img * soft_circle(bm, self.radius_a / self.apix_max, 3.0, dev)
        return img.cpu().numpy().astype(np.float32)
```

</details>

[celeris/engine.py lines 3759-3786 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/engine.py#L3759-L3786)

## Settings

The CTF is fitted by MotionCtf (*Motion correction & CTF*); these are its settings that concern the CTF.

| Setting | Default | What it changes |
|---|---|---|
| `kv` | 300 | Accelerating voltage (kV); sets $\lambda$. |
| `cs_mm` | 2.7 | Spherical aberration (mm). |
| `amp_contrast` | 0.1 | Amplitude contrast $Q_0$. 0.07 to 0.1 for ice; negative stain needs more. |
| `ctf` | fit | fit: the CTF in every model (Wiener); flip: phase flipping only; none: CTF = 1. |
| `ctf_res_lo_a` | 30 | Low-resolution end of the fit band (Å). |
| `ctf_res_hi_a` | 4.2 | High-resolution end (Å). Short of the 3.7 Å ice ring. On TMV (EMPIAR-13339), close to focus with only 3 to 4 rings between 30 and 5 Å, the share of 187 micrographs fitted within 300 Å of CtfRefine's values was 40 % without the spot mask and this limit, 53 % with the spot mask and 73 % with both. |
| `defocus_min_a`, `defocus_max_a` | 1,000, 50,000 | The defocus search range (Å). A fit at a bound is marked failed. |
| `phase_plate` | off | fit: the phase shift $\varphi$ of a phase plate is fitted per micrograph (above) and given to its particles. |
| `phase_min_deg`, `phase_max_deg` | 0, 180 | The phase-shift search range (degrees), at most 180° wide (it decides between a shift and that shift plus 180°). |
| `patch_ctf` | auto | Local defocus plane: auto applies it to the particles only for a significant tilt of at least 5°; apply, measure, off. |
| `patch_ctf_grid` | 3 | Regions per side for the local defocus. |
| `steep_planes` | tilted | Planes steeper than 30° are used only when the whole collection is tilted. |
| `flip_y` | off | Read TIFF movies mirrored in y, which matches RELION's coordinates and astigmatism angle. |

## Reading the results

MotionCtf's micrograph panel shows, for each micrograph, the power spectrum split into data and fit (as in Figure 2),
the equal-phase profile and the ring-by-ring correlation with its significance threshold. Read three numbers:

- **Defocus** ($\Delta f_U$, $\Delta f_V$): typically 0.5 to 3 µm for single particles. A cluster of micrographs at a
  bound of the search range means the range is wrong or there are no rings.
- **Astigmatism** ($\Delta f_U - \Delta f_V$): usually a few hundred Å. Thousands of Å point to a lens that was not
  aligned, or to a fit that latched onto something else.
- **Fit resolution**: how far out the rings agree. It reflects the micrograph (motion, ice, drift) more than the
  particles; [[Curate: which micrographs go on to picking|curate]] uses it to remove the clearly bad micrographs.

## Pitfalls

- **Wrong optics.** Voltage, $C_s$ and pixel size enter every frequency's phase. A pixel size off by a few percent
  shifts every ring and the resolution at which the fitted CTF goes wrong.
- **The hand of the astigmatism angle.** TIFF movies read in file row order are the y-mirror of RELION's micrographs
  of the same movies; `flip_y` matches RELION's coordinates, astigmatism angle and hand.
- **Fit resolution is not particle resolution.** A micrograph whose rings are fitted to 4 Å can still give poor
  particles (motion, thick ice), and a fit to 8 Å on thin, flat ice can give particles that reach 3 Å after
  per-particle refinement.
- **Close to focus** (fewer than 2 rings in the band) the defocus is not constrained, and the job warns. A finer
  `ctf_res_hi_a` holds more rings; Curate's `min_ctf_rings` leaves such micrographs out.
- **Phase plates.** Without `phase_plate` fit, a phase-plate spectrum's rings do not match any CTF with the
  amplitude contrast alone; raising `amp_contrast` is a constant phase for all micrographs, while a Volta plate's shift
  drifts. Fit the shift per micrograph instead.
- **Negative stain** has rings only to about 15 Å and much more amplitude contrast: use `ctf` flip or none there.

## References

1. Erickson HP, Klug A (1971) Measurement and compensation of defocusing and aberrations by Fourier processing of electron micrographs. *Philosophical Transactions of the Royal Society of London. B, Biological Sciences* 261:105-118. [doi:10.1098/rstb.1971.0040](https://doi.org/10.1098/rstb.1971.0040)
2. Wade RH (1992) A brief look at imaging and contrast transfer. *Ultramicroscopy* 46:145-156. [doi:10.1016/0304-3991(92)90011-8](https://doi.org/10.1016/0304-3991(92)90011-8)
3. Rohou A, Grigorieff N (2015) CTFFIND4: Fast and accurate defocus estimation from electron micrographs. *Journal of Structural Biology* 192:216-221. [doi:10.1016/j.jsb.2015.08.008](https://doi.org/10.1016/j.jsb.2015.08.008)
4. Mindell JA, Grigorieff N (2003) Accurate determination of local defocus and specimen tilt in electron microscopy. *Journal of Structural Biology* 142:334-347. [doi:10.1016/S1047-8477(03)00069-8](https://doi.org/10.1016/S1047-8477(03)00069-8)
5. Zhang K (2016) Gctf: Real-time CTF determination and correction. *Journal of Structural Biology* 193:1-12. [doi:10.1016/j.jsb.2015.11.003](https://doi.org/10.1016/j.jsb.2015.11.003)
6. Penczek PA (2010) Image restoration in cryo-electron microscopy. *Methods in Enzymology* 482:35-72. [doi:10.1016/S0076-6879(10)82002-6](https://doi.org/10.1016/S0076-6879(10)82002-6)
