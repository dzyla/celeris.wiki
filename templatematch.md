# TemplateMatch: high-resolution 2D template matching

## In plain words

Particles are usually found by their rough shape, as dark blobs of the right size. Dirt and neighbouring proteins can
look like that too. If the structure of your protein is already known, you can search for its fine pattern instead,
which hardly anything else shares.

The program compares the known structure, turned in every possible way, with every place in the picture. A match gives
the position and also the direction of the particle. With so many attempts some matches happen by chance, so only
those that are clearly better than chance are kept. It takes much more computing than the usual search.

## The problem

Picking by shape ([[Pick and ManualPick: finding particles on micrographs|pick]]) uses only low resolution, where a particle is a blob and so are its neighbours, ice and
aggregates. At high resolution a projection of a known structure is a very specific pattern: it matches the particle
and almost nothing else, but only at the right orientation (within a degree or two) and at the right defocus. *High-resolution template matching* (TemplateMatch) searches every micrograph with projections of a known 3D map at every
orientation of a fine grid and several defocus planes, at 3.5 Å by default. Where a projection fits far better than
chance, there is a particle, and the search has found its position, its 3D orientation and its height in the ice (from
the defocus) at once. The method is that of Rickgauer et al. (2017), as implemented in the `match_template` program of cisTEM
(Grant et al. 2018; Lucas et al. 2021): the same whitening, per-pixel statistics and false-positive threshold, with a faster cascade as
the default mode. The picks feed [[Extract: cutting particle images out of the micrographs|extract]], and their poses start a [[Refine3D: gold-standard 3D refinement|refine3d]] or a [[Reconstruct: a 3D map from images at known poses|reconstruct]] without any
search. The difficulty is the size of the search: for beta-galactosidase (EMPIAR-10204, D2 symmetry) 395,760
orientations times 13 defocus planes at every pixel, and with that many trials the best match on pure noise is high
too.

## The idea in simple terms

Imagine sliding a transparency of the particle, in every possible orientation, over a very noisy photograph, and
recording at every position the best agreement. Noise alone produces some agreement everywhere, and the more
orientations you try, the higher the best accidental agreement becomes. If the noise is made white and every template
has the same total energy, the agreement on noise follows a known distribution, so the height that one accidental
match per micrograph reaches can be computed in advance. Anything well above that height is a particle.

The picture leaves out that the trials are not independent (neighbouring orientations look alike), which makes the
computed threshold conservative, and that the full search is too slow for routine use; the default mode finds
candidate sites at low resolution first and searches only there at full resolution.

## The model

**Whitening.** The micrograph is Fourier-binned to `res_a` / 2 per pixel, divided by the square root of its radially
averaged power spectrum $P(k)$ (lightly smoothed over shells), and scaled to unit variance:

$$\hat{f}(k) = \frac{F(k)}{\sqrt{P(|k|)}}$$

The noise is then white, the same at every frequency. Dark particles are negated (white protein).

**Templates.** For an orientation $A$ and a defocus offset $\delta z$, the template is the map's central slice
([[Projections and the central slice|projection]]) times the micrograph's CTF at defocus $\Delta f + \delta z$ ([[The contrast transfer function|ctf]]), times the same whitening curve,
low-passed to `res_a`; back in real space it is set to zero mean and unit norm:

$$t_{A, \delta z} = \mathcal{F}^{-1}\left[ \frac{\mathrm{CTF}_{\Delta f + \delta z}(k)\, \hat{V}(A^T k)}{\sqrt{P(|k|)}} \right], \qquad \sum_u t = 0, \quad \sum_u t^2 = 1$$

The map is solvent-masked and low-passed first. With a unit-norm template on white, unit-variance noise, the
cross-correlation $c(x) = \sum_u t(u)\, \hat{f}(x + u)$ at a position without a particle is close to
$\mathcal{N}(0, 1)$.

**The z-score.** For every pixel $x$ the search keeps, over all $N_T$ trials (orientations times planes), the maximum
$c_{max}(x)$, the trial that gave it, and the mean and standard deviation of $c$ over all trials:

$$z(x) = \frac{c_{max}(x) - \mu(x)}{\sigma(x)}$$

Dividing by the pixel's own trial statistics removes what all templates share (local contrast, ice); this map is
cisTEM's scaled maximum intensity projection.

**The threshold.** If the $N_{pix} N_T$ values were independent $\mathcal{N}(0, 1)$, the expected number above $z$
would be $N_{pix} N_T \cdot \frac{1}{2} \mathrm{erfc}(z / \sqrt{2})$. Setting it to $n_{fp}$ = `false_positives` (1 per
micrograph) gives

$$z^{*} = \sqrt{2}\ \mathrm{erfc}^{-1}\left( \frac{2\, n_{fp}}{N_{pix}\, N_T} \right)$$

7.0 to 7.65 for $10^{12}$ to $10^{14}$ trials (7.35 for $10^{13}$, the 7.34 of Rickgauer et al. 2017; 7.43 for
beta-galactosidase). The expected number of trials above $z^*$ is a sum over the trials, so it needs no independence
between them; and since each pick carries the score of one trial, the expected number of false picks is at most
$n_{fp}$. What the threshold does assume is the null distribution of each score: $\mu$ and $\sigma$ are estimated
from a sample of trials, and the tail of the score need not be Gaussian, so $z^*$ is a nominal threshold, and its
false-positive rate is measured. At $z^*$ = 7.72 the fast search made 10 false picks on 30 phase-randomised images of
yeast lamellae (EMPIAR-11544), 0.33 per image against a nominal 1, and none on 15 real images searched with an
unrelated template.

**Depth.** The best plane's offset $\delta z$ (refined by a parabola through the planes' scores) is the particle's
height in the ice. Defocus is underfocus-positive (the RELION convention), so $\delta z > 0$ means *lower* in the ice,
nearer the objective lens. Per micrograph a plane is fitted to the kept picks' depths: the ice's tilt, and the spread
of the depths about it (the thickness the particle centres fill, plus each pick's defocus error of about 25 Å).

**Statistics of each pick.** Besides $z$, every pick stores the numbers the search has at its pixel: its best
correlation $c_{max}$, the mean $\mu$ and standard deviation $\sigma$ of the correlation over the sampled orientations
and planes (`search_mean`, `search_sd`), and the signal-to-noise ratio

$$\mathrm{SNR} = c_{max} / \sigma_0, \qquad \sigma_0 = 1$$

the best correlation over the noise level of one correlation (the micrograph is whitened to unit variance and every
template has unit norm, so a correlation on noise is $\mathcal{N}(0, 1)$; cisTEM's SNR divides by the standard
deviation over the whole search instead). At a particle the spread over orientations is large, which lowers $z$ but
not the SNR: strong particles can have a modest $z$, and peaks beside a particle can reach the particles' $z$ with a
third of their SNR. Zhang, Grant and Grigorieff (2026) used both numbers. Celeris combines them into one score: with
$Q$ the upper tail of the standard normal,

$$p_N(t) = 1 - (1 - Q(t))^{N_T}, \qquad p = \max(p_N(z),\ p_N(\mathrm{SNR})), \qquad \mathrm{log\_p} = -\log_{10} p$$

$p_N(t)$ is the chance that the best of $N_T$ independent $\mathcal{N}(0, 1)$ correlations at one pixel reaches $t$.
Taking the larger of the two is an intersection-union test, valid at its level whatever the dependence between $z$
and the SNR: a pick counts only when both are improbable under noise. Like $z^*$, $p_N$ assumes standard normal scores
under noise; positive correlation between the trials only makes it conservative. This is Celeris's own score, not
the 2D template-matching p-value of Zhang, Cossio, Rangan, Lucas and Grigorieff (2025), which models the joint noise
distribution of the two statistics. The expected number of false picks per micrograph at a score is
$N_{pix}\, p$. Each pick also carries its micrograph's CTF fit resolution, whether that fit is trusted, the water-ring
index, the ice share of the region map and the relative ice thickness (Å above the thinnest micrograph of the MotionCtf
job).

**Filters.** `rules` keeps a pick only inside every given range of these values, besides the threshold, for example
`snr >= 6`, `log_p >= 8`, `search_mean >= 0`, `search_sd <= 1.1` or `ice_a 0..800`. `ice_a` is relative to the
thinnest micrograph of the job, not an absolute thickness: the 100 to 800 Å range of Zhang et al. (2026) does not carry
over. The job's page changes the rules on the same job, like the threshold. On two simulated micrographs of nine
particles each, the peaks around each particle reached $z$ 6.6 to 7.8, as high as the particles' own 6.8 to 8.8, but
their SNR was 8 to 18 against the particles' 30 to 37 and their mean correlation over orientations 0 to 3 against 6 to
9: `snr >= 20` or `search_mean >= 3` kept every particle and no other peak.

**Picks kept by a false-discovery rate.** With `decoy_share` above 0 the job also searches a phase-randomised copy of
a share of its micrographs (every micrograph whose movie number is a multiple of $1 / s$, at least one): the copy keeps
the micrograph's Fourier amplitudes, so the whitening and every stage of the search see the same noise level, and
holds no particle. Only the area the micrograph's own search covers is randomised (a padded border stays as it is),
and the copy is searched over that area. The phases are those of white noise, so every Fourier amplitude is kept
exactly. Its candidates are decoys, kept in the job's `decoys` table with every value a pick carries and never
extracted. With $T(t)$ the job's candidates with SNR $\geq t$, $D(t)$ the decoys with SNR $\geq t$ and $\pi$ the
pixels searched on the micrographs over the pixels searched on their decoy copies (about $1 / s$), the estimated
false-discovery rate of the picks above $t$ is

$$\widehat{\mathrm{FDR}}(t) = \pi\, D(t) / T(t)$$

With `threshold_by` fdr the job keeps the largest set of candidates for which the conservative bound
$\pi\, (D(t) + 1) / T(t)$ stays at or below `fdr`. No cut holds unless at least $\pi\, (D + 1) / \mathrm{fdr}$
candidates lie at or above it, $D$ the decoys there: $\pi / \mathrm{fdr}$ when there are none. The candidates are
ranked by SNR, not by $z$; the $z$ gates of the search stay as they are, so only candidates stored by the search
(`min_z`) can be kept. The job's limits (`rules`, the P(ice) limit at the source micrograph's position) apply to the
decoys as to the picks; a rule on a value the decoys lack is refused rather than applied to the picks alone. While the
job runs, every micrograph is kept by $z$, and the cut is applied when it ends (or when a stopped job is finalized).
When another job takes the picks as they are made (an Extract following the job, a Live session), the job keeps them
by $z$ at its end, says so, and the cut can be applied on the finished job. A job keeping by $z$ with decoys reports
the FDR of its $z$ picks the same way. What the decoys cannot model is structure (ice contamination, carbon edges,
other molecules the template matches) that phase randomisation removes: false picks on it count as particles, so the
estimate is the rate on unstructured noise and a lower bound of the false share. With particles planted in
phase-randomised micrographs it is calibrated (98.9, 95.1 and 90.4 % of the picks true at 1, 5 and 10 %); on the real
micrographs of a small protein the picks at 5 % behaved as 40-47 % particles in planted-particle mixtures, about ten
times more false picks than estimated. Keeping by $z$ is therefore the default and the FDR an option; a decoy with
structure (the mirrored-hand template, or another fold of similar size, searched on the same micrographs) would measure
the structured part and is not implemented.

## A worked example

Figure 1 is a search on a simulated micrograph of 672 × 672 Å at 1.75 Å per pixel: twelve copies of adenylate kinase
(a 214-residue protein; its Cα atoms from PDB 1AKE as a density map), each at an orientation of the search grid, imaged
at 300 kV and 1.0 µm defocus with white noise 12.5 times the particles' signal variance per pixel. The search tries
8,580 orientations (12° out of plane, 12° in plane) at one defocus plane. With 112,896 searchable pixels the threshold
for one expected false pixel is $z^*$ = 5.99. On a copy of the micrograph with random phases, which has the same power
spectrum but no particles, the number of pixels above each $z$ follows the prediction for independent trials closely,
slightly below it, and one pixel reaches 6.01. On the micrograph twelve pixels lie above the threshold, one at each
particle, at $z$ 7.3 to 8.4; there are no false picks.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/templatematch-z.png"><img src="figures/templatematch-z.light.png" alt="Figure 1" width="100%"></picture>

*Figure 1.* Left: the $z$ of the best orientation at every pixel of a simulated micrograph with twelve copies of adenylate kinase (circles: their true positions), each pixel shown as the maximum of its 5 × 5 neighbourhood. Right: the number of pixels whose $z$ reaches each value, on the micrograph and on a phase-randomised copy of it, against the prediction for the best of $N_T$ independent normal trials per pixel; the dotted line is the threshold $z^*$, ticks mark the particles' $z$. Computed with `celeris.tm2d.search_full` and `celeris.tm2d.threshold_for`.


## The algorithm

**Exhaustive** (`mode` exhaustive): every orientation of the asymmetric unit (directions `angle_step` apart, reduced
to one asymmetric unit of `sym`, times in-plane angles every `psi_step`) and every defocus plane against the whole
micrograph. Each template is zero-padded to the micrograph and correlated by FFT, in batches reduced in one pass into
the running maximum, sum and sum of squares per pixel. This is the reference statistic; it takes minutes per
micrograph for beta-galactosidase and many hours for images of cell lamellae.

**Fast** (`mode` fast, the default): a cascade in which each stage costs less per candidate than the last did per
pixel.

1. **Sieve** at `sieve_res_a` (8 Å) over the whole micrograph, at an angular step from the particle's size (half a step
   moves its edge by 0.75 times the sieve's resolution: 4° for the 60S ribosome, 6.5° for beta-galactosidase), keeping
   per pixel the best orientation and the best one at least `sieve_second_deg` (20°) from it. Sites are maxima in
   position *and* orientation: a pixel is suppressed only by a better one within 0.2 diameters at an orientation
   within `site_alpha_deg` (15°), so particles overlapping in projection keep their own sites.
2. **The sieve's low-rank basis** (part of step 1; `sieve_energy` 0.98). The sieve's templates go through a basis. In the coordinates $y_j$ of
   their band-limited spectra, the eigenvectors $e_k$ of $G = \sum_j y_j y_j^T$ with the largest eigenvalues
   $\lambda_k$ hold a share $f = \sum_{k \leq K} \lambda_k / \sum_k \lambda_k$ of the templates' energy (the 60S
   ribosome at 8 Å: 232,380 orientations of 9,216 pixels, $K$ = 1,428 for $f$ = 0.98). Each template is
   $t_j \approx \sum_k a_{jk} u_k$, so its correlation map is $c_j(p) \approx \sum_k a_{jk} U_k(p)$, with $U_k$ the
   correlation of basis image $u_k$ with the micrograph: $K$ FFTs instead of one per template, then a matrix product
   that keeps only each pixel's running maximum. The mean and variance over the templates follow from the
   coefficients, $\sum_j c_j(p) = \bar{a} \cdot U(p)$ and $\sum_j c_j(p)^2 = \sum_k \lambda_k U_k(p)^2$ (exact
   for the approximate scores; the discarded share of the energy is not modelled). The basis keeps $f$ of the
   templates' *summed* energy; a single template can lose more or less than that. The sieve uses these approximate
   scores only to propose sites, with its site threshold scaled by $\sqrt{f}$, and every site is scored again with
   the exact templates. On 30 lamella images (EMPIAR-11544) the cascade with and without the basis had the same recall
   and 99.1 % of their picks in common, at 17.6 s against 28.1 s per image on an RTX 5090.
3. **Screen** at the sieve's resolution: both orientations of each site are perturbed by half a step within 2
   pixels, and sites with $z \geq$ `screen_z` (5) go on.
4. **Middle stage** at `mid_res_a` (6 Å): a local search a quarter step about the best (`mid_levels`), over the depth
   planes of that resolution (3 planes for ±1,200 Å), $z$ from 4,096 random orientations at that pixel; sites with
   $z \geq$ `mid_z` (6.25) go on, at most `max_sites` (5,000) per micrograph.
5. **Refinement** at `res_a`: every plane at the best orientation, perturbations within one grid step, every plane
   again, half a step; sub-pixel position and defocus by parabolas (the role of cisTEM's `refine_template`).
6. **Statistics**: the exhaustive search's $\mu$ and $\sigma$ at each final pixel, from `stats_orientations` (40,000)
   random orientations of the full grid times every plane, and the grid's best value there, not the refined one (a
   maximum over a continuum of orientations is higher for noise too). That best trial is then correlated once more
   with its template made as the exhaustive mode makes it (`unwrapped_score`): the stages work with templates cut to
   the template box, in which the signal the CTF spreads beyond the box is lost, while the exhaustive mode applies the
   CTF on the micrograph's grid. $z$ is then compared with the full search's threshold.

The gates of stages 2 to 4 (`site_z`, `screen_z`, `mid_z`) were set on a 342 Å particle. With `stage_cuts` scaled
each is multiplied by the score a particle at this search's threshold is expected to show at that stage,
over 0.9 times the same for that particle, and never raised. The default, auto, scales the gates for particles up to
about 100 Å across (the `diameter_a` given, else twice the largest distance of the template's mask from its own
centroid, to within a voxel or two) and keeps them fixed for
larger ones and for a template whose mask is empty; a job decides once, when it first runs, and keeps that rule when it
is resumed (`SCALED_MAX_DIAMETER_A`): on planted 60 Å particles (192 per noise
level, 3.5 Å search) the fixed gates found 15 and 1 at noise 1.0 and 1.5, the scaled ones 22 and 4; on planted 112 Å
and 164 Å particles the scaled gates were the fixed ones; on EMPIAR-10644 beta-galactosidase (205 Å, 40 micrographs
at 3.5 Å) they were lowered by about 13 %, so that the cascade carried 5 to 13 times as many sites through its
stages: 4.3 times the search time (94.6 s against 22.1 s) for 2,949 against 2,937 of 3,029 particles refined
independently (+0.4 %); on the EMPIAR-11544 lamellae (60S ribosome, images 105 and 138) both gave the same recall
(0.931 of the deposited peaks, 0.967 of the exhaustive set) in the same time. The expected score follows from the template: at the particle's
pixel the matching template correlates $S$, another orientation's $S \rho$ plus noise, so
$z = S (1 - \bar{\rho}) / \sqrt{1 + S^2 \sigma_\rho^2}$, with $\bar{\rho}$ and $\sigma_\rho$ the mean and spread of
the correlation between projections in the stage's band and $S$ the stage's share of the full band's. Projections of
a large particle are unlike each other at 8 Å ($\bar{\rho}$ = 0.02 for the 60S ribosome, 0.06 for
beta-galactosidase); those of a 60 Å particle are alike (0.74 for a pseudo-atomic test particle), and the fixed gates
dropped two thirds of such particles the full search detects. A threshold set below the automatic one keeps the fixed gates: scaled to it,
they fell to their floor and the cascade stored near-duplicates of one particle (threshold 4 on simulated micrographs:
1,753 candidates against 71).

**Final picks** (both modes). Picks closer than `min_dist_frac` times the diameter keep only the best when their
orientations are within 15°; within half that distance only the best, unless their centres (image position and
depth) are more than `depth_sep_frac` times the diameter apart in 3D (two particles above each other in a thick
sample). Applied to the whole minimum distance, the 3D rule dropped picks at deposited particle positions (recall of
the deposited peaks 0.898 against 0.923 on 30 lamella images), so it stays at half. The
duplicate rule of the jobs that use the particles (Reconstruct, refinements, classifications, ParticleSets) applies
the same 3D separation: of two template-matched particles closer than half the minimum distance in the image, both
stay only when their centres with their depths are `depth_sep_frac` times the diameter apart or more. Of
two picks closer than `ghost_xy_a` (5 Å) in the image with poses within `ghost_deg` (30°), up to the
template's symmetry, the weaker is dropped whatever their depths: the same particle found again at a depth alias.
Of two picks closer than `ghost_any_xy_a` (1 Å), whatever their poses, the weaker is dropped too: a nearly
symmetric particle searched without its symmetry has aliases at the rotation of the symmetry it nearly has. On
simulated beta-galactosidase micrographs searched with its D2 symmetry the two rules removed every depth alias (the
same particle found 150 to 840 Å above or below itself) with recall unchanged. Searched without the symmetry, aliases
remain: 1 of 36 for D2 beta-galactosidase searched as C1, and 25 of 43 for a nearly symmetric particle (beta-
galactosidase without one quarter) searched as C1. Give the template's symmetry in `sym` when it has one. On the
lamella images the rules dropped no pick, because the close pairs there are ribosomes above each other at unrelated
poses. Candidates down to `min_z` are stored, so the threshold
can move later. In exhaustive mode they are every candidate; in fast mode they are the sites that passed the screen
and the middle stage, so below the automatic threshold the list is incomplete (on 30 phase-randomised lamella images
the counts below $z \approx 7.0$ were incomplete at a threshold of 7.72). A threshold lowered afterwards keeps what is
stored and cannot bring back a site the middle stage dropped: for a much lower threshold, lower `mid_z` and
`screen_z` and search again.

**Baited reconstruction** (`omit_sphere`; Lucas et al. 2023): a sphere of the template is set to zero (at every
symmetry copy) before the search; the picks are reconstructed at their poses and the density in the sphere is compared
with the full map's. Density that comes back came from the micrographs, not from the template. Zhang et al. (2026) used
this route for a 43 kDa kinase (EMPIAR-10252): reconstructed directly at the template-matching poses of about 8,000
stringently selected picks, it recovered ATP and a deleted helical turn left out of the template. Weak second picks 32 -
55 Å from a strong particle at another pose carry the template into the map: on synthetic micrographs at 0.01 false
positives, the default score (`unwrapped_score`) let 9 such picks through beside the 8 particles found, and a region absent from
the template read 0.20 - 0.23 of the plain map's density in the omit composite (box-cut score: below 0), so check close pairs of picks before reading density in an omitted region.

## In the code

The false-positive threshold:

<details><summary><code>celeris.tm2d_search.threshold_for</code> · celeris/tm2d_search.py:109 · 6 lines</summary>

```python
def threshold_for(n_pixels: float, n_trials: float, false_positives: float = 1.0) -> float:
    """z at which false_positives of n_pixels x n_trials independent N(0, 1) values are expected above it (cisTEM:
    sqrt(2) erfcinv(2 / (pixels x trials)))."""
    from scipy.special import erfcinv
    p = min(0.5, max(false_positives, 1e-12) / max(n_pixels * n_trials, 1.0))
    return float(math.sqrt(2.0) * erfcinv(2.0 * p))
```

</details>

[celeris/tm2d_search.py lines 109-114 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tm2d_search.py#L109-L114)

Whitening the micrograph: the radial power spectrum (half weight on the $k_x = 0$ column, which holds each frequency
and its mate), its smoothing and the curve the templates reuse.

<details><summary><code>celeris.tm2d_search.whiten</code> · celeris/tm2d_search.py:328 · 39 lines</summary>

```python
def whiten(mic: torch.Tensor, apix: float, work_apix: float, dark: bool = True, bounds=None) -> Whitened:
    """The micrograph Fourier-binned to ~work_apix and whitened: its spectrum divided by the square root of its
    radially averaged power (lightly smoothed over shells), so the noise is white with unit variance per pixel.
    bounds: the area searched ((x0, x1, y0, y1) in mic's pixels; None: picking.valid_bounds of mic - a decoy copy is
    searched over its micrograph's, tmfdr)."""
    from .picking import valid_bounds
    ny, nx = mic.shape
    wa = max(apix, work_apix)
    my, mx = int(round(ny * apix / wa / 2)) * 2, int(round(nx * apix / wa / 2)) * 2
    # an odd width at the micrograph's own sampling rounded up (95 -> 96): its spectrum has one column fewer than that
    # grid (index_add_ size error on every micrograph) - the width alone is held at the input's (an odd height
    # rounded up ran: its sampling is kept as it was)
    mx = min(mx, nx - nx % 2)
    wa = apix * ny / my
    x = mic.float()
    Fm = crop_half(torch.fft.rfft2(x - x.mean(), norm="forward"), my, mx)
    ky, kx = _grid(my, mx, wa, mic.device)
    kr = torch.sqrt(ky * ky + kx * kx)
    dk = 1.0 / (max(my, mx) * wa)
    idx = torch.round(kr / dk).long()
    n = int(idx.max()) + 1
    p = Fm.real ** 2 + Fm.imag ** 2
    w = torch.ones_like(p)
    w[:, 0] = 0.5                                      # the kx = 0 column holds each frequency and its mate
    cnt = torch.zeros(n, device=mic.device).index_add_(0, idx.reshape(-1), w.reshape(-1))
    psd = torch.zeros(n, device=mic.device).index_add_(0, idx.reshape(-1), (p * w).reshape(-1)) / cnt.clamp_min(1e-9)
    k = torch.tensor([1.0, 2.0, 3.0, 2.0, 1.0], device=mic.device) / 9
    psd = F.conv1d(F.pad(psd[None, None], (2, 2), mode="replicate"), k[None, None])[0, 0]
    curve = 1.0 / torch.sqrt(psd.clamp_min(psd[1:].max() * 1e-12))
    curve[0] = 0.0
    Fw = Fm * curve[idx]
    img = torch.fft.irfft2(Fw, s=(my, mx), norm="forward")
    img = img / img.std().clamp_min(1e-12)
    if dark:
        img = -img
    x0, x1, y0, y1 = valid_bounds(mic) if bounds is None else (int(v) for v in bounds)
    s = my / ny
    return Whitened(img, wa, dk, curve, (int(x0 * s), int(math.ceil(x1 * s)), int(y0 * s), int(math.ceil(y1 * s))),
                    apix * nx / mx)
```

</details>

[celeris/tm2d_search.py lines 328-366 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tm2d_search.py#L328-L366)

Making the templates: projection, CTF times whitening times band filter, zero mean and unit norm in real space.

<details><summary><code>celeris.tm2d_search.Templates.make</code> · celeris/tm2d_search.py:445 · 14 lines</summary>

```python
    def make(self, A: torch.Tensor, C: torch.Tensor) -> torch.Tensor:
        """Real templates (n, n_df, b, b) for orientations A (n, 3, 3) and filters C (n_df, b, bh) from ctf(); made in
        place where it can (one filter: the projections multiplied in place)."""
        P = project(self.vol, A)
        if C.shape[0] == 1:
            X = P.mul_(C[0])[:, None]
        else:
            X = P[:, None] * C[None]
        del P
        t = torch.fft.irfft2(X, s=(self.b, self.b), norm="forward")
        del X
        t -= t.mean((-2, -1), keepdim=True)
        t /= t.norm(dim=(-2, -1), keepdim=True).clamp_min(1e-12)
        return t
```

</details>

[celeris/tm2d_search.py lines 445-458 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tm2d_search.py#L445-L458)

The exhaustive search: the template's FFT on the padded grid, the correlation, the per-pixel reduction and $z$ at the
end.

<details><summary><code>celeris.tm2d_search.search_full</code> · celeris/tm2d_search.py:692 · 121 lines</summary>

```python
def search_full(wh: Whitened, tm: Templates, A: torch.Tensor, ctf_p: torch.Tensor, chunk: int = 0,
                log=None, work: int | None = None, progress=None, second_deg: float = 0.0,
                stats_every: int = 1, gemm_fwd: bool = False) -> dict:
    """Every orientation (A) x defocus plane (ctf_p rows) against the whole micrograph: the template zero-padded to
    the micrograph (FFT-friendly size), correlated by FFT. Per pixel of the micrograph: max, its trial (orientation
    index x n_df + plane), mean and std over all trials, z = (max - mean) / std. The templates are made per chunk of
    orientations (chunk: 0 = from the budget, a quarter of it) and correlated in batches (_batch). log: a line every
    LOG_S seconds (orientations done, time left); progress(fraction done) after every chunk. second_deg > 0: also the
    best trial at least that far (in orientation) from the best one, per pixel (max2 / arg2; tracked batch by batch,
    so approximate): a particle seen at a pixel where another particle's shoulder wins keeps its orientation there.
    stats_every k > 1: the mean and sd from every k-th batch of trials only (a uniform subset; a sieve's z needs no
    more). gemm_fwd: each template's transform on the padded grid as an rfft along x and a matrix product along y
    (the template's b rows only), not a zero-padded FFT.
    (Tried: the y correlation as GEMMs over the x frequencies with each column's Hankel matrix, then one transform
    along x - the same maps, but 91 vs 74 us per sieve template on an RTX 5090, 432 vs 250 on an RTX 2080 Ti.)"""
    m = wh.image
    dev = tm.vol.dev
    work = work or budget(dev)
    my, mx = m.shape
    b = tm.b
    c = b // 2
    Ny, Nx = fft_grid(my, mx, dev)
    mp = torch.zeros((Ny, Nx), device=dev)
    mp[:my, :mx] = m.to(dev)
    M = torch.fft.rfft2(mp)
    ky = torch.fft.fftfreq(Ny, device=dev)[:, None]
    kx = torch.fft.rfftfreq(Nx, device=dev)[None, :]
    # conj of the centring phase (the template centred at 0) and the inverse transform's 1 / (Ny Nx)
    MR = M * (torch.exp(-2j * math.pi * (ky * c + kx * c)) / (Ny * Nx))
    del M, mp
    C = tm.ctf(ctf_p)
    n_df = len(ctf_p)
    mxv = torch.full((my, mx), -1e30, device=dev)
    arg = torch.zeros((my, mx), dtype=torch.int32, device=dev)
    s1 = torch.zeros((my, mx), device=dev, dtype=gpu.wide(dev))
    s2 = torch.zeros((my, mx), device=dev, dtype=gpu.wide(dev))
    a1 = torch.zeros((my, mx), device=dev)
    a2 = torch.zeros((my, mx), device=dev)
    B = _batch(dev, Ny, Nx, b, work)
    if not chunk:
        chunk = int(max(1, min(512, 0.25 * work // (tm.bytes_per(n_df) + n_df * b * b * 4))))
    if second_deg > 0:
        Q = quaternions(A.cpu()).float().contiguous().to(dev)
        ca2 = math.cos(math.radians(second_deg) / 2)
        mx2 = torch.full((my, mx), -1e30, device=dev)
        arg2 = torch.zeros((my, mx), dtype=torch.int32, device=dev)
    if gemm_fwd:                                      # conj of the DFT along y of b rows: (Ny, b)
        xd = gpu.exact_device(dev)                     # (float64 phases: on the CPU for MPS)
        Ec = torch.exp(2j * math.pi * torch.outer(torch.arange(Ny, device=xd, dtype=torch.float64),
                                                  torch.arange(b, device=xd, dtype=torch.float64)) / Ny).to(torch.complex64).to(dev)
    Nh = Nx // 2 + 1
    Xb = torch.empty((min(B, len(A) * n_df), Ny, Nh), dtype=torch.complex64, device=dev)   # the maps, in place
    one = cufft.available(Xb)
    pad = None if gemm_fwd else torch.zeros((len(Xb), Ny, Nx), device=dev)    # the templates zero-padded (r2c)
    t0 = time.perf_counter()
    t_log = t0
    n_acc = 0
    n_stat = 0
    pace = gpu.Pace(dev)
    for i in range(0, len(A), chunk):
        t = tm.make(A[i:i + chunk], C).reshape(-1, b, b)           # trial index = orientation x n_df + plane
        for j in range(0, len(t), B):
            tb = t[j:j + B]
            nb = len(tb)
            if gemm_fwd:                              # each template's spectrum made and transformed in turn (in L2)
                R = gpu.conj_(torch.fft.rfft(tb, n=Nx, dim=-1))
                if one:
                    for k in range(nb):
                        torch.matmul(Ec, R[k], out=Xb[k]).mul_(MR)
                        cufft.c2r_inplace(Xb[k:k + 1], Ny, Nx)
                else:
                    torch.matmul(Ec, R, out=Xb[:nb]).mul_(MR)
                del R
            else:
                pc = pad[:nb]
                if n_acc:                             # (the corner written before: zero again)
                    pc.zero_()
                pc[:, :b, :b] = tb
                cufft.r2c(pc, out=Xb[:nb])
                gpu.conj_(Xb[:nb]).mul_(MR)
                if one:
                    for k in range(nb):
                        cufft.c2r_inplace(Xb[k:k + 1], Ny, Nx)
            if one:                                   # MR carries 1 / (Ny Nx)
                cc = torch.view_as_real(Xb[:nb]).view(nb, Ny, 2 * Nh)[..., :Nx]
            else:
                cc = torch.fft.irfft2(Xb[:nb], s=(Ny, Nx), norm="forward")
            stat = n_acc % stats_every == 0
            _reduce(cc, my, mx, mxv, arg, i * n_df + j, a1, a2, stat,
                    (mx2, arg2, Q, n_df, ca2) if second_deg > 0 else None)
            if stat:
                n_stat += len(cc)
            n_acc += 1
            pace.mark()                               # a bounded queue (several GPUs, one thread each)
            if n_acc % 64 == 0:                       # float32 partial sums, folded into float64 now and then
                s1 += a1
                s2 += a2
                a1.zero_()
                a2.zero_()
            del cc
        del t
        done_ = min(len(A), i + chunk)
        if progress is not None:
            progress(done_ / len(A))
        if log is not None and time.perf_counter() - t_log >= LOG_S:
            t_log = time.perf_counter()
            el = t_log - t0
            log(f"{done_:,} of {len(A):,} orientations x {n_df} planes ({el:.0f} s, {done_ * n_df / el:.0f} trials/s, "
                f"~{el * (len(A) - done_) / done_ / 60:.0f} min left)")
    s1 += a1
    s2 += a2
    del a1, a2, MR, Xb, pad
    N = len(A) * n_df
    Ns = max(n_stat, 1)
    mean = (s1 / Ns).float()
    sd = torch.sqrt((s2 / Ns - (s1 / Ns) ** 2).clamp_min(1e-12)).float()
    del s1, s2
    out = dict(max=mxv, arg=arg, mean=mean, std=sd, z=(mxv - mean) / sd, n_trials=N)
    if second_deg > 0:
        out.update(max2=mx2, arg2=arg2, z2=(mx2 - mean) / sd)
    return out
```

</details>

[celeris/tm2d_search.py lines 692-812 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tm2d_search.py#L692-L812)

The low-rank sieve: the basis, and the basis maps with the fused maximum and the statistics from the coefficients.

<details><summary><code>celeris.tm2d_search.svd_basis</code> · celeris/tm2d_search.py:1597 · 62 lines</summary>

```python
def svd_basis(band: "Band", A: torch.Tensor, C: torch.Tensor, energy: float, work: int, k_max: int = 0) -> dict:
    """The templates of orientations A x planes C (Band.templates, rows orientation x n_df + plane) in the Euclidean
    coordinates y = sqrt(w) [Re T, Im T] / |T|_w (|y| = 1 = the real-space template's norm): their Gram matrix, its
    leading eigenvectors E holding `energy` of the summed energy (K of them, padded to a multiple of SVD_BK), and each
    template's coefficients Acf = Y E (fp16 on a GPU, rows padded to a multiple of SVD_BT). Also lam = the column sums
    of Acf^2 and abar = the column sums of Acf (each pixel's sum and sum of squares over the trials follow from them),
    and the captured share of the energy. None when the coefficients would take more than half of work."""
    dev = band.w.device
    dt = torch.float16 if gpu.is_gpu(dev) else torch.float32
    es = 2 if dt == torch.float16 else 4
    n_df = len(C)
    D = 2 * band.K
    N = len(A) * n_df
    sw = torch.sqrt(band.w).repeat(2).to(dt)
    per_t = band.K * 8 * (1 + 2 * n_df) + n_df * D * es * 2
    chunk = int(max(64, min(8192, 0.2 * work // per_t)))
    G = torch.zeros((D, D), device=dev)
    for i in range(0, len(A), chunk):
        Y = band.templates(A[i:i + chunk], C, dt).mul_(sw)
        G += (Y.T @ Y).float()
        del Y
    # float32 on a GPU (7,200^2: 0.35 s on an RTX 5090), float64 on the CPU; MPS: on the CPU (no eigh / float64)
    try:
        ev, E = torch.linalg.eigh(G.to(gpu.exact_device(dev)).double() if not gpu.is_gpu(dev) or dev.type == "mps"
                                  else G)
    except torch.linalg.LinAlgError:                 # float32 on the GPU did not converge (a rod-shaped template
        ev, E = torch.linalg.eigh(G.cpu().double())  # at 8 A: "ill-conditioned"; job failed): float64 on the CPU
    del G
    ev_all = ev.flip(0).clamp_min(0)
    ev, E = ev_all.float().to(dev), E.flip(1).float().to(dev)
    cum = torch.cumsum(ev, 0) / ev.sum().clamp_min(1e-30)
    if float(energy) >= 1.0:
        # every component: the float32 share reached 1.0 while components with energy were left (energy 1.0 kept 764
        # or 789 of them by the thread count of the BLAS that summed G, and the basis search differed from search_full
        # by 0.0021 or 0.0007: tests/test_tm2d.py's CPU tolerance). The share in float64 on the host keeps them all.
        # A share below 1 (the default 0.98) keeps the float32 rule, so its basis is unchanged.
        cum = (torch.cumsum(ev_all.double().cpu(), 0) / ev_all.double().cpu().sum().clamp_min(1e-300))
        K = int(torch.searchsorted(cum, torch.tensor(1.0, dtype=cum.dtype)).item()) + 1
    else:
        K = int(torch.searchsorted(cum, torch.tensor(float(energy), device=dev, dtype=cum.dtype)).item()) + 1
    K = min(K, D, k_max or D)
    Kp = triton_cdiv(K, SVD_BK) * SVD_BK
    Tp = triton_cdiv(N, SVD_BT) * SVD_BT
    if Tp * Kp * es > 0.5 * work:                      # the coefficients would not fit: the caller searches plainly
        return None
    Ek = torch.zeros((D, Kp), device=dev, dtype=dt)
    Ek[:, :K] = E[:, :K].to(dt)
    Acf = torch.zeros((Tp, Kp), device=dev, dtype=dt)
    for i in range(0, len(A), chunk):
        Y = band.templates(A[i:i + chunk], C, dt).mul_(sw)
        Acf[i * n_df:i * n_df + len(Y)] = Y @ Ek
        del Y
    wd = gpu.wide(dev)
    lam = torch.zeros(Kp, device=dev, dtype=wd)
    abar = torch.zeros(Kp, device=dev, dtype=wd)
    rows = int(max(SVD_BT, min(65536, 0.05 * work // (Kp * 8))))     # (a float32 copy and its square)
    for i in range(0, N, rows):
        a = Acf[i:min(N, i + rows)].float()
        lam += a.square().sum(0).to(wd)
        abar += a.sum(0).to(wd)
    return dict(E=E[:, :K].contiguous(), K=K, Kp=Kp, Acf=Acf, lam=lam.float(), abar=abar.float(), N=N,
                captured=float(cum[K - 1]))
```

</details>

[celeris/tm2d_search.py lines 1597-1658 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tm2d_search.py#L1597-L1658)

<details><summary><code>celeris.tm2d_search.search_svd</code> · celeris/tm2d_search.py:1673 · 116 lines</summary>

```python
def search_svd(wh: Whitened, tm: Templates, A: torch.Tensor, ctf_p: torch.Tensor, work: int | None = None,
               second_deg: float = 0.0, energy: float = 0.98, k_max: int = 0, info: dict | None = None) -> dict:
    """search_full through a low-rank basis of the templates (svd_basis): the K basis templates correlated with the
    micrograph by FFT (in strips of rows, so their maps fit the budget), then every trial's map = its K coefficients
    times the basis maps, maximised per pixel inside the fused kernel (_svd_max) - the trials' maps are never
    written. The mean and sd per pixel come from the coefficients: sum_j c_j = abar . U, sum_j c_j^2 = sum_k lam_k
    U_k^2 (the basis is orthogonal, so Acf^T Acf is diagonal). Each trial's map is its template's projection on the
    basis: on noise its sd is sqrt(captured share) and a matching particle's peak the share, so z falls by
    1 - sqrt(share) (energy 0.98: ~1 %). Same outputs as search_full (max / arg / mean / std / z, max2 / arg2 / z2)
    and `captured` (the share); z and z2 are the basis maps' own scores, std is the exact maps' sd estimated as the
    basis maps' / sqrt(share) (for exact templates scored against this pixel's statistics: lamella image 105, ratio
    to the exact sd 0.986 - 0.992 at the 1st - 99th percentile at share 0.98, mean within 4e-4 sd); info gets K, the
    share, the strips and stage times."""
    m = wh.image
    dev = tm.vol.dev
    work = work or budget(dev)
    my, mx = m.shape
    b = tm.b
    c = b // 2
    t0 = time.perf_counter()
    band = Band(tm)
    C = band.ctf(ctf_p)
    n_df = len(C)
    D = 2 * band.K
    # the Gram matrix, its eigenvectors and eigh's workspace (~3 D^2 floats), then the coefficients: a template box
    # too large for the budget (D 7,200 for the lamellae's sieve: 0.6 GB) is searched plainly
    fits = 12 * D * D <= 0.5 * work and (svd_fused(dev) or not gpu.is_gpu(dev))   # (a GPU without the kernel: plain)
    bs = svd_basis(band, A, C, energy, work, k_max) if fits else None
    if bs is None:
        if info is not None:
            info.update(fallback="search_full")
        return search_full(wh, tm, A, ctf_p, work=work, second_deg=second_deg, gemm_fwd=True)
    K, Kp, Acf, N = bs["K"], bs["Kp"], bs["Acf"], bs["N"]
    u = basis_templates(band, bs["E"])
    tim = dict(basis=0.0, maps=0.0, max=0.0)

    def lap(key, t):                                  # stage times for info (synchronised only then)
        if info is not None:
            gpu.synchronize(dev)
            tim[key] += time.perf_counter() - t
        return time.perf_counter()
    t1 = lap("basis", t0)
    dt = Acf.dtype
    es = 2 if dt == torch.float16 else 4
    Ny, Nx = fft_grid(my, mx, dev)
    mp = torch.zeros((Ny, Nx), device=dev)
    mp[:my, :mx] = m.to(dev)
    # strips of rows: their basis maps (Kp x rows x mx) in a third of the budget
    left = max(work * 0.35 - Acf.numel() * es, work * 0.1)
    H = int(max(8, min(my, left // (Kp * mx * es))))
    n_st = triton_cdiv(my, H)
    H = triton_cdiv(my, n_st)
    Hs = smooth_sizes(H + b - 1)[0]
    # rows aligned and padded to whole pixel tiles: the kernel loads them unmasked (a masked load of a row length
    # that is no multiple of 16 is split into scalar loads: 177 vs 240 TFLOPS on an RTX 5090)
    Ub = torch.zeros((Kp, triton_cdiv(H * mx, SVD_BP) * SVD_BP), device=dev, dtype=dt)
    kx = torch.fft.rfftfreq(Nx, device=dev)[None, :]
    ph = torch.exp(-2j * math.pi * kx * c) / (Hs * Nx)
    B = _batch(dev, Hs, Nx, b, int(work * 0.4))
    mxv = torch.empty((my, mx), device=dev)
    arg = torch.empty((my, mx), dtype=torch.int32, device=dev)
    second = None
    if second_deg > 0:
        mx2 = torch.empty((my, mx), device=dev)
        arg2 = torch.empty((my, mx), dtype=torch.int32, device=dev)
        Q = quaternions(A.cpu()).float().contiguous().to(dev)
        ca2 = math.cos(math.radians(second_deg) / 2)
    s1 = torch.empty((my, mx), device=dev)
    s2 = torch.empty((my, mx), device=dev)
    lam, abar = bs["lam"][:K], bs["abar"][:K]
    pace = gpu.Pace(dev)
    for st in range(n_st):
        y0 = st * H
        h = min(H, my - y0)
        P = h * mx
        rows = (y0 - c + torch.arange(h + b - 1, device=dev)) % Ny     # the full grid's rows, as search_full reads them
        S = torch.zeros((Hs, Nx), device=dev)
        S[:h + b - 1] = mp[rows]
        MS = torch.fft.rfft2(S) * ph
        del S
        for k0 in range(0, K, B):
            T = gpu.conj_(torch.fft.fft(torch.fft.rfft(u[k0:k0 + B], n=Nx, dim=-1), n=Hs, dim=-2)).mul_(MS)
            cc = torch.fft.irfft2(T, s=(Hs, Nx), norm="forward")     # (not cufft.c2r: the low-rank basis is stored
            # at float16, where the in-place plan's last-bit differences flipped roundings - z up to 0.004 apart, 2 of 605
            # lamella picks at the threshold; this path is not where the time goes)
            del T
            Ub[k0:k0 + len(cc), :P] = cc[:, :h, :mx].reshape(len(cc), -1).to(dt)
            del cc
            pace.mark()
        del MS
        sl = slice(y0 * mx, y0 * mx + P)
        s1v, s2v = s1.view(-1)[sl], s2.view(-1)[sl]
        s1v.zero_()
        s2v.zero_()
        for k0 in range(0, K, 64):                     # sums over the trials from the coefficients
            Uf = Ub[k0:min(K, k0 + 64), :P].float()
            s1v += abar[k0:k0 + len(Uf)] @ Uf
            s2v += lam[k0:k0 + len(Uf)] @ Uf.square()     # (not in place: .float() of a float32 store is itself)
            del Uf
        t1 = lap("maps", t1)
        sec = None if second_deg <= 0 else (mx2.view(-1)[sl], arg2.view(-1)[sl], Q, n_df, ca2)
        _svd_max(Acf, Ub, P, N, mxv.view(-1)[sl], arg.view(-1)[sl], sec, work)
        pace.mark()
        t1 = lap("max", t1)
    if info is not None:
        info.update(K=K, captured=round(bs["captured"], 5), strips=n_st,
                    stage_s={k: round(v, 2) for k, v in tim.items()})
    del Ub, Acf, mp
    mean = s1 / N
    sd = torch.sqrt((s2 / N - mean * mean).clamp_min(1e-12))
    del s1, s2
    f = max(bs["captured"], 1e-6)
    out = dict(max=mxv, arg=arg, mean=mean, std=sd / math.sqrt(f), z=(mxv - mean) / sd, n_trials=N, captured=f)
    if second_deg > 0:
        out.update(max2=mx2, arg2=arg2, z2=(mx2 - mean) / sd)
    return out
```

</details>

[celeris/tm2d_search.py lines 1673-1788 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tm2d_search.py#L1673-L1788)

The sieve's angular step from the particle's size:

<details><summary><code>celeris.tm2d_search.cascade_step_for</code> · celeris/tm2d_search.py:72 · 10 lines</summary>

```python
def cascade_step_for(diameter_a: float, sieve_res_a: float, cap: float = 6.5) -> float:
    """The cascade's sieve step (deg): half a step moves the particle's edge (diameter / 2 from the centre) by 0.75 x
    the sieve's resolution (60S, 342 A at 8 A: 4.0 deg), at most cap (beta-gal, 198 A: 6.5). The sieve's grid limits
    the recall: lamellae (EMPIAR-11544) images 105 + 138, our exhaustive detections found at 5.0 / 4.5 / 4.0 deg:
    0.916 / 0.957 / 0.970 (the shallowest depth tercile 0.885 / 0.930 / 0.959), sieve 31 / 42 / 59 s on an RTX
    2080 Ti; a lower screen_z or a wider middle stage gained 0 - 2 of 810 (at 5.0 deg the true pose's sieve z is
    ~1.3 above the nearest grid orientation's)."""
    if not diameter_a or diameter_a <= 0:
        return cap
    return float(min(cap, math.degrees(1.49 * sieve_res_a / (0.5 * diameter_a))))
```

</details>

[celeris/tm2d_search.py lines 72-81 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tm2d_search.py#L72-L81)

The final de-duplication with depth:

<details><summary><code>celeris.tm2d_search.final_picks</code> · celeris/tm2d_search.py:1832 · 36 lines</summary>

```python
def final_picks(xy_a: np.ndarray, A: torch.Tensor, z: np.ndarray, md: float, deg: float = 15.0,
                dz: np.ndarray | None = None, depth_a: float = 0.0) -> np.ndarray:
    """Boolean keep of the picks (best first): a pick closer than md to a better one is dropped when its orientation
    is within deg of the better one's (the same particle found twice); one closer than md / 2 whatever its orientation
    (with dz and depth_a > 0: only when its centre - image position and defocus offset (depth) - is also closer than
    depth_a to the better one's in 3D).
    Particles overlapping in projection at other depths keep their own picks: on the lamellae (EMPIAR-11544, image
    105) a plain md (137 A) dropped 25 of the 175 exhaustive detections, md / 2 none (the deposited MIP peaks are
    maxima in squares of 137 A: at least 68 A apart); on image 111, 7 of its 509 were dropped by md / 2 for a better
    exhaustive detection 27 - 61 A away and 300 - 700 A deeper or higher (the full statistic at both within 0.02 of
    the cascade's z): two particles. Pairs between md / 2 and md with other orientations stay whatever their depths:
    the 3D rule extended to md dropped such pairs 69 - 135 A apart in the image, and on the 30
    lamella images recall of the deposited MIP peaks fell 0.923 -> 0.898 (the deposited maxima of squares of 137 A hold
    pairs that close; refined depths are not precise enough to call them one particle). Record tm2d-depth-duplicates."""
    keep = np.zeros(len(z), bool)
    if not len(z):
        return keep
    k = _dedup_orient(xy_a, A, z, md, deg)
    if dz is None or depth_a <= 0:
        from .picking import dedup
        k = k[dedup(xy_a[k], z[k], 0.5 * md)]
    else:
        from scipy.spatial import cKDTree
        o = k[np.argsort(-z[k], kind="stable")]
        xs, ds = xy_a[o], np.asarray(dz, np.float64)[o]
        alive = np.ones(len(o), bool)
        for i, js in enumerate(cKDTree(xs).query_ball_point(xs, 0.5 * md)):
            if not alive[i] or len(js) < 2:
                continue
            js = np.asarray(js)
            js = js[js > i]
            d3 = np.sqrt(((xs[js] - xs[i]) ** 2).sum(1) + (ds[js] - ds[i]) ** 2)    # centre to centre in 3D
            alive[js[d3 < depth_a]] = False
        k = o[alive]
    keep[k] = True
    return keep
```

</details>

[celeris/tm2d_search.py lines 1832-1867 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tm2d_search.py#L1832-L1867)

The statistics of each pick and their combined score:

<details><summary><code>celeris.tm2d_search.log_p_max</code> · celeris/tm2d_search.py:149 · 10 lines</summary>

```python
def log_p_max(t, n_trials: float) -> np.ndarray:
    """-log10 of p_N(t) = 1 - (1 - Q(t))^N (the best of N independent N(0, 1) values reaching t), stable in the tails."""
    from scipy.special import log_ndtr
    t = np.asarray(t, np.float64)
    n = max(float(n_trials), 1.0)
    lq = log_ndtr(-t)                                  # ln Q(t)
    with np.errstate(over="ignore", invalid="ignore"):
        lp = np.where(lq + np.log(n) < -7.0, np.log(n) + lq,            # p ~ N Q (relative error < 1e-3)
                      np.log(np.clip(-np.expm1(n * np.log1p(-np.exp(np.minimum(lq, -1e-300)))), 1e-300, 1.0)))
    return -lp / np.log(10.0)
```

</details>

[celeris/tm2d_search.py lines 149-158 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tm2d_search.py#L149-L158)

<details><summary><code>celeris.tm2d_search.match_statistics</code> · celeris/tm2d_search.py:161 · 11 lines</summary>

```python
def match_statistics(cc, mean, sd, n_trials: float, sd_ref: float = 1.0) -> dict:
    """Per pick: snr, log_p, search_mean, search_sd (see STAT_COLUMNS) from its best correlation cc, the mean / sd of
    the correlation over the trials at its pixel and the trials per pixel. sd_ref: the noise sd of a correlation (1:
    the whitened micrograph's)."""
    cc, mean, sd = (np.asarray(v, np.float64) for v in (cc, mean, sd))
    sd_ref = max(float(sd_ref), 1e-12)
    z = (cc - mean) / np.maximum(sd, 1e-12)
    snr = cc / sd_ref
    lp = np.minimum(log_p_max(z, n_trials), log_p_max(snr, n_trials))
    return dict(snr=snr.astype(np.float32), log_p=lp.astype(np.float32), search_mean=mean.astype(np.float32),
                search_sd=sd.astype(np.float32))
```

</details>

[celeris/tm2d_search.py lines 161-171 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tm2d_search.py#L161-L171)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `template`, `template_class`, `template_file` | 0, 0, empty | The map: a job's map before masking (a class of a HeteroRefine / Class3D job; 0: the largest), or an .mrc file, such as an EMDB entry. It must match the data's hand and pixel size closely: align a deposited map onto your own first ([VolumeTools: operations on a map](volumetools)). |
| `sym` | C1 | The template's point group: only its asymmetric unit is searched (D2: a quarter of the orientations). |
| `diameter_a` | 0 | The particle's longest dimension (Å): spacing of picks, sieve step, Extract's box. 0: from the template's solvent mask. |
| `res_a` | 3.5 | Resolution of the search (Å); the micrographs are binned to `res_a` / 2. Higher resolution: more specific, slower, more sensitive to defocus and pose errors. |
| `angle_step`, `psi_step` | 2.5, 1.5 | The orientation grid (degrees): its size sets $N_T$ and with it the threshold. |
| `defocus_range_a`, `defocus_step_a` | 1,200, 200 | Defocus planes from -range to +range about the micrograph's fit (Å). Thick samples need the range. |
| `mode` | fast | fast (the cascade), exhaustive (the reference, very slow), sieve (the sieve, then a search at its candidate sites). |
| `threshold`, `false_positives` | 0, 1 | 0: per micrograph, the $z$ at which `false_positives` noise peaks are expected. |
| `threshold_by`, `fdr`, `decoy_share` | z, 0.05, 0 | How picks are kept: by the $z$ threshold (z), or by SNR at the false-discovery rate `fdr` against the decoys of a `decoy_share` of the micrographs (fdr, above; a rate on noise only). A decoy search takes as long as the micrograph's own, so 0.25 adds about a quarter to the search time; 0: no decoys. |
| `min_z` | 5 | Candidates stored down to this $z$ (the threshold slider's lower end; in fast mode incomplete below the automatic threshold, see Final picks). |
| `bfactor` | 0 | B-factor applied to the template (Å²). |
| `template_box_a` | 0 | Template box (Å); 0: the diameter plus a quarter of the CTF delocalisation at 1.2 µm. |
| `min_dist_frac`, `depth_sep_frac` | 0.4, 0.6 | Spacing of picks (times the diameter), and when two close picks at different depths both stay. |
| `ghost_xy_a`, `ghost_deg`, `ghost_any_xy_a` | 5, 30, 1 | The two alias rules above: picks closer than `ghost_xy_a` (Å) with poses within `ghost_deg`, and picks closer than `ghost_any_xy_a` whatever their poses. `ghost_xy_a` or `ghost_any_xy_a` 0: that rule off; `ghost_deg` 0: no pose condition, so every pair closer than `ghost_xy_a` is suppressed by position alone. |
| `sieve_res_a`, `sieve_step`, `sieve_second_deg` | 8, 0, 20 | fast: the sieve's resolution (Å), its angular step (0: from the size, at most 6.5°) and the distance of the second orientation kept per pixel. The step sets the recall: on lamella images, 5.0 / 4.5 / 4.0° found 0.916 / 0.957 / 0.970 of the exhaustive search's detections. |
| `sieve_energy` | 0.98 | fast: the share of the sieve templates' energy its basis keeps; 0 (or no GPU with Triton): every template correlated by FFT. |
| `stage_cuts` | auto | fast: auto = scaled for particles up to 100 Å across, fixed above; `site_z`, `screen_z` and `mid_z` as given (fixed), or scaled to the search: each times $z / z_{ref}$, never above the setting nor below 3. $z$ is the score a particle at this search's threshold is expected to show at the stage's resolution, from the template alone: the share of its whitened, CTF-modulated power in the stage's band, and how alike its projections are there (their correlation enters every trial's mean); $z_{ref}$ = 5.6 (8 Å) and 6.2 (6 Å) is 0.9 times the same for the 60S ribosome on the lamella images the gates were tuned on (6.25 and 6.86). A small or featureless particle lowers the gates; a threshold below the automatic one keeps the fixed gates. |
| `site_z`, `site_alpha_deg`, `second_z` | 4.5, 15, 0 | fast: the sites the sieve passes on, their suppression angle, and where the second orientation is followed (0: at every site). |
| `screen_z` | 5 | fast: the screen's gate. |
| `mid_res_a`, `mid_z`, `mid_levels`, `mid_planes` | 6, 6.25, 0.25:1, 0 | fast: the middle stage's resolution, gate, local search ("fraction of the sieve step : steps either side") and depth planes (0: from its resolution). |
| `depth_planes` | 1 | fast and sieve: defocus planes of the sieve (sieve mode: and of its site searches); 0: from the resolution, for thick samples. |
| `unwrapped_score` | on | fast and sieve: the final score is the best grid trial's correlation with its template made as the exhaustive mode makes it (the projection times the CTF in a box that holds the CTF's spread), not cut to the template box. Off: the box-cut correlation (jobs made before settings version 6). |
| `sieve_score` | grid | sieve: a site's score is the exhaustive statistic there, as the cascade's last stage (grid); refined: the refined maximum over the site search's mean and standard deviation (jobs made before settings version 6; above the threshold's false-pick rate when the pre-screen is off). |
| `stats_orientations` | 40,000 | fast: orientations sampled for each final pixel's mean and standard deviation (0: all). |
| `max_sites` | 5,000 | fast and sieve: at most this many sites per micrograph (fast: after the middle stage). |
| `sieve_z`, `site_radius`, `prescreen_z`, `site_search`, `local_z` | 4.5, 2, 6, full, 4 | sieve mode only: the sieve peaks taken as sites, the pixels searched around each, a coarse pre-screen on a grid of twice the steps (0: off), and at each site every orientation of the grid (full) or a coarse grid and a local refinement (local) for sites whose coarse $z$ reaches `local_z`. The default fast mode does not use them. |
| `dark` | on | Particles darker than the background (cryo-EM); off for negative stain. |
| `membrane` and its settings | off | edge / face / both: search only near traced membranes, with the template's axis along the membrane normal (`membrane_offset_a` 100, `membrane_band_a` 40, `membrane_cone_deg` 15, `membrane_face_r` 0.5, `membrane_bilayer_a` 37). Far fewer trials, so a lower threshold. |
| `rules` | none | Ranges on each pick's values that a pick must be inside besides the threshold; changed later on the page. |
| `omit_sphere` | none | (x, y, z, radius) Å from the map centre: baited reconstruction. |
| `save_zmaps` | off | Write each micrograph's $z$-map (the exhaustive search's, or the sieve's) for comparison with another program. |
| `curate` | 0 | A Curate job: only the micrographs it accepts are searched. |
| `figures`, `gpus` | sample, auto | Control figures; GPUs (micrographs shared among them). |

## Reading the results

- **The z histogram** (summary figure): kept picks above the dashed threshold, candidates below it. Real particles
  stand well above it (beta-galactosidase: median kept $z$ 11.6, 5 to 95 % 9.1 to 13.7); a pile-up just above the
  threshold suggests a threshold too low or a template that matches something systematic.
- **The survival curve** of every pixel's $z$ against the threshold, as in Figure 1: for noise it falls like a
  Gaussian tail; a slow fall means structure the template matches everywhere.
- **Depth histogram and the 3D view**: picks at plausible heights in a plane are particles in one ice layer; the
  spread gives the ice the particles fill (with about 25 Å of defocus error per pick).
- **Poses** (beta-galactosidase, EMPIAR-10204, 24 micrographs): with a template made from a map of the same data the
  poses differed from those of the RELION refinement by 0.60° (median). With the independent template EMD-7770 they
  differed by 1.18°, or 0.69° after a single rotation of 1.05° between the aligned template's frame and the
  refinement's was removed. Picks on phase-randomised micrographs reach a masked FSC of 0.143 at 3.70 Å with the same
  template, so the FSC above about 3.6 Å is no evidence against template bias.
- **Recall and speed**: beta-galactosidase (crowded) 93 % of the 4,452 curated RELION particles found with a template
  from the same data, 1.3 s per micrograph on an RTX PRO 4000 Blackwell; 92 % with EMD-7770, 1.5 s. Yeast lamellae
  (EMPIAR-11544, 30 images, the deposited 60S template): 92.3 % of the 10,082 local maxima of the deposited cisTEM
  maximum-intensity projections, 17.6 s per image on an RTX 5090. In a separate run on the beta-galactosidase
  micrographs (EMD-7770 low-passed to 6 Å with a 20 Å sphere left out, 7,201 picks) the omitted density came back at
  0.947 of the rest.
- **The false-discovery rate** (with decoys): the summary and the page give the decoy micrographs and candidates, the
  SNR cut, the decoys above it and the estimated FDR of the picks against the decoys (noise only, see above), and the
  picks at FDR 0.5 to 50 %; the page's
  slider moves the rate on the same job, with Undo. On the 30 lamella images (EMPIAR-11544, 7 decoy images) FDR 5 %
  kept 13,549 picks at SNR 6.97 (156 decoys above it, estimate 4.93 %) against 10,751 for the $z$ threshold, and found
  0.954 of the deposited peaks against 0.924 (about 300 of its 2,798 additional picks are deposited peaks); 0.968 of the
  detections of the exhaustive statistic either way. On the
  same images phase-randomised it kept none (the $z$ threshold kept 23). Beta-galactosidase (48 micrographs, a map of
  the same data as template, D2): 15,396 against 13,720 picks, recall of the refined particles 0.837 against 0.829,
  precision 0.546 against 0.607, pose error 0.50° in both, and the TM-pose reconstructions 2.96 and 2.84 Å (an
  earlier run of the same comparison: 2.89 and 2.90 Å). The $z$ picks of a job with decoys get
  their own estimate: 0.2 % on the lamellae (5 decoys above the $z$ threshold), 0.03 % on beta-galactosidase (1). On a small-protein data set
  (2,439 micrographs) the $z$ threshold near its default kept 628 picks with an estimated FDR of 28 %, FDR 5 % kept 9,615;
  there the picks at 5 % behaved as 40-47 % particles (above): read the rate as one against noise.
- **map.mrc**: the template map, solvent-masked at its own pixel size; a Refine3D on the job's poses starts from it.
  A deposited map whose box is not a cube (EMD-21920, 188 × 188 × 166 voxels) is first padded with its edge value to a
  cube of its largest side, and the job says so in its log and summary.

## Pitfalls

- **Template bias.** A template finds what it is, and a map made from its picks looks like the template. The baited
  check is the control: a region left out of the template that comes back in the reconstruction is in the data.
- **Hand and pixel size.** A template of the wrong hand, or with a pixel size off by a percent or two, matches far
  worse at 3.5 Å. Align a deposited map onto a map of your data, and check the hand, before searching.
- **Small particles.** The SNR of a match grows with the particle's mass, so small particles reach the threshold less
  often, and peaks beside particles then compete with them: use `rules` on the SNR or the search mean.
- **Thick samples.** Particles far from the micrograph's defocus are judged at the wrong defocus by a one-plane sieve:
  set `depth_planes` 0 for lamellae and thick ice.
- **A threshold changed by hand** loses the false-positive meaning: use `false_positives` to move it in units of
  expected false picks per micrograph.

## References

1. Rickgauer JP, Grigorieff N, Denk W (2017) Single-protein detection in crowded molecular environments in cryo-EM images. *eLife* 6:e25648. [doi:10.7554/eLife.25648](https://doi.org/10.7554/eLife.25648)
2. Lucas BA, Himes BA, Xue L, Grant T, Mahamid J, Grigorieff N (2021) Locating macromolecular assemblies in cells by 2D template matching with cisTEM. *eLife* 10:e68946. [doi:10.7554/eLife.68946](https://doi.org/10.7554/eLife.68946)
3. Grant T, Rohou A, Grigorieff N (2018) cisTEM, user-friendly software for single-particle image processing. *eLife* 7:e35383. [doi:10.7554/eLife.35383](https://doi.org/10.7554/eLife.35383)
4. Lucas BA, Himes BA, Grigorieff N (2023) Baited reconstruction with 2D template matching for high-resolution structure determination in vitro and in vivo without template bias. *eLife* 12:RP90486. [doi:10.7554/eLife.90486](https://doi.org/10.7554/eLife.90486)
5. Zhang K, Cossio P, Rangan AV, Lucas BA, Grigorieff N (2025) A new statistical metric for robust target detection in cryo-EM using 2D template matching. *IUCrJ* 12:155-176. [doi:10.1107/S2052252524011771](https://doi.org/10.1107/S2052252524011771)
6. Zhang K, Grant T, Grigorieff N (2026) Improved cryo-EM reconstruction of sub-50 kDa complexes using 2D template matching. *eLife* 15:RP109790. [doi:10.7554/eLife.109790](https://doi.org/10.7554/eLife.109790)
