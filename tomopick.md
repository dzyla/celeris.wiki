# Pick in tomograms: template matching, spheres, filaments and a learned picker

## In plain words

A three-dimensional picture of a cell is crowded and noisy. This step finds the proteins you are interested in and, if
possible, also how each of them is turned.

The main way is to search for a known shape, like looking for a face in a crowd by holding a photograph next to
everyone. The shape is first blurred and stretched in the same way as the picture itself. With millions of places and
thousands of ways to turn it, something always fits by chance, so the program measures how well pure noise can fit and
keeps only what is better. Other ways search for round objects, threads or membranes, or use a small neural network
that learns from examples.

## The problem

*Pick in tomograms* (TomoPick) finds particles in 3D. Its main mode is **template matching**: a reference map, turned
over all orientations, is correlated with the tomogram by the fast local normalised cross-correlation (Roseman 2003),
after the template has been given what the tomogram did to it: the missing wedge of the tilt series and the tilts' CTF
and dose weighting (Frangakis et al. 2002). Other modes find blobs, spherical shells with particles on their surfaces,
filaments traced in 3D, particles on segmented membranes, or use a small 3D network trained on picks; RELION 5 picks and
sphere annotations can be imported. The job is marked experimental in the dashboard.

A tomogram is noisy (each tilt received a few e/Å²), anisotropic (the missing wedge stretches every object along the
beam, [[Reconstruct tomograms: weighted back-projection|tomoreconstruct]]) and modulated by the CTF. A particle in it does not look like the reference map: it looks
like the reference after the same filtering. Matching against the bare map rewards the wrong features and misses
particles whose detail falls into the wedge. And the score of the best rotation at a voxel is a maximum over thousands
of rotations, so noise alone reaches high values: the threshold has to account for how many tries there were. The job
estimates each particle's position and orientation, and a threshold that separates particles from noise.

## The idea in simple terms

Template matching is like looking for a known face in a crowd photograph by sliding a cut-out of the face over every
position and turning it through every angle, noting where it fits best. Two refinements make this work in a tomogram.
First, the cut-out is blurred and stretched in exactly the way the tomogram blurs and stretches everything, so that a
true particle matches it. Second, with millions of positions and thousands of angles, some noise will fit by chance;
the threshold is set from how often noise alone reaches a score, measured on the tomogram itself or on a scrambled copy
that has the same noise but no particles. The picture leaves out the local normalisation, which keeps bright regions
such as gold or membranes from scoring high for any template.

## The model

**The template's transfer function.** Tilt $t$ fills the central plane of the tomogram's spectrum perpendicular to its
beam direction $n_t$. On the $b^3$ grid of the template, the coverage of a frequency $k$ is the largest over tilts of a
Gaussian in its distance from each plane,

$$\mathrm{cover}(k) = \max_t \exp\left(-\frac{(k \cdot n_t)^2}{2 \sigma_k^2}\right) \qquad \sigma_k = \max\left(|k| \sin\frac{\Delta\theta}{2},\ \frac{1}{b a}\right)$$

with $\Delta\theta$ the median tilt step and $a$ the voxel size (Å): the missing wedge from the tilt geometry itself.
With `ctf` on, it is multiplied by the coverage-weighted mean over tilts of each tilt's CTF and dose weight
$\exp(-N_t / 2N_e(k))$; |CTF| for a phase-flipped tomogram, none for a deconvolved one. The reference is resampled to
the voxel size, made dark (`invert`: dense matter is dark in a tomogram of untreated micrographs) and band-passed like
the tomogram; after each rotation its spectrum is multiplied by this transfer function.

**The score** at voxel $x$ for a rotated template $T_R$, zero-mean and unit-variance under a soft spherical mask $M$ of
$N$ voxels:

$$c_R(x) = \frac{\sum_y M(y)\, T_R(y)\, V(x + y)}{N\, \sigma_V(x)}$$

with $\sigma_V(x)$ the standard deviation of the tomogram $V$ under the mask placed at $x$,

$$\sigma_V^2(x) = \frac{(M \star V^2)(x)}{N} - \left(\frac{(M \star V)(x)}{N}\right)^2$$

All the sums are Fourier-transform convolutions over the whole tomogram; $c$ lies between -1 and 1. The local spread is
floored at 0.1 times its median, since back-projected corners hold almost nothing. The map kept is $\max_R c_R(x)$ and
the best $R$.

**Rotations**: near-uniform directions of the template's $z$ axis at `angle_step_deg`, times in-plane angles over
[0, 360°/$n$) for a $C_n$ template. The number grows as $1/\Delta^3$: 15° gives 4,392 rotations for C1 (732 for C6),
10° gives 14,868. With `angle_step_deg` 0 the step is $\Delta$ = degrees(low-pass / diameter), which moves the
particle's edge by one resolution element.

**Specificity statistics.** With $r_i$ the reference's test score at pick $i$, $c_{ij}$ the $J$ = 4 scrambled
controls', $\bar c_i$ their mean and $s$ the controls' own spread (the standard deviation between draws at a pick,
pooled over the picks):

$$g = \frac{1}{n} \sum_i (r_i - \bar c_i), \qquad e = \frac{g}{s}, \qquad z = \frac{g}{\mathrm{sd}_i(r_i - \bar c_i) / \sqrt{n}}$$

and the share of picks at which the reference beats every control (by chance one over the number of templates). The picks are called not specific when $z <$ 3 (the reference does no better than its
scrambled copies), weak when $z \geq$ 3 but $e <$ 1 (it leads them by less than their own spread), and specific
otherwise; the decoy, when one is given, is held to the same two limits. With fewer than 10 picks, or without a test
band, the check reports "not assessed". Not specific and weak are warnings; no pick is dropped. The mirror's and the decoy's leads are reported on
the same scale; a mirror scoring higher than the reference ($z \leq -3$) is a second warning (the hand). The job's
verdict pools every checked tomogram's picks; tomograms that are not specific are named.

**Thresholds.** With an empty `threshold`, one of four rules:

- **Candidate noise** (the exhaustive search with `cutoff` auto): most local maxima of a tomogram are noise, so the
  threshold is the median plus `threshold_k` robust standard deviations (1.4826 times the median absolute deviation)
  of the lowest 80 % of the candidates' scores.
- **Background / particle split** (blob mode with `blob_threshold` split). A solid-sphere filter scores every dense
  object of a crowded cell, so most candidates are not noise, as the candidate-noise rule assumes. The threshold is the median of three splits of all the candidates' scores: Otsu's threshold (Otsu 1979),
  the crossing of two Gaussians fitted by expectation maximisation, and the median plus one robust standard deviation.
  On 7 public cellular tilt series with annotated ribosomes (tomograms at 10 Å from the deposited alignment, ramp and
  SIRT-like weighting with 30 and 10 iterations; blob diameter 280 Å, 5,000 candidates; one-to-one matches within
  140 Å), the mean F1 at the automatic threshold was 0.13 with the candidate-noise rule and 0.32 with the split on the
  5 series the rule was chosen on (0.38 at the best threshold), and 0.17 and 0.22 on the other 2 series (0.26 at the
  best threshold). The split was lower on 5 of the 21 tomograms, by at most 0.11. It is not the default: in a sparse
  sample most candidates are noise, and on a simulated tomogram with 10 balls in noise the split kept 496 of 2,456
  candidates (the candidate-noise rule 85).
- **Search size** (`cutoff` erfc, or `tm_statistics`; the rule of Rickgauer et al. 2017, as used by Chaillet et al.
  2025): with $\mu$ and $\sigma$ the score's mean and spread over every rotation and voxel, and $N_s$ = voxels × rotations,
  the score that a Gaussian exceeds about $r$ = `fp_ratio` times in $N_s$ draws,

$$t = \mu + \sigma \sqrt{2}\, \mathrm{erfc}^{-1}\left(\frac{2 r}{N_s}\right)$$

- **Null search** (`cutoff` null; with auto, for the cascade and for denoised, wedge-filled or SIRT-weighted
  tomograms). The erfc rule counts every voxel and rotation as an independent trial; the noise of a filtered tomogram is
  correlated over many voxels, so there are far fewer independent trials and the erfc cut-off is too high. The same
  search is run on a phase-randomised copy of the tomogram, which keeps the amplitudes (the noise power and its
  correlation) and has no particles. Its peak scores $z_i$, in that search's own $\mu$ and $\sigma$, are fitted above the
  $K$-th highest ($K$ = 20) by an exponential tail with the maximum-likelihood rate
  $b = (K - 1) / \sum_{i<K} (z_i - z_K)$, so that about $K e^{-b (z - z_K)}$ noise peaks exceed $z$, and

$$z^* = z_K + \frac{\ln(K / r)}{b}$$

  gives about $r$ false picks. The cut-off is $\mu + \sigma z^*$ in the real search's statistics, never above the erfc
  cut-off.

## A worked example

Figure 1 simulates a slab tomogram 1120 × 1120 × 400 Å at 10 Å voxels with 18 copies of a 200 Å three-lobed object at
random orientations, the missing wedge of a -60° to +60° series and white noise of five times the slab's standard
deviation. An exhaustive search at 15° steps (about 4,400 rotations) with the template given the same wedge scores the
true particles at 0.6 to 0.7 and the noise maxima below 0.3; the candidate-noise threshold falls between them.

The search-size rule on the same search: $N_s$ = 112 × 112 × 40 voxels × 4,392 rotations ≈ $2.2 \cdot 10^9$, and for
$r$ = 1, $\sqrt{2}\, \mathrm{erfc}^{-1}(2 / N_s)$ = 6.1: the cut-off sits 6.1 standard deviations above the mean score.
On a real tomogram particles are far less separated from noise than here, which is why the rule matters.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/tomo-tm-scores.png"><img src="figures/tomo-tm-scores.light.png" alt="Figure 1" width="100%"></picture>

*Figure 1.* Template matching on a simulated slab (10 Å voxels, 18 copies of a 200 Å object at random orientations, missing wedge of −60° to +60°, noise five times the slab's standard deviation). Left: a 50 Å thick central slice with the true particles (+). Centre: the best score per voxel over 7 slices, with the picks above the threshold (circles). Right: the scores of the local maxima, at true particles and elsewhere, and the candidate-noise threshold (median + 4 robust standard deviations). Computed with `celeris.tomo_pick.template_mode` (exhaustive search, 15°).


## The algorithm

The modes:

| `mode` | What it picks | Pose |
|---|---|---|
| template | maxima of the template-matching score | the best rotation |
| blob | maxima of the score of a solid sphere of `diameter_a` | none |
| spheres | spherical shells (vesicles, virus-like particles), then particles spread over each surface | normal to the surface |
| annotations | RELION 5 sphere annotations, then particles on their surfaces | normal to the surface |
| star | a RELION 5 particles.star or optimisation set | as in the file |
| filament | filaments traced in 3D, segments along them | along the filament |
| filament_net | filaments found by a 3D network trained on trusted filaments | along the filament |
| learned | a 3D network trained on picks | none |
| pretrained | a 3D network trained in advance on public annotations (an option for large particles) | none |
| membrane | particles on segmented membranes or hand-drawn surfaces | normal to the surface |

### Template mode

Per tomogram:

1. Load the tomogram; bin it to `pick_apix` if coarser; resample the reference to that voxel size, low-pass it
   (`lowpass_a`, default 2.5 voxels) and invert it.
2. Make the transfer function on the template's grid (`wedge`, `ctf`).
3. Band-pass the tomogram (high-pass `highpass_a`, default twice the diameter) and zero-pad it by half a template box
   on every side (no wrapped correlation).
4. Search (`search`, below): for batches of rotations, rotate the template, multiply by the transfer function,
   normalise in the mask and correlate; keep the best score and rotation per voxel. Voxels whose mask is less than 60 %
   inside the tomogram score -1.
5. Optional: subtract the scores of a phase-randomised template (`phase_random_template`), or restrict the search to
   heights above the membranes of a spheres pick with the template's axis near the normal (`surface`,
   `normal_cone_deg`), optionally as robust z within each vesicle (`local_norm`).
6. Candidates: local maxima at least `min_distance_a` apart (greedy, best first), at most `max_candidates`, refined to
   sub-voxel by a parabola per axis; optionally the tophat test (`tophat`).
7. Threshold; `margin_a` drops picks near the edges. Poses are written as RELION subtomogram angles.
8. Hand check (`hand_check`, on): the same search with the reference's mirror image (mirrored through the box
   centre; across x instead of z when a `surface` constrains the template's z axis). At the 100 best sites of either
   search, each search's best score within half a diameter is taken (its lowest candidate's score where it has none),
   and the paired difference mirror − reference is tested: a mean at least 3 standard errors above zero calls the
   tomogram mirrored, 3 below calls the hand right, anything between is unclear (also a mean difference under 0.1 %
   of the top scores, as for a reference with a mirror plane). The job reports the call per tomogram and warns about
   mirrored ones; it changes nothing.
9. Specificity check (`specificity`, off; `specificity_decoy`): whether the picks are the template's object or any
   dense object of its size. Control templates are scored at the kept picks: four scrambled copies of the reference
   (its spherical average kept, the rest phase-randomised, each Fourier shell's power matched to the reference's: the
   same size, radial density profile and power spectrum, no shape), the reference's mirror image and an optional
   decoy map. Each template first finds its own pose at each pick in the search band (the best of the sieve's
   rotation grid at the pick, then the cascade's local refinement within a sieve step and 2 voxels). All are then
   scored at those poses, without any search, in the *test band*: from the search's low-pass to 2.2 voxels of the
   reconstructed tomogram binned to at most a quarter of the low-pass. The search never saw these frequencies, so
   their noise is independent of how the picks were chosen; in the search band the reference leads the controls at
   picks made in pure noise. The test band is split into 4 sub-bands of equal width in $k^2$, and the score is the sum
   of the sub-band correlations, each turned by the sign of the reference's lead there over the other half of the
   picks (a transfer function whose sign is wrong in a sub-band then does not cancel the match).

**Exhaustive search** scores every rotation at every voxel. The tomogram is transformed once on a zero-padded grid;
each rotated template, non-zero only in a $b^3$ corner of that grid, is transformed axis by axis on that corner alone,
multiplied by the tomogram's conjugate spectrum and transformed back once. One pass over a batch of maps divides by
$N \sigma_V(x)$ and updates the maximum, its rotation and the sums for $\mu$ and $\sigma$.

**Cascade search** (the default) finds the same particles with a fraction of the rotations:

1. *Sieve*: the exhaustive search on the tomogram binned to `sieve_apix` (0: the mask's diameter 14 voxels across) with
   the rotation step `sieve_step_deg` (0: twice `angle_step_deg`).
2. *Sites*: local maxima of the sieve's score at least `site_z` standard deviations above its mean (0: 5), at most
   50,000.
3. *Local refinement* at the matching voxel size: around each site, rotations on a cubic grid of rotation vectors of
   spacing `angle_step_deg` within one sieve step of the sieve's best, and positions within a sieve voxel, scored by the
   same correlation on a small box around the site.
4. *Threshold*: the cascade's candidates are only its sites, so the candidate-noise rule does not apply; the search-size
   cut-off of the exhaustive search it stands in for ($\mu$ and $\sigma$ measured for 96 random rotations of the fine
   grid), or, with `cutoff` auto or null, the null search (the whole cascade run again on the phase-randomised copy).

The tophat test and the scrambled-template subtraction need a whole score map, so with either on the cascade runs as the
exhaustive search. Matching on membranes (`surface`) uses the direct search (`search` legacy), whose rotations are
restricted voxel by voxel.

### Spheres, annotations and membranes

**Spheres.** Shells of Gaussian profile (full width `shell_width_a`) at radii from `radius_min_a` to `radius_max_a` are
matched as templates without rotations. A voxel whose best radius is the smallest or largest searched does not count:
most false spheres (gold, edges, clusters) sit at a limit of the range. Each kept sphere is covered with particles
`spacing_a` apart, at the density of RELION's sphere sampler (Burt et al. 2024),

$$n = \frac{1}{A s^2} - \frac{B}{A} \qquad s = \frac{\mathrm{spacing}}{r},\ A = 0.07726,\ B = 0.02657$$

on a Fibonacci lattice, each with its $z$ axis along the outward normal (moved by `radius_offset_a`), a random in-plane
angle (`seed`) and a tilt prior of 90°. Annotations take the spheres from RELION 5's files instead.

**Fitted spheres** (`sphere_refine`). Each shell candidate above the median plus one robust spread of the shell scores
is fitted again on the tomogram at its own voxel size (no coarser than a twelfth of `shell_width_a`). Along 1,500 ray
directions the shell is placed where a dark band of the shell's width is darkest against its two flanks; a ray is used
only where the tomogram can show a membrane facing that way (a tilt's plane passes within about 17° of its direction:
the missing wedge hides the caps that face the beam) and where its whole profile lies inside the tomogram, so a sphere
cut by an edge keeps its inside half. Centre and radius are a robust least-squares sphere through those points
(soft L1 loss, scale 15 Å), repeated five times with a narrowing window. A sphere's completeness is the share of its
rays (within about 10° of a tilt plane) whose band response at the fitted radius exceeds half a standard deviation of
the band-passed tomogram: closed shells score near 1, the arcs of neighbouring spheres, beads and edges that the shell
search also finds score low. Spheres are ranked by completeness, one closer than 0.6 times the larger radius to a better
one is the same object, and `threshold` (empty: `sphere_completeness`) applies to completeness. On the five tilt series
of the RELION 5 tutorial (HIV-1 Gag virus-like particles, RELION's own tilt series, 10 Å tomograms), against RELION's
refined lattice, the fitted spheres found 28 of 28 lattice VLPs of the development series with 4 spheres that matched
none, against 26 and 11 for the shell score alone, and moved the median centre error from 42 to 24 Å; on the two
held-out series it found 13 of 18 against 14, with 2 unmatched spheres against 14 and a median centre error of 21
against 46 Å (the lost VLP is in the series with the weakest shell contrast, where a fixed completeness cut keeps
fewer spheres). Maps refined from the picks (two seeds each) were better on the held-out series (map-model FSC
4.5-3.5 Å against 5L93 0.27 against 0.06) but worse on the development series (0.26 against 0.31), so it is off by
default.

**Membranes.** Each surface of a [[Segment membranes: Hessian sheets and plate voting|membranesegment]] job (its labels, `membrane_labels`) or of a [[Pick by hand in tomograms: particles on geometric models|tomohandpick]] job
(surface, sphere and ellipsoid models) is sampled at one particle per `spacing_a`² of area on the face `membrane_side`
(out, in or both), moved `membrane_offset_a` along the normal, with the normal as its pose prior. Samples outside the
tomogram are dropped.

### Filaments

A filament of diameter $w$ (`filament_width_a`) along a unit direction $d$ is a bright line once dense matter is made
bright. For each direction $d$ of a half sphere (12° apart), the tomogram in units of its robust noise is filtered by
the Laplacian across $d$ of a Gaussian elongated along $d$:

$$K_d(k) = s_p^2 k_\perp^2 \exp\left(-\frac{s_p^2 k_\perp^2}{2} - \frac{s_l^2 k_\parallel^2}{2}\right)$$

with $k_\parallel = k \cdot d$, $k_\perp$ the rest of $k$, $s_p = 0.5 w$ and $s_l = 1.5 w$. Each direction's response is
divided by its own noise (the missing wedge gives noise more power along $z$), and the line evidence $L$ is the largest
over directions, with $A$ the direction that gave it. The Hessian's line measure, which needs two large curvatures across
the filament, fails in tomograms because the missing wedge flattens one of them. Traces are scored by bars along a
direction against the same bars in a phase-randomised copy (the same amplitudes without the filaments' continuity), as
a $z$ value; a filament's score is the median $z$ of its short bars.

1. Seeds: local maxima of $L$ whose bars both ways reach $z \geq 5$ (`filament_seed_z`; 3 with `filament_bundles`).
2. Trace both ways in steps of $w/4$, turning at most `filament_bend_deg` per width, while the short bar's $z \geq 2.5$;
   gaps up to 1.5 widths (crossings) are bridged.
3. The sheet test (`filament_sheet_test`): a bar moved sideways keeps most of its score on a sheet (a membrane) and
   loses it beside a filament; stretches on sheets are cut out.
4. Traces shorter than `filament_min_length_a`, steeper than `filament_max_elevation_deg`, or covered by the tilts over
   less than 45° are dropped. The tilts measure the plane across a filament only in some directions: a filament along
   the tilt axis with tilts of ±60° is seen over 120° of 180°, one perpendicular to the axis in the specimen plane over
   none, and its height is then not in the data.
5. Segments every `filament_step_a`, the particle's $z$ axis along the filament, starting at tilt 90° and psi 0° as
   RELION 5's filaments do; filaments within a width of each other share a half set.
6. Threshold: given, or where about one filament of the phase-randomised copy is expected in a volume of the
   tomogram's size.

**Learned filaments** (`filament_net`). A 3D U-Net learns where filament axes are from filaments already trusted: the
kept segments of the `positives` jobs (a filament pick, a [[Pick by hand in tomograms: particles on geometric models|tomohandpick]] job's drawn filaments, or a refinement of
filament segments), filtered by `filament_label_min_segments` and `filament_label_score`. Voxels within $0.15\,w$ of a
trusted axis are positive, the filament's body ($0.3$ to $0.6\,w$) negative, untrusted traces (`filament_left_out`) and
held-back trusted filaments left out, and everything else unlabelled, since an untraced filament may lie there. With
logits $f$ and the logistic loss $\ell$ on the positive, unlabelled and negative sets, the risk is the non-negative
positive-unlabelled risk (Kiryo et al. 2017) with the positive term class-balanced (weight 1 instead of $\pi$):

$$R = \bar{\ell}_P(f) + \max\left(0,\ \bar{\ell}_U(-f) - \pi\, \bar{\ell}_P(-f)\right) + \bar{\ell}_N(-f)$$

with $\pi$ from `filament_prior`. The value minimised in training is Kiryo's gradient surrogate, which puts the absolute
value $|\bar{\ell}_U(-f) - \pi\, \bar{\ell}_P(-f)|$ in place of the maximum: equal to the risk while the unlabelled term
is positive, and descending on minus that term when it is negative, which pushes it back up. The tracer above then
follows the ridges of the network's probability, and the threshold is set at a false discovery rate `fdr_q` against
phase-randomised copies (`threshold_rule` fdr) or to keep 95 % of the held-back filaments (heldout). The held-out
rule counts only held-back filaments covered by a trace that follows no trained filament: a filament no trace covers
cannot be kept by any threshold, and counted, such filaments held the threshold at its floor of 0.15 whenever more than
5 % were missed. It needs at least three covered filaments; without a value for the rule (nothing held back, too few
covered, nothing traced at the FDR) the threshold is 0.5, with a warning that gives the reason. The held-back recall
reported is the share of all held-back filaments covered by a trace kept at the threshold.

The trusted filaments are usually isolated ones that refined well, so filaments packed in arrays are unlabelled, and
with $\pi$ at its floor of $10^{-4}$ the unlabelled term treats them as background: $\pi\, \bar{\ell}_P(-f)$, about
$3 \times 10^{-4}$ against $3 \times 10^{-2}$ for $\bar{\ell}_U(-f)$, never makes the non-negative correction engage
(below about $10^{-3}$ the prior has no effect). In a test tomogram with an array of tubes packed side by side, the
probability map of a network trained without array filaments was near zero (0.01-0.08) on all but two of the array's
stripes; filaments of an array drawn by hand and given as `positives` are the remedy. A second training round with the
voxels the first network sees as possible axes left out of the background was tried and gave no gain, and so did
adding, as positives, the parallel neighbours of trusted filaments found by a narrow line filter on the tomogram (on
simulated arrays the narrow filter's traces lay 0.4-1.9 widths off the tube axes, on walls or between tubes).

Two rules of the tracer handle tubes of an array that the network marks (`filament_arrays`, on for jobs made with
settings version 6 or later). The direction of a filament at each voxel comes from an oriented line filter on $P$; at the
full filament width that filter averages over the neighbouring tubes and reads an array as a sheet, so inner tubes have
no defined direction. With `filament_arrays` it runs at 0.4 of the width. The side-lobe rule drops a weaker trace parallel to a stronger
one within two widths when its median score is under 0.6 of the stronger one's. A weaker trace at a median distance of
at least 0.75 widths is kept when it belongs to a regular array: a third parallel trace lies beyond it, on the side
away from the stronger trace, at a gap within 25 % of the pair's distance, and the weaker trace's median score is at
least 0.6 of that third trace's as well. Without such a trace the side-lobe rule applies as stated. The two walls of a single hollow
tube, which lie 0.8 to 1 widths apart when the width is set to the tube's diameter, therefore remain one filament when
two conditions hold: the weaker wall's median probability is under 0.6 of the stronger wall's, and no parallel trace
lies beyond the weaker wall at the walls' own spacing (within 25 %) with a median score below 1/0.6 times the weaker
wall's. A strong tube beyond the weak wall, as in an array of hollow tubes lying in one orientation (walls strong, weak,
strong, weak), does not make the weak wall a filament: it is then a side lobe on both sides.

The rules were measured on simulated probability maps: ten parallel ridges with peak values drawn uniformly from 0.5
to 0.9, noise of standard deviation 0.03, eight maps per condition, threshold 0.15. With ridges 0.84 widths apart the
tracer without `filament_arrays` followed 6 to 8 of the 10 ridges and with it 9 to 10; at 1.1 widths 6 to 8 against 10; at 1.4 widths 9
to 10 against 10. With peak values down to 0.3 it followed 4 to 8 without the setting and 6 to 9 with it (the missed ridges
peaked below the seed level; without the array test 7 to 10). With equal peak values at 1.1 widths or more both rule
sets followed all ten; at 0.84 widths 3 without the setting and 10 with it. Hollow tubes were simulated as two wall
ridges 0.8 widths apart with peaks 0.8 and 0.45 (three maps per case). One tube alone, a tube with a solid tube (peak
0.8) 1 to 2 widths from its axis on either side, two tubes 1 to 1.6 widths apart with their weak walls facing or 1 to
1.2 widths apart in one orientation, and a tube crossed by a solid tube at 30 or 60 degrees all gave the ideal number
of filaments. Two tubes 1.6 widths apart in one orientation gave 3 traces in 3 of 8 maps with `filament_arrays`, against 2
in all 8 without it: the outer weak wall's median score reached 0.603 of its neighbour's, just above the ratio
of 0.6, and was kept by the side-lobe rule, which the setting leaves as it is there. The likely cause is the narrower direction filter, which raises
the median score of a weak wall; with weak walls of peak 0.4 both rule sets gave 2 in all 8 maps. A crossing at 15
degrees gave 3 under both rule sets. Without the array test (the distance exemption alone) a single tube gave 2
filaments and most of these cases one too many; with a third trace accepted on either side of the pair, the arrays
with peaks down to 0.3 gained one tube (7 to 10) but two hollow tubes 1.6 widths apart gave 3 in every map. Walls
whose median value is at least 0.6 of the stronger wall's are traced as two filaments under both rule sets.

On 25 tomograms of hollow helical tubes (outer diameter about 455 Å, filament width set to 330 Å, 21 tubes marked by
hand), both rule sets traced the same network's saved probability maps. The precision proxy is the share of picks on
segments that a score pass against the reference map kept, among picks on kept or rejected segments. At threshold 0.15
both found 20 of the 21 marked tubes and the proxy rose from 0.360 to 0.397; at 0.5 the marks were 20 and 19 and the
proxy 0.427 and 0.456; at 0.7, 19 and 19 and 0.568 and 0.590. In the packed array no tube was gained: without the setting
two parallel traces were kept there and with it one, a weak outer trace (score 0.45) being lost. With a width of
455 Å, the outer diameter, a retrained network found fewer marked tubes (19 against 21 at threshold 0.15) and fewer
of the segments that refined well (0.82 against 0.98).

### Learned particles

The learned mode trains a 3D residual U-Net on crops of the tomogram binned so that the particle is 16 voxels across.
Targets are Gaussian peaks at the `positives` picks, with the penalty-reduced focal loss of CenterNet (Zhou et al. 2019)
near them; everywhere else voxels are unlabelled, not background, and enter through the non-negative
positive-unlabelled risk with the prior `expected` (or `expected_factor` times the picks), as in [[DeepPick: learned particle picking|deeppick]]. Candidates
rejected by hand in a [[Pick by hand in tomograms: particles on geometric models|tomohandpick]] job (`negatives`) are certain background and enter at full weight. The threshold
follows `threshold_rule` as for learned filaments.

### The pretrained network

The pretrained mode uses a network trained in advance on public annotations of the CryoET Data Portal (Ermel et al.
2024), all released under CC0: the phantom and simulated tomograms of the CZII object-identification challenge (Peck
et al. 2024), simulated cellular tomograms (Martinez-Sanchez et al. 2024) and annotated cellular tomograms. It ships
with Celeris (9.1 MB; celeris/licenses/NOTICE lists the data sets). It is the learned mode's U-Net with five levels
and one output per channel: a generic channel, trained on every annotated particle of every class, and one channel
per class it was trained on (`pretrained_class`). Its input is the tomogram resampled to 10 Å, band-passed and
normalised. Each data set labels only some classes and only some of their particles, so a class enters the loss only
on the data sets that label it, voxels away from the labels are unlabelled (the positive-unlabelled risk above), and
the labelled particles of another class are background for a class's heatmap. Without `positives` the network picks
as it is. With them the whole network is trained further, for `finetune_steps` (500, at a tenth of the training
learning rate), on the loss of the heatmap picked from alone, and the fine-tuned network is saved with the job for
`network`. Candidates are kept at least 0.6 diameters apart, as in its tests, unless `min_distance_a` is set.

Its automatic threshold (`pretrained_threshold` auto) is meant to over-pick, leaving the sorting to classification.
Each class keeps the candidates above a threshold shipped with the network: the one with the best F-beta 4 on
validation tomograms it was not trained on (24 runs of the CZII challenge's public test set; 6 cellular tomograms
with hand-annotated ribosomes for the ribosome and generic classes). The generic class's scores shift between data
sets, so it also keeps at least $N = 0.1\,V / (\pi d^3 / 6)$ candidates per tomogram of volume $V$, particles of
diameter $d$ filling a tenth of it. A fine-tuned network keeps 95 % of the picks held back from fine-tuning. The false
discovery rate rule of learned picking keeps too few generic picks: that heatmap scores phase-randomised copies as
highly as the tomogram (one 70S test tomogram: 298 picks for 353 annotated ribosomes).

It was tested on cellular tomograms from depositions it was not trained on, as the depositors reconstructed them (on 12
public tilt series reconstructed by [[Reconstruct tomograms: weighted back-projection|tomoreconstruct]] at 10 Å, the default sirt_like weighting with 30 iterations
instead of ramp changed the ribosome class's best F1, picks within 140 Å, by -0.037 to +0.072, mean +0.028, higher on 9
of the 12). With a pick counted as found when the cubes of the class diameter around it and around an annotated particle
overlap with an intersection over union above 0.6, the generic channel, with no picks given, reached F1 0.553 at the
best threshold on 70S ribosomes (TomoTwin's own workflow with five reference particles: 0.581), and 0.600 and 0.256 on
two sets of 80S ribosomes. At the automatic threshold, a pick counted when within one radius: the ribosome class kept
0.89 of the 70S ribosomes and 0.80 and 0.92 of the 80S ribosomes (F1 0.73, 0.76 and 0.72, against 0.74, 0.77 and 0.86 at
the best threshold; on a fourth set of three tomograms 0.78, F1 0.37, against 0.49); the generic class, with its
over-pick floor, kept 0.87, 0.78 and 0.91 of them (F1 0.44, 0.68 and 0.68). These sets also informed the automatic
threshold rule, so the numbers at the automatic threshold are development results, not an independent test. It did not
find smaller proteins or proteins it was not trained on (F1 at the best threshold): RuBisCO 0.155 (TomoTwin 0.053; at
the automatic threshold the generic class kept 0.10 of them), fatty acid synthase, ATP synthase and V-ATPase 0.03 or
less, as for TomoTwin. Its centres can be off by about a quarter of the diameter: on the two 80S sets 0.72 and 0.66 of
the ribosomes had a candidate within half a radius, but 0.90 and 0.95 within one radius. On the CZII challenge's private
test set (364 phantom runs) its weighted F-beta 4 at the per-class thresholds set on validation runs was 0.732, against
0.789 for the winning entry, with the gap in beta-galactosidase and thyroglobulin. Fine-tuning did not help in tests (F1
at the best threshold, picks matched one-to-one within 135 Å): the generic class fine-tuned on 30 ribosome picks reached
0.51 on cellular validation tomograms, against 0.54 without it, and fine-tuning on 300 picks changed F1 by +0.02 and
0.00 on two ribosome test sets and lowered it from 0.86 to 0.75 on the third. It is therefore an option for large,
abundant particles and not the default.

### Imported picks and half sets

Star mode reads a RELION 5 particles.star or optimisation set, with the refined origins applied (`apply_offsets`); a
RELION trajectory set (`trajectories`) becomes each pick's per-tilt image shifts, which [[Extract tilt stacks: particles as stacks of 2D images|tomoextract]] cuts at.

Every mode keeps its candidates with their scores, so that the threshold can be moved later without matching again,
on the same job or as a new one. Half sets are decided when a pick is first made and kept: a pick's identifier is its
series and position, and a pick kept again after a threshold change keeps its half. Particles on one sphere and segments
of one filament, which overlap, are kept in one half set. Without this, a threshold change on one tomogram of the RELION
5 tutorial data (EMPIAR-10164) moved 2,611 of 10,468 particles into the other half set, and a continued refinement held
their images in both half maps.

## In the code

The transfer function: the coverage of each tilt's plane and the coverage-weighted CTF and dose profile.

<details><summary><code>celeris.tomo_pick.TiltTransfer.weight</code> · celeris/tomo_pick.py:257 · 32 lines</summary>

```python
    def weight(self, box: int, apix: float, dev) -> torch.Tensor:
        """Transfer function on the rfftn grid of a box^3 template: max over tilts of each plane's coverage (the
        wedge), times the coverage-weighted mean CTF x dose weight of the planes there (|CTF| for flip, none for
        deconv)."""
        kz, ky, kx = freq3((box,) * 3, apix, dev)
        k = torch.sqrt(kz ** 2 + ky ** 2 + kx ** 2)
        sig = torch.clamp(k * math.sin(math.radians(self.step_deg) / 2), min=1.0 / (box * apix))
        cover = torch.zeros_like(k)
        num = torch.zeros_like(k)
        den = torch.zeros_like(k)
        use_ctf = self.ctf is not None and self.mode != "deconv"
        if use_ctf:
            from .tomo_extract import dose_weight
            kk = torch.linspace(0, float(k.max()) * 1.001, 512, device=dev)
        for t, n in enumerate(self.normals):
            d = (kx * n[0] + ky * n[1] + kz * n[2]).abs()
            g = torch.exp(-0.5 * (d / sig) ** 2)
            cover = torch.maximum(cover, g)
            if use_ctf:
                c = self.ctf[t]
                p = torch.tensor([[0.5 * (c[0] + c[1]), 0.5 * (c[0] + c[1]), 0.0, 0.0, 0.0, c[3]]], dtype=gpu.wide(dev),
                                 device=dev)
                prof = ctf_2d(p, self.optics, kk, torch.zeros(1, device=dev), 1.0, bfactor=False)[0, :, 0]
                if self.mode == "flip":
                    prof = prof.abs()
                prof = prof * dose_weight(kk, torch.tensor([float(self.dose[t])], device=dev), self.optics.voltage_kv)[0]
                i = (k / kk[-1] * (len(kk) - 1)).round().long().clamp(0, len(kk) - 1)
                num += g * prof[i]
                den += g
        if use_ctf:
            return cover * num / den.clamp_min(1e-6)
        return cover
```

</details>

[celeris/tomo_pick.py lines 257-288 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_pick.py#L257-L288)

The local mean and spread of the tomogram under the mask, as Fourier-transform convolutions:

<details><summary><code>celeris.tomo_pick.local_stats</code> · celeris/tomo_pick.py:354 · 11 lines</summary>

```python
def local_stats(vf: torch.Tensor, shape, mask: torch.Tensor):
    """Mean and std of the tomogram under the mask at every voxel (FFT convolutions); vf = rfftn(tomogram)."""
    mp = pad_centred(mask, shape)
    mf = torch.fft.rfftn(mp)
    n = float(mask.sum())
    mean = torch.fft.irfftn(vf * mf.conj(), s=shape) / n
    v = torch.fft.irfftn(vf, s=shape)
    v2f = torch.fft.rfftn(v * v)
    del v
    var = torch.fft.irfftn(v2f * mf.conj(), s=shape) / n - mean * mean
    return mean, var.clamp_min_(1e-12).sqrt_()
```

</details>

[celeris/tomo_pick.py lines 354-364 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_pick.py#L354-L364)

The exhaustive engine's transform of the templates onto the tomogram's grid, times its conjugate spectrum:

<details><summary><code>celeris.tomo_tm.spectrum_times</code> · celeris/tomo_tm.py:264 · 37 lines</summary>

```python
def spectrum_times(t: torch.Tensor, prep: "Prepared") -> torch.Tensor:
    """The templates' spectra on the padded grid times the tomogram's conjugate spectrum (B, Nz, Ny, Nx // 2 + 1):
    the pruned transform's x and y stages, the z stage as one complex matrix product with the (Nz, b) DFT matrix
    (cuBLAS; the zero-padded FFT along z took 2.4 vs 0.8 ms per rotation on the 360 x 672 x 672 grid of TS_027 at
    20 Å, RTX PRO 6000; relative error 4e-7), then the product (Triton: 1.0 vs 1.3 ms)."""
    global _CMUL
    Nz, Ny, Nx = prep.shape
    B, b = t.shape[0], t.shape[-3]
    Nxh = Nx // 2 + 1
    Y = torch.fft.fft(torch.fft.rfft(t, n=Nx, dim=-1), n=Ny, dim=-2)          # (B, b, Ny, Nxh)
    if not gpu.is_gpu(t.device):
        X = torch.fft.fft(Y, n=Nz, dim=-3)
        X.mul_(prep.cspec)
        return X
    key = (str(t.device), Nz, b)
    E = _EZ.get(key)
    if E is None:
        kz = torch.arange(Nz, dtype=torch.float64)[:, None]
        z = torch.arange(b, dtype=torch.float64)[None, :]
        E = torch.exp(-2j * math.pi * (kz * z % Nz) / Nz).to(torch.complex64).to(t.device)
        if len(_EZ) > 16:                                  # (one per device and grid; several GPUs share the dict)
            _EZ.clear()
        _EZ[key] = E
    X = torch.matmul(E, Y.reshape(B, b, Ny * Nxh)).reshape(B, Nz, Ny, Nxh)
    del Y
    kern = _cmul_kernel() if _triton_ok() else None
    if kern is not None:
        try:
            n = Nz * Ny * Nxh
            gpu.launch(kern, ((n + 1023) // 1024,), X.device)(torch.view_as_real(X), torch.view_as_real(prep.cspec), n, B,
                                                              BLOCK=1024)
            return X
        except Exception as e:                                     # noqa: BLE001 - torch below
            gpu.kernel_fallback("the spectrum product (tomo_tm)", e)
            _CMUL = False
    X.mul_(prep.cspec)
    return X
```

</details>

[celeris/tomo_tm.py lines 264-300 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_tm.py#L264-L300)

The search-size cut-off, and the null search's cut-off from the highest peaks on a phase-randomised copy:

<details><summary><code>celeris.tomo_pick.erfc_cutoff</code> · celeris/tomo_pick.py:541 · 6 lines</summary>

```python
def erfc_cutoff(sigma: float, n_search: float, fp_ratio: float = 1.0, mean: float = 0.0) -> float:
    """pytom-match-pick's cut-off (Chaillet et al. 2025, eq. 4): mean + sigma sqrt(2) erfc^-1(2 fp_ratio / n_search),
    the score a Gaussian of that spread exceeds about fp_ratio times in n_search draws (voxels x rotations)."""
    from scipy.special import erfcinv
    x = min(1.0, 2.0 * max(fp_ratio, 1e-12) / max(n_search, 1.0))
    return float(mean + sigma * math.sqrt(2.0) * erfcinv(x))
```

</details>

[celeris/tomo_pick.py lines 541-546 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_pick.py#L541-L546)

<details><summary><code>celeris.tomo_pick.null_cutoff</code> · celeris/tomo_pick.py:555 · 43 lines</summary>

```python
def null_cutoff(null_scores, null_mean: float, null_sigma: float, mean: float, sigma: float, fp_ratio: float = 1.0,
                n_trials: float = math.inf, floor_z: float = -math.inf) -> tuple[float, dict]:
    """The cut-off for about fp_ratio false picks measured on a null search instead of counted from the search size
    (erfc_cutoff): the same search on a phase-randomised copy of the tomogram (the same amplitudes: the same noise
    power and correlation, no particles) gives peak scores z = (score - null_mean) / null_sigma. Above z_K, its K-th
    highest peak (K = NULL_PEAKS), the tail is taken as exponential (peaks over a threshold): rate
    b = (K - 1) / sum_{i<K} (z_i - z_K) (maximum likelihood), so about K exp(-b (z - z_K)) peaks stand above z and
    z* = z_K + ln(K / fp_ratio) / b. A Gaussian tail has b ~ z (the erfc rule with a smaller number of trials); a
    smooth tomogram's lighter tail (few independent samples under the mask) a larger b. With fewer than K peaks above
    floor_z (the cascade's: only maxima of its sites), the erfc rule with N_eff = n(z >= floor_z) / Q(floor_z) trials
    (Q the Gaussian tail; half a peak when none). The cut-off is mean + sigma z*, in the real search's own mean and sd,
    and never above the erfc cut-off of n_trials (voxels x rotations). A denoised or SIRT-weighted tomogram's noise
    is correlated over many voxels and rotations, so the erfc cut-off is far too high there
    (tests/test_tomo_pick_null.py). Returns (cut-off, dict(z, z0, peaks, rate, n_eff = the trials an erfc rule would
    need for the same z*, n_trials, null_mean, null_sigma, top))."""
    from scipy.special import erfc, erfcinv
    fp = max(float(fp_ratio), 1e-12)
    z = np.sort((np.asarray(null_scores, np.float64) - null_mean) / max(null_sigma, 1e-12))[::-1]
    z = z[z >= floor_z]
    k = NULL_PEAKS
    rate, z0 = None, None
    if len(z) >= k and float(np.sum(z[:k - 1] - z[k - 1])) > 0:
        z0 = float(z[k - 1])
        rate = (k - 1) / float(np.sum(z[:k - 1] - z0))
        zs = z0 + math.log(k / fp) / rate
    else:
        if np.isfinite(floor_z):
            z0, c = float(floor_z), float(max(len(z), 0.5))
        elif len(z):
            z0, c = float(z[-1]), float(len(z))
        else:
            z0, c = None, None
        n_eff = float(n_trials) if z0 is None else \
            min(float(n_trials), c / max(0.5 * float(erfc(z0 / math.sqrt(2.0))), 1e-300))
        zs = float(math.sqrt(2.0) * erfcinv(2.0 * min(0.5, fp / max(n_eff, 1.0))))
    if np.isfinite(n_trials):                        # never stricter than the search size allows
        zs = min(zs, float(math.sqrt(2.0) * erfcinv(2.0 * min(0.5, fp / max(float(n_trials), 1.0)))))
    q = 0.5 * float(erfc(zs / math.sqrt(2.0)))
    return float(mean + sigma * zs), dict(z=round(zs, 3), z0=None if z0 is None else round(z0, 3), peaks=int(len(z)),
                                          rate=None if rate is None else round(rate, 3),
                                          n_eff=float(f"{fp / max(q, 1e-300):.4g}"), n_trials=float(f"{n_trials:.4g}"),
                                          null_mean=float(null_mean), null_sigma=float(null_sigma),
                                          top=round(float(z[0]), 3) if len(z) else None)
```

</details>

[celeris/tomo_pick.py lines 555-597 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_pick.py#L555-L597)

The specificity check's controls, the sign of each test sub-band from the other half of the picks, and the verdict:

<details><summary><code>celeris.tomo_specificity.scrambled</code> · celeris/tomo_specificity.py:116 · 15 lines</summary>

```python
def scrambled(ref: np.ndarray, seed: int, symmetry: str = "C1", keep_radial: bool = True) -> np.ndarray:
    """A control template: the reference's phases randomised, its power spectrum kept. keep_radial (the default):
    only what is not its spherical average is randomised - the radial density profile (a blob of the reference's
    size and mass) stays, so the control differs from the reference by its shape alone. Cn: the control averaged over
    the n turns (it is searched over the same reduced rotations as the reference). Each Fourier shell's power is then
    matched to the reference's."""
    from .tomo_pick import phase_random
    ref = np.asarray(ref, np.float32)
    if keep_radial:
        avg = radial_average(ref)
        out = avg + phase_random(ref - avg, seed)
    else:
        out = phase_random(ref, seed)
    out = symmetrise_cn(out, cn_order(symmetry))
    return shell_power_match(out, ref)
```

</details>

[celeris/tomo_specificity.py lines 116-130 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_specificity.py#L116-L130)

<details><summary><code>celeris.tomo_specificity.oriented</code> · celeris/tomo_specificity.py:314 · 20 lines</summary>

```python
def oriented(bands: dict) -> dict:
    """{name: (n, nb) sub-band scores} -> {name: (n,) the sum over sub-bands, each turned by the sign of the
    reference's lead over the scrambled controls there}. The signs of a pick come from the OTHER half of the picks
    (even / odd order): under the null the reference's lead stays zero-mean (signs chosen on the same picks would
    make it positive), while a CTF model whose sign is wrong in a sub-band no longer cancels the template's match."""
    names = list(bands)
    if "reference" not in bands:
        return {k: np.nansum(v, 1) for k, v in bands.items()}
    R = np.asarray(bands["reference"], np.float64)
    scr = [np.asarray(bands[k], np.float64) for k in names if k.startswith("scrambled")]
    n, nb = R.shape
    lead = R - (np.mean(scr, 0) if scr else 0.0)
    fold = np.arange(n) % 2
    sig = np.ones((n, nb))
    for f in (0, 1):
        other = (fold != f) & np.isfinite(lead).all(1)
        if other.any():
            sg = np.sign(lead[other].mean(0))
            sig[fold == f] = np.where(sg == 0, 1.0, sg)
    return {k: (np.asarray(v, np.float64) * sig).sum(1).astype(np.float32) for k, v in bands.items()}
```

</details>

[celeris/tomo_specificity.py lines 314-333 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_specificity.py#L314-L333)

<details><summary><code>celeris.tomo_specificity.summarise</code> · celeris/tomo_specificity.py:336 · 45 lines</summary>

```python
def summarise(scores: dict) -> dict:
    """scores: {name: (n,) test-band scores at the same picks} (reference, scrambled1.., mirror, decoy). The verdict
    and its numbers (module docstring); picks with a non-finite score in any template are left out."""
    names = list(scores)
    S = np.stack([np.asarray(scores[k], np.float64) for k in names], 1) if names else np.zeros((0, 0))
    ok = np.isfinite(S).all(1) if S.size else np.zeros(0, bool)
    S = S[ok]
    n = int(len(S))
    out = dict(picks=n)
    scr = [i for i, k in enumerate(names) if k.startswith("scrambled")]
    if n < SPEC_MIN_PICKS or len(scr) < 2:
        out["verdict"] = "not assessed"
        out["reason"] = f"{n} picks (fewer than {SPEC_MIN_PICKS})" if n < SPEC_MIN_PICKS else "fewer than 2 controls"
        return out
    r = S[:, names.index("reference")]
    C = S[:, scr]
    cbar = C.mean(1)
    s = float(np.sqrt(C.var(1, ddof=1).mean()))
    d = r - cbar
    gap = float(d.mean())
    se = float(d.std(ddof=1) / math.sqrt(n))
    others = [i for i, k in enumerate(names) if k != "reference"]
    out.update(reference=round(float(r.mean()), 5), scrambled=round(float(cbar.mean()), 5), spread=round(s, 5),
               gap=round(gap, 5), effect=round(gap / max(s, 1e-12), 2), z=round(gap / max(se, 1e-12), 1),
               share=round(float((r[:, None] > S[:, others]).all(1).mean()), 3),
               share_scrambled=round(float((r[:, None] > C).all(1).mean()), 3), chance=round(1.0 / len(names), 3),
               chance_scrambled=round(1.0 / (len(scr) + 1), 3))
    for k in ("mirror", "decoy"):
        if k in names:
            x = S[:, names.index(k)]
            dk = r - x
            sek = float(dk.std(ddof=1) / math.sqrt(n))
            out[k] = dict(score=round(float(x.mean()), 5), gap=round(float(dk.mean()), 5),
                          effect=round(float(dk.mean()) / max(s, 1e-12), 2), z=round(float(dk.mean()) / max(sek, 1e-12), 1),
                          share=round(float((dk > 0).mean()), 3))
    leads = [(out["effect"], out["z"])] + ([(out["decoy"]["effect"], out["decoy"]["z"])] if "decoy" in out else [])
    if any(z < SPEC_Z for _, z in leads):
        out["verdict"] = "not specific"
    elif any(e < SPEC_EFFECT for e, _ in leads):
        out["verdict"] = "weak"
    else:
        out["verdict"] = "specific"
    if "mirror" in out and out["mirror"]["z"] <= -SPEC_Z:
        out["mirror_better"] = True
    return out
```

</details>

[celeris/tomo_specificity.py lines 336-380 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_specificity.py#L336-L380)

Particles on a sphere: positions, the normal frame, the random in-plane turn and the 90° turn about $y$.

<details><summary><code>celeris.tomo_pick.sphere_poses</code> · celeris/tomo_pick.py:119 · 8 lines</summary>

```python
def sphere_poses(centre_a, radius_a: float, spacing_a: float, rng: np.random.Generator):
    """Particles on a sphere: positions (n, 3) Å and RELION subtomogram angles (n, 3) - z along the outward normal,
    random in-plane angle, basis turned +90° about y (so the particle's rlnAngleTilt prior is 90)."""
    n = n_on_sphere(radius_a, spacing_a)
    z = fibonacci_sphere(n)
    pos = z * radius_a + np.asarray(centre_a, np.float64)
    from .tomogeom import oriented_poses
    return pos, oriented_poses(z, rng.uniform(0, 360, n))        # the subtomogram frame -> tomogram
```

</details>

[celeris/tomo_pick.py lines 119-126 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_pick.py#L119-L126)

Filaments: the tilts' cover of a filament's cross-section, and the half sets.

<details><summary><code>celeris.tomo_filament.wedge_cover_deg</code> · celeris/tomo_filament.py:705 · 18 lines</summary>

```python
def wedge_cover_deg(D: np.ndarray, beams: np.ndarray) -> np.ndarray:
    """Per direction D (m, 3) the angle (deg, of 180) over which the tilts measure the plane across it: tilt t fills
    the central plane perpendicular to its beam n_t, which meets the plane across D along n_t x D; the cover is 180
    less the largest gap between those directions. A filament's cross-section is resolved in the directions covered
    and smeared along the others (along x, perpendicular to the tilt axis y: every n_t x D is y, cover 0)."""
    D = np.asarray(D, np.float64).reshape(-1, 3)
    B = np.asarray(beams, np.float64).reshape(-1, 3)
    out = np.zeros(len(D))
    for i, d in enumerate(D):
        e1, e2 = _perp(d / max(np.linalg.norm(d), 1e-12))
        u = np.cross(B, d)
        n = np.linalg.norm(u, axis=1)
        u = u[n > 1e-6]
        if len(u) < 2:
            continue
        a = np.sort(np.mod(np.degrees(np.arctan2(u @ e2, u @ e1)), 180.0))
        out[i] = 180.0 - float(np.max(np.diff(np.r_[a, a[0] + 180.0])))
    return out
```

</details>

[celeris/tomo_filament.py lines 705-722 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_filament.py#L705-L722)

<details><summary><code>celeris.tomo_filament.filament_halves</code> · celeris/tomo_filament.py:983 · 20 lines</summary>

```python
def filament_halves(X: np.ndarray, fid: np.ndarray, link_a: float, weight=None, start: list | None = None) -> np.ndarray:
    """Half sets (1 / 2) of filament segments (X (n, 3) Å, filament id per segment): filaments whose segments come
    within link_a of each other's (crossing, touching) form one group, every group in one half - the larger groups
    first, each to the half with less so far (tomo_pick.sphere_halves' balance), size = the sum of weight (default 1
    per segment; filament_picks: the kept ones, so the halves balance what is extracted). start: [half 1, half 2]
    sizes the job's earlier tilt series already put into the halves, updated in place - a job gives the same list to
    every series, so the balance is the job's: with each series balanced alone the largest group of every series went
    to half 1 (one membrane, sphere or bundle per tomogram: every particle of the job in half 1, none in half 2)."""
    wt = np.ones(len(fid)) if weight is None else np.asarray(weight, np.float64)
    grp = touching_groups(X, fid, link_a)
    g, inv = np.unique(grp, return_inverse=True)
    size = np.bincount(inv, weights=wt, minlength=len(g))
    cnt = np.bincount(inv, minlength=len(g))
    out = np.zeros(len(grp), np.int8)
    tot = [0.0, 0.0] if start is None else start
    for k in np.lexsort((g, -cnt, -size)):
        h = int(tot[1] < tot[0])
        out[inv == k] = h + 1
        tot[h] += float(size[k])
    return out
```

</details>

[celeris/tomo_filament.py lines 983-1002 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_filament.py#L983-L1002)

The learned picker's loss, and the learned filament mode's:

<details><summary><code>celeris.tomonet.focal_pu_loss</code> · celeris/tomonet.py:339 · 21 lines</summary>

```python
def focal_pu_loss(logit, y, peak, near, unl, prior: float, alpha: float = 2.0, beta: float = 4.0, neg=None):
    """CenterNet's penalty-reduced focal loss on the labelled neighbourhoods (per labelled peak) + the non-negative
    PU estimate of the negative risk on the unlabelled voxels, R_u - prior R_p (scaled to the same per-peak sums).
    neg: rejected candidates' voxels, certain background: the negative term at full weight, per labelled peak, never in
    the unlabelled estimate. Returns (loss, the PU negative risk before the correction)."""
    logit = logit.float()
    p = torch.sigmoid(logit).clamp(1e-4, 1 - 1e-4)
    lneg = -(p ** alpha) * F.logsigmoid(-logit).clamp_min(math.log(1e-4))        # called positive where it is not
    lpos = -((1 - p) ** alpha) * F.logsigmoid(logit).clamp_min(math.log(1e-4))
    n = peak.sum().clamp_min(1).float()
    around = near & ~peak
    lab = ((lpos * peak).sum() + (lneg * (1 - y) ** beta * around).sum()) / n
    if neg is not None and neg.any():
        lab = lab + (lneg * neg).sum() / n
    core = near & (y >= 0.5)
    if not unl.any():
        return lab, 0.0
    ru = (lneg * unl).sum() / unl.sum()
    rp = (lneg * core).sum() / core.sum().clamp_min(1) if core.any() else torch.zeros((), device=logit.device)
    r = ru - prior * rp
    return lab + _nn(r) * (unl.sum().float() / n), float(r.detach())
```

</details>

[celeris/tomonet.py lines 339-359 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomonet.py#L339-L359)

The pretrained network's input:

<details><summary><code>celeris.tomonet_multi.prepare</code> · celeris/tomonet_multi.py:660 · 25 lines</summary>

```python
def prepare(tomo, invert: bool = True, dev=None):
    """A tomo_pick.Tomogram as the network's input: Fourier-resampled to APIX (finer or coarser), band-passed
    (HIGHPASS_A, LOWPASS_VOX voxels), dense = bright (invert: the tomogram has dense matter dark), robust z-score
    clipped. Returns a Tomogram, its z offset kept. dev: where to work - when the tomogram, its spectrum and the
    resampled grid's do not fit in 80 % of what the process may use there (engine.gpu_free), on the host (the result
    stays there, as float16 when a float32 grid would take over a quarter of the host's available memory:
    candidates takes it in slabs); refused when not even the host holds the work (engine._host_available)."""
    from .tomo_pick import Tomogram, bandpass, rebin
    from .tomonet import robust_z
    dev = torch.device(dev) if dev is not None else tomo.data.device
    n_in = int(np.prod(tomo.data.shape))
    n_out = int(np.prod([max(1, round(n * a / APIX)) for n, a in zip(tomo.data.shape, tomo.apix)]))
    need = 4 * (4 * n_in + 6 * n_out)                   # (input and its half spectrum, the grid, its spectra, the band)
    work = dev if (gpu_device(dev) and need < 0.8 * _free(dev)) else torch.device("cpu")
    host = _host_free()
    if work.type == "cpu" and need > 0.9 * host:
        raise ValueError(f"a tomogram of {tomo.data.shape[0]} x {tomo.data.shape[1]} x {tomo.data.shape[2]} voxels "
                         f"needs about {need / 1e9:.0f} GB to resample to {APIX:g} Å; {host / 1e9:.0f} GB are free")
    t = rebin(Tomogram(tomo.data.to(work).float(), tomo.apix, tomo.z_offset_a), APIX)
    v = t.data.float()
    v = torch.fft.irfftn(bandpass(torch.fft.rfftn(v), v.shape, t.apix, HIGHPASS_A, LOWPASS_VOX * APIX), s=v.shape)
    z = robust_z(-v if invert else v)
    if z.device.type == "cpu" and 4 * z.numel() > 0.25 * host:
        z = z.half()
    return Tomogram(z, t.apix, t.z_offset_a)
```

</details>

[celeris/tomonet_multi.py lines 660-684 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomonet_multi.py#L660-L684)

<details><summary><code>celeris.tomo_filnet.balanced_pu_loss</code> · celeris/tomo_filnet.py:335 · 12 lines</summary>

```python
def balanced_pu_loss(logit, pos, unl, pi: float, pos_weight: float = POS_WEIGHT):
    """The non-negative PU risk (deeppick.pu_loss, Kiryo et al. 2017) with the positive term weighted pos_weight
    instead of pi: pos_weight E_p[l(f)] + max(0, E_u[l(-f)] - pi E_p[l(-f)]). An axis core is ~1e-3 of a tomogram's
    voxels, so pi ~1e-4 and at that weight the network called every voxel background (P < 0.02 on the trusted axes
    after 1,500 steps); weighted as a class-balanced loss the odds are scaled by pos_weight / pi, which the
    thresholds (held out / FDR, on P) absorb. When the unlabelled risk E_u[l(-f)] - pi E_p[l(-f)] is negative the
    value returned is pos_weight E_p[l(f)] + |that risk|: not the risk but Kiryo's gradient surrogate (the step then
    descends on minus the negative risk). Masked means, so no host sync. Returns (loss, negative risk)."""
    rp = _mean(F.softplus(-logit), pos)
    rpn = _mean(F.softplus(logit), pos)
    neg = _mean(F.softplus(logit), unl) - pi * rpn
    return pos_weight * rp + neg.abs(), neg.detach()
```

</details>

[celeris/tomo_filnet.py lines 335-346 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_filnet.py#L335-L346)

## Settings

General and template matching:

| Setting | Default | What it changes |
|---|---|---|
| `mode` | template | The mode (table above). |
| `reference` | (none) | Template: the map (.mrc), dense = bright, any pixel size. |
| `diameter_a` | 0 | Template: mask diameter (Å; 0: 0.9 × the reference's box); blob and learned: the particle's. |
| `symmetry` | C1 | Template: the reference's point group ($C_n$ shortens the in-plane search $n$ times). |
| `angle_step_deg` | 0 | Template: angular step (°); 0: automatic, degrees(low-pass / diameter). |
| `search` | cascade | cascade, exhaustive, or legacy (the exhaustive scores computed directly, 3 to 6 times slower). |
| `sieve_step_deg` | 0 | Cascade: the sieve's step; 0: twice `angle_step_deg`. |
| `sieve_apix` | 0 | Cascade: the sieve's voxel size (Å); 0: the mask's diameter 14 voxels across. |
| `site_z` | 0 | Cascade: sieve maxima this many standard deviations above its mean are refined; 0: 5. |
| `pick_apix` | 0 | Match on the tomogram binned to this voxel size (Å; never finer than the tomogram); 0: automatic (template: 12.8 Å; spheres: shell width / 6; learned: diameter / 16; otherwise as it is); -1: the tomogram as it is. |
| `lowpass_a` | 0 | Low-pass of tomogram and template (Å); 0: 2.5 voxels (spheres: 2/3 of the shell width). |
| `highpass_a` | 0 | High-pass (Å); 0: twice the diameter (spheres: 4 × the largest radius). |
| `ctf` | on | Weight the template by the tilts' CTF and dose. |
| `wedge` | on | Give the template the missing wedge. |
| `invert` | on | Particles are dark in the tomogram; off for a tomogram with white particles. |
| `min_distance_a` | 0 | Candidates at least this far apart (Å); 0: 0.8 × the diameter. |
| `max_candidates` | 5000 | Candidates kept per tomogram. |
| `threshold` | (empty) | A fixed score; empty: automatic (`cutoff`). |
| `threshold_k` | 4.0 | Candidate noise: median + this many robust standard deviations. |
| `blob_threshold` | noise | Blob mode, empty `threshold`: noise (the candidate-noise rule, for sparse samples) or split (the background / particle split, for crowded cells). |
| `cutoff` | auto | erfc, null or auto (null for the cascade and for denoised, wedge-filled or SIRT-weighted tomograms; candidate noise for an exhaustive search on a raw tomogram). |
| `tm_statistics` | off | The search-size cut-off for an exhaustive search too. |
| `fp_ratio` | 1.0 | False picks expected per tomogram for the search-size and null rules. |
| `tophat` | off | Also a cut-off on the white tophat of the score map (Chaillet et al. 2025). On EMPIAR-10988 (20 Å voxels) F1 0.73 → 0.13; not on the New job form. |
| `phase_random_template` | off | Subtract the scores of a phase-randomised template (Chaillet et al. 2025). On EMPIAR-10988 best F1 0.57 vs 0.73, at 2 × the time; not on the New job form. |
| `null_tomogram` | off | A control: each tomogram phase-randomised before picking; every pick is then a false one. |
| `specificity` | off | Template: score control templates (scrambled copies of the reference, its mirror image, the decoy) at the picks in the band above the low-pass, and warn when the reference does not lead them by more than their own spread (step 9 above). Needs a reconstructed tomogram finer than about a third of `lowpass_a`. |
| `specificity_decoy` | (none) | Template, `specificity`: a map of another complex of about the particle's size, scored as one more control. |
| `hand_check` | on | Template: also search with the reference's mirror image and call the tomogram's hand (step 8 above). One more search per tomogram (1.8 to 21 s at 20 Å on the TomoAlign bench, depending on the GPU). |
| `tomogram` | raw | Template, blob, spheres, filament: pick on the reconstructed tomograms (raw), or on the copies of the newest finished [Denoise: micrographs and tomograms for the eye](denoise) (denoised) or [Fill the missing wedge: learned wedge filling of tomograms](tomodewedge) (wedge_filled) job; a Denoise or TomoDewedge job given as the tomograms input sets it to that job's copies. Only positions come from the copy. |
| `margin_a` | 0 | Drop picks this close to the tomogram's edges (Å). |
| `surface` | (none) | Template: search only above the vesicles of this spheres job. |
| `surface_min_a`, `surface_max_a` | 60, 180 | ... between these heights above the membrane (Å). |
| `normal_cone_deg` | 0 | ... with the template's $z$ axis within this angle of the normal (0: any). |
| `normal_sign` | 1 | ... +1 pointing away from the membrane, -1 towards it, 0 either. |
| `local_norm` | off | ... scores as robust z within each vesicle's shell. |
| `exclude_series` | (none) | Series left without picks, by name or pattern. |
| `gpus` | auto | auto: one free GPU; template matching on several: one tomogram per GPU. |

Spheres, imports and membranes:

| Setting | Default | What it changes |
|---|---|---|
| `radius_min_a`, `radius_max_a` | 300, 600 | Spheres: the shell radii searched (Å). |
| `shell_width_a` | 60 | Spheres: thickness of the shell (Å; a membrane about 40, HIV-1 Gag virus-like particles 120). |
| `radius_offset_a` | 0 | Spheres, annotations: particles this far outside (+) or inside (-) the shell (Å). |
| `sphere_refine` | off | Spheres: fit each candidate on the tomogram along the rays its tilts can show and keep spheres by shell completeness. |
| `sphere_completeness` | 0.5 | Spheres, fitted: the completeness kept when `threshold` is empty (0-1). |
| `spacing_a` | 60 | Spheres, annotations, membrane: particle spacing on the surfaces (Å). |
| `seed` | 0 | In-plane angles of the surface particles. |
| `star` | (none) | Star: the particles.star or optimisation set; annotations: the folder of sphere files. |
| `apply_offsets` | on | Star: add the refined origins to the coordinates. |
| `trajectories` | (empty) | Star: a RELION 5 trajectory set; empty: the one the optimisation set names; "none": without. |
| `surfaces` | (none) | Membrane: a [Segment membranes: Hessian sheets and plate voting](membranesegment) or [Pick by hand in tomograms: particles on geometric models](tomohandpick) job. |
| `membrane_labels` | (all) | Membrane: the labels to use. |
| `membrane_side` | out | Membrane: out, in or both. |
| `membrane_offset_a` | 0 | Membrane: distance from the membrane's face along the normal (Å). |

Filaments and learned modes:

| Setting | Default | What it changes |
|---|---|---|
| `filament_width_a` | 0 | The filament's diameter (Å; actin about 70, a microtubule about 250). |
| `filament_step_a` | 0 | Segment spacing (Å); 0: half the width. |
| `filament_bend_deg` | 20 | The most a filament turns over one width (°). |
| `filament_min_length_a` | 0 | Shorter traces dropped (Å); 0: three widths. |
| `filament_max_elevation_deg` | 50 | Traces steeper than this out of the specimen plane dropped (°): the missing wedge elongates noise along the beam. |
| `filament_bundles` | off | Dense bundles: filaments stacked along $z$ kept, seeds from $z$ 3. The automatic threshold is then conservative. |
| `filament_sheet_test` | auto | auto, full, plane (moves within 40° of the specimen plane) or off. |
| `filament_seed_z` | 0 | Seeds' $z$; 0: 5, or 3 with `filament_bundles`. |
| `positives` | (none) | Learned modes: the picks (or trusted filaments) to learn from. Pretrained: picks to fine-tune on (optional). |
| `negatives` | (none) | Learned: a [Pick by hand in tomograms: particles on geometric models](tomohandpick) job whose rejected candidates are certain background. |
| `network` | (none) | Learned modes: pick with the network of an earlier job instead of training (pretrained: one fine-tuned on positives). |
| `pretrained_class` | generic | Pretrained: the heatmap picked from, generic (any particle of `diameter_a`) or a class the network was trained on. |
| `train_series` | (all) | Learned: train on these series only. |
| `steps` | 1500 | Learned modes: training steps. |
| `finetune_steps` | 500 | Pretrained with `positives`: fine-tuning steps. |
| `pretrained_threshold` | auto | Pretrained: auto (the validation threshold with the generic over-pick floor; held-out when fine-tuned), validation, fdr or heldout. |
| `loss` | focal | Learned: focal or mse. |
| `expected_factor` | 2.0 | Learned (and pretrained, fine-tuned): particles per training tomogram = this × its positives. |
| `expected` | 0 | Learned: particles per training tomogram when known; 0: from `expected_factor`. |
| `threshold_rule` | fdr | Learned modes: fdr or heldout. |
| `fdr_q` | 0.1 | The false discovery rate of the fdr rule. |
| `membranes` | (none) | Learned: a second input, the distance to membranes. |
| `filament_left_out` | auto | Learned filaments: filaments left out of training (auto: the tracer's candidates). |
| `filament_label_score` | (empty) | Learned filaments: trusted filaments need at least this median segment score. |
| `filament_label_min_segments` | 3 | Learned filaments: trusted filaments need at least this many segments. |
| `filament_prior` | 0 | Learned filaments: the class prior's factor; 0: 0.15 with left-out candidates, 1.5 without. |

## Reading the results

- **The picks figure** shows slices with the picks and the score histogram with its threshold. A good template search
  has a tail of high scores standing out of a broad noise peak, as in Figure 1; when the histogram is one smooth hump the
  threshold is a guess.
- **On the RELION 5 tutorial data** (EMPIAR-10164, HIV-1 virus-like particles, tomograms at 10 Å): spheres found 32 of
  47 annotated particles in 0.5 s per tomogram; template matching (C6, 15°) recalled 0.25 to 0.53 of the refined
  particle set within 30 Å, with a precision of 0.64 to 0.74 on the annotated spheres. Picks that the refinement later
  rejects are expected: template matching is a first sieve.
- **On lamellae** (EMPIAR-10988 TS_027, *S. pombe* ribosomes, scored against the depositors' annotations, de
  Teresa-Trueba et al. 2023, at 13.48 Å voxels and 7°): the cascade took 87 s for a best F1 of 0.751, the exhaustive
  search 1,196 s for 0.761. On TS_026 (838 ribosomes), the erfc cut-off kept 30 picks on a denoised tomogram (F1 0.03)
  where the null cut-off kept 605 (F1 0.59).
- **Filaments.** On simulated tomograms (60 Å tubes, ±60° tilts, noise 8 to 16 times the filaments' image), 90 to 99 %
  of the paths were traced within 1.5 voxels and nothing above the automatic threshold in noise. On an RPE1 stress
  fibre (CZ cryoET Data Portal dataset 10002), with `filament_bundles` and the threshold 3.5, traces lay within 70 Å of
  24 % of the annotated voxels: in crowded cells the score does not rank actin first.

## Pitfalls

- **Template bias.** An average at template-matching poses reproduces the template, even from noise. Check picks with a
  control template (mirrored or phase-randomised) or `null_tomogram`, and refine from a featureless start
  ([[Subtomogram reconstruction and refinement on tilt stacks|tomorefine]] warns at such poses).
- **The wrong hand.** A tilt stack stored as the mirror image of the specimen's projections still aligns, and its
  defocus gradient still agrees with a geometry, the mirrored one: the tomograms are then mirror images. On the
  TomoAlign bench (13 CZ cryoET Data Portal tilt series with annotated ribosomes, ribosome templates), the defocus
  gradient gave the wrong hand on 5 series, all from two data sets (10004 and 10301), whose stacks need TomoImport
  `hand` +1. The hand check called 23 of the 26 tomograms of these series (deposited and TomoAlign alignments) right,
  none wrong; 3 were unclear (one misaligned tomogram, two with 77 and 180 annotated particles). The threshold of 3
  was set on these series, so these are development numbers, not a held-out test. A template of a chiral complex is
  needed; for a mirrored tomogram, import the tilt series again with the other `hand`.
- **Edges, gold and membranes** raise the score of any template: look at where the top picks are before trusting the
  threshold; `margin_a`, `surface` with `local_norm`, or the learned mode with `membranes` help.
- **A step too coarse.** Recall falls with the angular step: on EMPIAR-10164, 15° recalled 0.25 to 0.53 of the refined set across the tomograms, 10° 0.64 on TS_01.
- **The tophat test and the scrambled template** lowered F1 on EMPIAR-10988 (0.73 to 0.13 and to 0.57), so both are
  off.
- **The erfc rule on filtered tomograms.** Denoised, wedge-filled and SIRT-weighted tomograms have correlated noise; the
  null search (`cutoff` auto) is the rule for them.
- **Filaments perpendicular to the tilt axis** in the specimen plane cannot be traced: their height is not in the data.

## References

1. Roseman AM (2003) Particle finding in electron micrographs using a fast local correlation algorithm. *Ultramicroscopy* 94:225-236. [doi:10.1016/S0304-3991(02)00333-9](https://doi.org/10.1016/S0304-3991(02)00333-9)
2. Frangakis AS, Böhm J, Förster F, Nickell S, Nicastro D, Typke D, Hegerl R, Baumeister W (2002) Identification of macromolecular complexes in cryoelectron tomograms of phantom cells. *Proceedings of the National Academy of Sciences USA* 99:14153-14158. [doi:10.1073/pnas.172520299](https://doi.org/10.1073/pnas.172520299)
3. Rickgauer JP, Grigorieff N, Denk W (2017) Single-protein detection in crowded molecular environments in cryo-EM images. *eLife* 6:e25648. [doi:10.7554/eLife.25648](https://doi.org/10.7554/eLife.25648)
4. Chaillet ML, Roet S, Veltkamp RC, Förster F (2025) pytom-match-pick: A tophat-transform constraint for automated classification in template matching. *Journal of Structural Biology: X* 11:100125. [doi:10.1016/j.yjsbx.2025.100125](https://doi.org/10.1016/j.yjsbx.2025.100125)
5. Burt A, Toader B, Warshamanage R, von Kügelgen A, Pyle E, Zivanov J, Kimanius D, Bharat TAM, Scheres SHW (2024) An image processing pipeline for electron cryo-tomography in RELION-5. *FEBS Open Bio* 14:1788-1804. [doi:10.1002/2211-5463.13873](https://doi.org/10.1002/2211-5463.13873)
6. Kiryo R, Niu G, du Plessis MC, Sugiyama M (2017) Positive-Unlabeled Learning with Non-Negative Risk Estimator. *Advances in Neural Information Processing Systems* 30. <https://proceedings.neurips.cc/paper/2017/hash/7cce53cf90577442771720a370c3c723-Abstract.html>
7. Zhou X, Wang D, Krähenbühl P (2019) Objects as Points. *arXiv* 1904.07850. <https://arxiv.org/abs/1904.07850>
8. de Teresa-Trueba I, Goetz SK, Mattausch A, Stojanovska F, Zimmerli CE, Toro-Nahuelpan M, Cheng DWC, Tollervey F, Pape C, Beck M, et al. (2023) Convolutional networks for supervised mining of molecular patterns within cellular context. *Nature Methods* 20:284-294. [doi:10.1038/s41592-022-01746-2](https://doi.org/10.1038/s41592-022-01746-2)
9. Otsu N (1979) A Threshold Selection Method from Gray-Level Histograms. *IEEE Transactions on Systems, Man, and Cybernetics* 9:62-66. [doi:10.1109/TSMC.1979.4310076](https://doi.org/10.1109/TSMC.1979.4310076)
10. Ermel U, Cheng A, Ni JX, Gadling J, Venkatakrishnan M, Evans K, Asuncion J, Sweet A, Pourroy J, Wang ZS, Khandwala K, Nelson B, McCarthy D, Wang EM, Agarwal R, Carragher B (2024) A data portal for providing standardized annotations for cryo-electron tomography. *Nature Methods* 21:2200-2202. [doi:10.1038/s41592-024-02477-2](https://doi.org/10.1038/s41592-024-02477-2)
11. Peck A, Yu Y, Schwartz J, Cheng A, Ermel UH, Kandel S, Kimanius D, Montabana E, Serwas D, Siems H, et al. (2024) Annotating CryoET Volumes: A Machine Learning Challenge. *bioRxiv*. [doi:10.1101/2024.11.04.621686](https://doi.org/10.1101/2024.11.04.621686)
12. Martinez-Sanchez A, Lamm L, Jasnin M, Phelippeau H (2024) Simulating the Cellular Context in Synthetic Datasets for Cryo-Electron Tomography. *IEEE Transactions on Medical Imaging* 43:3742-3754. [doi:10.1109/TMI.2024.3398401](https://doi.org/10.1109/TMI.2024.3398401)
