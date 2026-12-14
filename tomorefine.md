# Subtomogram reconstruction and refinement on tilt stacks

## In plain words

A protein inside a cell is photographed some 30 to 40 times while the sample is tilted. Every photograph is very
noisy, and some directions are never seen. One copy of the protein alone gives a poor picture, but there are often
thousands of copies, each lying in a different way.

This step finds out exactly how each copy is turned and where it sits, and combines all photographs of all copies into
one map. The better the map, the better the copies can be lined up, so the two steps are repeated in turn. As with
single particles ([[Refine3D: gold-standard 3D refinement|refine3d]]), two halves of the data are kept apart, and the detail on which both agree is the
detail you can trust.

## The problem

Two jobs work on the 2D tilt stacks that [[Extract tilt stacks: particles as stacks of 2D images|tomoextract]] cuts. *Reconstruct subtomograms* (TomoReconstructParticle)
builds the two gold-standard half maps at the particles' current poses: every tilt image of every particle is inserted
into the 3D spectrum with its CTF and dose weight. *Subtomogram refinement* (TomoRefine3D) refines each particle's 3D
orientation and position against those maps, scoring all its tilt images together, and rebuilds the maps every
iteration. This is subtomogram averaging in the form of RELION 4 and 5 (Zivanov et al. 2022; Burt et al. 2024): a
particle is a set of 2D images with one shared 3D pose, not a 3D subvolume. Both jobs are marked experimental in the
dashboard.

A particle in a tomogram is seen in 30 to 40 tilt images, each a projection along a different direction, each with its
own CTF (the defocus at the particle's depth), its own amount of radiation damage and its own small alignment error.
No single image shows the particle clearly, and the tilts never cover the missing wedge, so one particle on its own
gives an elongated, noisy and incomplete view. Averaging thousands of copies in different orientations fills in what
each one lacks, but only if each copy's orientation and position are known to a fraction of the target resolution.
The quantities estimated are each particle's pose and the two half maps.

## The idea in simple terms

Each particle has measured its own slices of Fourier space: one plane per tilt, all sharing the tilt axis, with an
empty wedge in between. A particle lying in another orientation has measured other slices. Turned into a common frame,
the particles' slices together fill Fourier space, and the average is complete even though no particle is (Figure 1).
Refinement alternates two steps: with the current map, find for each particle the orientation and position whose
projections best match all its tilt images at once; with the new poses, insert every image again and rebuild the map.
Two halves of the data are kept apart throughout, so that the resolution measured by their agreement is honest
([[Resolution: the Fourier shell correlation|fsc]]).

The picture leaves out the noise and the CTF; the model below weights every image by how much signal it carries.

## The model

**Geometry.** Particle $p$ has a subtomogram matrix $M_s$ (from picking: the template's rotation, or a sphere's normal
frame), a particle matrix $M_p$ (what refinement changes) and an origin $o$ (Å, subtomogram frame, RELION's
rlnOrigin). Its image in tilt $t$ (tilt matrix $A_t$, [[Align tilt series: the geometry of every tilt|tomoalign]]) is a projection of the map at the composite
orientation, shifted:

$$C_{pt} = A_t\, M_s\, M_p \qquad \tau_{pt} = -\left[ A_t M_s o \right]_{xy} + \delta_{pt}$$

The image frequency $k$ samples the map's spectrum at $C^T k$ ([[Projections and the central slice|projection]]). The particle sits at $X - M_s o$, with
$X$ its picked position; $\delta_{pt}$ is the image's own shift from local motion (zero unless `local_radius_a` is on).

**Premultiplied images.** With $w_{pt}(k)$ the CTF at the particle's depth times the dose weight and the tilt's scale,
an extracted image is

$$x = w^2\, e_\tau P + w\, n$$

with $P$ the projection, $e_\tau$ the phase ramp of the shift and $n$ noise of power $\sigma^2(k)$ per shell. Hence:

- **Reconstruction**, each half on its own: the image, shifted back, is added to a numerator grid at $C$ and $w^2$ to a
  weight grid; the map is numerator / (weight + regulariser) voxel by voxel, as [[Reconstruct: a 3D map from images at known poses|reconstruct]] does for single
  particles. The weight grid is where the missing wedges show: a frequency no particle measured has weight 0.
- **Score** of a pose, summed over the particle's tilts and frequencies:

$$L = \sum_t \sum_k \frac{\mathrm{Re}\left(\bar{x}\, e_\tau P\right) - \frac{1}{2} w^2 |P|^2}{\sigma^2(k)}$$

  This is the Gaussian $-|x - w^2 e_\tau P|^2 / (2 w^2 \sigma^2)$ up to a constant, so a high tilt or a CTF zero, whose
  $w$ is small, weighs little in both the score and the map.
- **Noise**: $\sigma^2(k) = \sum |x - w^2 e_\tau P|^2 / \sum w^2$ per shell at the best poses (at the start
  $\sum |x|^2 / \sum w^2$, the images being mostly noise).

**Priors on the angles.** With $\sigma^2$ the power of complex noise, $L$ is half the log-likelihood, as the
single-particle score is. A Gaussian prior on the particle's tilt about its prior direction (`sigma_tilt_deg`, for
example a membrane normal) therefore enters halved too,

$$\log \pi(\Delta t) = -\frac{1}{4} \left(\frac{\Delta t}{\sigma}\right)^2$$

so that $\sigma$ keeps its meaning. The prior on psi (`sigma_psi_deg`) has the same form, with the difference wrapped to
±90° when `psi_flip` is on: a traced filament's direction has no sign. Filament segments from [[Pick in tomograms: template matching, spheres, filaments and a learned picker|tomopick]] start at
tilt 90°, psi 0°, so the two priors keep the map's $z$ axis (the helical axis) near the traced filament while the angle
about it is searched freely. A prior on rot (`sigma_rot_deg`, the same form) keeps sub-particles of a helical lattice
on their element instead of sliding round the tube onto the next one. Its difference is the turn about the map's $z$
axis in the move from the particle's pose at the start of the run, $R = M_0^T M$: the twist of a swing-twist split,
$\arctan2(R_{01} - R_{10}, R_{00} + R_{11})$. Measured on the move, it is defined at any pose, also at tilt 0° or 180°
where Euler rot is not (template picks start there). With $C_n$ or $D_n$ symmetry the turn is taken modulo 360° / $n$,
the range the global search samples, so a small turn either way pays the same; a move that turns the axis over (more
than 90° from the start's, for every symmetry copy) counts as the farthest turn, 180°. A helical refinement does not
use the prior, since its axial moves change rot by the twist.

**References.** Each half's map is weighted shell by shell by $\sqrt{2\,\mathrm{FSC} / (1 + \mathrm{FSC})}$, low-passed
a little beyond the current resolution (1.15 times, plus 3 shells) and masked (the automatic solvent mask once finer
than 15 Å, else the soft sphere). A half's particles only ever meet their own half's map.

**Local motion** (`local_radius_a` above 0, from the middle iteration on). One particle's tilt image is too noisy to give
its own shift, but neighbouring particles in the same tilt move together. Each image's cross-correlation with its model
near zero shift (±3 pixels) is summed with those of the same-half particles within the radius in that tilt (Gaussian
weights of $\sigma$ = radius / 2); the peak, refined by a parabola, is the image's shift $\delta_{pt}$. The 3D
translation per particle that best explains its images' shifts, $\delta_{pt} \approx [A_t M_s u]_{xy}$, then moves into
its origin, so that origin and shifts do not drift together. With `max_offset_a` set, the origin moves only as far as
that limit from its start and the rest of $u$ is rejected (removed from the shifts as well), so the limit holds for the
particle's position as a whole, not only for the search (`absorb_within_limit`; jobs made before this setting skipped
the move into the origin under a limit and kept such shifts per image). With `local_motion` bayesian, each particle instead gets
one 3D trajectory over the tilts in dose order with the Gaussian-process prior of Bayesian polishing (Zivanov et al.
2019): velocities correlated between particles $r$ apart as $e^{-r / \sigma_d}$ (`local_sigma_div`), of scale
`local_sigma_vel` per e/Å², with an acceleration prior (`local_sigma_acc`); each half set is solved alone. This model has
been checked on simulated series only.

**The map's place in its box** (`hold_centre`). A map moved by $d$ and every origin moved to $o + M_p d$ give the same
images, so the likelihood does not fix where the map sits: whatever small bias one iteration has (interpolation, a fixed
mask, the sub-pixel fit) carries the map and the particles' origins along together, iteration after iteration. On a tube
data set every refinement moved the map 0.7 - 0.9 Å along the spike axis while the particles' centres in the map frame
moved by the same amount, so a mask made once drifted off the density. With the hold, each half set $h$ keeps the mean
of its own particles' pick points in the map frame,
$$c_h = \frac{1}{|h|} \sum_{i \in h} P \, M_{p,i}^{T} o_i, \qquad P = \frac{1}{|G|} \sum_{g \in G} R_g,$$
at its value at the start: after every search each origin of that half moves by $-M_{p,i}(c_h - c_h^0)$, and the next
reconstruction is made there. $P$ is the group average of the symmetry operators, the projector onto the translations
the symmetry leaves free: the identity for C1, the $z$ axis for Cn, zero for Dn, T, O and I (a 2-fold across the axis
pins the map). From a start map of another job the particles register to that map first, so $c_h^0$ is taken again
after every iteration until the poses settle (fewer than 30 % of the particles off the centre of the search grid), and
held from then on. Helical refinements are held by their screw symmetry and axial wrap instead. The mean is taken over
the particles of the next reconstruction (those `drop_frac` leaves out do not count), and in a Live round over the
particles that came with the best round's refined poses only: the new particles register to that round's map without
moving it (a simulated round with half its particles new and 9 Å off along $z$: the map moved 0.08 Å, 4.4 Å with every
particle in the mean). Every particle, and the centre of its `max_offset_a` limit, moves with the hold. The same refinement
(C1, 18,244 particles, box 164 at 2.94 Å/px, 6 iterations from its own half maps) moved its half maps 0.71 / 0.83 Å
along $z$ without the hold and 0.14 / 0.09 Å with it, at the same corrected FSC in one mask (10.03 Å both; mean FSC
30 - 15 Å 0.764 both, 15 - 10 Å 0.404 / 0.403).

### Per-particle scales and weights

Per-tilt scales ([[Per-tilt CTF refinement and tilt polishing|tomoctfrefine]]) cover what changes from tilt to tilt; what changes from particle to particle -
the ice above and below it, its depth, its local contrast - is left over. With `particle_scale` the model of every
tilt image of particle $p$ is $a_p\, w^2 e_\tau P$ with one amplitude $a_p$ for all its tilts, so the score becomes

$$L = \sum_t \sum_k \frac{a_p\, \mathrm{Re}\left(\bar{x}\, e_\tau P\right) - \frac{1}{2} a_p^2 w^2 |P|^2}{\sigma^2(k)}$$

in the local and the global search, the noise and local-motion terms use the model $a_p w^2 e_\tau P$, and the
reconstruction adds $a_p$ times the image to the numerator and $a_p^2 w^2$ to the weight grid. After every search,
at each particle's best pose and against its own half's reference, the score's maximum over $a$ gives the least-squares
scale $\hat a_p = N_p / D_p$ with

$$N_p = \sum_t \sum_k \frac{\mathrm{Re}(\bar{x}\, e_\tau P)}{\sigma^2(k)}, \qquad D_p = \sum_t \sum_k \frac{w^2 |P|^2}{\sigma^2(k)}$$

over the alignment band, with variance $v_p = 1 / (2 D_p)$ ($L$ is half the log-likelihood). Each half set is treated
alone: the scales are divided by the half's median, and shrunk toward 1 by the normal-normal posterior mean
$1 + (\hat a_p - 1)\, \tau^2 / (\tau^2 + v_p)$, with $\tau^2$ the spread of the true scales (the robust variance of
the $\hat a_p$ less their median $v_p$, at least $0.02^2$). A particle with few or noisy tilts (large $v_p$) therefore
stays near 1. The result is clipped to 0.2 - 5, the range of the single-particle `particle_scale` ([[Refine3D: gold-standard 3D refinement|refine3d]]). The
first search uses 1; each later reconstruction and search uses the scales of the search before it.

With `particle_weight` fit, each particle's reconstruction weight $o_p$ follows from its fit $f_p$ (the normalised
correlation with its model at the best pose, the measure `drop_frac` ranks by): within its tilt series and half set,
$z_p = (f_p - \mathrm{median}) / (1.4826\, \mathrm{MAD})$ and

$$o_p = \frac{1}{1 + e^{-(z_p + 1) / s}}, \qquad s = \frac{1}{\ln 19}$$

so 0.5 one robust standard deviation below the median, 0.95 at the median and 0.05 two below; better fits are not
weighted up. The reconstruction adds $o_p a_p x$ and $o_p a_p^2 w^2$, the weighted least-squares map of the model, so
a particle that fits poorly counts less instead of being cut out as `drop_frac` does. Both are written to the poses
table (columns `particle_scale`, `particle_weight`), the summary (median, 5 - 95 % range, share clipped) and the
figure particle_scale.png (histogram, scale against fit and against the particle's mean defocus). A
**Subtomogram reconstruction** at these poses applies the scales and weights, so it remakes this job's map; a
refinement continued from these poses starts from them when `particle_scale` is on and does not use them when it is
off. Subtomogram 3D classification, modes of variation and the tilt fits do not apply them; their logs say so. With
`join_halves_a` the scales are fitted only in the shells finer than it, where each half set's reference is its own,
and helical segments that the polarity vote turns keep the scale and weight they had.

On the RELION 5 HIV-1 capsid tutorial at bin 1 (24,598 particles, C6, one refinement per setting from the same poses
and settings), measured in RELION's FSC mask after alignment onto RELION's map and against the deposited model 5L93
docked once into RELION's map:

| Setting | Resolution (Å) | Half-map FSC, 4.5 - 3.5 Å | Map-model FSC, 4.5 - 3.5 Å | Map-model FSC, 6 - 4 Å |
|---|---|---|---|---|
| off | 4.11 | 0.089 | 0.224 | 0.454 |
| `drop_frac` 0.2 | 4.05 | 0.123 | 0.255 | 0.487 |
| `particle_scale` | 3.87 | 0.224 | 0.342 | 0.576 |
| `particle_scale` + `particle_weight` fit | 3.81 | 0.244 | 0.350 | 0.583 |

The scales were bimodal in each of the five tilt series: a group with low fits near 0.8 and a group with high fits
near 2.2 (5th, 50th and 95th percentiles 0.62, 1.00 and 2.55; rank correlation with the fit 0.85). The weights added
little to the scales (mean weight 0.87). The scales cost about 23 % more time per refinement. Both settings remain
off by default until they are measured on a second data set.

### Pose marginalisation

The local search scores each particle at the $J$ rotations and $S$ origins of its grid (27 x 27 at `n_local` 1) and,
by default, keeps the best point. When the grid's step is about one standard error of a single particle's pose, the
best point is mostly the particle's own noise: every particle moves in every iteration, and the moves follow the noise
in the half map the particle itself is part of. With `marginalize` $K$ the score $L_{js}$ (half the log-likelihood,
priors included) is turned into a posterior over the grid,

$$p_{js} = \frac{e^{L_{js}}}{\sum_{j's'} e^{L_{j's'}}},$$

which is the full likelihood's posterior at temperature 2, as the single-particle `marginalize` ([[Refine3D: gold-standard 3D refinement|refine3d]]). The $K$
rotations of most mass $p_j = \sum_s p_{js}$ are kept, each with all $S$ origins, and the weights renormalised to 1.
The next reconstruction inserts every image of the particle at each kept rotation $j$ once, with its $S$ shifts
$\tau_s$ combined into one phase factor and the weight grid scaled by the rotation's mass:

$$\Delta\mathrm{num} = x \sum_s p_{js}\, e^{2\pi i k \cdot \tau_s}, \qquad \Delta\mathrm{den} = w^2 \sum_s p_{js},$$

the M step of the expectation-maximisation algorithm on that support (the weight grid does not depend on the shift).
The pose the next iteration searches about, and the one written (`marginal_pose`), is the posterior mean (the
rotation vectors and origins averaged over the whole grid) or the best grid point. With the mean, a particle counts as
moved for the step schedule when its mean moves more than half a step. The posterior's width per particle (rotation
in degrees, the root mean square over the three axes; origin in Å) and the kept share of the posterior are written to
the poses table (`pose_sd_deg`, `origin_sd_a`, `marginal_mass`) and their medians to the summary (`marginal`). Noise
spectrum, fit and particle scales are taken at the best grid point; local shifts are measured against the model at the
origin carried on. With `step_rule` heldout, or with `subpixel_rotation` and the mean carried on, the job refuses
`marginalize`; an iteration that `align_lo_a` holds has no posterior, and its reconstruction inserts the images at the
kept poses.

On 36 simulated particles with noise 25 times the signal, started at their true poses with a 2° step (the posterior's
standard deviation on the grid 1.5°): the hard search ends 6.7° from the truth (median, in each half set's frame),
the whole-grid posterior with its mean carried on 1.3°, with the best grid point carried on 5.3°, with a support of
4 rotations 4.0°. Only the whole grid with the mean both reconstructs from the posterior and keeps the pose at its
centre.

On real data it did not keep a good start. A tube set refined from another program's poses (8.94 Å, corrected masked
FSC 0.143 interpolated in a fixed mask; posterior standard deviation 0.5-0.7° and 1.0 Å at a 1° / 1.5 Å grid) ended at
9.31 Å with the whole grid and the mean against 9.38 Å with the best grid point alone: the mean halved the origins'
walk (median 3.3 against 7.4 Å) and shortened the rotations' (3.5 against 4.4°), but the poses still left the start.
The untempered posterior (`CELERIS_LL_FULL=1`: 9.29 Å) and a 0.25° start step (9.84 Å) did not keep it either. On HIV CA, where the
refinement from 8 Å still improves the poses, the mean moved them less than the hard search (median 0.38 against
0.57°) and lost (mean FSC 4.5-3.5 Å in RELION's mask 0.175 against 0.196), while the best grid point carried on gained
a little (0.204). The shrinkage of the mean towards the grid's centre is what keeps the phantom's poses and what holds
back HIV's; the setting stays off.

## A worked example

Figure 1 simulates the principle with 300 copies of a small protein (a map of bovine pancreatic trypsin inhibitor, 58
residues, at 1.5 Å voxels), each measured over -60° to +60° about its own tomogram's $y$ axis, at random orientations, with
white noise of three times the signal's standard deviation per voxel. In its own frame each particle lacks a double
wedge, a third of Fourier space (A and B). Turned into the reference frame, the 300 wedges point in 300 directions:
every frequency beyond the lowest was measured by 173 to 231 particles (right), and the average divided by that count per voxel
reproduces the model without the elongation that each particle alone shows (bottom). Divided by the plain particle
count instead, frequencies measured by fewer particles would be damped and the map anisotropic.

In TomoRefine3D the count per voxel is the weight grid $\sum w^2$, built from the inserted tilt images. Two numbers set
the search. For a 300 Å particle at a starting resolution of 20 Å (`res_start_a`), the first angular step is
20 / 300 rad = 3.8°; `n_local` 1 tries 27 rotations around the current pose and 27 origins on a grid of
max(0.5, 3.8 / 3) = 1.3 pixels. The step halves once fewer than 30 % of the particles move, down to `min_step_deg`
(0.5°).

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/tomo-sta-wedge.png"><img src="figures/tomo-sta-wedge.light.png" alt="Figure 1" width="100%"></picture>

*Figure 1.* Top: the measured Fourier components (white) in the $k_y$ = 0 section of two of 300 simulated subtomograms, each tilted from −60° to +60° about its own tomogram's y axis and turned into the reference frame, and the number of the 300 that measured each component. Bottom: x-z slabs (7.5 Å thick) of the model (bovine pancreatic trypsin inhibitor at 1.5 Å voxels, B-factor 60 Å²), of particle A with noise and its missing wedge, and of the average of all 300, each frequency divided by the number of particles that measured it plus 2 % of the mean count. Computed with `celeris.subvolumes.wedge_mask`.


## The algorithm

TomoReconstructParticle loads the stacks, inserts every image into its half's 2× padded volume, applies the symmetry
`sym` to the accumulators, solves, and reports the FSC in the mask (`mask`) with the FSC-weighted average.

TomoRefine3D:

1. **Load** the stacks (float16; on the GPU when they take less than a third of its free memory, else in host memory,
   or memory-mapped when larger than a quarter of the free host memory), sorted by half set; poses from the extraction
   or the earlier refinement; duplicates removed ([[Extract tilt stacks: particles as stacks of 2D images|tomoextract]]: of centres closer than `duplicate_distance_a`, only
   the best-fitting).
2. **Start**: a reference map scaled to the data by the least-squares scale $a$ of its projections against the images
   and low-passed to `res_start_a`, the same for both halves; without one, the half maps at the current poses. The
   reference's contrast follows the convention, not $a$: maps and the stacks of [[Extract tilt stacks: particles as stacks of 2D images|tomoextract]] (with `invert` on) have
   the matter white, so the reference is used as it is; `invert_reference` turns a reference with the matter dark. At
   the picks' poses $a$ cannot decide the sign: on the 24,447 sphere picks of the RELION 5 tutorial data (EMPIAR-10164)
   it was +2.4 standard errors at 1,000 particles and changed sign between runs at 300, and the inverted start converged
   to a map anti-correlated with EMD-4015. A scale three standard errors against the sign used is reported as a warning.
3. **Each iteration**:
   1. references from the half maps. With `ref_denmod` each half's alignment reference is density-modified once the
      resolution is finer than `ref_denmod_from_a` ([[DensityModify: half-map density modification|densitymodify]]); with `local_reg` it is weighted region by region
      by its own local signal-to-noise ratio ([[Local regularisation of refinement references|localreg]]). Both change only the alignment references: the
      reconstructions, their FSC and the reported resolution come from the images at the poses found. With `wiener`
      above 0 the half maps are solved with the previous FSC as the regulariser instead of a fixed 2 % of each shell's
      mean weight;
   2. for every particle a local grid: $(2n+1)$ in-plane times $(2n+1)^2$ out-of-plane rotations of the current step
      ($n$ = `n_local`), applied in the subtomogram frame, times a $3^3$ grid of origins; $L$ summed over the particle's
      tilts with the angle priors, the optional priors about the start (`sigma_angle_deg`, `sigma_origin_a`) and
      `max_offset_a`; the best kept (with `step_rule` heldout only when the other dose-rank half of the particle's
      tilts confirms it) and its origin, with `subpixel_rotation` also its rotation, refined by a parabola per axis
      (with `marginalize`, the posterior over the grid instead: [Pose marginalisation](#pose-marginalisation));
   3. the new noise power and each particle's fit (normalised correlation with its model);
   4. local motion from the middle iteration on; with `hold_centre`, each half set's mean centre moved back to its
      start; with `drop_frac`, the worst-fitting share of each series is left out of the next reconstruction (scored
      again every iteration, so particles can come back); with `particle_scale`, each particle's amplitude scale is
      fitted at its best pose; with `particle_weight` fit, each particle's weight in the next reconstruction is set
      from its fit (both under [Per-particle scales and weights](#per-particle-scales-and-weights));
   5. the halves reconstructed at the new poses, the solvent mask, the FSC, and the next alignment resolution, never
      closer than 2.2 pixels to Nyquist; with `max_res_a` 0 the working box first grows with the resolution (below).
4. **Global search** (`global_iters`, a first map from picks without orientations). Instead of step 3.2, every rotation
   $M_p \leftarrow M_p G$ with $G = R_z(\varphi) R_y(\theta) R_z(-\varphi) R_z(\omega)$ is tried: axis directions
   $(\theta, \varphi)$ on a Fibonacci cap within `global_cone_deg` of the current axis, spins $\omega$ over the whole
   circle (360° / n for Cn and Dn), both every `global_step_deg`; origins on a ball of radius `global_offset_a` that
   stays within that distance of the pick. For one rotation the score of all shifts of an image is one small inverse
   Fourier transform, evaluated only on the window of shifts the origins reach, so the cost is the projections, not the
   origins. Below `join_halves_a` both halves align against their average, so that the two halves settle on one hand
   and one frame. This is the exhaustive search of RELION's refinement (Scheres 2012b) in the subtomogram frame.
5. **Step schedule**: the first step is `res_start_a` / diameter radians, at least 1°, unless `step_start_deg` is given;
   once fewer than 30 % of the particles move it halves every iteration down to `min_step_deg`; at the finest step a
   pass with fewer than 15 % moving ends the run.
6. **Output**: half maps, the FSC-weighted map (sharpened with `sharpen`), masks, the FSC set, poses, refined picks
   ($X - M_s o$, for re-extraction) and per-image shifts. Of centres closer than `duplicate_distance_a` only the
   best-fitting particle goes on; the job warns when more than 2 % of the particles have one of the other half set
   within 0.15 diameters.

**Continuous rounds.** In a Live session of subtomogram averaging, the same refinement runs as rounds while the
extraction grows: round $k+1$ starts once the particles have grown by a set factor, from the best round's poses and each
half set's own half map. Rounds are compared by the FSC 0.143 crossing of their half maps in one fixed mask, and a round
worse than the best by more than 1 % does not become a start. At the end of the collection a final round refines every
particle from the user's reference and becomes the result.

### The working box

The images are cut at the extraction's pixel size, but a refinement at a coarse resolution uses only the inner part of
their Fourier transform: each iteration inserts frequencies up to its band of $1.3\,k_r + 6$ shells, with
$k_r = L / d$ the current resolution $d$ in shells of the box of $L$ Å. Every computation in 3D (the padded volumes, their
Fourier transforms, masks, FSC) costs as the cube of the working box $b$, and the Fourier grid's spacing $1/L$ does not
depend on $b$: a smaller box over the same field of view holds the same frequencies up to its own Nyquist $b/2$. With
`max_res_a` 0 the working box therefore follows the resolution. Before every reconstruction it is the smallest
FFT-friendly box (no prime factor above 7) with

$$\frac{b}{2} - 1 \geq 1.5\,(1.3\,k_r + 6),$$

about twice the resolution's frequency plus nine shells, at most the stacks' box; it grows as the resolution improves and
never shrinks. Inside its band each iteration is then the full box's: the same frequencies are inserted and searched,
and the origin grid, the 2.2-pixel floor of the alignment resolution and the local-shift window keep the stacks' pixel
size. The last reconstruction, whose FSC is reported and whose maps are written, is made on the stacks' box. A
measurement on the working box would depend on that box: the half maps of the stacks' box hold noise up to its Nyquist,
which the box's real-space edge spreads into every shell, so their unmasked FSC is lower, and the corrected masked FSC
takes its randomisation shells from the unmasked FSC. On a simulated set at 3 Å per pixel (crop 224) and the same poses,
the masked FSC of a 108-pixel box agreed with the stacks' box within 0.03 per shell, but the corrected FSC differed by
up to 0.3 at one shell. The summary's `working_box` lists the box of every reconstruction. A field of view of 481 Å (224
pixels of 2.149 Å) at 13.4 Å iterates at 162 px (2.97 Å per pixel) instead of 224. A `max_res_a` above 0 fixes the
working box for the whole run at Nyquist there, and the maps are written at that pixel size; `box_mode` full keeps the
stacks' box throughout, as jobs made before the automatic box do when they are run again.

### Helical symmetry

With `helical_rise_a` above 0 the map is a helix about its $z$ axis, $V(R_z(\phi)\, r + \Delta z\, e_z) = V(r)$, for the
twist $\phi$ and rise $\Delta z$ the user gives (never taken from the data). After each half map is solved, the screw
(and `helical_sym` about the axis) is imposed on it in real space over the central `helical_z_percentage` of the box, as
in helical [[Refine3D: gold-standard 3D refinement|refine3d]]. References are masked by a cylinder, the FSC by the cylinder with a cosine taper beyond the
central part.

A segment's pose is defined only up to the screw: with $a = M_p e_z$ the axis in the subtomogram frame,
$(M_p, o)$ and $(M_p R_z(k\phi), o - k \Delta z\, a)$ give the same projections for every integer $k$. After each
iteration $k = \mathrm{round}((o - o_0) \cdot a / \Delta z)$ is taken out, so origins stay within half a rise of where
they were extracted. `helical_search` refines each half's rise and twist by its own cylindrical autocorrelation over the
central part of the box ([[HelicalSearch: the helical symmetry of a map|helicalsearch]]). In the global iterations each segment is also scored with its axis reversed,
and each filament takes the direction its segments' summed scores favour (`helical_polarity`). Before the screw is first
imposed, the map's helical axis is placed by two tilts and two offsets that maximise the correlation with its own
screw-symmetrised copy (`helical_axis_fit`), applied to both half sets alike, with the poses moved so that the
projections stay the same.

Screw hypotheses at fixed poses (TomoReconstructParticle `helical_hypotheses`, `helical_scan_rise`,
`helical_scan_twist`) are compared by the cross-validated FSC in the helical mask,

$$\mathrm{FSC}_{cv} = \frac{\mathrm{FSC}(S h_1, h_2)\, \mathrm{FSC}(S h_2, h_1)}{\mathrm{FSC}(h_1, h_2)}$$

with $h_1, h_2$ the unsymmetrised half maps and $S$ the screw: the imposed half meets only the other half's independent
noise, so a wrong screw that merely smooths gains nothing. A screw $(k\Delta z, k\phi)$ is a subgroup of
$(\Delta z, \phi)$ and scores close to it; the job names such pairs rather than ranking them by a margin within the
noise.

## In the code

The per-image weight $w$: the CTF at the particle's depth, the scale and the dose weight.

<details><summary><code>celeris.tomo_refine_set.TomoSet.weights</code> · celeris/tomo_refine_set.py:284 · 21 lines</summary>

```python
    def weights(self, i0: int, i1: int, dev, b: int) -> torch.Tensor:
        """w = CTF x dose weight x scale (n, b, b//2+1) of images i0..i1: each image is w^2 x its projection. Each
        image with its own tilt series' optics (CTF and the dose weight's voltage). The CTF as the extraction's ctf
        mode put it in (tomo_extract.ctf_optics: fitted, flip = sign(CTF) x scale, none = 1)."""
        from .tomo_extract import ctf_optics, dose_weight
        fy, fx = freqs(b, dev)
        k = torch.sqrt(fy[:, None] ** 2 + fx[None, :] ** 2) / self.box_a
        has_b = getattr(self, "has_b", False)
        mode = getattr(self, "ctf_mode", "fitted")
        ol = [ctf_optics(o, mode) for o in (getattr(self, "optics_list", None) or [self.optics])]
        if len(ol) == 1:
            c = ctf_2d(self.ctfp[i0:i1].to(dev), ol[0], fy, fx, self.box_a, bfactor=has_b)
            return c * dose_weight(k, self.dose[i0:i1].to(dev), ol[0].voltage_kv)
        og = self.img_optics[i0:i1]
        out = torch.empty((i1 - i0, b, b // 2 + 1), device=dev)
        for g, o in enumerate(ol):
            j = torch.nonzero(og == g).squeeze(1)                    # (host tensor: no GPU sync)
            if len(j):
                c = ctf_2d(self.ctfp[i0:i1][j].to(dev), o, fy, fx, self.box_a, bfactor=has_b)
                out[j.to(dev)] = c * dose_weight(k, self.dose[i0:i1][j].to(dev), o.voltage_kv)
        return out
```

</details>

[celeris/tomo_refine_set.py lines 284-304 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_refine_set.py#L284-L304)

The model shift of each image from the particle's origin and its own local shift:

<details><summary><code>celeris.tomo_refine_set.TomoSet.shifts</code> · celeris/tomo_refine_set.py:312 · 5 lines</summary>

```python
    def shifts(self, i0: int, i1: int, dev, off: torch.Tensor | None = None) -> torch.Tensor:
        """Model shifts t = -[A_t Ms o]_xy + the image's own shift (local motion) (n, 2) Å of images i0..i1."""
        p = self.pid[i0:i1]
        o = (self.off if off is None else off)[p]
        return (-(self.At[i0:i1] @ (self.Ms[p] @ o[:, :, None]))[:, :2, 0] + self.ishift[i0:i1]).to(dev)
```

</details>

[celeris/tomo_refine_set.py lines 312-316 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_refine_set.py#L312-L316)

The reconstruction: images shifted back and inserted with weight $w^2$ into their half's volume.

<details><summary><code>celeris.tomo_refine_set.backproject</code> · celeris/tomo_refine_set.py:649 · 53 lines</summary>

```python
def backproject(S: TomoSet, vols, b: int, kmax: float, dev, sym_ops=None, Mp=None, off=None, use=None, scale=None,
                weight=None, support=None):
    """Insert every image of the particles into its half's Volume (vols[0], vols[1]): num += x shifted back by its
    model shift at C = A_t Ms Mp, den += w^2. use: (n,) bool, the particles to insert (None: all). sym_ops: inserted
    at every operator too (pad 1); at pad 2 the caller symmetrises the accumulators instead. scale (n,): each
    particle's amplitude a (its model a w^2 P: particle_scales), weight (n,): its reconstruction weight o
    (particle_weights) - num += o a x, den += o a^2 w^2, the weighted least-squares map of that model (None: 1).
    support (refine marginalize): dict(D (n, K, 3, 3), dO (n, S, 3) Å, w (n, K, S)) - each particle's images
    inserted at K rotations D_k Mp, each with its S origins o + dO_s weighted by w_ks (sum 1 per particle): for
    rotation k one insertion of x times the w-weighted sum of the S shifts' phase ramps, den w^2 sum_s w_ks (the
    M-step of the pose posterior on the support; the den does not depend on the shift)."""
    fy, fx = freqs(b, dev)
    ph = TWO_PI / S.box_a
    step = _image_batch(S, b)
    wimg = None if use is None else torch.as_tensor(use, dtype=torch.bool)[S.pid]
    fa = fd = None
    if scale is not None or weight is not None:
        a_ = torch.ones(S.n) if scale is None else torch.as_tensor(scale, dtype=torch.float32).cpu()
        o_ = torch.ones(S.n) if weight is None else torch.as_tensor(weight, dtype=torch.float32).cpu()
        fa, fd = a_ * o_, a_ * a_ * o_
    if support is not None:
        step = max(1, step // 2)                 # (the summed phase ramps: one more image-sized array per image)
    for h in (0, 1):
        vols[h]._acc()
        p0, p1 = S.half_range(h)
        i0, i1 = int(S.start[p0]), int(S.start[p1])
        for a in range(i0, i1, step):
            e = min(i1, a + step)
            sel = None if wimg is None else torch.nonzero(wimg[a:e]).squeeze(1).to(dev)
            if sel is not None and not len(sel):
                continue
            x = S.spectra(a, e, dev, b)
            w = S.weights(a, e, dev, b)
            t = S.shifts(a, e, dev, off)
            x = x * torch.exp(1j * ph * (fx[None, None, :] * t[:, 0, None, None] + fy[None, :, None] * t[:, 1, None, None]))
            if support is not None:
                _insert_support(S, vols[h], x, w, a, e, dev, b, kmax, ph, fx, fy, sym_ops, Mp, support, sel, fa, fd)
                del x, w
                continue
            C = S.composite(a, e, dev, Mp)
            if fa is not None:                   # (scales / weights: an image's weights its particle's)
                pi_ = S.pid[a:e]
                x = x * fa[pi_].to(dev)[:, None, None]
                w = w * w * fd[pi_].to(dev)[:, None, None]
                if sel is not None:
                    x, w, C = x[sel], w[sel], C[sel]
                vols[h].insert(x, w, C, kmax=kmax, ops=sym_ops)
                del x, w, C
                continue
            if sel is not None:
                x, w, C = x[sel], w[sel], C[sel]
            vols[h].insert(x, w * w, C, kmax=kmax, ops=sym_ops)
            del x, w, C
```

</details>

[celeris/tomo_refine_set.py lines 649-701 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_refine_set.py#L649-L701)

The refinement: the local grid `Rc` (in-plane `dpsi` times out-of-plane `Rl`) and origins `sg`; the score
`cross - 0.5 * pw` gathered over each particle's tilts by `index_add_`; `tilt_log_prior`; the parabola; the noise update;
and the step schedule at the end of the loop.

<details><summary><code>celeris.tomo_refine_run.refine</code> · celeris/tomo_refine_run.py:32 · 996 lines</summary>

```python
def refine(S: TomoSet, start, sym: str = "C1", n_iter: int = 10, res_start: float = 20.0, step_start: float = 0.0,
           step_min: float = 0.5, n_local: int = 1, diameter_a: float = 0.0, b: int | None = None,
           solvent_mask="auto", solvent_from_a: float = 15.0, sigma_tilt: float = 0.0, max_offset_a: float = 0.0,
           pad: int = 2, grid_correct: bool = True, subpixel: bool = True, drop_frac: float = 0.0,
           local_radius_a: float = 0.0, local_window: int = 3, global_iters: int = 0, global_step: float = 7.5,
           global_cone: float = 30.0, global_offset_a: float = 0.0, join_halves_a: float = 0.0, ref_prior=None,
           local_reg: dict | None = None, wiener: float = 0.0, sigma_psi: float = 0.0, psi_flip: bool = True,
           local_motion: str = "neighbours", local_hyper=None, reference_sign: int = 1, helical=None, dev=None,
           log=print, sigma_rot: float = 0.0, absorb_within_limit: bool = True, box_auto: bool = False,
           hold_centre: bool = False, hold_from_start: bool | None = None, particle_scale: bool = False,
           particle_weight: str = "off", marginalize: int = 0, marginal_pose: str = "mean",
           step_rule: str = "moved", heldout_from_a: float = 0.0, sigma_angle: float = 0.0, sigma_origin_a: float = 0.0,
           align_lo_a: float = 0.0, subpixel_rotation: bool = False, start_in_data_units: bool = False) -> dict:
    """Gold-standard local refinement of the particles' poses (S.Mp, S.off, updated in place).

    start: "reconstruct" (the half maps at the current poses), a real map (b^3 tensor, scaled to the data and
    low-passed to res_start for both halves; reference_sign -1: inverted - start_scale) or a pair of half maps. Each iteration: references from the half maps
    (FSC-weighted, low-passed to 1.15 x the current resolution + 3 shells, masked), every particle's pose searched on
    a local grid (in-plane and out-of-plane rotations of the step about the current one in the subtomogram frame, x
    a 3 x 3 x 3 grid of origins) with all its tilts' log-likelihoods summed; then the halves are reconstructed at the
    new poses and the FSC sets the next resolution. The step halves once < 30 % of the particles move and every
    iteration after that, down to step_min; at step_min a pass with < 15 % moved ends it.
    sigma_tilt (deg, > 0): Gaussian prior on the particle tilt about its tilt prior (RELION --sigma_tilt; surface
    normals). sigma_psi (deg, > 0): the same on psi about its psi prior (RELION --sigma_psi; filament picks: with tilt
    90 the map's z axis kept along the traced filament), psi_flip: about psi + 180 too (polarity not known).
    sigma_rot (deg, > 0): the same on the turn about the map's z axis since each particle's pose at the start of the
    run (rot_change: measured on the move, so also at tilt 0 / 180 where Euler rot is undefined; modulo the symmetry's
    in-plane copies; an axis turned over counts as the farthest turn, 180): helical sub-particles keep their element.
    Not with a helical refinement (its axial moves change rot by the twist; turned off there).
    max_offset_a (> 0): origins at most this far from their start (Å), in the search, after its sub-pixel step and
    when local motion's rigid part moves into the origins (absorb_local_shifts). drop_frac: the worst-fitting share of each tilt
    series' particles (normalised correlation at the best pose) is left out of the next reconstructions
    (re-scored every iteration, so particles can come back); refine.last_used holds the final choice.
    local_radius_a > 0 (local motion, RELION's per-particle frame alignment in its simplest form): in the second half of
    the iterations every tilt image also gets a 2D shift of its own (S.ishift): the peak (within +- local_window px)
    of the cross-correlations with their models of the images of the same tilt, same half set, whose particles lie
    within local_radius_a in that tilt (Gaussian weights, sigma radius / 2) - a shift field that is smooth over each
    tilt, from many particles, where one particle's tilt image alone is too noisy.
    local_motion "bayesian" (local_radius_a > 0 turns it on): instead, Bayesian polishing's prior
    (bayesmotion.solve_tilts, local_hyper a bayesmotion.Hyper): one 3D trajectory per particle over its series' tilts in
    dose order, neighbours' velocities alike (GP over the 3D positions, per series and half set), an acceleration prior;
    fitted to the images' shift log-likelihoods (the window of +- local_window px about their current shift; the score
    doubled to the full log-likelihood, as tilt_log_prior's units), each iteration's shifts a correction on the last.
    global_iters > 0 (a start without poses: sphere or blob picks, RELION's Refine3D from Reconstruct particle at
    healpix order 2): the first global_iters iterations search exhaustively (_global_best) - every in-plane angle about
    the map's z axis (360 / n for Cn / Dn), axis directions within global_cone of the current one, every global_step
    degrees, and origins on a ball of radius global_offset_a (0: two steps of a quarter of the alignment band) about
    the current origin, kept within that radius of the starting one (a ball about the current origin alone let the
    five searches of the HIV de novo walk particles across the surface by 116 Å at the 90th percentile, RELION's 74 Å;
    the final map then read 3.76 instead of 3.65 Å in RELION's mask) - then the local
    search goes on from step_start. join_halves_a > 0: both halves' references share the average of the two half maps
    at resolutions coarser than this (RELION --low_resol_join_halves): from a featureless start the
    halves otherwise settle on different in-plane phases or origins of the same lattice and never agree.
    ref_prior: refine_particles' hook on the alignment references only (denmod.reference_prior: "RefineX", TomoRefine3D
    ref_denmod) - called with each half's solved map, the current mask (solvent, else the sphere), the FSC and the
    resolution; its maps (and per-shell weights) replace that half's reference. The reconstructions, their FSC and the
    reported resolution are the images' as always. local_reg (localreg.local_regularise's keyword arguments, below
    solvent_from_a): each half's reference regularised region by region from that half's own map (refine_particles'
    local_reg; with ref_prior, the modified map regularised with the raw half's statistics). wiener > 0: the half maps
    solved with the previous iteration's FSC as the Wiener / MAP regulariser (abinitio._regularise_solve(fsc=), RELION's
    tau2 with this fudge factor) instead of a fixed 2 %, the references and the final map then not FSC-weighted again.
    helical (a helical.HelicalRefine; sym stays C1, the point group about the axis is helical.sym): the screw imposed on
    each half map after every solve and on the start (helical_impose: before the FSC and the references; rise / twist
    refined per half with helical.search), references masked by a cylinder over the whole box and the FSC (and the
    final map) by that cylinder times a taper beyond the central z_percentage (helical.helical_masks: the solvent mask
    of this run), origins wrapped along the axis into +-rise / 2 with the equivalent rotation after every search
    (helical_wrap), the global search's in-plane range 360 / n of helical.sym; with helical.vote the global search
    scores both polarities of every segment and each filament's segments take the polarity their summed scores favour
    (helical_polarity); helical.lock_iters > 0: the first iterations both halves are joined after the reconstruction
    and aligned at helical.lock_res_a (a featureless start). No local regularisation.
    box_auto (TomoRefine3D max_res_a 0): the working box follows the resolution - b (default auto_box(res_start)) is
    the first one, and before each reconstruction it grows to auto_box of the current alignment resolution (never
    shrinks, at most the stacks' box), so every iteration's band lies well inside its Nyquist and the search and
    reconstructions are the full box's within it; the last reconstruction (the FSC reported, the maps returned) is
    made on the stacks' box, so the measurement is the one a run on the stacks' box makes at those poses. The origin
    grid, the alignment limit's floor (2.2 pixels) and the local-shift window keep the stacks' pixel size.
    history[i]["box"]: the box of that iteration's search, "rec_box": of the reconstruction after it.
    hold_centre: each half set's mean particle centre in the map frame (tomo_gauge.CentreHold, along the axes the
    symmetry leaves free) moved back to its start after every search, so the map stays in place; hold_from_start:
    from the start (None: for a reconstruction or own half maps), else once the poses settle (a map from elsewhere,
    which the particles register to first). The mean is over the next reconstruction's particles (drop_frac) and,
    when S.hold_anchor is set (a Live round: the particles with the best round's poses, _with_poses), over those
    only - new particles register without moving the map; every particle and the origin limit's centres move with
    it. Without the hold the drift is measured (history "centre", out "centre_hold"); not in helical refinements.
    particle_scale: an amplitude a_p per particle, shared by its tilts (the model of its tilt image a_p w^2 P): every
    search scores a_p cross - a_p^2 w^2 |P|^2 / 2 (the global one too), the models of the noise and local-motion
    terms are a_p w^2 P, each reconstruction inserts a_p x with weight a_p^2 w^2; after every search a_p is fitted at
    the best poses by least squares over the particle's tilts in the alignment band against its own half's reference
    (particle_scales: per half set, median 1, shrunk toward 1 by its variance, clipped to SCALE_RANGE; with
    join_halves_a only in the shells finer than it), used from the next reconstruction on. The first search and
    reconstruction use the poses job's scales (S.pscale: TomoSet.load) when it has them, else 1. Helical segments the
    polarity vote turns keep their scale and weight (their fit was at the other pose). particle_weight "fit": every
    reconstruction after a search weights each particle by particle_weights of that search's fit (a soft drop_frac;
    with drop_frac too, on the used ones), the first by the poses job's weights when it has them. Off (False /
    "off"): the arithmetic as before these settings, the poses job's scales / weights not used (logged). history[i]["scale"] / ["weight"]: their
    statistics; out particle_scale / particle_weight ((n,) host or None) and particle_scale_info / _weight_info.
    marginalize K > 0 (local iterations; not helical): pose marginalisation. The posterior over each particle's
    local grid (local_posterior: softmax of its score summed over all its tilt images, priors included, at the
    score's own temperature - T = 2 against the full likelihood, abinitio.posterior_scale, as Refine3D's marginalize)
    is kept on the K rotations of most mass, each with all 27 origins, renormalised; the next reconstruction inserts
    every particle's images at that support (backproject support), the FSC and half sets as before. The pose carried
    on and written (marginal_pose): "mean" - the posterior mean (rotation vector and origin averaged over the whole
    grid; no sub-pixel parabola), "map" - the best grid point as without marginalisation; with "mean" a particle
    counts as moved for the step rule when its mean moves more than half a step (rotation) or half the origin step.
    The support is stored relative to the pose carried on (rotations D_k with D_k Mp, origin offsets from the origin),
    so the centre hold and local motion's absorption move it with the pose. Noise spectrum, fit and particle scales
    stay at the best grid point; local shifts are measured against the model at the origin carried on (the
    absorption then moves the shifts' common part into that origin). history[i]["marginal"]: medians of the posterior width (rotation deg,
    origin Å), the support's mass and effective number of grid points; out pose_sd_deg / origin_sd_a /
    marginal_mass ((n,) of the last local search) and out marginal (the settings and those medians). With the local
    search controls: an iteration align_lo_a holds (poses kept) has no posterior - its reconstruction inserts at the
    kept poses; the start priors enter the posterior as the other priors; refused with step_rule heldout (a
    confirmed single move against a posterior) and, with marginal_pose mean, with subpixel_rotation (the mean is
    already between grid points); with marginal_pose map, subpixel_rotation refines the carried rotation.
    Local search controls (all off by default: the search as before them):
    step_rule "heldout": each particle's tilt images are split in two by dose rank (heldout_split: even / odd ranks),
    the best grid point is found on each set alone and scored on the other, and a particle moves (grid step and
    sub-pixel step) only when the summed held-out gain (heldout_gain) is positive - otherwise it keeps its pose; the
    step halves when < 30 % of the particles move so, and at step_min a pass with < 15 % ends it ("moved": the share
    of particles whose best point is off the grid centre decides, every best point taken). heldout_from_a > 0: the
    held-out gain is scored only on the alignment band's shells finer than this (Å); the search itself uses the whole
    band (while that band ends coarser than heldout_from_a, the gain is scored on the whole band, logged); a particle
    with images in one set only keeps its pose. sigma_angle (deg) / sigma_origin_a (Å) > 0: Gaussian priors on each
    particle's rotation (the angle of the turn) and origin (the distance) away from its pose at the start of the run,
    in refine()'s score units (-(d / sigma)^2 / 4, as tilt_log_prior); local iterations only, not in helical
    refinements, refused with global_iters. align_lo_a > 0: the local search's band starts at this resolution (Å; a
    high-pass of the alignment band - the search, the fit, the particle scales' fit and local motion's
    cross-correlations use that band; the noise model is updated on its shells and the coarser ones keep their
    values, noise_update; the references and FSC as before); while the band ends coarser than it, the poses are kept,
    the step stays and local motion waits. subpixel_rotation: the best rotation refined between grid points by a parabola through
    the three scores along each of the grid's axes (in-plane, and the two out-of-plane tilts), where the best point
    is inside the grid along that axis, as subpixel does for origins.
    start_in_data_units: a map start made from these stacks (tomo_denovo's chosen start) is used at scale 1, not
    scaled by scale_to_data at the current poses (picks' poses say nothing about its scale).
    Returns dict(maps (b^3 FSC-weighted average, unmasked), halves (h1, h2) real, fsc, res, mask, history, fit,
    A_start (n, 3, 3), b (the last working box), helical (the run's symmetry per half, polarity and wrap counts per
    iteration), centre_hold (CentreHold.record))."""
    dev = dev or gpu.default()
    box_a = S.box_a
    b = int(b or (S.auto_box(res_start) if box_auto else S.c))
    apix = box_a / b
    apix_s = box_a / S.c if box_auto else apix    # the search's pixel (origin step, 2.2-pixel floor, shift window)
    mask_src = None                               # a given mask as given (box_auto: resampled to each working box)
    diam = diameter_a or 0.8 * box_a
    ops = ab.symmetry_ops(sym).to(dev)
    sym_after = len(ops) > 1 and pad >= 2
    sphere = sphere_for(S, b, diam, dev, edge_apix=apix_s)
    hel = helical
    hel_ref_mask = None
    hel_rec = None
    if hel is not None:
        from . import helical as hx
        if len(ops) > 1:
            raise ValueError("helical refinement: sym stays C1 - the point group about the helical axis is the "
                             f"helical symmetry's ({hel.sym})")
        hel_ref_mask, solvent_mask = hx.helical_masks(b, apix, hel.outer_a, hel.inner_a, hel.z_percentage, dev)
        if local_reg is not None:
            log("[tomo helical] no local regularisation in a helical refinement")
            local_reg = None
        if ref_prior is not None:      # (its prior is fitted in the solvent mask: here the z-tapered FSC mask, not
            log("[tomo helical] no density-modified references in a helical refinement")    # measured on helices)
            ref_prior = None
        if sigma_rot > 0:              # (its axial moves change rot by the twist: a rot prior would fight them)
            log("[tomo helical] no rot prior in a helical refinement")
            sigma_rot = 0.0
        if sigma_angle > 0 or sigma_origin_a > 0:     # (the axial wrap moves poses by whole subunits: as sigma_rot)
            log("[tomo helical] no pose priors about the start in a helical refinement")
            sigma_angle = sigma_origin_a = 0.0
        if hel.lock_iters and hel.lock_iters > max(0, n_iter - 2):
            # a run ending while the halves are joined has one map twice: no FSC
            lk = max(0, n_iter - 2)
            w = (f"helical_lock_iters {hel.lock_iters} with n_iter {n_iter}: the halves are joined for {lk} "
                 f"iteration{'' if lk == 1 else 's'} only, so that at least two run apart before the end")
            hel.warnings = list(getattr(hel, "warnings", []) or []) + [w]
            log(f"[tomo helical] warning: {w}")
            hel.lock_iters = lk
        hel_rec = dict(iterations=[])
        log(f"[tomo helical] rise {hel.rise_a:.4f} Å, twist {hel.twist_deg:.4f}°, {hel.sym} about the axis, outer "
            f"diameter {2 * (hel.outer_a or 0.45 * box_a):.0f} Å, z {hel.z_percentage:g} of the box"
            + (f", rise / twist refined per half within {hel.bounds()[0][0]:.3f} - {hel.bounds()[0][1]:.3f} Å, "
               f"{hel.bounds()[1][0]:.2f} - {hel.bounds()[1][1]:.2f}°" if hel.search else "")
            + (f"; the halves joined for the first {hel.lock_iters} iterations at {hel.lock_res_a:g} Å"
               if hel.lock_iters else ""))
    if box_auto and n_iter < 1 and b != S.c:
        raise ValueError("an automatic working box needs an iteration: with n_iter 0 the only reconstruction is the "
                         "last one, made on the stacks' box (working_box gives it)")
    if box_auto and hel is None and isinstance(solvent_mask, torch.Tensor):
        if solvent_mask.shape[-1] != S.c:
            raise ValueError(f"a given mask with the automatic working box: on the stacks' box ({S.c}), not "
                             f"{solvent_mask.shape[-1]}")
        mask_src = solvent_mask
        solvent_mask = _regrid_mask(mask_src.to(dev).float(), b)
    Mp_ref = S.Mp.clone()
    fy, fx = freqs(b, dev)
    kr = torch.sqrt(fy[:, None] ** 2 + fx[None, :] ** 2)
    ph = TWO_PI / box_a
    n = S.n
    off0 = S.off.clone()
    rot0 = S.Mp.clone() if sigma_rot > 0 else None        # the rot prior's centres: the start poses (rot_change)
    if step_rule not in ("moved", "heldout"):
        raise ValueError(f"step_rule {step_rule!r}: moved or heldout")
    if heldout_from_a > 0 and step_rule != "heldout":
        raise ValueError("heldout_from_a: the held-out gain's band, used with step_rule heldout only")
    if (sigma_angle > 0 or sigma_origin_a > 0) and global_iters > 0:
        raise ValueError("sigma_angle / sigma_origin_a: priors about the start pose, which a global search replaces")
    if subpixel_rotation and n_local < 1:
        raise ValueError("subpixel_rotation: needs a rotation grid (n_local >= 1)")
    pose0 = S.Mp.clone() if sigma_angle > 0 else None     # the angle prior's centres: the start poses
    iset = heldout_split(S) if step_rule == "heldout" else None     # (m,) bool: each particle's even dose ranks
    A_start = S.Ms @ S.Mp     # the whole pose, as the report's A: template picks hold their rotation in Ms (Mp = I),
    #                           so Mp alone read every TM pose as a move from the identity (EMPIAR-11983: median 130 deg)
    t0 = time.time()
    vols = [ab.Volume(b, dev, pad=pad, grid_correct=grid_correct) for _ in (0, 1)]
    res = float(res_start)
    fsc = None
    cur_mask = None
    sigma2 = _noise_start(S, b, dev)
    contrast = {}
    if particle_weight not in ("off", "fit", "", None, False):
        raise ValueError(f"particle_weight {particle_weight!r}: off or fit")
    use_w = particle_weight == "fit"
    # the poses job's scales / weights (TomoSet.load) start these when on (else 1: the first search and
    # reconstruction); off, they are not used, and the log says so
    s0_, w0_ = getattr(S, "pscale", None), getattr(S, "pweight", None)
    pscale = (s0_.clone().float() if s0_ is not None else torch.ones(n)) if particle_scale else None
    pweight = w0_.clone().float() if use_w and w0_ is not None else None
    if s0_ is not None:
        log(f"[tomo 3d] per-particle scales of {S.scales_of}: " + (
            f"the start (median {float(s0_.median()):.3f}, 5 - 95 % {float(s0_.quantile(0.05)):.2f} - "
            f"{float(s0_.quantile(0.95)):.2f})" if particle_scale else "not used (particle_scale off): every particle 1"))
    if w0_ is not None:
        log(f"[tomo 3d] per-particle weights of {S.scales_of}: " + (
            f"the start (mean {float(w0_.mean()):.3f})" if use_w else "not used (particle_weight off)"))
    rsw = {k_: v_ for k_, v_ in (("scale", pscale), ("weight", pweight)) if v_ is not None}
    scale_info = weight_info = None
    marg = int(marginalize or 0)
    if marg < 0:
        raise ValueError(f"marginalize {marg}: 0 (off) or the number of rotations kept")
    if marginal_pose not in ("mean", "map"):
        raise ValueError(f"marginal_pose {marginal_pose!r}: mean or map")
    if marg and hel is not None:
        log("[tomo helical] no pose marginalisation in a helical refinement (its axial wrap moves the poses)")
        marg = 0
    if marg and step_rule == "heldout":
        raise ValueError("marginalize with step_rule heldout: the held-out rule confirms one move, the posterior "
                         "replaces the move - use one of them")
    if marg and marginal_pose == "mean" and subpixel_rotation:
        raise ValueError("subpixel_rotation with marginalize and marginal_pose mean: the posterior mean is already "
                         "between grid points")
    tf_m = ab.posterior_scale()
    support = None                        # (marginalize: the last local search's pose support, backproject's)
    marg_out = marg_rec = None            # (the last posterior's per-particle widths and their medians)
    if isinstance(start, str):
        if start != "reconstruct":
            raise ValueError("start: 'reconstruct', a map or two half maps")
        vols = reconstruct_halves(S, b, sym, res_start, pad, dev=dev, grid_correct=grid_correct, **rsw)
        if hel is not None and getattr(hel, "axis_fit", False):
            # the axis of the map at these poses (a C1 refinement's map need not have it on z), per half - on the
            # joined map while the halves are joined - then the poses moved and the halves made again at them
            ms = [0.5 * (vols[0].real() + vols[1].real())] if hel.lock_iters else [v.real() for v in vols]
            com, rec, ws = place_axis(ms, hel, apix, max(res_start, 3 * apix), log=log)
            del ms
            _note_axis(hel, rec, ws, log)
            if com is not None:                         # one move for both halves, then both made again
                apply_axis(S, com)
                vols = reconstruct_halves(S, b, sym, res_start, pad, dev=dev, grid_correct=grid_correct, **rsw)
        if hel is not None:
            helical_impose(vols, hel, apix, search=False, log=log)
            if hel.lock_iters:                                   # one start for both halves
                mft = 0.5 * (vols[0].ft + vols[1].ft)
                vols[0].ft, vols[1].ft = mft, mft.clone()
    else:
        maps0 = list(start) if isinstance(start, (list, tuple)) else [start, start]
        st = {}
        if start_in_data_units:         # (reconstructions from these stacks: already the data's scale)
            a = 1.0
            contrast.update(scale=a, z=None, sign=1)
        else:
            a, contrast["warning"] = start_scale(scale_to_data(S, maps0[0], b, max(res_start, 2.5 * apix), dev,
                                                               sigma2, stats=st), st.get("z", 0.0), reference_sign, log)
            contrast.update(scale=a, z=round(float(st.get("z", 0.0)), 2), sign=-1 if reference_sign < 0 else 1)
            log(f"[tomo 3d] reference scaled by {a:.3g} to the data")
        if hel is not None and getattr(hel, "axis_fit", False):
            # the start map's axis (each half map's, a pair; one map: both halves), the map and the poses moved with it
            one = maps0[0] is maps0[1]
            ms = [maps0[0].to(dev).float()] if one else [m_.to(dev).float() for m_ in maps0]
            com, rec, ws = place_axis(ms, hel, apix, max(res_start, 3 * apix), log=log)
            _note_axis(hel, rec, ws, log)
            if com is not None:                         # one move for both halves (maps and poses)
                apply_axis(S, com)
                maps0 = [hx.moved_map(m_.to(dev).float(), com["R"].to(dev), (com["c_a"] / apix).to(dev))
                         for m_ in maps0]
            del ms
        for h in (0, 1):
            m_ = maps0[h].to(dev).float() * a
            if hel is not None:                                  # the start is screw-symmetric too
                m_ = hx.symmetrize_helical(m_, apix, *hel.halves_sym[h], hel.sym, hel.z_percentage,
                                           dihedral_axis="find" if hel.sym.upper().startswith("D") else None)
            vols[h].set_real(m_)
            del m_
            ab.lowpass(vols[h], res_start, box_a)
    if hel is not None and (getattr(hel, "axis_record", None) or {}).get("applied"):
        # the moved poses: local limits, the axial wrap and the report's pose changes about them (the frame move itself
        # is in the summary's helical.axis)
        Mp_ref, off0 = S.Mp.clone(), S.off.clone()
        A_start = S.Ms @ S.Mp
    step = step_start or (global_step / 2 if global_iters > 0 else max(1.0, math.degrees(res_start / diam)))
    # the translation gauge (tomo_gauge): each half's mean centre held where it starts - a start made from these
    # poses (a reconstruction, own half maps) at once, a map from elsewhere once the poses have settled at their
    # step (its registration: from the first, coarse searches of a few particles each half registered by a different
    # part of a 9 Å offset, and holding there froze the halves 4 Å apart, band FSC 0.77 vs 0.86 unheld); measured only
    # without hold_centre; helical refinements: the screw and the axial wrap hold it
    hold = None if hel is not None else CentreHold(S, ops.cpu(), on=hold_centre,
                                                   anchor=getattr(S, "hold_anchor", None))
    hold_when_settled = not isinstance(start, (str, list, tuple)) if hold_from_start is None else not hold_from_start
    if hold is not None:
        hold.since = "settled" if hold_when_settled else "start"
    history = []
    fit = torch.zeros(n)
    settled = converged = False
    kmax_used = b / 2 - 1
    k_band = b / 2 - 1                  # the iterations' band (the returned map's weights stop there)
    full_final = FINAL_TO_NYQUIST and not wiener
    res_fsc = res
    used = None
    lr_first = True
    for it in range(n_iter + 1):
        if it > 0:
            # ---- reconstruct the halves at the poses found, FSC, resolution
            b_need = (S.c if it == n_iter or converged else S.auto_box(res)) if box_auto else b
            if b_need > b:                          # a larger working box: every per-box array made again
                b_old = b
                b = b_need
                apix = box_a / b
                fy, fx = freqs(b, dev)
                kr = torch.sqrt(fy[:, None] ** 2 + fx[None, :] ** 2)
                sphere = sphere_for(S, b, diam, dev, edge_apix=apix_s)
                if hel is not None:
                    hel_ref_mask, solvent_mask = hx.helical_masks(b, apix, hel.outer_a, hel.inner_a, hel.z_percentage,
                                                                  dev)
                elif mask_src is not None:
                    solvent_mask = _regrid_mask(mask_src.to(dev).float(), b)
                # the noise per shell: the old box's shells as they are, the new ones the band edge's value - what a
                # run on the stacks' box holds there after its noise update (sigma2[~ok] = the last measured shell)
                keep = min(len(sigma2), b_old // 2 + 1)
                s2n = torch.full((max(_n_shells(b, dev), keep),), float(sigma2[keep - 1]), device=sigma2.device,
                                 dtype=sigma2.dtype)
                s2n[:keep] = sigma2[:keep]
                sigma2 = s2n
                log(f"[tomo 3d] it {it}: working box {b_old} -> {b} px ({apix:.3f} Å/px, Nyquist {2 * apix:.2f} Å)"
                    + (" - the last reconstruction, on the stacks' box" if b == S.c and (it == n_iter or converged)
                       else ""))
            k_band = min(b / 2 - 1, 1.3 * box_a / res + 6)
            last = full_final and (it == n_iter or converged)        # the last reconstruction: every shell (data, noise)
            kmax_used = b / 2 - 1 if last else k_band
            vols = [ab.Volume(b, dev, pad=pad, grid_correct=grid_correct, spectrum=False) for _ in (0, 1)]
            backproject(S, vols, b, kmax_used, dev, sym_ops=None if sym_after or len(ops) < 2 else ops, use=used,
                        support=support,
                        **({"scale": pscale, "weight": pweight} if pscale is not None or pweight is not None else {}))
            support = None                      # (inserted: the search builds the next one)
            for v in vols:
                if sym_after:
                    v.symmetrize(ops)
                ab._regularise_solve(v, 0.02, fsc=fsc if wiener > 0 else None, tau2_fudge=wiener or 1.0)
                v.free_acc()
            joined = hel is not None and bool(hel.lock_iters) and it <= hel.lock_iters
            if hel is not None:          # before the masks and the FSC: the halves compared as symmetric maps
                go_ = hel.search and (not hel.search_below_a or res_fsc < hel.search_below_a) and not last
                #     (no symmetry search on the last pass's maps, noisy to Nyquist: the symmetry the iterations refined)
                helical_impose(vols, hel, apix, search=go_, joined=joined, final=it == n_iter or converged, log=log)
                history[-1].setdefault("helical", {})["halves_sym"] = [[round(float(r_), 5), round(float(w_), 5)]
                                                                       for r_, w_ in hel.halves_sym]
                if go_ and getattr(hel, "last_scores", None):     # (score at the start of the window and at its best)
                    history[-1]["helical"]["search"] = hel.last_scores
            h1, h2 = vols[0].real(), vols[1].real()
            cur_mask = None
            if isinstance(solvent_mask, torch.Tensor):
                cur_mask = solvent_mask.to(dev).float()
            elif solvent_mask == "auto" and res < solvent_from_a:
                from .masking import auto_mask
                try:
                    cur_mask = auto_mask((h1 + h2).mul_(0.5).mul_(sphere), apix, res_a=res, k_sigma=5.0,
                                         halves=((h1 - h2).mul_(0.5), None), diameter_a=diam)
                except Exception as e:                           # noqa: BLE001 - the sphere this time
                    log(f"[tomo 3d] no solvent mask this iteration ({e})")
            fsc = half_fsc(h1, h2, sphere, cur_mask, kmax_used)
            del h1, h2
            res_fsc = ab.resolution_from_fsc(fsc, box_a, rule="first_below")     # (alignment control)
            res = max(res_fsc, 2.2 * apix_s)                   # the next alignment's limit: never at Nyquist
            # the FSC is measured only to the insertion band's last shell (kmax_used): a curve still above 0.143 there
            # reads that limit, not a measured resolution (bin-1 refinements from a bin-2 map read 6.17 Å from any
            # start until the step fell): logged as "<=" the last shell measured, history res_at_limit
            fc = fsc.detach().float().cpu().numpy()
            low = np.flatnonzero(~(fc[1:int(kmax_used) + 1] >= 0.143))     # (below 0.143, or NaN: no value)
            at_limit = not len(low) or bool(np.isnan(fc[1 + low[0]]))
            lim_a = box_a / max(int(kmax_used) if not len(low) else int(low[0]), 1)    # (the last shell measured)
            history[-1]["res"] = [round(res_fsc, 3)]
            if at_limit:
                history[-1]["res_at_limit"] = True
            history[-1]["rec_box"] = int(b)
            if joined:
                # a start without features: halves searched on their own settle in different (rot, z) frames of the
                # lattice (HelicalRefine.lock_iters); both align to their mean at lock_res_a
                log(f"[tomo helical] lock {it}/{hel.lock_iters}: FSC of the halves {res_fsc:.1f} Å; both align to "
                    f"their mean at {hel.lock_res_a:g} Å")
                mft = 0.5 * (vols[0].ft + vols[1].ft)
                vols[0].ft, vols[1].ft = mft, mft.clone()
                fsc, res = None, float(hel.lock_res_a)
                hel.lock_record.update(iters=int(hel.lock_iters), declared_res_a=float(hel.lock_res_a),
                                       final_joined=bool(it == n_iter or converged))
            history[-1]["seconds"] = round(since(t0), 1)
            ab._live("refine", it, n_iter, [vols], [res_fsc], apix, fsc=[fsc], box_a=box_a)
            log(f"[tomo 3d] it {it}: resolution {f'<= {lim_a:.2f}' if at_limit else f'{res_fsc:.2f}'} Å "
                f"({'solvent mask, corrected' if cur_mask is not None else 'sphere'}"
                f"{'; the FSC is above 0.143 to the last shell measured: the measurement limit' if at_limit else ''})"
                f" ({since(t0):.1f} s)")
        if it == n_iter or converged:
            break
        # ---- references
        k_al = min(b / 2 - 1, 1.15 * box_a / res + 3)
        if it < global_iters:      # an angular step of global_step moves the particle's edge by r x step: finer is wasted
            k_al = min(k_al, box_a / max(diam / 2 * math.radians(global_step), 2.2 * apix_s))
        refs = []
        lr_rec = None
        # RefineX (ref_prior) / local regularisation: on the alignment references only, never on the reconstructions
        use_lr = local_reg is not None and fsc is not None and res < solvent_from_a
        hr = pri = None
        msk = sphere if cur_mask is None else cur_mask
        if fsc is not None and (ref_prior is not None or use_lr):
            hr = [v.real() for v in vols]
            if ref_prior is not None:
                pri = ab._apply_ref_prior(ref_prior, hr, it, dict(mask=msk, fsc=fsc, res=res, apix=apix, box_a=box_a,
                                                                  k_al=k_al, stage="half"))
                if not pri[2] and all(w_ is None for w_ in pri[1]):
                    pri = None
        if use_lr:
            from . import localreg as lreg
            lro = dict(local_reg)
            own = lro.pop("stats", "raw") == "modified"
            for k_ in ("mask_floor", "noise_region"):    # (refine_particles' experimental options)
                lro.pop(k_, None)
            var_ = None
            if grid_correct:            # a gridding-corrected reconstruction: its noise is scaled by 1 / K(x)
                k1_ = vols[0]._kernel()
                var_ = 1.0 / (k1_[:, None, None] * k1_[None, :, None] * k1_[None, None, :]) ** 2
            infos = [{}, {}]
        for h, v in enumerate(vols):
            w_ = fsc
            if pri is not None and pri[1][h] is not None:
                w_ = torch.as_tensor(pri[1][h], dtype=torch.float32, device=dev)
            if use_lr:
                x_ = hr[h] if pri is None else pri[0][h]
                mod_ = own and pri is not None and pri[1][h] is not None
                f_ = lreg.local_regularise(x_, apix, res, h=None if mod_ else hr[h], mask=cur_mask,
                                           fsc=w_ if mod_ else fsc, weights=None if mod_ or pri is None else pri[1][h],
                                           k_top=min(b / 2, 1.25 * k_al), diameter_a=diam, var_map=var_,
                                           info=infos[h], **lro)
                r = ab.Volume(b, dev, pad=pad, grid_correct=grid_correct, spectrum=False)
                r.set_real(f_ * msk)
                del f_
            else:
                r = ab.Volume(b, dev, pad=pad, ft=v.ft.clone(), pre=v.pre, grid_correct=grid_correct)
                if pri is not None and pri[0][h] is not hr[h]:
                    r.set_real(pri[0][h])
                if w_ is not None and not wiener:
                    r.filter_shells(torch.sqrt((2 * w_ / (1 + w_)).clamp(0, 1).nan_to_num(0)))
            ab.lowpass(r, box_a / k_al, box_a)
            refs.append(r)
        if use_lr:
            lr_it = lreg.stats(infos, msk, res)
            lr_rec = {k_: lr_it[k_] for k_ in ("p05_a", "median_a", "p95_a", "at_global_pct", "coarse_pct", "halves_r")}
            if lr_first or it == n_iter - 1:
                lr_first = False
                log(f"[tomo 3d] local regularisation: local resolution in the mask {lr_it['p05_a']:.1f} / "
                    f"{lr_it['median_a']:.1f} / {lr_it['p95_a']:.1f} A (5 / 50 / 95 %), {lr_it['at_global_pct']:.0f}% "
                    f"at the global resolution or finer, halves agree r = {lr_it['halves_r']:.2f}")
            del infos, var_
        del hr, pri
        if join_halves_a > 0 and len(refs) == 2:   # the halves' average below join_halves_a in both references
            kj = box_a / join_halves_a
            lo = (torch.arange(b, device=dev, dtype=torch.float32) < kj).float()
            avg = ab.Volume(b, dev, pad=pad, ft=0.5 * (refs[0].ft + refs[1].ft), pre=refs[0].pre, grid_correct=grid_correct)
            avg.filter_shells(lo)
            for r in refs:
                r.filter_shells(1 - lo)
                r.ft += avg.ft
            del avg
        for r in refs:                  # (helical: a cylinder over the whole box - the symmetrised map runs through it)
            ab._real_space_constraints(r, hel_ref_mask if hel is not None else sphere if cur_mask is None else cur_mask,
                                       positive=False, center=False)
        if it == 0 and not isinstance(start, str):
            vols = None                                        # the starting reference: only the references needed
        # ---- local search
        k_lo = box_a / align_lo_a if align_lo_a > 0 and it >= global_iters else 1.0    # (high-pass: local only)
        band = (kr >= max(1.0, k_lo)) & (kr <= k_al)
        hp_hold = not bool(band.any())      # align_lo_a: a band that ends coarser than it - the poses are kept this
        if hp_hold:                         # iteration (scored on the whole band for the noise model and the map)
            band = (kr >= 1) & (kr <= k_al)
            log(f"[tomo 3d] it {it + 1}: the alignment band ends at {box_a / k_al:.1f} Å, coarser than align_lo_a "
                f"{align_lo_a:g} Å: poses kept")
        bix = torch.nonzero(band.reshape(-1)).squeeze(1)
        fxb = fx[None, :].expand(b, b // 2 + 1)[band]
        fyb = fy[:, None].expand(b, b // 2 + 1)[band]
        shb = torch.round(kr[band]).long()
        isig = 1.0 / sigma2[shb.clamp(max=len(sigma2) - 1)]
        isig = isig * ab.half_plane_weight(fx, band)
        F = len(fxb)
        Rl = ab.local_rotations(step, n_local)
        dpsi = torch.arange(-n_local, n_local + 1, dtype=torch.float32) * step
        Rc = (ab.rotz(dpsi)[:, None] @ Rl[None]).reshape(-1, 3, 3).to(dev)        # (J, 3, 3)
        J = len(Rc)
        jc = J // 2                                                               # the identity
        ds = apix_s * max(0.5, step / 3)                                          # origin step (Å)
        g1 = torch.tensor([-1.0, 0.0, 1.0], device=dev) * ds
        sg = torch.stack(torch.meshgrid(g1, g1, g1, indexing="ij"), -1).reshape(-1, 3)   # (S, 3) x, y, z offsets
        Sn = len(sg)
        sc = Sn // 2
        mk = 0 if it < global_iters or hp_hold else min(marg, J)    # (marginalize: the support's rotations; none
        #                                                                   while align_lo_a holds the poses)
        if mk:
            rv_ = rotvec_deg(Rc)
            sup = dict(D=torch.zeros((n, mk, 3, 3)), dO=torch.zeros((n, Sn, 3)), w=torch.zeros((n, mk, Sn)))
            m_sd = torch.zeros((n, 2))
            m_mass = torch.zeros(n)
            m_ess = torch.zeros(n)
        rp = torch.zeros(len(sigma2), device=dev)
        rc = torch.zeros(len(sigma2), device=dev)
        if pscale is not None:              # the scale fit's sums at the best poses (particle_scales)
            sc_num, sc_den = torch.zeros(n, dtype=torch.float64), torch.zeros(n, dtype=torch.float64)
            isig_sc = isig
            if join_halves_a > 0 and len(refs) == 2:   # (both references hold the halves' average below
                isig_sc = isig * (shb >= box_a / join_halves_a).float()   # join_halves_a: fitted above it only)
        moved = 0
        d_ang = torch.zeros(n)
        d_off = torch.zeros(n)
        Mp_new, off_new = S.Mp.clone(), S.off.clone()
        glob = it < global_iters
        ho_band = None                      # step_rule heldout: the shells its gain is scored on (None: the band)
        if iset is not None and heldout_from_a > 0:
            ho_band = (shb >= box_a / heldout_from_a).float()
            if not bool(ho_band.any()):
                ho_band = None              # (an alignment band coarser than heldout_from_a: the whole band)
                log(f"[tomo 3d] it {it + 1}: the alignment band ends at {box_a / k_al:.1f} Å, coarser than "
                    f"heldout_from_a {heldout_from_a:g} Å: moves confirmed on the whole band")
        ho_gain = ho_moved = 0.0            # (this pass's summed held-out gain; particles moved by it)
        ho_n = 0
        do_local = local_radius_a > 0 and it + 1 > n_iter // 2 and not glob and not hp_hold
        bayes_local = do_local and local_motion == "bayesian"
        if glob:                 # the exhaustive search's candidates: rotations, origin grid, correlation grid
            isig_full = 1.0 / sigma2[shb.clamp(max=len(sigma2) - 1)]
            hw = ab.half_plane_weight(fx, band)
            Gm = global_rotations(global_step, global_cone, spin_range(hel.sym if hel is not None else sym)).to(dev)
            n_pol = 0
            if hel is not None and hel.vote:     # both polarities of every segment's axis: Mp @ Rx(180) @ G too
                n_pol = len(Gm)
                Gm = torch.cat([Gm, torch.diag(torch.tensor([1.0, -1.0, -1.0], device=dev)) @ Gm])
                pol_groups = dict(ll=torch.full((2, n), -float("inf")), Mp=torch.zeros(2, n, 3, 3),
                                  o=torch.zeros(2, n, 3))
            ds_g = max(apix_s, box_a / k_al / 4, global_offset_a / 4)             # origin step: a quarter of the band
            n_g = max(1, int(math.ceil((global_offset_a or 2 * ds_g) / ds_g - 1e-6)))   # (<= 4 steps: <= 257 origins)
            g1 = torch.arange(-n_g, n_g + 1, dtype=torch.float32, device=dev) * ds_g
            og = torch.stack(torch.meshgrid(g1, g1, g1, indexing="ij"), -1).reshape(-1, 3)
            og = og[og.norm(dim=1) <= n_g * ds_g + 1e-3]                          # a ball of origins
            og = og[torch.argsort(og.norm(dim=1))]                                # the current origin first
            bp = int(min(256, 2 * math.ceil(2 * k_al + 2)))                       # correlation grid: 2x the band
            bp += bp % 2
            # the origins' window on the correlation grid (_shift_window: |[A_t Ms o]_xy| <= |o|), for the batch size
            r_px = float(og.norm(dim=1).max()) / (box_a / bp) + 2
            nwin = 2 * int(math.ceil(r_px)) + 2
            K_ = int(math.floor(k_al))
            wsz = dict(R=2 * K_ + 1, C=K_ + 1, nw=nwin) if GLOBAL_WINDOW and 2 * nwin <= bp else None
            per_img = min(len(Gm), GLOBAL_BATCH_ROTATIONS) * (F * 8 * 2 + _grid_bytes(bp, wsz)
                                                             + len(og) * 4 * 6)   # (_global_best chunks the rotations)
            log(f"[tomo 3d] it {it + 1}: global search, {len(Gm):,} rotations (cone {global_cone:g}°, step "
                f"{global_step:g}°, in-plane {spin_range(hel.sym if hel is not None else sym):g}°"
                f"{', both polarities' if n_pol else ''}) x {len(og)} origins ({ds_g:.1f} Å apart, within "
                f"{n_g * ds_g:.0f} Å)")
        W_ = int(local_window) if apix_s == apix else max(1, int(round(local_window * apix_s / apix)))   # (same Å)
        ccw = torch.zeros((S.m, 2 * W_ + 1, 2 * W_ + 1)) if do_local else None
        imgs_per = max(1.0, S.m / max(n, 1))
        if not glob:
            per_img = F * 8 * (3 * J + 3 * Sn + 4)
        free = gpu_free(dev) if gpu.is_gpu(dev) else 4e9
        bt_img = int(max(64 if not glob else 1, min(20000, 0.3 * free / per_img)))
        bt = max(1, int(bt_img / imgs_per))
        steps = None
        if glob:                 # minutes per pass: its progress on the job page and in the log
            from .progress import Steps
            steps = Steps(n, f"global search {it + 1}/{global_iters}", log=log, tag="[tomo 3d]", what="particle")
        for h in (0, 1):
            p0h, p1h = S.half_range(h)
            for p0 in range(p0h, p1h, bt):
                p1 = min(p1h, p0 + bt)
                nb = p1 - p0
                i0, i1 = int(S.start[p0]), int(S.start[p1])
                lp = (S.pid[i0:i1] - p0).to(dev)
                if steps is not None:
                    steps(p0)
                if glob:                # exhaustive: every in-plane angle, directions in the cone, the origin grid
                    grp_ = {} if n_pol else None
                    gx_ = {} if pscale is not None else None
                    Mb, o_new, mv, mdl, x, w = _global_best(S, refs[h], p0, p1, dev, b, band, bix, fxb, fyb, isig_full,
                                                            hw, Gm, og, bp, sigma_tilt, ph, off0=off0[p0:p1],
                                                            limit_a=global_limit_a(n_g * ds_g, max_offset_a),
                                                            sigma_psi=sigma_psi,
                                                            psi_flip=psi_flip, split=n_pol, groups=grp_,
                                                            sigma_rot=sigma_rot,
                                                            rot0=None if rot0 is None else rot0[p0:p1], rot_ops=ops,
                                                            **({"scales": pscale[p0:p1], "extra": gx_}
                                                               if gx_ is not None else {}))
                    if gx_ is not None:
                        mdl0 = gx_["mdl0"]
                    if grp_:
                        for k_ in ("ll", "Mp", "o"):
                            pol_groups[k_][:, p0:p1] = grp_[k_].cpu()
                    del grp_
                    Mp_new[p0:p1] = Mb.cpu()
                    off_new[p0:p1] = o_new.cpu()
                    moved += int(mv.sum())
                    del Mb, mv
                else:
                    x = S.spectra(i0, i1, dev, b).flatten(1)[:, bix]                  # (m, F)
                    w = S.weights(i0, i1, dev, b).flatten(1)[:, bix]
                    w2i = w * w * isig
                    Ms_b = S.Ms[p0:p1].to(dev)
                    B = Ms_b[:, None] @ Rc[None] @ S.Mp[p0:p1].to(dev)[:, None]           # (nb, J, 3, 3)
                    At = S.At[i0:i1].to(dev)
                    C = At[:, None] @ B[lp]                                           # (m, J, 3, 3)
                    P = refs[h].project(C.reshape(-1, 3, 3), band).reshape(i1 - i0, J, F)
                    del C
                    t = S.shifts(i0, i1, dev)
                    e = torch.exp(-1j * ph * (fxb[None] * t[:, 0, None] + fyb[None] * t[:, 1, None]))     # (m, F)
                    D = -(At @ Ms_b[lp])[:, :2, :]                                     # (m, 2, 3): origin -> image shift
                    d = D @ sg.T                                                      # (m, 2, S)
                    E = torch.exp(-1j * ph * (fxb[None, :, None] * d[:, 0, None, :] + fyb[None, :, None] * d[:, 1, None, :]))
                    Q = (x.conj() * e * isig)[:, :, None] * E                         # (m, F, S)
                    cross = torch.matmul(P, Q).real                                   # (m, J, S)
                    del Q
                    pw = (torch.view_as_real(P).pow(2).sum(-1) @ w2i[:, :, None])[..., 0]   # (m, J)
                    if pscale is not None:      # (particle_scale: the model a_p w^2 P of each of its images)
                        ai_ = pscale[p0:p1].to(dev)[lp]
                        term = cross * ai_[:, None, None] - 0.5 * (ai_ * ai_)[:, None, None] * pw[..., None]
                    else:
                        term = cross - 0.5 * pw[..., None]
                    del cross
                    ll = torch.zeros((nb, J, Sn), device=dev).index_add_(0, lp, term)
                    if iset is not None:        # step_rule heldout: the two image sets' scores apart
                        saf = iset[i0:i1].to(dev).float()[:, None, None]
                        nA_ = torch.zeros(nb, device=dev).index_add_(0, lp, saf[:, 0, 0])
                        both_ = (nA_ > 0) & (nA_ < torch.bincount(lp, minlength=nb))
                        llA = torch.zeros((nb, J, Sn), device=dev).index_add_(0, lp, term * saf)
                        llB = ll - llA
                        if ho_band is not None:     # (the held-out score on the finer shells only)
                            Qh = (x.conj() * e * isig * ho_band)[:, :, None] * E
                            th = torch.matmul(P, Qh).real
                            del Qh
                            pwh = (torch.view_as_real(P).pow(2).sum(-1) @ (w2i * ho_band)[:, :, None])[..., 0]
                            th = (th * ai_[:, None, None] - 0.5 * (ai_ * ai_)[:, None, None] * pwh[..., None]
                                  if pscale is not None else th - 0.5 * pwh[..., None])
                            scA = torch.zeros((nb, J, Sn), device=dev).index_add_(0, lp, th * saf)
                            scB = torch.zeros((nb, J, Sn), device=dev).index_add_(0, lp, th) - scA
                            del th, pwh
                        else:
                            scA, scB = llA, llB
                        del saf
                    del term, pw
                    pri_ = []                   # the priors on every grid point, added to ll one by one in this
                    if sigma_tilt > 0:          # order (the sums as without the held-out rule's copy, pri)
                        tp_ = S.tilt_prior[p0:p1].to(dev)
                        dt = _tilt_deg(Rc[None] @ S.Mp[p0:p1].to(dev)[:, None]) - tp_[:, None]
                        pri_.append(tilt_log_prior(dt, sigma_tilt).nan_to_num(0)[..., None])
                    if sigma_psi > 0:
                        pp_ = S.psi_prior[p0:p1].to(dev)
                        dp = _psi_deg(Rc[None] @ S.Mp[p0:p1].to(dev)[:, None]) - pp_[:, None]
                        pri_.append(psi_log_prior(dp, sigma_psi, psi_flip).nan_to_num(0)[..., None])
                    if rot0 is not None:
                        dr = rot_change(rot0[p0:p1].to(dev)[:, None], Rc[None] @ S.Mp[p0:p1].to(dev)[:, None], ops)
                        pri_.append(rot_log_prior(dr, sigma_rot).nan_to_num(0)[..., None])
                    if pose0 is not None:       # sigma_angle: the turn from the run's start pose
                        da = pose_angle_deg(pose0[p0:p1].to(dev)[:, None], Rc[None] @ S.Mp[p0:p1].to(dev)[:, None])
                        pri_.append(start_log_prior(da, sigma_angle)[..., None])
                    if sigma_origin_a > 0:      # ... and the origin's distance from its start
                        do_ = (S.off[p0:p1].to(dev)[:, None] + sg[None] - off0[p0:p1].to(dev)[:, None]).norm(dim=-1)
                        pri_.append(start_log_prior(do_, sigma_origin_a)[:, None, :])
                    out_ = None
                    if max_offset_a > 0:
                        o = S.off[p0:p1].to(dev)[:, None] + sg[None] - off0[p0:p1].to(dev)[:, None]
                        out_ = (o.norm(dim=-1) > max_offset_a + 1e-3)[:, None, :]
                    pri = torch.zeros((nb, J, Sn), device=dev) if iset is not None else None
                    for t_ in pri_:
                        ll = ll + t_
                        if pri is not None:
                            pri = pri + t_
                    if out_ is not None:
                        ll = ll.masked_fill(out_, -float("inf"))
                        if pri is not None:
                            pri = pri.masked_fill(out_, -float("inf"))
                    del pri_, out_
                    best = ll.reshape(nb, -1).argmax(1)
                    bj, bs = best // Sn, best % Sn
                    ar = torch.arange(nb, device=dev)
                    keep_ = None
                    if hp_hold:                 # (align_lo_a: no band to search this iteration)
                        bj, bs = torch.full_like(bj, jc), torch.full_like(bs, sc)
                        keep_ = torch.ones(nb, dtype=torch.bool, device=dev)
                    elif iset is not None:      # a move only where the held-out images confirm it
                        g_ = heldout_gain((llA + pri).reshape(nb, -1), (llB + pri).reshape(nb, -1),
                                          scA.reshape(nb, -1), scB.reshape(nb, -1), jc * Sn + sc, both_)
                        ok_ = g_ > 0
                        keep_ = ~ok_
                        bj = torch.where(ok_, bj, torch.full_like(bj, jc))
                        bs = torch.where(ok_, bs, torch.full_like(bs, sc))
                        ho_gain += float(g_.clamp_min(0).sum())
                        ho_n += nb
                        del llA, llB, scA, scB, g_, ok_, both_
                    del pri
                    o_old = S.off[p0:p1].to(dev)
                    Rrel = Rc[bj]
                    o_new = o_old + sg[bs]
                    post = local_posterior(ll, rv_, sg, mk, tf_m) if mk else None
                    if subpixel_rotation:       # parabola along each rotation axis of the grid (psi, x, y) at the best
                        nl_ = 2 * n_local + 1
                        lr_ = ll[ar, :, bs].reshape(nb, nl_, nl_, nl_)               # (psi, x tilt, y tilt)
                        ip_, ix_, iy_ = bj // (nl_ * nl_), (bj // nl_) % nl_, bj % nl_
                        fr = []
                        for ax, ic in ((0, ip_), (1, ix_), (2, iy_)):
                            icl = ic.clamp(1, nl_ - 2)
                            def at_(k):
                                ii = [ip_, ix_, iy_]
                                ii[ax] = k
                                return lr_[ar, ii[0], ii[1], ii[2]]
                            l0, l1, l2 = at_(icl - 1), at_(icl), at_(icl + 1)
                            curv = l0 - 2 * l1 + l2
                            f_ = (0.5 * (l0 - l2) / curv.clamp(max=-1e-9)).clamp(-0.5, 0.5)
                            okp = (ic == icl) & (curv < 0) & torch.isfinite(f_)
                            if keep_ is not None:
                                okp = okp & ~keep_
                            fr.append(torch.where(okp, f_, torch.zeros_like(f_)) * step)
                        # the grid point's rotation Rz(psi) Rx(ax) Ry(ay) with the fractions added to its angles
                        g_ang = (torch.stack([ip_, ix_, iy_], 1).float() - n_local) * step
                        Rf = (ab.rotz((g_ang[:, 0] + fr[0]).cpu())
                              @ _rx_ry((g_ang[:, 1] + fr[1]).cpu(), (g_ang[:, 2] + fr[2]).cpu())).to(dev)
                        Rrel = Rf                   # (marginal_pose map: the support is stored relative to it)
                    if post is not None and marginal_pose == "mean":     # the posterior mean, rotation and origin
                        Rrel = exp_rotvec_deg(post["mean_rot"])
                        o_new = o_old + post["mean_off"]
                    elif subpixel:            # parabola through the 3 log-likelihoods along each axis, where the centre is best
                        lg = ll[ar, bj].reshape(nb, 3, 3, 3)                          # (x, y, z) offsets of sg
                        ix, iy, iz = bs // 9, (bs // 3) % 3, bs % 3
                        for ax, ic in ((0, ix), (1, iy), (2, iz)):
                            if ax == 0:
                                line = lg[ar, :, iy, iz]
                            elif ax == 1:
                                line = lg[ar, ix, :, iz]
                            else:
                                line = lg[ar, ix, iy, :]
                            l0, l1, l2 = line[:, 0], line[:, 1], line[:, 2]
                            curv = l0 - 2 * l1 + l2
                            f_ = (0.5 * (l0 - l2) / curv.clamp(max=-1e-9)).clamp(-0.5, 0.5)
                            okp = (ic == 1) & (curv < 0) & torch.isfinite(f_)
                            if keep_ is not None:   # (a particle the held-out images keep stays exactly)
                                okp = okp & ~keep_
                            o_new[:, ax] += torch.where(okp, f_, torch.zeros_like(f_)) * ds
                    if max_offset_a > 0:    # (the sub-pixel step may not carry it past the limit)
                        o_new = limit_origins(o_new, off0[p0:p1].to(dev), max_offset_a)
                    Mp_new[p0:p1] = (Rrel @ S.Mp[p0:p1].to(dev)).cpu()
                    off_new[p0:p1] = o_new.cpu()
                    if post is not None:    # the support, relative to the pose carried on (D_k Mp, o + dO_s)
                        sup["D"][p0:p1] = (Rc[post["j"]] @ Rrel.transpose(-1, -2)[:, None]).cpu()
                        sup["dO"][p0:p1] = (sg[None] - (o_new - o_old)[:, None]).cpu()
                        sup["w"][p0:p1] = post["w"].cpu()
                        m_sd[p0:p1] = torch.stack([post["sd_rot"], post["sd_off"]], 1).cpu()
                        m_mass[p0:p1], m_ess[p0:p1] = post["mass"].cpu(), post["ess"].cpu()
                    e_c = None
                    if post is not None and marginal_pose == "mean":      # moved: more than half a step
                        tr_ = Rrel.diagonal(dim1=-2, dim2=-1).sum(-1)
                        a_ = torch.rad2deg(torch.arccos(((tr_ - 1) / 2).clamp(-1, 1)))
                        moved += int(((a_ > 0.5 * step) | ((o_new - o_old).norm(dim=-1) > 0.5 * ds)).sum())
                        if do_local:    # local shifts against the model at the origin carried on, not the best point's
                            d_c = (D @ (o_new - o_old - sg[bs])[lp][:, :, None])[:, :, 0]         # (m, 2) Å
                            e_c = torch.exp(-1j * ph * (fxb[None] * d_c[:, 0, None] + fyb[None] * d_c[:, 1, None]))
                    else:
                        moved += int(((bj != jc) | (bs != sc)).sum())
                    del post
                    # residual power at the best pose (noise model) and fit (normalised correlation)
                    ai = torch.arange(i1 - i0, device=dev)
                    mdl0 = P[ai, bj[lp]] * e * E[ai, :, bs[lp]]
                    mdl = w * w * mdl0
                    if pscale is not None:
                        mdl = mdl * ai_[:, None]
                r2 = (x - mdl).abs() ** 2
                rp.index_add_(0, shb, r2.sum(0))
                rc.index_add_(0, shb, (w * w).sum(0))
                cc = torch.zeros(nb, device=dev).index_add_(0, lp, (x.conj() * mdl).real.sum(1))
                xx = torch.zeros(nb, device=dev).index_add_(0, lp, (x.abs() ** 2).sum(1))
                mm = torch.zeros(nb, device=dev).index_add_(0, lp, (mdl.abs() ** 2).sum(1))
                fit[p0:p1] = (cc / (xx.sqrt() * mm.sqrt()).clamp_min(1e-30)).cpu()
                if pscale is not None:          # the scale fit at the best pose, against this half's reference
                    sc_num[p0:p1] = torch.zeros(nb, device=dev).index_add_(
                        0, lp, (x.conj() * mdl0 * isig_sc).real.sum(1)).cpu().double()
                    sc_den[p0:p1] = torch.zeros(nb, device=dev).index_add_(
                        0, lp, (mdl0.abs() ** 2 * (w * w * isig_sc)).sum(1)).cpu().double()
                if do_local:            # each image's cross-correlation with its model near zero shift
                    for c0 in range(0, i1 - i0, 1024):
                        c1 = min(i1 - i0, c0 + 1024)
                        g_ = torch.zeros((c1 - c0, b * (b // 2 + 1)), dtype=torch.complex64, device=dev)
                        if bayes_local:
                            # the shift's log-likelihood: Re conj(P e) x / sigma2 summed over the half plane (isig holds
                            # the kx = 0 column's half weight) is HALF of it (tilt_log_prior); irfft2 'forward' sums
                            # the Hermitian full plane, i.e. twice: the full log-likelihood, the prior's units
                            g_[:, bix] = mdl0[c0:c1].conj() * x[c0:c1] * isig
                            if pscale is not None:     # (a_p Re conj(P e) x)
                                g_[:, bix] *= ai_[c0:c1, None]
                            if e_c is not None:
                                g_[:, bix] *= e_c[c0:c1].conj()
                            cmap = torch.fft.irfft2(g_.reshape(c1 - c0, b, b // 2 + 1), s=(b, b), norm="forward")
                        else:
                            g_[:, bix] = mdl[c0:c1].conj() * x[c0:c1] * isig
                            if e_c is not None:
                                g_[:, bix] *= e_c[c0:c1].conj()
                            cmap = torch.fft.irfft2(g_.reshape(c1 - c0, b, b // 2 + 1), s=(b, b))
                        idx_ = torch.arange(-W_, W_ + 1, device=dev) % b
                        ccw[i0 + c0:i0 + c1] = cmap[:, idx_][:, :, idx_].cpu()
                        del g_, cmap
                if not glob:
                    del P, E, e, w2i, ll
                del x, w, mdl, r2
                mdl0 = e_c = None
        mrec = None
        if mk:                                 # the next reconstruction's pose support
            support = sup
            pose_sd_, origin_sd_ = m_sd[:, 0].clone(), m_sd[:, 1].clone()
            mrec = dict(rot_sd_deg=round(float(m_sd[:, 0].median()), 3), origin_sd_a=round(float(m_sd[:, 1].median()), 3),
                        mass=round(float(m_mass.median()), 4), ess=round(float(m_ess.median()), 2))
            marg_out = dict(pose_sd_deg=pose_sd_, origin_sd_a=origin_sd_, marginal_mass=m_mass.clone())
            marg_rec = mrec
            del sup, m_sd, m_ess
        elif glob:
            support = None                     # (a global search's poses are hard)
        hinfo = None
        turned_ = None
        if hel is not None:
            hinfo = {}
            if glob and n_pol:                 # each filament's segments vote on its polarity
                Mp_pre = Mp_new
                Mp_new, off_new, pinfo = helical_polarity(S, pol_groups, Mp_ref)
                # (segments turned to their filament's polarity: their scale fit and fit were at the other pose)
                turned_ = (Mp_new - Mp_pre).abs().flatten(1).amax(1) > 1e-6
                del Mp_pre
                hinfo["polarity"] = pinfo
                log(f"[tomo helical] polarity: {pinfo['reversed_filaments']} of {pinfo['filaments']} filaments "
                    f"against their traced direction; {pinfo['turned']} segments turned to their filament's")
                del pol_groups
        Q_ = S.Mp.transpose(1, 2) @ Mp_new
        d_ang = torch.rad2deg(torch.arccos(((Q_.diagonal(dim1=-2, dim2=-1).sum(-1) - 1) / 2).clamp(-1, 1)))
        d_off = (off_new - S.off).norm(dim=-1)
        S.Mp, S.off = Mp_new, off_new
        if do_local:
            if bayes_local:
                new = tilt_motion(S, ccw, W_ * apix, local_hyper, dev)
                dsh = new - S.ishift
                S.ishift = new
            else:
                dsh = local_shifts(S, ccw, local_radius_a, apix)
                S.ishift += dsh
            moved_u = absorb_local_shifts(S, off0, max_offset_a) if (absorb_within_limit or max_offset_a <= 0) \
                else torch.zeros(1)          # (a job made before absorb_within_limit: skipped under a limit, as then)
            if not (absorb_within_limit or max_offset_a <= 0):
                S.absorb_limited = 0
            mag = S.ishift.norm(dim=1)
            log(f"[tomo 3d] local shifts (radius {local_radius_a:g} Å): change median {float(dsh.norm(dim=1).median()):.2f} Å, "
                f"total median {float(mag.median()):.2f} Å, 90 % {float(mag.quantile(0.9)):.2f} Å; into the origins "
                f"median {float(moved_u.median()):.2f} Å"
                + (f" ({S.absorb_limited:,} cut at max_offset_a {max_offset_a:g} Å)" if S.absorb_limited else ""))
            del ccw
        if hel is not None:                    # origins along the axis into +-rise / 2 of their start
            S.Mp, S.off, k_w = helical_wrap(S.Mp, S.off, off0, S.half, hel.halves_sym)
            hinfo["wrapped"] = int((k_w != 0).sum())
        if drop_frac > 0:                     # the worst fits of each series out of the next reconstruction
            used = np.ones(n, bool)
            fn = fit.numpy()
            for t_ in np.unique(S.ts):
                k_ = np.flatnonzero(S.ts == t_)
                used[k_[fn[k_] < np.quantile(fn[k_], drop_frac)]] = False
        rec_sw = {}
        nt_ = int(turned_.sum()) if turned_ is not None else 0
        if pscale is not None:                # this search's scales: the next reconstruction's and search's
            if nt_:                           # turned segments: out of the fit (and its medians), their scale kept
                sc_num[turned_], sc_den[turned_] = 0.0, 0.0
            prev_ = pscale
            pscale, scale_info = particle_scales(sc_num, sc_den, S.half)
            if nt_:
                pscale[turned_] = prev_[turned_]
                scale_info["kept_turned"] = nt_
            rec_sw["scale"] = {k_: scale_info[k_] for k_ in ("p05", "median", "p95", "clipped_share")}
            del sc_num, sc_den, prev_
        if use_w:                             # this search's fits: the next reconstruction's weights
            fw_ = fit.numpy().copy()
            if nt_:
                fw_[turned_.numpy()] = np.nan  # (not in their group's median; their weight kept below)
            prev_w = pweight
            pweight, weight_info = particle_weights(fw_, S.ts, S.half)
            if nt_:
                pweight[turned_] = prev_w[turned_] if prev_w is not None else 1.0
                pw_ = pweight.numpy()
                weight_info.update(mean=round(float(pw_.mean()), 4), below_half=round(float((pw_ < 0.5).mean()), 4),
                                   p05=round(float(np.percentile(pw_, 5)), 4), kept_turned=nt_)
            rec_sw["weight"] = {k_: weight_info[k_] for k_ in ("mean", "below_half", "p05")}
        crec = None                           # (the gauge: tomo_gauge.CentreHold, over the next reconstruction's set)
        if hold is not None:
            if hold_when_settled and (it == 0 or glob or not settled):
                hold.reset(S)
            else:
                crec = hold(S, use=used, carry=(off0,))
        refs = None
        sigma2 = noise_update(sigma2, rp, rc)
        frac = moved / max(n, 1)
        ch = dict(change_deg=round(float(d_ang.median()), 3), change_p90_deg=round(float(d_ang.quantile(0.9)), 3),
                  shift_change_a=round(float(d_off.median()), 3), shift_change_p90_a=round(float(d_off.quantile(0.9)), 3))
        grid = (f"global search every {global_step:g}°" if glob else
                f"step {step:.2f}° / {ds:.2f} Å")
        log(f"[tomo 3d] it {it + 1}/{n_iter}: align {box_a / k_al:.1f} Å, {grid}, pose change "
            f"median {ch['change_deg']:.2f}° (90%: {ch['change_p90_deg']:.1f}°), origin {ch['shift_change_a']:.2f} Å, "
            + ("" if glob else f"{frac * 100:.0f}% off the grid centre, " if iset is None else
               f"{frac * 100:.0f}% moved where the held-out images confirm it (gain {ho_gain:,.0f}), ")
            + f"fit {float(fit.mean()):.4f}"
            + (f", scale 5 / 50 / 95 % {scale_info['p05']:.2f} / {scale_info['median']:.2f} / {scale_info['p95']:.2f}"
               if "scale" in rec_sw else "")
            + (f", weight mean {weight_info['mean']:.2f}" if "weight" in rec_sw else "")
            + (f", centre {'held' if crec['held'] else 'drift'} {_centre_text(crec['drift_a'])}" if crec else "")
            + (f"; posterior sd {mrec['rot_sd_deg']:.2f}° / {mrec['origin_sd_a']:.2f} Å, support of {mk} rotations "
               f"holds {mrec['mass'] * 100:.0f} %, {mrec['ess']:.1f} grid points effective" if mrec else "")
            + f" ({since(t0):.1f} s)")
        history.append(dict(it=it + 1, align_res=round(box_a / k_al, 3), box=int(b), step=round(global_step if glob else step, 3),
                            **({"global": True} if glob else {}), moved=round(frac, 4),
                            **({"heldout_gain": round(ho_gain, 2)} if iset is not None and not glob else {}),
                            **({"local_reg": lr_rec} if lr_rec else {}), **({"helical": hinfo} if hinfo else {}),
                            **({"centre": crec} if crec else {}), **({"marginal": mrec} if mrec else {}),
                            **rec_sw, **ch))
        if glob or hp_hold:        # the local step schedule starts after the global iterations (and once the
            continue               # band reaches past align_lo_a)
        at_min = step <= step_min * 1.001
        # local motion starts at the middle iteration: poses that settle before it must not end the run, or the
        # asked-for local shifts are never made (EMPIAR-11983 bin 1 from a converged start: settled after 5 of 10,
        # local_radius_a 500 did nothing and the map was the plain run's to 4 digits); two local iterations at least
        local_wait = local_radius_a > 0 and not glob and it + 1 < n_iter // 2 + 2
        in_lock = hel is not None and bool(hel.lock_iters) and it + 1 <= hel.lock_iters   # (the next map joined)
        if at_min and settled and frac < 0.15 and it + 1 < n_iter and not local_wait and not in_lock:
            converged = True
            log(f"[tomo 3d] poses converged at the finest step ({step_min:g}°) after {it + 1} of {n_iter} iterations")
        settled = settled or frac < 0.3
        if settled:
            step = max(step_min, step / 2)
    h1, h2 = vols[0].real(), vols[1].real()
    if fsc is not None and cur_mask is None:
        # ended in the sphere (mask none, or the auto mask failed): the reported curve and the map's weighting from
        # the sphere FSC corrected by phase randomisation - its edge across density correlates the halves
        fsc = ab.corrected_masked_fsc(h1, h2, fsc_sphere(b, diam, apix, dev, edge_apix=apix_s))
        fsc[int(kmax_used) + 1:] = 0
    avg = ab.Volume(b, dev, pad=pad, ft=0.5 * (vols[0].ft + vols[1].ft), pre=vols[0].pre, grid_correct=grid_correct)
    if fsc is not None and not wiener:          # (Wiener-solved halves already hold the FSC weighting)
        fw = fsc.clone()
        fw[int(k_band) + 1:] = 0                # the map as before: the noise past the iterations' band left out
        avg.filter_shells(torch.sqrt((2 * fw / (1 + fw)).clamp(0, 1).nan_to_num(0)))
    elif kmax_used > k_band:                    # no FSC (halves joined at the end; the lock is capped at n_iter - 2,
        # so not reached from refine's own settings): the plain mean, still cut at the iterations' band
        avg.filter_shells((torch.arange(b, device=dev) <= int(k_band)).float())
    mp = avg.real().nan_to_num(0)
    res_align = res                             # (the last alignment control's resolution, tomo_denovo's next start)
    res = ab.resolution_from_fsc(fsc, box_a) if fsc is not None else res    # reported (maputil.FSC_RULE)
    log(f"[tomo 3d] final resolution {res:.2f} Å (FSC 0.143, "
        f"{'solvent mask, corrected' if cur_mask is not None else 'soft sphere, corrected'}) after {len(history)} iterations "
        f"({since(t0):.1f} s)")
    refine.last_used = np.ones(n, bool) if used is None else used
    if hel is not None:
        hel_rec.update(halves_sym=[[round(float(r_), 5), round(float(w_), 5)] for r_, w_ in hel.halves_sym],
                       rise_a=round(float(np.mean([r_ for r_, _ in hel.halves_sym])), 5),
                       twist_deg=round(float(np.mean([w_ for _, w_ in hel.halves_sym])), 5), sym=hel.sym,
                       z_percentage=hel.z_percentage, outer_diameter_a=round(2 * (hel.outer_a or 0.45 * box_a), 1),
                       inner_diameter_a=round(2 * hel.inner_a, 1), search=bool(hel.search),
                       at_bound=list(hel.at_bound), **({"lock": dict(hel.lock_record)} if hel.lock_record else {}),
                       **({"axis": hel.axis_record} if getattr(hel, "axis_record", None) else {}))
        hel_rec["iterations"] = [dict(it=r_["it"], **r_["helical"]) for r_ in history if r_.get("helical")]
    return dict(contrast=contrast, helical=hel_rec, helical_run=hel is not None, ref_mask=hel_ref_mask, map=mp, halves=(h1, h2), fsc=fsc, res=res, res_align=res_align, mask=cur_mask, sphere=sphere, history=history, fit=fit,
                A_start=A_start, b=b, apix=apix, sigma2=sigma2, mask_given=isinstance(solvent_mask, torch.Tensor),
                k_band=float(k_band), kmax_final=float(kmax_used),
                **({"box_auto": dict(boxes=[int(r_.get("box", b)) for r_ in history],
                                     rec_boxes=[int(r_["rec_box"]) for r_ in history if "rec_box" in r_],
                                     stacks_box=int(S.c), stacks_apix=box_a / S.c)} if box_auto else {}),
                centre_hold=None if hold is None else hold.record(),
                **({"particle_scale": pscale, "particle_scale_info": scale_info} if particle_scale else {}),
                **({"particle_weight": pweight, "particle_weight_info": weight_info} if use_w else {}),
                **(dict(marg_out, marginal=dict(
                    rotations=int(marg), pose=marginal_pose, temperature=round(2.0 / tf_m, 3),
                    **(marg_rec or {})))
                   if marg_out is not None else {}))
```

</details>

[celeris/tomo_refine_run.py lines 32-1027 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_refine_run.py#L32-L1027)

Pose marginalisation: the posterior on the local grid, and the insertion of an image at its support.

<details><summary><code>celeris.tomo_refine_terms.local_posterior</code> · celeris/tomo_refine_terms.py:329 · 24 lines</summary>

```python
def local_posterior(ll: torch.Tensor, rv: torch.Tensor, sg: torch.Tensor, keep: int, tf: float = 1.0) -> dict:
    """The pose posterior on one particle's local grid (refine marginalize). ll (nb, J, S): refine()'s score (half
    the log-likelihood, priors included, -inf outside max_offset_a) of the J grid rotations x S origin offsets; rv
    (J, 3): the rotations' vectors (deg, rotvec_deg); sg (S, 3): the origin offsets (Å); tf: the factor on the score
    before the softmax (abinitio.posterior_scale: 1 = T 2 against the full likelihood, as Refine3D's marginalize).
    Returns p (nb, J, S) the posterior over the grid; mean_rot (nb, 3) deg, mean_off (nb, 3) Å its mean (rotation in
    the tangent space at the grid centre); sd_rot (nb,) deg (rms over the three axes), sd_off (nb,) Å; the support =
    the `keep` rotations of most posterior mass, each with all S origins: j (nb, K), w (nb, K, S) renormalised to
    1 over the support; mass (nb,) the share of the grid's posterior the support holds; ess (nb,) its effective
    number of grid points 1 / sum w^2."""
    nb, J, Sn = ll.shape
    K = max(1, min(int(keep), J))
    p = torch.softmax((ll * tf).reshape(nb, -1), -1).reshape(nb, J, Sn)
    pj, ps = p.sum(2), p.sum(1)                                           # (nb, J), (nb, S)
    rv, sg = rv.to(p), sg.to(p)
    mr, mo = pj @ rv, ps @ sg
    sd_r = ((pj @ (rv * rv)) - mr * mr).sum(-1).clamp_min(0).div(3).sqrt()
    sd_o = ((ps @ (sg * sg)) - mo * mo).sum(-1).clamp_min(0).div(3).sqrt()
    pk, jk = pj.topk(K, dim=1)
    w = p[torch.arange(nb, device=p.device)[:, None], jk]                 # (nb, K, S)
    mass = pk.sum(1)
    w = w / mass.clamp_min(1e-30)[:, None, None]
    ess = 1.0 / (w * w).sum((1, 2)).clamp_min(1e-30)
    return dict(p=p, mean_rot=mr, mean_off=mo, sd_rot=sd_r, sd_off=sd_o, j=jk, w=w, mass=mass, ess=ess)
```

</details>

[celeris/tomo_refine_terms.py lines 329-352 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_refine_terms.py#L329-L352)

<details><summary><code>celeris.tomo_refine_set._insert_support</code> · celeris/tomo_refine_set.py:704 · 31 lines</summary>

```python
def _insert_support(S: TomoSet, vol, x, w, a: int, e: int, dev, b: int, kmax: float, ph: float, fx, fy, sym_ops,
                    Mp, support: dict, sel, fa, fd) -> None:
    """backproject's insertion of images a..e at their particles' pose support (backproject's docstring); x already
    shifted back by the images' model shifts at the particles' origins."""
    pi_ = S.pid[a:e]
    Mp_ = (S.Mp if Mp is None else Mp)[pi_]
    B = S.At[a:e] @ S.Ms[pi_]                                              # (m, 3, 3) subtomogram frame -> image
    d = -(B[:, None] @ support["dO"][pi_][..., None])[..., :2, 0].to(dev)   # (m, S, 2): the offsets' image shifts (Å)
    ey = torch.exp(1j * ph * fy[None, None, :] * d[:, :, 1, None])          # (m, S, b)
    ex = torch.exp(1j * ph * fx[None, None, :] * d[:, :, 0, None])          # (m, S, b // 2 + 1)
    del d
    w2 = w * w
    if fa is not None:
        x = x * fa[pi_].to(dev)[:, None, None]
        w2 = w2 * fd[pi_].to(dev)[:, None, None]
    Bd = B.to(dev)
    D = support["D"][pi_]
    sw = support["w"][pi_]
    for k in range(D.shape[1]):
        wk = sw[:, k].to(dev)                                               # (m, S)
        Wk = wk.sum(1)
        if float(Wk.max()) < 1e-6:
            continue
        G = (ey * wk[:, :, None].to(ey.dtype)).transpose(1, 2) @ ex         # (m, b, b // 2 + 1): sum_s w e^(i ph k d_s)
        C = Bd @ (D[:, k] @ Mp_).to(dev)
        xk, dk = x * G, w2 * Wk[:, None, None]
        del G
        if sel is not None:
            xk, dk, C = xk[sel], dk[sel], C[sel]
        vol.insert(xk, dk, C, kmax=kmax, ops=sym_ops)
        del xk, dk, C
```

</details>

[celeris/tomo_refine_set.py lines 704-734 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_refine_set.py#L704-L734)

The automatic working box:

<details><summary><code>celeris.tomo_refine_set.auto_box</code> · celeris/tomo_refine_set.py:408 · 7 lines</summary>

```python
def auto_box(box_a: float, c: int, res_a: float, margin: float = AUTO_BOX_MARGIN) -> int:
    """The working box (px, even, at most the stacks' box c) whose Nyquist lies `margin` x past the insertion band of
    alignment resolution res_a (refine: 1.3 x box_a / res_a + 6 shells): b / 2 - 1 >= margin x band."""
    if not res_a or res_a <= 0 or not math.isfinite(res_a):
        return int(c)
    band = 1.3 * box_a / res_a + 6
    return int(min(c, _fft_size(2 * math.ceil(margin * band + 1))))
```

</details>

[celeris/tomo_refine_set.py lines 408-414 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_refine_set.py#L408-L414)

Local motion, and the gauge that moves each particle's best 3D translation into its origin:

<details><summary><code>celeris.tomo_refine_terms.local_shifts</code> · celeris/tomo_refine_terms.py:47 · 31 lines</summary>

```python
def local_shifts(S: TomoSet, ccw: torch.Tensor, radius_a: float, apix: float) -> torch.Tensor:
    """Per-image shift corrections (m, 2) Å: per tilt and half set, each image's window of cross-correlation (ccw
    (m, 2W+1, 2W+1), [dy, dx] from -W) summed with its neighbours' (particles within radius_a in that tilt's image,
    Gaussian weights of sigma radius / 2), peak refined by a parabola; 0 where the peak is at the window's edge."""
    from scipy.spatial import cKDTree
    W = (ccw.shape[1] - 1) // 2
    X = refined_positions(S)
    pid = S.pid.numpy()
    xy = np.einsum("nij,nj->ni", S.At.double().numpy()[:, :2], X[pid])        # image positions (Å) of every image
    half = S.half.numpy()[pid]
    out = np.zeros((S.m, 2))
    c = ccw.numpy().reshape(S.m, -1)
    for r in np.unique(S.tilt_row):
        for h in (0, 1):
            k = np.flatnonzero((S.tilt_row == r) & (half == h))
            if not len(k):
                continue
            tree = cKDTree(xy[k])
            pairs = tree.query_ball_point(xy[k], radius_a)
            for a, nb in enumerate(pairs):
                nb = np.asarray(nb)
                d2 = ((xy[k[nb]] - xy[k[a]]) ** 2).sum(1)
                wgt = np.exp(-0.5 * d2 / (0.5 * radius_a) ** 2)
                m_ = (wgt[:, None] * c[k[nb]]).sum(0).reshape(2 * W + 1, 2 * W + 1)
                iy, ix = np.unravel_index(int(np.argmax(m_)), m_.shape)
                if iy in (0, 2 * W) or ix in (0, 2 * W):
                    continue
                dy = _parabola(m_[:, ix], iy)
                dx = _parabola(m_[iy, :], ix)
                out[k[a]] = [(ix - W + dx) * apix, (iy - W + dy) * apix]
    return torch.as_tensor(out, dtype=torch.float32)
```

</details>

[celeris/tomo_refine_terms.py lines 47-77 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_refine_terms.py#L47-L77)

<details><summary><code>celeris.tomo_refine_terms.absorb_local_shifts</code> · celeris/tomo_refine_terms.py:141 · 26 lines</summary>

```python
def absorb_local_shifts(S: TomoSet, off0: torch.Tensor | None = None, max_offset_a: float = 0.0) -> torch.Tensor:
    """Gauge of the per-image shifts: the 3D translation u (subtomogram frame, Å) per particle that best explains its
    images' shifts (least squares: ishift_t ~ [A_t Ms u]_xy) moves into its origin (off - u: the model shift
    -[A_t Ms o]_xy + ishift_t stays the same), so the shifts keep only what one 3D position cannot - otherwise the
    origin and the shifts drift together over the iterations. max_offset_a > 0 (with off0, the run's starting
    origins): the origin moves at most to the ball of that radius about off0 (limit_origins) and the rest of u is
    rejected - taken out of the shifts all the same - so neither the origin nor the shifts carry a particle past the
    limit the search keeps (without it, local motion on a tube surface walked origins 418 Å over a run). Returns the
    origin move (n,) Å; S.absorb_limited = particles whose move the limit cut."""
    pid = S.pid
    B = (S.At @ S.Ms[pid])[:, :2].double()                      # (m, 2, 3)
    ish = S.ishift.double()
    N = torch.zeros((S.n, 3, 3), dtype=torch.float64).index_add_(0, pid, B.transpose(1, 2) @ B)
    r = torch.zeros((S.n, 3), dtype=torch.float64).index_add_(0, pid, (B.transpose(1, 2) @ ish[:, :, None])[:, :, 0])
    lam = 1e-6 * N.diagonal(dim1=-2, dim2=-1).sum(-1).clamp_min(1e-12)
    u = torch.linalg.solve(N + lam[:, None, None] * torch.eye(3, dtype=torch.float64), r[:, :, None])[:, :, 0]
    o_old = S.off.double()
    o_new = o_old - u
    S.absorb_limited = 0
    if max_offset_a and max_offset_a > 0 and off0 is not None:
        lim = limit_origins(o_new, off0.double(), max_offset_a)
        S.absorb_limited = int(((lim - o_new).norm(dim=1) > 1e-6).sum())
        o_new = lim
    S.off = o_new.float()
    S.ishift = (ish - (B @ u[pid][:, :, None])[:, :, 0]).float()
    return (o_old - o_new).norm(dim=1).float()
```

</details>

[celeris/tomo_refine_terms.py lines 141-166 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_refine_terms.py#L141-L166)

The screw taken out of the poses, and the comparison of screw hypotheses:

<details><summary><code>celeris.tomo_refine_terms.helical_wrap</code> · celeris/tomo_refine_terms.py:695 · 9 lines</summary>

```python
def helical_wrap(Mp: torch.Tensor, off: torch.Tensor, off0: torch.Tensor, half: torch.Tensor, halves_sym):
    """Origins wrapped along the helical axis into +-rise / 2 of their start: k = round(((o - o0) . a) / rise),
    o <- o - k rise a, Mp <- Mp Rz(k twist) (a = Mp e_z; each half with its own (rise, twist)). Returns (Mp, off, k)."""
    from .helical import _rz
    a = Mp[:, :, 2]
    rise = torch.tensor([float(halves_sym[int(h)][0]) for h in half], dtype=off.dtype)
    twist = torch.tensor([float(halves_sym[int(h)][1]) for h in half], dtype=off.dtype)
    k = torch.round(((off - off0) * a).sum(1) / rise)
    return Mp @ _rz(k * twist).to(Mp.dtype), off - (k * rise)[:, None] * a, k
```

</details>

[celeris/tomo_refine_terms.py lines 695-703 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_refine_terms.py#L695-L703)

<details><summary><code>celeris.tomo_refine.compare_hypotheses</code> · celeris/tomo_refine.py:694 · 149 lines</summary>

```python
def compare_hypotheses(h1: torch.Tensor, h2: torch.Tensor, hyps, hel, apix: float, kmax: float, log=print,
                       work_apix: float = 0.0) -> dict:
    """Helical hypotheses at fixed poses, nothing refined. For each (rise, twist, sym):
    - fsc_cv_band (the number to compare): each half with the screw imposed against the OTHER half unsymmetrised,
      FSC(S h1, h2) FSC(S h2, h1) / FSC(h1, h2) per shell (DensityModify's cross-validated FSC: the imposed half's noise
      is independent of the other's, so a wrong screw that only smooths gains nothing), its mean over the band from
      60 Å to the C1 halves' resolution, and resolution_cv_a; fsc_s1_h2 / fsc_s2_h1 its two factors' band means;
    - noise: |fsc_s1_h2 - fsc_s2_h1| - the same comparison made from the two independent halves - is the yardstick
      every difference is judged against (a hypothesis' own half-to-half spread);
    - score_half1 / _half2: the symmetry score of each half's unsymmetrised map alone (helical.CylindricalCorrelation
      over the central z_percentage), shown for the landscape only: it favours screws with fewer steps (a subgroup of
      the truth scored higher than the truth on a simulated tube), so it chooses nothing;
    - fsc_band / resolution_a: the FSC of the two imposed halves - NOT a comparison of hypotheses: averaging more
      copies raises it whether the screw is right or not;
    - relation: subgroup / supergroup of the best hypothesis (screw_relation; HelicalSearch's families). A subgroup
      of the true screw holds the true map too and scores close to it: the finer screw is the one that imposes more.
    All in the helical FSC mask (cylinder x z taper), plain masked FSC (the same mask for every row). The first row is
    C1 (nothing imposed). The summary: best, its margin over the runner-up and over the best hypothesis that is not
    its sub- / supergroup, the noise there (the larger |fsc_s1_h2 - fsc_s2_h1| of the two), within_noise when a
    margin is smaller; halves_agree: the best of each factor (half 1 imposed, half 2 imposed) lies within that
    factor's noise of the other's best; flat: the cv FSC's range over the hypotheses (best minus median) below
    FLAT_RATIO x the median noise, or the halves disagree. Nothing here picks a symmetry for the user.
    Dn hypotheses: the 2-fold axes are found in each half (symmetrize_helical dihedral_axis "find").
    Cost: the halves are Fourier-cropped to work_apix (0: SCAN_PIXEL_FRAC x the C1 halves' resolution in the helical
    mask, never finer than the maps' pixel) - the band the comparison can see; the job's own map and its headline FSC
    are made at the full pixel as always."""
    from . import helical as hx
    b = h1.shape[-1]
    box_a = b * apix
    fm0 = hx.helical_masks(b, apix, hel.outer_a, hel.inner_a, hel.z_percentage, h1.device)[1]
    f00 = ab.corrected_masked_fsc(h1, h2, fm0)
    f00[int(kmax) + 1:] = 0
    r00 = ab.resolution_from_fsc(f00, box_a)
    del fm0
    wa = float(work_apix) if work_apix and work_apix > 0 else max(apix, SCAN_PIXEL_FRAC * r00)
    bw = min(b, max(16, 2 * int(round(0.5 * box_a / wa))))
    if bw < b:
        h1, h2 = fourier_crop(h1, bw), fourier_crop(h2, bw)
        kmax = min(kmax * bw / b, bw / 2 - 1)
        apix = box_a / bw
        b = bw
    log(f"[tomo helical] {len(hyps)} hypotheses compared at {apix:.2f} Å per pixel (box {b}; the C1 halves "
        f"{r00:.1f} Å in the helical mask)")
    fmask = hx.helical_masks(b, apix, hel.outer_a, hel.inner_a, hel.z_percentage, h1.device)[1]
    m1, m2 = h1 * fmask, h2 * fmask

    def fsc_of(a, c):
        f = ab.fsc_maps(a, c)
        f[int(kmax) + 1:] = 0
        return f
    f0 = fsc_of(m1, m2)
    r0 = ab.resolution_from_fsc(f0, box_a)
    lo, hi = max(1, int(round(box_a / 60.0))), max(2, int(round(box_a / max(r0, 2.0 * apix))))
    band = slice(lo, min(hi, int(kmax)) + 1)
    ok = f0 > 0.02                                       # shells where the cv ratio is defined

    def cv(f1, f2):
        c = torch.where(ok, f1 * f2 / f0.clamp_min(0.02), torch.zeros_like(f0))
        return c.clamp(-1, 1)
    c1band = round(float(f0[band].mean()), 4)
    rows = [dict(rise_a=0.0, twist_deg=0.0, sym="C1", fsc_cv_band=c1band, resolution_cv_a=round(float(r0), 2),
                 fsc_s1_h2=c1band, fsc_s2_h1=c1band, noise=0.0, score_half1=None, score_half2=None,
                 fsc_band=c1band, resolution_a=round(float(r0), 2), relation="")]
    zf = min(0.9, max(hel.z_percentage, 0.1))                    # (the central part: helical_impose's note)
    ccs = [hx.CylindricalCorrelation(v, apix, hel.inner_a, hel.outer_a or None, zf) for v in (h1, h2)]
    t0 = time.time()
    for i, (r, w, sym) in enumerate(hyps):
        n = hx.parse_point_group(sym)[0]
        sc = [float(cc.score(torch.tensor([r], device=cc.dev), torch.tensor([w], device=cc.dev), cc.k_max(r), n)[0])
              for cc in ccs]
        dax = "find" if sym.upper().startswith("D") else None
        s1, s2 = (hx.symmetrize_helical(v, apix, r, w, sym, hel.z_percentage, dihedral_axis=dax) * fmask
                  for v in (h1, h2))
        fs = fsc_of(s1, s2)
        fa, fb = fsc_of(s1, m2), fsc_of(s2, m1)
        fc = cv(fa, fb)
        del s1, s2
        ba, bb = float(fa[band].mean()), float(fb[band].mean())
        rows.append(dict(rise_a=round(r, 5), twist_deg=round(w, 5), sym=sym, fsc_cv_band=round(float(fc[band].mean()), 4),
                         resolution_cv_a=round(float(ab.resolution_from_fsc(fc, box_a)), 2),
                         fsc_s1_h2=round(ba, 4), fsc_s2_h1=round(bb, 4), noise=round(abs(ba - bb), 4),
                         score_half1=round(sc[0], 5), score_half2=round(sc[1], 5),
                         fsc_band=round(float(fs[band].mean()), 4),
                         resolution_a=round(float(ab.resolution_from_fsc(fs, box_a)), 2), relation=""))
        if i == 0 or (i + 1) % 25 == 0 or i + 1 == len(hyps):
            q = rows[-1]
            log(f"[tomo helical] hypothesis {i + 1}/{len(hyps)}: rise {r:g} Å, twist {w:g}° {sym}: cross-validated "
                f"FSC {q['fsc_cv_band']:.3f} (halves {ba:.3f} / {bb:.3f}) ({time.time() - t0:.0f} s)")
    hy = rows[1:]
    out = dict(rows=rows, band_a=[round(box_a / lo, 1), round(box_a / max(band.stop - 1, 1), 1)],
               work_apix=round(apix, 3), seconds=round(time.time() - t0, 1), c1_fsc_cv_band=c1band,
               fsc="plain masked FSC in the helical mask (the same for every row)")
    if not hy:
        return out
    c = np.array([q["fsc_cv_band"] for q in hy])
    order = np.argsort(-c)
    bi = int(order[0])
    best = hy[bi]
    for q in hy:
        q["relation"] = "" if q is best else screw_relation(q["rise_a"], q["twist_deg"], best["rise_a"],
                                                              best["twist_deg"], q["sym"], best["sym"])
    out.update(best=bi + 1, best_rise_a=best["rise_a"], best_twist_deg=best["twist_deg"], best_sym=best["sym"],
               best_fsc_cv_band=best["fsc_cv_band"])
    notes = []
    if len(hy) > 1:
        ru = hy[int(order[1])]
        noise_ru = max(best["noise"], ru["noise"])
        out.update(runner_up=int(order[1]) + 1, runner_up_rise_a=ru["rise_a"], runner_up_twist_deg=ru["twist_deg"],
                   runner_up_relation=ru["relation"], margin=round(best["fsc_cv_band"] - ru["fsc_cv_band"], 4),
                   margin_noise=round(noise_ru, 4))
        out["within_noise"] = bool(out["margin"] <= noise_ru)
        un = next((hy[int(j)] for j in order[1:] if not hy[int(j)]["relation"]), None)
        if un is not None:
            nu = max(best["noise"], un["noise"])
            out.update(unrelated=hy.index(un) + 1, unrelated_rise_a=un["rise_a"], unrelated_twist_deg=un["twist_deg"],
                       margin_unrelated=round(best["fsc_cv_band"] - un["fsc_cv_band"], 4),
                       margin_unrelated_noise=round(nu, 4))
            out["unrelated_within_noise"] = bool(out["margin_unrelated"] <= nu)
        a_, b_ = np.array([q["fsc_s1_h2"] for q in hy]), np.array([q["fsc_s2_h1"] for q in hy])
        ia, ib = int(np.argmax(a_)), int(np.argmax(b_))
        agree = (a_[ib] >= a_[ia] - max(hy[ia]["noise"], hy[ib]["noise"])
                 and b_[ia] >= b_[ib] - max(hy[ia]["noise"], hy[ib]["noise"]))
        noise_med = float(np.median([q["noise"] for q in hy]))
        rng = float(c.max() - np.median(c))
        flat = rng < FLAT_RATIO * noise_med or not agree
        out.update(best_half1=ia + 1, best_half2=ib + 1, halves_agree=bool(agree), cv_range=round(rng, 4),
                   noise_median=round(noise_med, 4), flat=bool(flat))
        if out["within_noise"]:
            notes.append(f"the best (#{bi + 1}: {best['rise_a']:g} Å / {best['twist_deg']:g}°) leads the runner-up "
                         f"(#{out['runner_up']}: {ru['rise_a']:g} Å / {ru['twist_deg']:g}°"
                         + (f", a {ru['relation']} of the best" if ru["relation"] else "")
                         + f") by {out['margin']:.4f}, within the noise {noise_ru:.4f}"
                         + (": a subgroup holds the map of its supergroup too, so it scores close to it - the best "
                            "imposes more" if ru["relation"].startswith("subgroup") else
                            ": a map with the runner-up's symmetry also has the best's (its subgroup), and the "
                            "runner-up, a supergroup, imposes more - consider it"
                            if ru["relation"].startswith("supergroup") else ""))
        if out.get("unrelated_within_noise"):
            notes.append(f"the best leads the best unrelated hypothesis (#{out['unrelated']}) by "
                         f"{out['margin_unrelated']:.4f}, within the noise {out['margin_unrelated_noise']:.4f}")
        if flat:
            notes.append(f"flat: the cross-validated FSC varies by {rng:.4f} above its median over the {len(hy)} "
                         f"hypotheses, against a median noise of {noise_med:.4f}"
                         + ("" if agree else f", and the two halves' best hypotheses differ beyond the noise "
                                             f"(#{ia + 1} vs #{ib + 1})")
                         + ": these poses do not choose a helical symmetry among them")
    if notes:
        out["note"] = "; ".join(notes)
    return out
```

</details>

[celeris/tomo_refine.py lines 694-842 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_refine.py#L694-L842)

## Settings

TomoRefine3D:

| Setting | Default | What it changes |
|---|---|---|
| `sym` | C1 | Point group imposed on the reconstruction (Cn, Dn, T, O, I; the user's choice, [Symmetry and the asymmetric unit](symmetry)). |
| `n_iter` | 10 | Most iterations; the run stops earlier once the poses settle at the finest step. |
| `res_start_a` | 20 | The reference's low-pass and the first alignment resolution (Å). Too fine a start from a template-matching reference feeds template bias. |
| `max_res_a` | 0 | Finest resolution loaded (Å): the working box's Nyquist for the whole run, maps at that pixel size; 0: the box `box_mode` sets. |
| `box_mode` | auto | With `max_res_a` 0: auto - the iterations on a box that follows the resolution, the last reconstruction on the stacks' box ([the working box](#the-working-box)); full - the stacks' box throughout. |
| `step_start_deg` | 0 | First angular step; 0: `res_start_a` / diameter in radians, at least 1°. |
| `min_step_deg` | 0.5 | Finest angular step (°). |
| `n_local` | 1 | Search half-width in steps (1: 27 rotations and 27 origins). |
| `marginalize` | 0 | Pose marginalisation: each particle's images inserted at this many rotations of its local grid with the most posterior mass, each with all its origins, weighted by the posterior; 27: the whole grid at `n_local` 1; 0: the best grid point only. |
| `marginal_pose` | mean | With `marginalize`: the pose carried on and written, the posterior mean over the grid (mean) or the best grid point (map). |
| `global_iters` | 0 | First iterations searched exhaustively (a start from picks without orientations); 0: local only. |
| `global_step_deg` | 7.5 | Global search: the step of axis directions and spins (°). |
| `global_cone_deg` | 30 | Global search: axis directions within this angle of the current axis. |
| `global_offset_a` | 0 | Global search: origins within this distance (Å) of the pick. |
| `join_halves_a` | 0 | Below this resolution (Å) both halves align against their average (0: never). |
| `denovo_starts` | 1 | From picks without orientations (`global_iters` > 0, no reference): this many short starts on a subset of the particles, the one whose half maps agree best above `join_halves_a` starts the run on all particles; 1: one start. |
| `denovo_particles` | 5000 | Particles of each de novo start (one random subset, the same for every start; at most the particles divided by `denovo_starts`). |
| `seed` | 0 | The de novo starts' particle subset and in-plane start angles. |
| `half_start` | off | Each half set starts from its own half map of the reference job (a continued refinement stays gold standard). |
| `diameter_a` | 0 | The soft sphere's diameter (Å; 0: 0.8 × the box). |
| `mask` | auto | Solvent mask: auto (made from the map below 15 Å), none, or a mask job or file. |
| `sigma_tilt_deg` | 0 | Gaussian prior (°) on the tilt about its prior direction; 0: none. |
| `sigma_psi_deg` | 0 | Gaussian prior (°) on psi about its prior; 0: none. |
| `psi_flip` | on | The psi prior also about psi + 180° (filaments). |
| `sigma_rot_deg` | 0 | Gaussian prior (°) on rot (the turn about the map's $z$ axis) since each particle's pose at the start of the run, modulo the symmetry's in-plane copies: sub-particles of a helical lattice keep their element; not used in helical refinements; 0: none. |
| `max_offset_a` | 0 | Hard limit (Å) on how far origins move from the run's start, local motion included; 0: none. |
| `step_rule` | moved | moved: each particle takes the best point of its local grid. heldout: each particle's tilt images are split by dose rank into two sets, the best point of each set is scored on the other set, and the particle moves only when the summed gain $s_B(j_A) - s_B(c) + s_A(j_B) - s_A(c)$ over the centre $c$ is positive; the step halves once fewer than 30 % move so; a particle with images in one set only keeps its pose. |
| `heldout_from_a` | 0 | With `step_rule` heldout: the held-out scores use only the alignment band finer than this (Å); 0, or while the band ends coarser than it: the whole band. |
| `sigma_angle_deg` | 0 | Gaussian prior (°) on the angle each particle turns from its pose at the start of the run, $-\frac{1}{4}(d/\sigma)^2$ on the half log-likelihood as the tilt prior; not in helical refinements nor with `global_iters`; 0: none. |
| `sigma_origin_a` | 0 | The same prior (Å) on the distance each origin moves from the start; 0: none. |
| `align_lo_a` | 0 | The local search's band starts at this resolution (Å): a high-pass of the alignment band (the fit, particle scales and local motion on it too; the noise model's coarser shells keep their values); while the band ends coarser than it, the poses are kept and the step does not change; 0: from the lowest shell. |
| `subpixel_rotation` | off | The best rotation refined between grid points by a parabola along each of the grid's three rotation axes, where the best point is inside the grid along that axis; needs `n_local` 1 or more. |
| `absorb_within_limit` | on | With `max_offset_a` set, the rigid part of the local shifts still moves into the origins, cut at the limit (off: jobs made before the setting). |
| `hold_centre` | on | Each half set's mean particle centre (map frame, along the axes the symmetry leaves free) held at its start, so the map stays in place; off for jobs made before it. |
| `local_radius_a` | 0 | Local motion: each tilt image's own shift from the particles within this radius (Å); 0: off. |
| `local_motion` | neighbours | neighbours (summed correlations) or bayesian (one trajectory per particle). |
| `local_sigma_vel` | 0.2 | Bayesian: velocity prior (Å per e/Å²). |
| `local_sigma_div` | 5000 | Bayesian: correlation distance of neighbours' motion (Å). |
| `local_sigma_acc` | 2.0 | Bayesian: acceleration prior. |
| `drop_frac` | 0 | Share of each series' worst-fitting particles left out of the reconstructions. |
| `particle_scale` | off | One amplitude scale $a_p$ per particle, shared by its tilts, fitted after every search and used in the score and the reconstruction (below). |
| `particle_weight` | off | fit: each particle's reconstruction weight a logistic of its fit's robust $z$ within its series and half set (a soft `drop_frac`). |
| `ref_denmod` | on | Each half's alignment reference density-modified. On EMPIAR-10164 at bin 1 (HIV-1 capsid, C6), the map-model FSC against PDB 5L93 between 4.5 and 3.5 Å rose from 0.468 to 0.513; on the *E. coli* lamellae of EMPIAR-11983 (12,703 ribosomes), against PDB 7K00 between 6 and 4.5 Å, from 0.182 to 0.191. |
| `ref_denmod_from_a` | 6.0 | ... once the refinement is finer than this (Å). |
| `local_reg` | off | Local regularisation of the references ([Local regularisation of refinement references](localreg)). On EMPIAR-10164 it added nothing to `ref_denmod`. |
| `wiener` | 0 | Above 0: half maps solved with the previous FSC as the regulariser (1 = as published, Scheres 2012a). On EMPIAR-10164 the map-model FSC fell (0.467 to 0.373) while the half-map FSC read Nyquist. |
| `duplicate_distance_a` | 0 | Of centres closer than this (Å) in one series only the best-fitting is used and passed on; 0: 0.15 × the diameter, or half the particles' spacing on their spheres, surfaces or filaments when that is less. |
| `invert_reference` | off | The reference has the matter dark; its contrast is turned. |
| `keep_duplicates` | off | Keep the duplicates (counted and logged); pairs in different half sets inflate the FSC. |
| `classes` | (all) | Stacks from a [Subtomogram 3D classification](tomoclass3d) job: only the particles of these 1-based classes. |
| `reference_map` | (none) | Start from this map instead of the reference job's; neither: the half maps at the particles' poses. |
| `sharpen` | on | Sharpen the final half maps with the job's own mask ([Masks, B-factors and sharpening](masks-sharpening)). |
| `local_res` | on | Also the local resolution, when the job sharpens (`sharpen`). |
| `mtf`, `mtf_apix` | (none), 0 | The detector MTF for sharpening (RELION .star, auto, ideal) and the pixel size it refers to (0: the map's). |
| `scratch` | auto | Copy the stacks to the scratch disk (auto: when they are on another file system). |
| `gpus` | auto | The GPU the queue runs it on. |

TomoReconstructParticle has `sym`, `max_res_a`, `diameter_a`, `mask`, `classes`, `keep_duplicates`, `scratch` and `gpus`
with the same meaning and defaults, and the helical settings below except those of the refinement.

Helical settings (both jobs unless stated):

| Setting | Default | What it changes |
|---|---|---|
| `helical_rise_a` | 0 | Rise per subunit (Å); 0: no helical symmetry. |
| `helical_twist_deg` | 0 | Twist per subunit (°; positive right-handed). It fixes the hand. |
| `helical_sym` | C1 | Point group about the helical axis (Cn, Dn). |
| `helical_z_percentage` | 0.3 | Central part of the box the symmetry is imposed from, also the length of the FSC mask. |
| `helical_outer_a` | 0 | Outer diameter (Å) of the cylinder masks; 0: the picking job's filament width, else the particle diameter, else 0.9 × the box. |
| `helical_inner_a` | 0 | Inner diameter (Å) of a hollow tube's lumen, left out of the masks. |
| `helical_search` | off | Refine rise and twist, each half on its own map, within the bounds below. |
| `helical_rise_min_a`, `helical_rise_max_a` | 0, 0 | Rise bounds (Å); 0: the start's rise ±3 %. |
| `helical_twist_min_deg`, `helical_twist_max_deg` | 0, 0 | Twist bounds (°); 0: the start's twist ±3°. |
| `helical_search_rise_frac` | 0.02 | Each search's window about the last rise (fraction). |
| `helical_search_twist_deg` | 1.0 | Each search's window about the last twist (°). |
| `helical_axis_fit` | on | Fit the map's helical axis before the screw is first imposed. |
| `helical_axis_screw` | (empty) | "rise / twist" whose symmetry places the axis; empty: each half's own. |
| `helical_start` | map | TomoRefine3D: the start, map (the reference), lattice (a cylinder carrying the helical lattice) or cylinder. |
| `helical_lock_iters` | 8 | TomoRefine3D: from a start without the segments' phases, the first iterations align both halves against one joint reference. |
| `helical_lock_res_a` | 12 | TomoRefine3D: the resolution (Å) of that joint reference. |
| `helical_polarity` | on | TomoRefine3D: each filament's direction decided by its segments' summed scores. |
| `helical_hypotheses` | (empty) | TomoReconstructParticle: screws to compare at fixed poses. |
| `helical_scan_rise`, `helical_scan_twist` | (empty) | TomoReconstructParticle: rise and twist ranges to scan. |
| `helical_scan_hands` | both | TomoReconstructParticle: the hands scanned. |

## Reading the results

- **Resolution** is the solvent-masked FSC of the two independently refined halves (Scheres and Chen 2012), corrected
  by phase randomisation (Chen et al. 2013), at the 0.143 threshold (Rosenthal and Henderson 2003; [[Resolution: the Fourier shell correlation|fsc]]); the report
  also gives the sphere and unmasked values. Judge changes with one fixed mask: the automatic mask changes from run to run, and a difference of a shell
  can come from the mask alone.
- **A measured comparison.** On EMPIAR-10164 (HIV-1 capsid, C6, 21,346 particles at bin 1 after duplicate removal), the
  chain of refinement, two rounds of per-tilt CTF and shift fits ([[Per-tilt CTF refinement and tilt polishing|tomoctfrefine]]) and refinement with `ref_denmod`
  reached 3.37 Å in the tutorial's FSC mask (mask_fsc.mrc); RELION 5's final map from the tutorial, measured in the
  same mask by the same interpolated crossing, reads 3.28 Å (the tutorial reports 3.32 Å). RELION's chain includes
  per-particle motion; Tilt alignment polishing's `motion` changed this map by less than 0.01 Å.
- **Duplicates across halves inflate the FSC.** In the tutorial's particle set before its duplicate removal (30,596
  particles), 31.8 % of the particles lay within 30 Å of a particle of the other half set; refined without removing
  them, the corrected FSC stayed at 0.15 to 0.2 between 3.3 and 2.8 Å, beyond the true resolution. Heed the cross-half
  warning.
- **Objects split between the halves.** Segments of one filament overlap, and particles on one vesicle share its
  membrane: [[Pick in tomograms: template matching, spheres, filaments and a learned picker|tomopick]] keeps each filament or sphere in one half set. The report counts the objects with particles in
  both halves (`objects_in_both_halves`) and warns when there are any.
- **The progress figure** shows the pose change, the share of particles moving and the resolution per iteration. A pose
  change that does not fall, or a resolution that stalls far above Nyquist, means the poses are not settling.

## Pitfalls

- **Template bias.** From template-matching poses, an average reproduces the template from noise alone;
  TomoReconstructParticle warns when its poses come from template matching. The FSC and the likeness to the template
  prove nothing: compare with the picks of a control template, or start from a featureless map with `global_iters`.
- **Half-set drift.** On small sets one half can slide as a whole relative to the other. Compare the two half maps in
  the figures, not only the FSC.
- **A start that is too fine or too narrow.** If the poses do not settle, start coarser (`res_start_a`) or search wider
  (`n_local`).
- **A dark reference.** An average of a tomogram that was not inverted has the matter dark; set `invert_reference`, as
  the images cannot decide the sign at the picks' poses.

## References

1. Zivanov J, Otón J, Ke Z, von Kügelgen A, Pyle E, Qu K, Morado D, Castaño-Díez D, Zanetti G, Bharat TA, et al. (2022) A Bayesian approach to single-particle electron cryo-tomography in RELION-4.0. *eLife* 11:e83724. [doi:10.7554/eLife.83724](https://doi.org/10.7554/eLife.83724)
2. Burt A, Toader B, Warshamanage R, von Kügelgen A, Pyle E, Zivanov J, Kimanius D, Bharat TAM, Scheres SHW (2024) An image processing pipeline for electron cryo-tomography in RELION-5. *FEBS Open Bio* 14:1788-1804. [doi:10.1002/2211-5463.13873](https://doi.org/10.1002/2211-5463.13873)
3. Scheres SHW (2012) A Bayesian View on Cryo-EM Structure Determination. *Journal of Molecular Biology* 415:406-418. [doi:10.1016/j.jmb.2011.11.010](https://doi.org/10.1016/j.jmb.2011.11.010)
4. Scheres SHW (2012) RELION: Implementation of a Bayesian approach to cryo-EM structure determination. *Journal of Structural Biology* 180:519-530. [doi:10.1016/j.jsb.2012.09.006](https://doi.org/10.1016/j.jsb.2012.09.006)
5. Zivanov J, Nakane T, Scheres SHW (2019) A Bayesian approach to beam-induced motion correction in cryo-EM single-particle analysis. *IUCrJ* 6:5-17. [doi:10.1107/S205225251801463X](https://doi.org/10.1107/S205225251801463X)
6. Scheres SHW, Chen S (2012) Prevention of overfitting in cryo-EM structure determination. *Nature Methods* 9:853-854. [doi:10.1038/nmeth.2115](https://doi.org/10.1038/nmeth.2115)
7. Rosenthal PB, Henderson R (2003) Optimal Determination of Particle Orientation, Absolute Hand, and Contrast Loss in Single-particle Electron Cryomicroscopy. *Journal of Molecular Biology* 333:721-745. [doi:10.1016/j.jmb.2003.07.013](https://doi.org/10.1016/j.jmb.2003.07.013)
8. Chen S, McMullan G, Faruqi AR, Murshudov GN, Short JM, Scheres SHW, Henderson R (2013) High-resolution noise substitution to measure overfitting and validate resolution in 3D structure determination by single particle electron cryomicroscopy. *Ultramicroscopy* 135:24-35. [doi:10.1016/j.ultramic.2013.06.004](https://doi.org/10.1016/j.ultramic.2013.06.004)
