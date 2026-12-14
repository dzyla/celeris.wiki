# From movies to a map

## In plain words

A cryo-EM picture of a protein is like a photograph taken in near darkness: almost all of it is grain, and the protein
is barely there. It has to be this way, because enough electrons for a clear picture would destroy the protein. The way
out is to photograph a great many copies of it. If the pictures are laid exactly on top of each other, the protein is in
the same place in each and adds up, while the grain is different in each and cancels.

That is easy to say and hard to do. Every copy lies somewhere else in the ice, is turned another way, and moved a little
while it was photographed. The steps on this page find all that out, one thing after another: where the copies are, how
each one is turned, and how the microscope changed its picture. At the end, hundreds of thousands of poor pictures become
one sharp 3D map.

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/overview.html#demo-averaging) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). Simulated images of one view of beta-galactosidase (PDB 5A1A, 2 Å per pixel), with white noise 50 times as strong as the protein (a signal-to-noise ratio of 0.02, in power). The middle picture is the average, and the curve shows how much its details resemble those of the protein. With small errors the images are misplaced by about 8° and 5 Å. The blurring by the microscope's defocus is left out; [[The contrast transfer function|ctf]] shows it.


Three things to try:

1. **Add images, perfectly lined up.** The protein appears after ten or twenty and is clear after a few hundred. A hundred
   images make the noise ten times weaker, and it takes ten thousand to make it a hundred times weaker.
2. **Choose "Small errors".** The shape still appears, but the detail does not get sharp, even with 10,000 images. Finding
   the exact position and angle of every particle is what most of the processing is about.
3. **Choose "Not at all".** The noise fades just as fast, but what remains is a smooth disc.

## The route

A single-particle cryo-EM data set is a few thousand movies of a thin layer of ice in which copies of one molecule lie
in unknown orientations. Each copy is so faint that it can hardly be seen; the map comes from averaging tens of
thousands to millions of them, once their positions, orientations and the microscope's distortions are known. Every
job in Celeris estimates one of those unknowns from the data, or uses them to make a better average. This page walks
the route in the order the jobs usually run, says what each step estimates, and links to the page that explains it.
The concept pages ([[Fourier transforms, sampling and filters|fourier]], [[The contrast transfer function|ctf]], [[Projections and the central slice|projection]], [[Maximum likelihood and expectation-maximisation|likelihood]], [[Resolution: the Fourier shell correlation|fsc]], [[Symmetry and the asymmetric unit|symmetry]], [[Masks, B-factors and sharpening|masks-sharpening]])
hold the ideas every step shares.

## Why averaging works, and what limits it

An image $x_i$ of one particle is its projection plus noise. If $N$ images are aligned perfectly and averaged, the
signal adds coherently and the noise does not: the signal stays, the noise's standard deviation falls as
$1/\sqrt{N}$, and the signal-to-noise ratio (the ratio of the signal's power to the noise's) of the average grows as

$$\mathrm{SNR}_N = N\, \mathrm{SNR}_1$$

Figure 1 shows it for a projection of a small protein: invisible in one image at an SNR of 0.05, recognisable in the
average of 100, and close to the noise-free projection in the average of 1,000.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/averaging.png"><img src="figures/averaging.light.png" alt="Figure 1" width="100%"></picture>

*Figure 1.* Averages of 1, 10, 100 and 1,000 copies of one projection (adenylate kinase, the Cα atoms of PDB 1AKE as a density map, 1 Å per pixel), each copy with independent white noise at a signal-to-noise ratio of 0.05, and the noise-free projection.


At low resolution $\mathrm{SNR}_1$ is a few percent; at 3 Å it is far below one in a thousand, because the high
frequencies are damped by everything that blurs the images: beam-induced motion, radiation damage, the detector,
errors in the orientations, flexibility. Rosenthal and Henderson (2003) wrote this damping as one overall B-factor
($\exp(-B s^2 / 4)$ on the amplitudes, $s$ = spatial frequency) and found that the resolution $d$ reached with $N$
particles then follows

$$\ln N = \frac{B}{2 d^2} + c$$

So halving $d^2$ multiplies the number of particles needed by $e^{B/(2d^2)}$, with $d$ the starting (coarser)
resolution, and the B-factor decides how fast that cost explodes (Figure 2): from 3.5 Å to 2.5 Å it is a factor of 4.8 at
$B$ = 40 Å² and of 530 at $B$ = 160 Å². Most of the route below is about making $B$ smaller (better motion
correction, better CTF and pose estimates, cleaner particle sets), not about collecting more particles.
[[ParticleCurve: particles against resolution|particlecurve]] measures the line for your own refinement: random subsets reconstructed at their fixed poses,
$1/d^2$ against $\ln N$, slope $2/B$; [[Best micrographs: which micrographs gave the good particles|bestmicrographs]] measures it micrograph by micrograph.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/rosenthal-henderson.svg"><img src="figures/rosenthal-henderson.light.svg" alt="Figure 2" width="100%"></picture>

*Figure 2.* Left: the Rosenthal-Henderson line $1/d^2 = (2/B) \ln N + c$ for B-factors of 40, 80 and 160 Å², through 3.5 Å at 20,000 particles. Right: the same lines as the number of particles needed for each resolution.


## 1. Movies to micrographs

The detector records each exposure as a movie of dozens of frames. The sample moves under the beam (fastest in the
first frames) and is damaged by it (the high frequencies first).

- [[MotionCtf: from movies to micrographs with a fitted CTF|motionctf]] aligns the frames (one shift per frame, then a smooth local model on patches, as in MotionCor2, Zheng
  et al. 2017), sums them with **dose
  weighting** (each frame's frequencies weighted by how much of their signal the dose so far has left, Grant and
  Grigorieff 2015), and fits each micrograph's CTF: defocus, astigmatism and how far the Thon rings reach
  ([[The contrast transfer function|ctf]]; the search follows CTFFIND4, Rohou and Grigorieff 2015). It also reads the ice: the 3.7 Å water ring and the relative thickness from the exposure.
- [[Curate: which micrographs go on to picking|curate]] and [[Best micrographs: which micrographs gave the good particles|bestmicrographs]] keep the micrographs worth using: limits on CTF fit resolution, defocus, drift,
  ice; a micrograph with a bad fit poisons every particle cut from it.

## 2. Finding particles

- [[Pick and ManualPick: finding particles on micrographs|pick]]: a blob picker (the micrographs choose among disks and rings of the particle's size, and each
  micrograph's threshold comes from a copy of it with random phases) or a template picker (2D class averages or map
  projections at many in-plane angles) on a binned, phase-flipped micrograph; candidates keep their scores, so
  thresholds change without picking again. Hand picking (ManualPick) is on the same page.
- [[DeepPick: learned particle picking|deeppick]]: a network, either the general model that ships with Celeris or one trained on the particles of good
  2D classes (positive-unlabelled learning, as in Topaz, Bepler et al. 2019).
- [[TemplateMatch: high-resolution 2D template matching|templatematch]]: high-resolution 2D template matching with projections of a known map (Rickgauer et al. 2017;
  as implemented in cisTEM, Lucas et al. 2021), which also gives every pick an orientation and a depth in the ice.
- [[Filaments: tracing, drawing and learning filaments|filaments]]: filaments traced as polylines and cut into overlapping segments (helical data).
- [[Extract: cutting particle images out of the micrographs|extract]] cuts each pick out in a box large enough for the particle and its CTF-spread signal, normalises it on
  the background and Fourier-crops it to the pixel size you choose ([[Fourier transforms, sampling and filters|fourier]]).

## 3. 2D: sorting particles by what they look like

- [[Class2D: maximum-likelihood 2D classification|class2d]] is maximum-likelihood 2D classification (Scheres et al. 2005; RELION, Scheres 2012): every particle compared with every class at every in-plane
  angle and shift, classes rebuilt as CTF-corrected weighted averages, repeated ([[Maximum likelihood and expectation-maximisation|likelihood]]). Good classes show
  secondary structure; junk (ice, carbon edges, aggregates, empty boxes) falls into its own classes.
- Select keeps the particles of the classes you choose; its automatic mode proposes the classes that stand out by
  resolution and contrast, a choice to check, not to trust blindly. [[ClassAverages: 2D class averages again, from stored alignments|classaverages]] makes averages of any
  grouping, [[MapScore: particles against a map and against controls|mapscore]] scores particles against a map with phase-randomised controls, [[Sieve: particles ranked by their agreement with the map|sieve]] ranks them by their
  high-frequency agreement with a map.

## 4. 3D: from views to a map

- [[InitialModel: an ab initio 3D map|initialmodel]] builds a first map without any reference: the 2D class averages are placed on the sphere of
  orientations, then particles refine it by stochastic projection matching (after cryoSPARC's ab initio, Punjani et
  al. 2017); several models at once separate different structures.
- [[Refine3D: gold-standard 3D refinement|refine3d]] refines every particle's orientation and shift against projections of the map ([[Projections and the central slice|projection]]), with
  the two half sets kept apart (the gold standard, Scheres and Chen 2012; [[Resolution: the Fourier shell correlation|fsc]]) and a solvent mask made from the map every iteration
  ([[Masks, B-factors and sharpening|masks-sharpening]]). The symmetry is yours to choose ([[Symmetry and the asymmetric unit|symmetry]]).
- [[Class3D and HeteroRefine: sorting particles into 3D classes|class3d]] (3D classification and heterogeneous refinement) splits particles among several maps.
- [[Reconstruct: a 3D map from images at known poses|reconstruct]] makes the map of any particles at known poses, without searching; [[RebalanceViews: preferred orientation and thinning the crowded views|rebalanceviews]] deals with
  preferred orientation.

## 5. Particle corrections

Once a map is good, the particles can be corrected against it, and a new refinement then goes further.

- [[CtfRefine: per-particle defocus and the microscope's optics|ctfrefine]]: per-particle defocus, and global optics (beam tilt, higher-order aberrations, anisotropic
  magnification).
- [[Polish: per-particle motion and frame weighting|polish]]: per-particle motion through the frames and per-frame weights, from the movies.

A usual high-resolution loop is Refine3D, CtfRefine, Polish, Refine3D, and again while the resolution improves.
[[Gains by step: which correction improved the map|attributegains]] measures afterwards which of these steps improved the map, each at fixed poses with its noise.

## 6. Parts of the particle, and motion

- [[LocalRefine: a focused refinement of one region|localrefine]] refines a masked region about a pivot point; [[Subtract: particle images of one region|subtract]] removes the rest of the particle from the
  images; [[SymExpand: one pose per symmetry copy|symexpand]] makes one copy of every particle per symmetry operator, for asymmetric features.
- [[MultiBody: rigid parts of a flexible particle, refined apart|multibody]] refines rigid bodies; [[Modes3D and ModeMaps: modes of variation at fixed poses|modes3d]], [[Manifold3D: a non-linear latent space of the particles (experimental)|manifold3d]] and [[ModelMorph: an atomic model along a motion|modelmorph]] describe continuous motion.

## 7. Maps and models

- [[MaskCreate: soft masks from a map|maskcreate]] makes solvent masks by hand; [[Sharpen: B-factor, FSC weighting and local resolution|sharpen]] fits the B-factor and sharpens ([[Masks, B-factors and sharpening|masks-sharpening]]);
  [[DensityModify: half-map density modification|densitymodify]] improves a map from what protein density looks like, cross-validated between the halves.
- [[VolumeTools: operations on a map|volumetools]] resamples, flips the hand, aligns and combines maps; [[HelicalSearch: the helical symmetry of a map|helicalsearch]] finds a helical symmetry.
- [[FitModel: placing an atomic model in a map|fitmodel]] places an atomic model in the map, [[RefineModel: real-space refinement of an atomic model|refinemodel]] refines it, [[ModelValidate: how well an atomic model explains a map|modelvalidate]] scores the pair
  (map-model FSC, Q-scores, geometry), [[ModelMap: a map computed from an atomic model|modelmap]] makes a map from a model.

## Tomography

For cells and other crowded samples, a tilt series replaces the movie: [[Tilt motion correction and CTF: from tilt movies to tilt images|tomo-preprocess]] (motion and CTF per
tilt), [[Align tilt series: the geometry of every tilt|tomoalign]] (the tilt geometry), [[Reconstruct tomograms: weighted back-projection|tomoreconstruct]] (the tomogram), [[Pick in tomograms: template matching, spheres, filaments and a learned picker|tomopick]], [[Extract tilt stacks: particles as stacks of 2D images|tomoextract]]
(subtomograms as stacks of 2D tilt images), [[Subtomogram reconstruction and refinement on tilt stacks|tomorefine]] and [[Per-tilt CTF refinement and tilt polishing|tomoctfrefine]] (subtomogram averaging and per-tilt
corrections). The same concepts apply: each tilt image is a projection with its own CTF and dose.

## Judging a result

Three numbers recur on every page, and each has a trap:

- **Resolution** is the corrected masked FSC at 0.143 between half maps that never saw each other ([[Resolution: the Fourier shell correlation|fsc]]). A mask
  that is too tight, or half sets that share particles, make it optimistic. The directional FSC says whether it holds
  in every direction.
- **The B-factor** says how steeply the map's amplitudes fall; sharpening undoes it ([[Masks, B-factors and sharpening|masks-sharpening]]). Too much
  sharpening shows noise as detail.
- **The map against a model** (map-model FSC, Q-scores) is the independent check when a model exists; the half-map FSC
  can improve without the map getting better (e.g. after density-modified references).

## References

1. Rosenthal PB, Henderson R (2003) Optimal Determination of Particle Orientation, Absolute Hand, and Contrast Loss in Single-particle Electron Cryomicroscopy. *Journal of Molecular Biology* 333:721-745. [doi:10.1016/j.jmb.2003.07.013](https://doi.org/10.1016/j.jmb.2003.07.013)
2. Zheng SQ, Palovcak E, Armache JP, Verba KA, Cheng Y, Agard DA (2017) MotionCor2: anisotropic correction of beam-induced motion for improved cryo-electron microscopy. *Nature Methods* 14:331-332. [doi:10.1038/nmeth.4193](https://doi.org/10.1038/nmeth.4193)
3. Grant T, Grigorieff N (2015) Measuring the optimal exposure for single particle cryo-EM using a 2.6 Å reconstruction of rotavirus VP6. *eLife* 4:e06980. [doi:10.7554/eLife.06980](https://doi.org/10.7554/eLife.06980)
4. Rohou A, Grigorieff N (2015) CTFFIND4: Fast and accurate defocus estimation from electron micrographs. *Journal of Structural Biology* 192:216-221. [doi:10.1016/j.jsb.2015.08.008](https://doi.org/10.1016/j.jsb.2015.08.008)
5. Bepler T, Morin A, Rapp M, Brasch J, Shapiro L, Noble AJ, Berger B (2019) Positive-unlabeled convolutional neural networks for particle picking in cryo-electron micrographs. *Nature Methods* 16:1153-1160. [doi:10.1038/s41592-019-0575-8](https://doi.org/10.1038/s41592-019-0575-8)
6. Rickgauer JP, Grigorieff N, Denk W (2017) Single-protein detection in crowded molecular environments in cryo-EM images. *eLife* 6:e25648. [doi:10.7554/eLife.25648](https://doi.org/10.7554/eLife.25648)
7. Lucas BA, Himes BA, Xue L, Grant T, Mahamid J, Grigorieff N (2021) Locating macromolecular assemblies in cells by 2D template matching with cisTEM. *eLife* 10:e68946. [doi:10.7554/eLife.68946](https://doi.org/10.7554/eLife.68946)
8. Scheres SHW, Valle M, Nuñez R, Sorzano COS, Marabini R, Herman GT, Carazo JM (2005) Maximum-likelihood Multi-reference Refinement for Electron Microscopy Images. *Journal of Molecular Biology* 348:139-149. [doi:10.1016/j.jmb.2005.02.031](https://doi.org/10.1016/j.jmb.2005.02.031)
9. Scheres SHW (2012) A Bayesian View on Cryo-EM Structure Determination. *Journal of Molecular Biology* 415:406-418. [doi:10.1016/j.jmb.2011.11.010](https://doi.org/10.1016/j.jmb.2011.11.010)
10. Punjani A, Rubinstein JL, Fleet DJ, Brubaker MA (2017) cryoSPARC: algorithms for rapid unsupervised cryo-EM structure determination. *Nature Methods* 14:290-296. [doi:10.1038/nmeth.4169](https://doi.org/10.1038/nmeth.4169)
11. Scheres SHW, Chen S (2012) Prevention of overfitting in cryo-EM structure determination. *Nature Methods* 9:853-854. [doi:10.1038/nmeth.2115](https://doi.org/10.1038/nmeth.2115)
