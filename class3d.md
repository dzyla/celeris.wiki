# Class3D and HeteroRefine: sorting particles into 3D classes

## In plain words

A refinement treats all particles as copies of the same thing. Often they are not. Some have a partner bound and
others do not, a part of the protein is open in some and closed in others, and some are damaged. Averaged together,
the parts that differ become blurred or fade away.

**3D classification** makes several maps at once and lets every particle go to the map it fits best. This can separate
the different states, so that each can be seen clearly, and it can remove bad particles. A warning belongs to it: the
program always returns as many groups as you asked for, even when all the particles are the same. Two classes are a
discovery only if they differ in a way that makes sense and that appears again when the sorting is repeated.

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/class3d.html#demo-sorting) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). A 3D classification in three steps. In the sample, half of the 200 simulated pictures show the whole beta-galactosidase (PDB 5A1A), and half show one in which half a chain is missing. Computed in your browser. Step 1 shows a sorting after five rounds, so the two maps already differ. The pictures are shown without their finest detail, as they are compared. A picture that fits both maps is shared between them; its dot lies in the more probable group.


Three steps:

1. **Compare one picture.** The side is known, so both maps are shown from that side. The question is only which of them
   explains the picture better.
2. **Sort all pictures.** The start is a random split. A small accidental difference between the groups grows from round to
   round, because each map attracts the pictures that are like it.
3. **Check it.** The program returns two groups even when all pictures show the same protein. Sort twice: real groups come
   back, accidental ones mostly do not. Between any two of 12 starts, 88 to 100 % of the pictures ended up together again
   with two states, and 50 to 89 % (typically 62 %) with one. One repetition can mislead, so repeat more than once.

### In more depth: how the pixels vote

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/class3d.html#demo-classes3d) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). How a 3D classification decides. In the sample, half of the 300 simulated pictures show the whole beta-galactosidase (PDB 5A1A) and half show one in which half a chain is missing. Computed in your browser. Both maps are viewed from the direction of the picture. Where the two views differ, every pixel of the picture votes: blue for map 1, orange for map 2. The sum of the votes decides how much of the picture goes into each map; in the first rounds the votes count for less, so that chance does not decide. The picture is shown without its coarsest and finest detail, as it is compared. The directions are known to within a few degrees, as after a refinement. Class3D starts by default from the main differences it finds between the pictures, which works better than the random split used here.


The figure keeps every picture at its direction and only chooses the map, as **Class3D** does. **HeteroRefine** also
adjusts the direction for each map before it counts the votes. That helps when the states differ so much that the
directions from one common map are wrong.

Five things to try:

1. **Look at the first row, then press "Another picture" a few times.** Most of the picture does not matter for the
   decision. Only the places where the two maps differ count. At the start these are just noise.
2. **Press "One round" several times and watch the bars.** By chance, one map has a few more pictures of one state. It
   therefore shows that state a little more strongly, attracts more of its pictures, and the difference grows. The
   bars move apart into two groups, and "Where they differ" shows the missing piece.
3. **Tick "Show which state each picture is".** The two groups are the two states, with a few mistakes.
4. **Choose "One state only" and sort.** The bars split into two groups again, although all pictures show the same
   protein. Each picture recognises its own noise in the map that it is part of. The votes are weaker here (a typical
   sum is about 14, against 38), but with real data you have nothing to compare them with.
5. **Press "Sort from another random start", for both samples.** This is the test. With two real states, typically
   97 % of the pictures end up together again; 2 of 12 starts got stuck half way. With one state it is typically 61 %.

## The problem

A consensus refinement assumes every particle is the same structure. Most samples are not: a ligand is bound or not,
a domain sits in two places, some particles are damaged or not particles at all. **3D classification** (Class3D) and
**multi-model refinement** (HeteroRefine) fit several 3D maps at once and give every particle to the map that explains
it best. Class3D keeps each particle at its consensus pose and only chooses the class (the maximum-likelihood
classification of Scheres 2012, without alignment); HeteroRefine also refines each particle's pose in every class
(heterogeneous refinement, Punjani et al. 2017). Each image $x_i$ is a projection of one of $K$ unknown maps $V_1 \ldots V_K$, which one being
unknown. With the labels known, each class would be an ordinary reconstruction ([[Reconstruct: a 3D map from images at known poses|reconstruct]]); with the maps
known, each label would be a comparison. Neither is known, so both are estimated by expectation-maximisation
([[Maximum likelihood and expectation-maximisation|likelihood]]): compare every particle with every map (E-step), rebuild every map from the particles it got
(M-step), repeat.

## The idea in simple terms

Imagine sorting thousands of blurred photographs of two kinds of car that differ only in their wing mirrors. If the
photographs are compared as wholes, the sorting follows whatever differs most between them: the angle of the front
wheels, the lighting, the noise. A card with a hole cut out over the wing mirror, laid on every photograph, makes the
sorting follow the mirrors. That card is the **focus mask** of a focused classification, and removing the rest of the
car from each photograph first (**signal subtraction**) keeps the rest from leaking through the hole's soft edge.

Two difficulties make 3D classification harder than it looks:

- **The start.** The classes must begin different. If they start as random subsets of one population, their maps
  differ only by noise, and the iterations have to amplify that noise into the real difference. At low signal they
  often amplify the noise instead and split by it.
- **Self-attraction.** A particle in class $k$ is part of class $k$'s reference, so it agrees with that reference a
  little more than with the others. Hard classification therefore freezes any first partition: a population with no
  heterogeneity at all still ends in $K$ stable, plausible-looking classes with confident posteriors (about 0.8). The
  main run cannot tell; a test on independent particles can (`check_halves` below).

## The model

**Likelihood at a fixed pose.** In Class3D the pose $(A_i, t_i)$ of every particle is the consensus one. Over the
frequencies $f$ up to the E-step resolution `res_a`, with the particle's CTF $c_i$ ([[The contrast transfer function|ctf]]), its projection operator
$\mathcal{P}_{A_i}$ ([[Projections and the central slice|projection]]) and a noise power $\sigma^2(f)$ per shell:

$$\ell_{ik} = -s \sum_f h_f\, \frac{|x_i(f) - c_i(f)\, e^{-2\pi i f \cdot t_i}\, \mathcal{P}_{A_i}[V_k](f)|^2}{\sigma^2(f)}$$

$h_f$ is the half-plane weight (the $k_x = 0$ column holds each frequency and its mate, so it counts half) and $s$ the
share of the box inside the particles' soft circular mask: masked images hold only that share of independent Fourier
coefficients, and without $s$ the posteriors would be far too confident. The posterior over the classes, with class
priors $\pi_k$ and a temperature $\tau$:

$$p_{ik} = \frac{\pi_k\, \exp(\ell_{ik} / \tau)}{\sum_l \pi_l\, \exp(\ell_{il} / \tau)}$$

The noise spectrum $\sigma^2$ is the residual power against each particle's best class, re-estimated every iteration.

**The references.** Each class is reconstructed as two half maps from the particles' gold-standard halves ([[Resolution: the Fourier shell correlation|fsc]]);
the reference is their average, filtered shell by shell with the class's own half-map FSC and a regularisation
parameter $T_{reg}$ (`reg_t`; Scheres 2012):

$$\hat{V}_k(q) \leftarrow \hat{V}_k(q)\, \frac{T_{reg}\, \mathrm{SSNR}}{1 + T_{reg}\, \mathrm{SSNR}}$$

$$\mathrm{SSNR} = \frac{2\, \mathrm{FSC}}{1 - \mathrm{FSC}}$$

$T_{reg} = 1$ is the Wiener filter; larger values trust the data more, with more detail and more overfitting of small
classes. The default is 4, the value RELION uses for 3D classification. The reference is then multiplied by the
particle sphere, and by the focus mask when one is given.

**Hard or soft.** By default (`soft` off) each particle goes into its best class only; soft assignment weights it into
every class by $p_{ik}$. On a simulated two-state mixture (30 / 70 %) hard assignment put 0.93 and 0.85 of the
particles in the right class at two noise levels, soft assignment 0.91 and 0.81. From starts whose classes differ by
noise only (random subsets, consensus plus noise) the first iterations are kept soft by the temperature: $\tau_0$ is
chosen so the typical particle is about 60 / 40 between its two best classes, and $\tau = \tau_0^{1 - u}$ falls to 1
over the first half of the iterations ($u$ the fraction of that half done).

**The variability start** (`init` variability, the default). Instead of random subsets, the classes start from the
main directions in which the particles differ from the consensus map $C$, found by EM-PCA over all particles at once
(probabilistic PCA of the density; Tagare et al. 2015, Punjani and Fleet 2021). Every particle's residual against the
consensus, with a least-squares scale $s_i$,

$$r_i = x_i - s_i\, c_i\, e^{-2\pi i f \cdot t_i}\, \mathcal{P}_{A_i}[C]$$

is computed once, and a component $D$ is found by alternating the coefficient of each particle and the
reconstruction from the coefficient-weighted residuals, a power iteration on the covariance of the residuals:

$$a_i = \frac{\langle r_i,\, c_i \mathcal{P}_{A_i}[D] \rangle}{|c_i \mathcal{P}_{A_i}[D]|^2}$$

$$D \leftarrow \frac{\sum_i a_i\, \mathcal{P}^T_{A_i}[c_i\, r_i]}{\sum_i a_i^2\, \mathcal{P}^T_{A_i}[c_i^2]}$$

Up to $\min(K - 1, 4)$ components are found, each orthogonal to the consensus and the earlier ones and Wiener-filtered
like the consensus (a component cannot be finer than the map it varies); each residual is deflated by a component
once found, so the images are read only twice. The coordinates $a_i$ of all particles are then cut into $K$ groups by
a Gaussian mixture in which every row carries its own measurement noise $N_i$ (from its CTF and the noise; extreme
deconvolution, Bovy et al. 2011):

$$a_i \sim \sum_k \pi_k\, \mathcal{N}(\mu_k,\, V + N_i)$$

with one intrinsic spread $V$ shared by the classes. k-means on such coordinates cuts a single round cloud into $K$
equal pieces whatever the data hold; the mixture lets the classes keep the sizes the coordinates show. Any starting
class below $\max(20, 1\,\%)$ of the rows, or below half that in either half set, is refilled with the rows nearest
its centre, so no class starts with an empty half map.

The components are found from the frequencies to `var_res_a` (20 Å) only; the E-step compares the particles to
`res_a`. A state held by few particles adds a variance $p(1-p)|\Delta|^2$ ($p$ its share, $\Delta$ its difference
from the mean map) that falls below the main directions of the noise when many frequencies are included, so the
first component found over the whole E-step band can be a direction of noise alone. On simulated two-state mixtures
of 40,000 particles at SNR 0.01 with a 5 % minority, the start over 8 Å split the particles 50 / 50 by noise (adjusted
Rand index 0.000, 3 seeds) and the start over 20 Å found the minority (0.643). The **adjusted Rand index** (ARI)
measures the agreement of two partitions: 1 for identical, 0 for the agreement of chance.

**References without the particle** (`loo_folds`, `diff_filter`, `split_merge`; without a focus mask). A particle
that is part of the reference it is compared with fits that reference by its own noise as well: with a class of
20,000 particles that favours the particle's current class by 1.7 - 2.9 nats, enough to hold whatever partition the
first E-step makes. The particles are therefore split into `loo_folds` random folds (every copy of one image, such
as a symmetry copy, in the same fold), and a particle of fold $f$ is compared with references reconstructed without
fold $f$ (its half set's map without the fold, averaged with the other half set's map). Each class reference is then the classes' mean $\bar{V}$ (filtered by its half-set FSC as above)
plus the class's difference from it, filtered by the half-set FSC of that difference:

$$V_k^{ref} = F_{\bar{V}} \bar{V} + \frac{2 FSC_{\Delta k}}{1 + FSC_{\Delta k}} (V_k - \bar{V})$$

Noise that one class reference has and the others have not enters every comparison at every frequency, while the
classes differ at few of them; the filter keeps a difference only where its two half sets agree. On simulated
two-state mixtures (40,000 particles, SNR 0.01, at the true poses) one E-step against the true maps classifies as the
Bayes classifier does (ARI 0.855 against 0.854), one against references rebuilt from the true labels with the particle
inside them 0.938 (its own noise), without it 0.755, and without it with the filtered differences 0.816. After the
EM, `split_merge` (off by default) tries up to that many moves: the two classes that cost least to merge become one and the class whose own
variability coordinates hold two populations (by BIC) is split in two; the EM runs again from there and the move is
kept only when the particles' log-likelihood against references without them rises.

**Focused classification.** With a focus mask $m$, only the masked region of the references is compared, and
(`subtract`, on by default) every particle first loses the projection of the consensus outside the mask, at its pose:
the signal subtraction of [[Subtract: particle images of one region|subtract]], on the fly. The class maps are always reconstructed from the original, whole
particles. Figure 1 shows why the mask matters when the particles vary in more than one place.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/class3d-masked.svg"><img src="figures/class3d-masked.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* Why a focus mask chooses the difference that is classified. 3,000 simulated 2D particles (64 pixels, white noise): a fixed core, an arm at a random position, and in half of them (state B) a small domain inside the mask (orange). Middle and right: the coordinate of every particle along the first principal component of the particles' variability, computed over the whole image and inside the mask only, by true state, and the share of particles right when that coordinate is cut in two. Over the whole image the main variability is the arm; inside the mask it is the domain.


**Symmetry expansion** (`sym_expand`, for example D2). Every particle is classified once per symmetry-related pose
$A_i S_j$ ($S_j$ in the group), each copy on its own and in C1 ([[SymExpand: one pose per symmetry copy|symexpand]]). With a focus mask on one subunit, each
copy looks at a different subunit, so the classes say which subunits are in which state; the table has one row per
copy (column `copy`). A SymExpand job's poses give the same rows. Symmetry, imposed or expanded, is always the user's
choice: it is never applied unless the user states it.

**HeteroRefine** ([[Refine3D: gold-standard 3D refinement|refine3d]] with $K$ models). Every particle has a pose in every class; each iteration searches the
pose locally in every class, and the particle goes to the class whose best pose scores best. All classes are compared
at the same resolution, that of the worst live class, so a class with more particles (a cleaner reconstruction) does
not win particles just for being less noisy. A class left with fewer than $\max(50, 1\,\%)$ of the particles is merged
into the others (its particles go to the class that fits them best next). The references come from the user: maps (a
job, or "job:class"), a map repeated (each copy gets 5 % independent noise so the copies can separate), or `decoy`:
the first map with its phases randomised beyond `decoy_res_a` and each shell's amplitude restored, which has the
map's size and power but no structure, a bin for particles that fit no structure. Every reference is scaled to the
data at low resolution.

**Without poses** (particles from a 2D selection, `poses` none; `global_search` on). Nothing is known about the
orientations, so every particle searches all orientations $R$ and, around its extraction centre, shifts $t$ up to a
tenth of the particle diameter (step `global_res_a` / 2) against every reference at `global_res_a`, and starts in the
class $k$ with the highest $\max_{R,t} \log p(x_i \mid V_k, R, t)$ - the start of cryoSPARC's heterogeneous refinement
for 2D-selected particles. The search scores each hypothesis at the reference's own scale, so the references' scales
decide which one a particle prefers. The first reference is scaled to the data from the poses that 2,000 particles
find in the same search (no poses to scale it by), the others to its amplitudes; then, twice, those 2,000 particles
search every reference, each goes to the reference it fits best, and each reference is scaled again on its own
particles at the poses they found (`scales_by_members`). A repeated reference takes the scale of its first
occurrence (copies of one map tie on every particle), and a decoy the scale of the map it is made from. Matching the amplitudes alone leaves the choice to the power
each object has in the search band: on a simulated set of 300 particles, an object and the same object with an extra
domain (60 / 40, `global_res_a` 16 Å, `res_start_a` 8 Å), the domain's class was emptied in all of 6 simulated data
sets (class accuracy 0.61 on average); with the scales fitted on each class's particles its share was within 0.01 of
the true share (0.35 - 0.42) in every data set (accuracy 0.99), and over 36 such conditions (two pairs of objects,
`res_start_a` 8 / 10 / 12 Å, 6 data sets) the mean accuracy was 0.962, and 0.881 with the amplitudes matched
alone. The half sets are split at random, as a
[[Refine3D: gold-standard 3D refinement|refine3d]] from a map alone, after duplicate picks are removed; both halves are searched against the same
references, so the half-set record lists that search's resolution as shared. The classes start from the references:
the start from a classification at the poses (`start` classes) and `final_classes` need input poses.
The search grid is the costly part: on EMPIAR-10076 (80,511 particles, box 128 at 3.27 Å/px, five references from
[[InitialModel: an ab initio 3D map|initialmodel]], one RTX 4500 Ada GPU) it took 1,501 s of the job's 1,856 s with 69 shifts up to 34 Å, and the
classes agreed with the published five-class assignment with an adjusted Rand index (ARI) of 0.38; the same
references started at the ab initio job's own poses gave 0.11, with two classes emptied. The shift step is
`global_res_a` / 2: on simulated mixtures of 40,000 particles (two states 50/50, three states 60/30/10) a step of
`global_res_a` / 4 gave ARI 0.603 and 0.261 against 0.578 and 0.273, at 2.2-2.3 times the run time. The search runs
once: further whole-sphere searches in every class at iterations 2 and 3 changed the ARI by +0.010 and +0.001 on the
simulated mixtures and lowered it from 0.38 to 0.34 on EMPIAR-10076. Without poses the classes reach ARI 0.58 and
0.27 on the simulated mixtures, against 0.59 and 0.22 at the true poses with the same reference start, and 0.81 and
0.64 when the classes start from a classification at the true poses: where a refinement has poses, the start from
classes at them is the better route.

**Start from classes** (`start` auto, the default). When every reference is the same map and the
poses come from a job, the references only set $K$: the classes start from a Class3D classification at those poses
(its variability start and E-step at `start_res_a`, 8 Å), the refinement begins at that resolution without a global
search, each particle's class is chosen with the classes' populations as the prior (`class_prior`), and at the end
the start classification's classes and the input poses are kept (`final_classes`). A Class3D partition at the
refined poses, scored against the start's at the input poses with the same rule (one E-step, references without each
particle's fold, each partition's own class shares as the prior), was chosen on 7 of 22 benchmark runs (the 10 % class
of h1 on 3 seeds, h2 on 2 of 3, EMPIAR-10076 on 2 of 4) and was worse on every one (h1 ARI 0.612 / 0.609 / 0.602 ->
0.585 / 0.579 / 0.589, EMPIAR-10076 0.811 -> 0.761 and 0.798 -> 0.735), so it is not used. $K$ copies of one map
differ by noise only, and the first comparison
against them sorts the particles by that noise: on simulated mixtures at the true poses (40,000 particles, SNR 0.01)
the start from copies gave ARI 0.000 - 0.006, the start from classes 0.81 (50 / 50), 0.83 (80 / 20), 0.82 (95 / 5) and 0.64
(60 / 30 / 10), and EMPIAR-10076 0.603 against 0.747 (4 seeds) - the start classification's numbers. Its half sets
were assigned against shared references to `start_res_a`, so the class FSCs are selection-dependent and the half-set
check cannot confirm classes that differ only at lower resolution. The start from classes with a comparison of the
start classification and the final partition took 7 - 27 % longer than the start from copies (median of 3 runs on an
idle RTX PRO 4000, copies / classes with the comparison: 58.1 / 66.6 s on the 50 / 50 mixture, 71.9 / 77.2 s on the
60 / 30 / 10 one, 278.9 / 353.5 s on the EMPIAR-10076 subset); the job keeps the start classification and does not run
that comparison's two classifications.

## Which tool for which difference

The tools were compared on cases with a known answer (simulated) and on two public data sets with published classes.
The simulated particles carry the views, defocus values and per-frequency signal-to-noise ratio of a refinement of
EMPIAR-10204 (beta-galactosidase, 4,452 particles); their states are built from the deposited model PDB 6CVM and
differ only inside a mask; 50,000 particles per case; every method starts from one C1 Refine3D consensus of the
particles, so the poses carry realistic errors. Scores are the ARI against the true states, mean of two seeds:

| States (50 / 50 unless noted) | Class3D, no mask | Class3D, mask (subtract on) | Class3D, mask, `sym_expand` D2 | HeteroRefine | Modes3D clusters | Bayes classifier with the true maps, at the consensus poses |
|---|---|---|---|---|---|---|
| a domain of 5 % of the mass absent | 0.193 | 0.405 | 0.536 | 0.002 | 0.434 | 0.449 |
| 10 % absent | 0.575 | 0.641 | 0.774 | 0.005 | 0.651 | 0.679 |
| 30 % absent | 0.917 | 0.921 | 0.953 | 0.842 | 0.845 | 0.941 |
| a 3 % partner, bound in 20 % | -0.001 | 0.248 | 0.230 | 0.001 | 0.238 | 0.281 |
| a 3 % partner, bound in 50 % | 0.014 | 0.214 | 0.302 | 0.000 | 0.207 | 0.258 |
| a 7 % domain turned by 10° | 0.001 | 0.240 | 0.569 | 0.000 | 0.237 | 0.241 |
| a 7 % domain turned by 15° | 0.382 | 0.496 | 0.765 | 0.006 | 0.492 | 0.493 |

With `sym_expand` a particle is counted in a state when any of its copies is classed so. What the comparison shows:

- **Masked Class3D with subtraction is the tool for a small, known region.** It is within 0.05 of the Bayes
  classifier given the true maps at the same poses on every case: what limits it is the precision of the consensus
  poses, not the classifier. With the true poses the same Bayes classifier reaches 0.78 to 0.92 on the domain cases;
  a sub-degree pose error of the whole particle is large next to the difference of a 3 to 7 % region.
- **Subtraction matters.** With the mask but `subtract` off the scores fall and the runs become unstable (partner in
  20 %: $-0.002$ against 0.248; turned by 10°: 0.000 to 0.226 between seeds against 0.240).
- **A particle of higher symmetry refined in C1** may have its odd region aligned at another symmetry copy (8 to 62 %
  of the asymmetric state's particles here). Classifying the copies (`sym_expand`) recovers most of it.
- **HeteroRefine does not find small masked differences.** Started from $K$ copies of the consensus, it stayed at
  ARI 0.006 or below on every case but the 30 % domain (0.842), and also on a 5° turn of the domain. Given the focus
  mask as its refinement mask it does no better (0.009 to 0.668), because the same mask then also drives the
  alignment, and the region alone cannot align the particle. Its own half-set check reports these splits as noise.
  Use HeteroRefine for large differences, for junk removal with decoy references, and for states that need their own
  poses; use masked Class3D for a region.
- **No heterogeneity**: on a one-state control (K 2), masked Class3D split off 2 to 3 % of the particles as a false
  class; classified again from each half set alone with its own consensus, the split did not come back (ARI 0.002).
  RELION 4.0's masked classification without alignment (Kimanius et al. 2021) on the same particles, mask and
  consensus was level with masked Class3D where the region was large or moved far (10 % domain 0.601, 30 % 0.941,
  15° 0.477) and emptied one class to 0.6 to 1.5 % of the particles on the 5 % domain, both partner cases, the 5° turn
  and the control.

On public data:

- **EMPIAR-10076** (bacterial ribosome assembly intermediates; 80,509 particles with five published classes of 1.8 to
  37 %, published consensus poses, K 5): Class3D without a mask agreed best with the published classes (ARI 0.759),
  with a mask on the varying region 0.720, Modes3D clusters 0.671, HeteroRefine 0.658, RELION 4.0 with the mask 0.711.
  The 1.8 % class was found (recall 0.92) but merged with others by Class3D, and missed by HeteroRefine (recall 0.01).
  Where the classes differ by whole regions, the mask adds little.
- **EMPIAR-10180** (pre-catalytic spliceosome, 139,715 particles, K 3, a mask on the SF3b region): no per-particle
  labels are published. Class3D's classes reproduced in both half sets and followed the published latent coordinates
  of the particles best (unmasked); HeteroRefine with the mask gave classes that carry no more of that information
  than their sizes.

## The algorithm

Class3D:

1. Read the consensus poses and half sets and load the particles (the images of every 3D job: [[Refine3D: gold-standard 3D refinement|refine3d]]); the
   alignment reads them through a soft circle 1.5 times the particle radius. The poses of a re-centring Subtract job
   are moved into its region's frame, as LocalRefine does ([[LocalRefine: a focused refinement of one region|localrefine]]).
2. Iterate on a small box whose Nyquist frequency is just beyond `res_a`: the E-step uses nothing finer.
3. Start: variability labels (above), random subsets, or the consensus map low-passed to `res_a` with independent
   noise per class. A start from labels begins with one M-step; a start from maps begins with a first noise estimate.
4. Iterate up to `n_iter` times: E-step (log-likelihoods against the references without each particle's fold, fold by
   fold; posteriors, noise spectrum, class priors $\pi_k$ = the mean assignment), M-step (two half maps per class, a few classes per pass so the GPU holds one or two classes at a time,
   references filtered with $T_{reg}$ and masked). Stop when fewer than 1 % of the particles change class (0.5 % without `loo_folds`), the
   temperature is 1 and at least 3 iterations ran.
5. Final half maps of every class at the working box; the corrected FSC in a sphere, the map FSC-weighted; per class a
   solvent mask, the set of FSC curves, the directional FSC and, with `sharpen`, sharpening and local resolution.
6. `split_merge`: merge / split moves, each a new EM from the moved labels, kept when the held-out log-likelihood
   rises.
7. `check_halves`: classify each half set again on its own and correlate their class differences (below).

HeteroRefine:

1. Read particles and poses; build the references (maps resampled to the working box, decoys, amplitudes matched
   between 2 and 1 times `res_start_a`, without poses then each scaled on the particles it wins, repeated maps with
   noise), each low-passed to `res_start_a`. With `start`
   classes (auto: $K$ copies of one map with poses from a job), the classes instead start from a Class3D
   classification at the poses, its maps low-passed to `start_res_a`, and the refinement begins there.
2. `global_search` (on; start references only): every particle searches all orientations against every class at
   `global_res_a` and starts in the class it fits best; this is needed when the references are in different frames
   (separate ab initio runs).
3. Refine with $K$ models for `n_iter` iterations: local search per class, class choice (hard; or soft, with a
   temperature that starts where the typical particle is about 60 / 40 and falls over the first half of the
   iterations to 2 against the full log-likelihood), merging of tiny classes, per-class solvent masks (`mask`).
4. With start classes and `final_classes`, the start classification's classes, maps and the input poses are kept
   (a Class3D partition at the refined poses, chosen by held-out fit, was worse on every benchmark run where it won).
   Its half sets were assigned against shared references to `start_res_a`, so the record calls the class FSCs
   selection-dependent; with `drop_frac`, a view limit or a set `mask` the step is not applied.
5. Per class: half maps, the corrected FSC in its mask, the set of FSC curves, and the half-set reproducibility of the
   class differences. With `class_refine_iters`, each class is then refined alone at its own resolution.

## In the code

The reference filter: look for the factor 2 of the full set's SSNR (a half-set reference would use 1).

<details><summary><code>celeris.class3d._ssnr_filter</code> · celeris/class3d.py:77 · 6 lines</summary>

```python
def _ssnr_filter(fsc_: torch.Tensor, reg_t: float, half_set: bool = False) -> torch.Tensor:
    """Per-shell reference filter T SSNR / (1 + T SSNR), SSNR from the half-set FSC: of the full set (2 FSC / (1 - FSC))
    or, for a half-set reference, of a half (FSC / (1 - FSC))."""
    f = fsc_.nan_to_num(0).clamp(0, 0.999)
    ssnr = (1 if half_set else 2) * f / (1 - f)
    return reg_t * ssnr / (1 + reg_t * ssnr)
```

</details>

[celeris/class3d.py lines 77-82 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/class3d.py#L77-L82)

The whole classification. The nested functions carry the steps: `variability_labels` (the residual store in half
precision, the power iteration with `ci` the coefficients and `acc` the reconstruction from them), `estep` (the
log-likelihood `-ll_scale * d2` per class with the half-plane weight in `isig`), `mstep` and `backproject` (half maps
per class, solved, `make_ref`), and the loop with the temperature `T` and the stopping rule.

<details><summary><code>celeris.class3d.classify</code> · celeris/class3d.py:450 · 977 lines</summary>

```python
def classify(clf, idx: torch.Tensor, A: torch.Tensor, t: torch.Tensor, n_classes: int, res_a: float, *,
             rows: torch.Tensor | None = None, half: torch.Tensor | None = None, sym: str = "C1", n_iter: int = 25,
             z0: torch.Tensor | None = None, init: str = "variability", init_maps: list | None = None,
             init_noise: float = 0.05, reg_t: float | None = 4.0, focus: torch.Tensor | None = None,
             subtract: torch.Tensor | None = None, soft: bool = False, priors: bool = True,
             relax_ops: torch.Tensor | None = None, box: int | None = None, final_box: int | None = None,
             min_change: float | None = None, seed: int = 0, anneal: bool | None = None, cross_half: bool = False,
             ll_scale: float | None = None, start_cluster: str = "mixture", var_starts: int = 4, var_probe: int = 3,
             var_res_a: float | None = None, helical=None, loo_folds: int = 0,
             estep_mask: bool = True, init_lowpass: bool = True, diff_filter: bool = False, diff_t: float = 1.0, split_merge: int = 0, split_merge_iters: int = 8,
             pi_from_z0: bool = False, start_core: float = 0.0, live: bool = True, log=print) -> Class3DResult:
    """3D classification of particles idx (host indices into clf) at fixed poses.

    rows: particle (index into idx) of each row (symmetry expansion: every particle several times, with A and t
    per row; rows of one particle next to each other); default one row per particle. A (R, 3, 3), t (R, 2) A.
    half: (n,) gold-standard half of each particle (default a random split, seed). sym: symmetry imposed on the
    class maps. Initialisation: the labels z0; else init_maps (K real maps in the units of the particle spectra at
    their box, e.g. the consensus scaled to the data), each low-passed to res_a with independent noise (init_noise x
    its standard deviation in the sphere); else init="variability" (labels from the main directions of variability
    of the residuals against the consensus, variability_labels) or "random" (random particle subsets). anneal (None:
    for random subsets and init_maps, whose first classes differ by noise only): the first posteriors are kept soft
    (typical particle ~60/40), the temperature falls to 1 over the first half of the iterations. reg_t: RELION's T
    (None: every reference low-passed to res_a instead, the ab initio behaviour). focus: mask (real, any box) applied
    to the references (only that region is compared); subtract: consensus map (units of the particle spectra) whose
    part outside the focus mask is subtracted from every particle at its pose before comparing. soft:
    posterior-weighted reconstructions (else each row in its best class, once annealed); priors: class priors in the
    posterior. cross_half: each row compared with the other half-set's reference only (no self-attraction; measured
    worse: the smaller class's noisier reference loses every particle, CB1 K 4 at 8 A -> 90,953 / 0 / 4 / 0, a
    simulated two-state set the same). ll_scale: log-likelihood factor (None: the share of the box inside the particles' soft circular mask -
    masked images have that share of independent Fourier coefficients, so the posteriors are calibrated). relax_ops:
    (S, 3, 3) operators of a (pseudo-)symmetry: each row is also tried at A @ R and keeps its best per class (the
    first reconstruction puts every row at all of them). box: box of the iterations (default: Nyquist just beyond
    res_a); final_box: box of the final maps (default clf.bmax). start_cluster (init "variability"): "mixture"
    (mixture_starts: the classes keep the sizes the coordinates hold) or "kmeans" (equal pieces of a
    unimodal cloud). Simulated 30/70 two-state sets (40k particles, 12 A): K 2 ARI 0.43 -> 0.52 at noise 6 (true
    labels as the start: 0.58), 0.11 -> 0.23 at noise 10 (0.31; sizes 12.1k / 27.9k, true 12k / 28k); K 4: share of
    particles in a class of their state 0.858 -> 0.843 (noise 6), 0.72 -> 0.71 (noise 10); one-state sets: equal
    classes either way. var_starts / var_probe: each variability component starts from var_starts random directions,
    var_probe passes each, and the one whose coefficients explain the most chi^2 (the variance along it, which the power
    iteration maximises) runs the rest of the passes. One start per component stayed off the main
    direction now and then: a simulated 50/50 set (6,000 particles, noise 3) had one half set in 20 seeds classified at
    chance (half-set r 0.30 instead of 0.95); four starts: 20 of 20 right, r 0.95. Variability start ~1.5x the time
    (CB1 91k, K 4: 11 -> 17 s, half-set check 7 -> 10 s); one-state sets stay unreproduced
    (simulated r 0.01-0.04, CB1 r <= 0.02).

    Not tried with success: a coarse-to-fine E-step, the PCA at 20 / 30 A, a measured
    self-term taken out of each row's own class (= cross_half: collapse), classes as the consensus plus a
    half-set-filtered difference (no collapse, no gain - while each particle was in its references; with loo_folds it
    is diff_filter), soft EM with or without priors. Even from the true maps the
    hard iterations drift from the true labels at low SNR (noise 10: ARI 0.27 after one E-step, 0.02 - 0.11 at the
    end): classes mix, their difference shrinks, assignments get worse. Whether the classes are in the data at all
    is half_reproducibility's question.

    var_res_a (None: res_a): the variability start's components (variability_labels)
    are found from the frequencies to var_res_a only; the E-step keeps res_a. The power iteration finds the top
    eigenvectors of the residuals' covariance, and with many frequencies a state held by few particles stays below
    the noise's own top directions: in a simulated heterogeneity benchmark, a 95/5
    two-state set of 40,000 particles - at 8 A the first component split it 50/50 by noise (ARI 0.00, then frozen), at
    20 A it found the minority (ARI 0.62, 1,646 of 2,000 particles; one seed, development run). The Class3D job's
    default (Class3DSettings version 2); a value not coarser than res_a is the start over res_a. The start then works
    at its own box (Nyquist just beyond var_res_a): the same frequencies, ~5x less time (variability_labels).

    loo_folds (RESEARCH, 0 = off): every row is compared with references that hold none of its own noise - the
    particles are split into loo_folds random folds (a particle's copies in one fold), and a row of fold f is scored
    against each class's reference made without fold f (its half map without the fold, averaged with the other half's
    whole map). A row is otherwise part of the reference it is compared with, and in hard EM that self-term holds any
    first partition (heterogeneity benchmark: from the true partition one E-step scores ARI 0.94 on a 50/50 set whose
    Bayes classifier with the true maps reaches 0.86). The final maps are made from every particle as before. The
    references of a fold are made in the E-step, fold by fold, from the classes' accumulators less that fold's (one
    more back-projection of the particles per iteration; the memory of a few classes' accumulators, not K x folds).
    diff_filter (RESEARCH, off): each class's reference is the classes' mean (weighted by their particles, filtered as
    a reference by its own half-set FSC) plus the class's difference from it filtered by that difference's own
    half-set FSC (diff_t SSNR / (1 + diff_t SSNR), diff_t 1: the Wiener filter of the difference). Noise in a class
    reference that is not in the others adds to every comparison over all frequencies, where the classes' difference
    has signal only at some: with the true maps as references one E-step reaches the Bayes classifier (50/50 set, ARI
    0.855 vs 0.854), with the true partition's reconstructions (20,000 particles a class, no self-term) 0.755.
    start_core (RESEARCH, 0 = off; variability start with the mixture): the first M-step reconstructs each starting
    class from its core only - the rows whose mixture posterior of their class is at least start_core (and the rows reseed_small moved);
    the other rows enter from the first E-step on. 0: every row. A starting class that holds a small state together
    with the edge of a large state makes a reference partly like the large state, which then gathers more of it every
    iteration (EMPIAR-10076's 1.8 % class: 1,917 -> 2,871 particles in 3 iterations, from the 37 % class; started from
    the published labels the EM keeps it clean). Not a default: without START_CORE_MIN, with more classes than states
    the spare classes' cores were empty and the classification collapsed into one class (held-out spike 95 / 5 and TRPV1
    90 / 10 at K 4: ARI 0.786 / 0.978 -> 0.000 / 0.007); with it (v2), level with the default on eight new held-out
    arms (70S and TmrAB pairs at 90 / 10 and 97 / 3, K 2 and 4) - EMPIAR-10076 K 5 minority F1 0.531 -> 0.711 (6 seeds,
    development) did not carry over.
    estep_mask / init_lowpass (RESEARCH): the E-step's images with the alignment circle (default) or as loaded;
    init_maps low-passed to res_a (default) or not.

    helical (filament segments): a helical.HelicalRefine - every class map gets the screw symmetry (its rise / twist /
    point group, helical.symmetrize_helical in real space) after each solve, the components of the variability start
    too; the references are masked by the cylinder over the whole box and the FSC by the cylinder tapered to the central
    z_percentage (helical_masks) instead of the sphere; with its per-particle filament (and track) a filament (or a
    window along it, class_unit) is one class: its segments' evidence summed (helical.filament_class_evidence).

    split_merge (RESEARCH, with loo_folds, K >= 3, one row per particle): after the EM, up to this many moves - the
    two classes that cost least to merge (by the final posteriors) become one, the class whose particles a two-class
    classification of their own splits with the most evidence (its variability start's mixture log-likelihood gain)
    becomes two (only a class whose own variability coordinates hold two populations by BIC), and the EM runs again
    from those labels for at most split_merge_iters iterations; the move is kept when the held-out log-likelihood
    rises (against the converged run: a move must win in fewer iterations).

    live: the iterations and the final class maps go to the job's live view (abinitio._live); False for runs that are
    not the job's own classification (the half-set check, split_merge's trial splits, HeteroRefine's scoring runs):
    their iterations and FSC curves are not the job's history. The final point carries no resolution - the returned
    `res` is the sphere's, and the jobs report each class in its solvent mask (report_class_mask)."""
    if split_merge and helical is not None:
        # (its candidate splits classify a class's segments alone, without the helical symmetry and filament grouping)
        log("[class3d] split_merge: not with helical classes (left out)")
        split_merge = 0
    if split_merge and int(n_classes) >= 3 and loo_folds and rows is None and init_maps is None:
        return _split_merge(dict(locals()), log)
    dev = clf.dev
    box_a, diam = clf.box_a, mask_diameter(clf)       # the 3D sphere (the map's envelope, >= the 2D particle mask)
    n, K = len(idx), int(n_classes)
    idx = torch.as_tensor(idx).long().cpu()
    rows = torch.arange(n) if rows is None else torch.as_tensor(rows).long().cpu()
    R = len(rows)
    g = torch.Generator().manual_seed(seed + 7)
    if half is None:
        half = torch.randperm(n, generator=g) % 2
    half_r = torch.as_tensor(half).long().cpu()[rows].to(dev)
    NF = int(loo_folds or 0)
    if NF == 1 or NF < 0:
        raise ValueError("loo_folds: 0 (off) or at least 2 folds")
    if min_change is None:      # with folds ~0.5 % of the particles flip between folds' references every iteration
        min_change = 0.01 if NF else 0.005      # (m4: 15 - 25 iterations at 0.005, ARI flat after ~6)
    fold_r = None
    if NF:              # every row of one physical image (symmetry copies, repeated indices) in one fold: they share its noise
        key_ = idx
        if helical is not None and getattr(helical, "filament", None) is not None:
            # (filament segments overlap: a filament's segments share noise, so one fold per filament, as the
            # refinement's helical folds)
            key_ = torch.as_tensor(np.asarray(helical.filament)).long()
        fold_r = fold_of_rows(key_, rows, NF, seed + 29).to(dev)
    host_tok = None                          # loo_folds: the host ledger's reservation of offloaded fold accumulators
    fold_ctx_place = [None]                  # loo_folds: where they are kept (logged when it changes)
    fold_ctx = None                          # loo_folds: what the E-step makes each fold's references from (mstep_loo)
    A, t = A.to(dev).float(), t.to(dev).float()
    ops = symmetry_ops(sym).to(dev)
    X = torch.eye(3, device=dev)[None] if relax_ops is None else relax_ops.to(dev).float()
    S = len(X)
    kal = box_a / res_a
    bf = final_box or clf.bmax
    be = box or min(bf, 2 * int(math.ceil(kal + 6)))
    ph = TWO_PI / box_a
    fy, fx = freqs(be, dev)
    kr = torch.sqrt(fy[:, None] ** 2 + fx[None, :] ** 2)
    band = (kr >= 1) & (kr <= kal)
    shb = torch.round(kr[band]).long()
    nsh = int(kr.max()) + 2
    fyb = fy[:, None].expand(be, be // 2 + 1)[band]
    fxb = fx[None, :].expand(be, be // 2 + 1)[band]
    hwb = half_plane_weight(fx, band)          # the kx = 0 column counts each frequency and its mate: half weight
    Fb = int(band.sum())
    sph = sphere_mask(be, diam / 2 / (box_a / be), 3.0, dev)
    fsc_m = sph
    if helical is not None:
        from . import helical as hx
        if relax_ops is not None:
            raise ValueError("helical 3D classification: no symmetry expansion (the screw is imposed on every class)")
        sph, fsc_m = hx.helical_masks(be, box_a / be, helical.outer_a, helical.inner_a, helical.z_percentage, dev)
    fm = None if focus is None else rebox(focus, be, dev, values=True).clamp(0, 1)
    rmask = sph if fm is None else fm * sph
    fmask_e = fsc_m if fm is None else fm * fsc_m          # the FSC of the iterations' class maps

    def grow_sphere(maps_, b_=None):
        """The 3D sphere grows to hold these maps' density (abinitio.envelope_diameter; not for helical); b_: the maps'
        box (default be)."""
        nonlocal diam, sph, fsc_m, rmask, fmask_e
        if helical is not None:
            return
        from .abinitio import envelope_diameter
        e_ = max([diam] + [envelope_diameter(x_, box_a / (b_ or be), diam) for x_ in maps_])
        if e_ > diam + 2 * box_a / be:
            log(f"[class3d] the density reaches {e_:.0f} A across: the 3D sphere is {e_:.0f} A (was {diam:.0f} A)")
            diam = e_
            clf.envelope_a = diam
            sph = fsc_m = sphere_mask(be, diam / 2 / (box_a / be), 3.0, dev)
            rmask = sph if fm is None else fm * sph
            fmask_e = fsc_m if fm is None else fm * fsc_m

    def screw(v: Volume, b: int, final: bool = False):
        """The class's screw symmetry imposed on a solved half map (helical); final (the reported halves): with the
        reported maps' in-plane oversampling (helical.SLAB_UP_FINAL; the plain one if the GPU has no room)."""
        if helical is not None:
            v.set_real(hx.symmetrize_reported(v.real(), box_a / b, helical.rise_a, helical.twist_deg, helical.sym,
                                              helical.z_percentage, final=final, log=log, dihedral_axis="find"))

    fil_ = trk_ = None
    if helical is not None and getattr(helical, "filament", None) is not None and helical.class_unit != "segment":
        fil_ = np.asarray(helical.filament)[rows.numpy()]
        trk_ = None if helical.track is None else np.asarray(helical.track, np.float64)[rows.numpy()]

    def unit_ll(ll_):
        """Per-row class evidence of its filament / window (helical), else the row's own."""
        if fil_ is None:
            return ll_
        return hx.filament_class_evidence(ll_, fil_, trk_, helical.class_unit, helical.class_window_a,
                                          helical.class_overlap)
    Vsub = None
    if subtract is not None:
        if fm is None:
            raise ValueError("subtraction needs a focus mask (the consensus outside it is subtracted)")
        Vsub = Volume(be, dev)
        Vsub.set_real(rebox(subtract, be, dev) * (1 - fm) * sph)
    s_best = torch.zeros((R, K), dtype=torch.long, device=dev)   # chosen relax copy per row and class
    if ll_scale is None:        # share of the box inside the particles' soft circular mask (engine._load)
        # (the 3D jobs' images carry the box-edge window and _fetch_align's 1.5 x radius circle instead, a larger
        # share - e.g. 0.67 vs 0.40 for the test mixture at diameter 170 A - but that calibrated worse there: mean max
        # posterior 0.989 at accuracy 0.978, against 0.973 with this; soft 0.984 / 0.971 against 0.962 / 0.975)
        B_ = getattr(clf, "B_full", None)
        r_px = clf.radius_a / clf.apix_full if B_ else 0
        ll_scale = min(1.0, math.pi * (r_px + 0.025 * B_) ** 2 / B_ ** 2) if B_ else 1.0
    pad_e = 2
    t0 = time.time()

    def fetch(sl, b, align=False):
        """Spectra and CTFs of rows sl at box b (each particle read once, then repeated for its rows); align: with the
        particle mask (the E-step; reconstructions use the unmasked images)."""
        pr = rows[sl]
        u, inv = torch.unique_consecutive(pr, return_inverse=True)
        j = idx[u]
        x = (clf._fetch_align if align else clf._fetch)(j, dev, b)
        fyy, fxx = freqs(b, dev)
        ctf = ctf_2d(clf.ctf_p[j].to(dev), clf.optics, fyy, fxx, box_a, bfactor=has_bfactor(clf.ctf_p))
        inv = inv.to(dev)
        return x[inv], ctf[inv]

    def ins_ops(pad):
        """Operators to insert every image at; None: insert once and resample the accumulators (Volume.symmetrize, pad
        2 only, as refine_particles: an |S| x shorter back-projection)."""
        return None if len(ops) > 1 and pad >= 2 and SYM_RESAMPLE else ops

    def backproject(W, classes, b, kmax, pad, gc, first=False, final=False, solve=True, rows_sel=None):
        """Half reconstructions (num / den accumulated, then solved) of these classes from weights W (R, K). solve
        False: the accumulators, not solved. rows_sel: only these rows (index tensor, ascending)."""
        vols = {k: [Volume(b, dev, pad=pad, grid_correct=gc, spectrum=False) for _ in (0, 1)] for k in classes}
        ops_i = ins_ops(pad)
        fyy, fxx = freqs(b, dev)
        bp = int(max(32, min(2048, 2e8 // (b * (b // 2 + 1) * 8))))
        if first and S > 1:
            bp = max(8, bp // S)
        n_sel = R if rows_sel is None else len(rows_sel)
        for r0 in range(0, n_sel, bp):
            sl = slice(r0, min(R, r0 + bp)) if rows_sel is None else rows_sel[r0:r0 + bp]
            sld = sl if rows_sel is None else sl.to(dev)
            x, ctf = fetch(sl, b)
            tt = t[sld]
            xs = x * torch.exp(1j * ph * (fxx[None, None, :] * tt[:, 0, None, None] + fyy[None, :, None] * tt[:, 1, None, None]))
            xc, c2 = xs * ctf, ctf * ctf
            del x, xs
            hh = half_r[sld]
            for k in classes:
                w = W[sld, k]
                for h in (0, 1):
                    sel = torch.nonzero((hh == h) & (w > 1e-3)).squeeze(1)
                    if not len(sel):
                        continue
                    ww = w[sel][:, None, None]
                    if first and S > 1:     # every row at all its related poses, so no copy is favoured at the start
                        Ain = (A[sld][sel][:, None] @ X[None]).reshape(-1, 3, 3)
                        vols[k][h].insert((xc[sel] * ww / S).repeat_interleave(S, 0),
                                          (c2[sel] * ww / S).repeat_interleave(S, 0), Ain, kmax=kmax, ops=ops_i)
                    else:
                        Ain = A[sld][sel] if S == 1 else A[sld][sel] @ X[s_best[sld][sel, k]]
                        vols[k][h].insert(xc[sel] * ww, c2[sel] * ww, Ain, kmax=kmax, ops=ops_i)
        if not solve:
            return vols
        for k in classes:
            for v in vols[k]:
                if ops_i is None:
                    v.symmetrize(ops)
                _regularise_solve(v, 0.02)
                v.free_acc()
                screw(v, b, final)
        return vols

    def make_ref(V: Volume, fk, half_set: bool = False, mask=None) -> Volume:
        r = V
        if reg_t is None:
            lowpass(r, res_a, box_a)
        else:
            r.filter_shells(_ssnr_filter(fk, reg_t, half_set))
        _real_space_constraints(r, rmask if mask is None else mask, positive=False, center=False)
        return r

    live_fsc = [None] * K

    def solved(accs, sym_=True):
        """A new solved half map from the sum of accumulators [(acc tensor (G G G/2, 3), already completed, or None,
        sign)] (on any device; not changed)."""
        v = Volume(be, dev, pad=pad_e, grid_correct=False, spectrum=False)
        v._acc()
        for a_, sgn in accs:
            if a_ is not None:
                v.acc.add_(a_.to(dev, non_blocking=True), alpha=sgn)
        if any(sgn < 0 and a_ is not None for a_, sgn in accs):
            # a fold taken out of a class's sums: where (nearly) all of a voxel's weight was the fold's, the float32
            # difference is rounding (weight <= 0, or ~1e-7 / ~1e-7): that voxel holds nothing
            d_ = v.acc[:, 2]
            v.acc[d_ <= 1e-5 * float(d_.abs().max().clamp_min(1e-30))] = 0
        v._open = False
        if sym_ and ins_ops(pad_e) is None:
            v.symmetrize(ops)
        _regularise_solve(v, 0.02)
        v.free_acc()
        screw(v, be)
        return v

    def acc_of(vol: Volume):
        """A back-projection volume's accumulator tensor, completed (None: nothing inserted)."""
        if vol.acc is None:
            return None
        vol._finish()
        return vol.acc

    def mstep_loo(W, first=False):
        """mstep with loo_folds and / or diff_filter. Classes in groups that fit the GPU (as mstep); what the E-step
        needs later - each class's accumulators (loo_folds) and solved halves - is kept on the GPU when it fits in 0.85
        of the free memory with a fold's references being made (fold_refs_of: per class two spectra without the fold,
        lo_ft, and two references, rf), else in host memory (reserved in the host ledger, lo_ft included). Returns the references of the whole
        set (the live view, the noise pass; diff_filter: mean + filtered difference) and keeps in fold_ctx what the
        E-step makes each fold's references from (fold_refs_of)."""
        nonlocal fold_ctx, host_tok
        from . import hostmem
        refs, res = [None] * K, [float("nan")] * K
        Kl = list(range(K))
        fold_ctx = None
        G3 = float(pad_e * be) ** 3
        acc_b, ft_b = 6.0 * G3, 8.0 * G3
        keep_b = 2 * K * ((acc_b if NF else 0.0) + ft_b) + 2 * ft_b
        fold_b = 2 * K * ft_b if NF else 0.0        # fold_refs_of: lo_ft (where the store is) and rf (on the GPU)
        on_gpu = (not gpu.is_gpu(dev)) or keep_b + 2 * fold_b + 2 * (3 * acc_b + 3 * ft_b) < 0.85 * _free(dev)
        if FOLD_STORE in ("gpu", "host"):     # (tests: force one place)
            on_gpu = FOLD_STORE == "gpu"
        if host_tok is not None:
            hostmem.release(host_tok)
            host_tok = None
        if not on_gpu:
            host_tok = hostmem.reserve(keep_b + fold_b, "Class3D fold accumulators")
        if fold_ctx_place[0] != on_gpu:
            fold_ctx_place[0] = on_gpu
            log(f"[class3d] the classes' accumulators ({keep_b / 1e9:.1f} GB) are kept "
                f"{'on the GPU' if on_gpu else 'in host memory: they do not fit the GPU (slower)'}")

        def put(t):
            if on_gpu:
                return t
            try:                # page-locked: the copies back to the GPU, once per fold, at full speed
                h_ = torch.empty(t.shape, dtype=t.dtype, pin_memory=True)
            except RuntimeError:
                h_ = torch.empty(t.shape, dtype=t.dtype)
            return h_.copy_(t)

        def get(t):
            return t.to(dev, non_blocking=True)
        pw = torch.stack([(W * (half_r == h)[:, None].float()).sum(0) for h in (0, 1)])           # (2, K)
        pw = (pw / pw.sum(1, keepdim=True).clamp_min(1e-12)).tolist()
        accs_s, hv_s, fks = {}, {}, {}
        Mh = [None, None]
        per = 2 * acc_b + 3 * ft_b
        for grp in _groups(K, per, 0.5 * _free(dev)):
            accs = backproject(W, grp, be, be / 2 - 1, pad_e, False, first, solve=False)
            for k in grp:
                a_k = [acc_of(accs[k][h]) for h in (0, 1)]
                hv_k = [solved([(a_k[h], 1.0)]) for h in (0, 1)]
                r0_, r1_ = hv_k[0].real(), hv_k[1].real()
                if float(W[:, k].sum()) >= 1:
                    grow_sphere([(r0_ + r1_) * 0.5])
                fk = fsc_maps(r0_ * fmask_e, r1_ * fmask_e)
                fks[k] = fk
                live_fsc[k] = fk
                if float(W[:, k].sum()) >= 1:
                    res[k] = resolution_from_fsc(fk, box_a, rule="first_below")
                del r0_, r1_
                if diff_filter:
                    for h in (0, 1):
                        Mh[h] = pw[h][k] * hv_k[h].ft if Mh[h] is None else Mh[h] + pw[h][k] * hv_k[h].ft
                if NF:
                    accs_s[k] = [None if a_ is None else put(a_) for a_ in a_k]
                hv_s[k] = [put(v.ft) for v in hv_k]
                accs[k] = None
                del a_k, hv_k
            del accs
        wk, filt_m = {}, None
        if diff_filter:
            Mr = [Volume(be, dev, ft=Mh[h]).real() for h in (0, 1)]
            filt_m = _ssnr_filter(fsc_maps(Mr[0] * fmask_e, Mr[1] * fmask_e), reg_t if reg_t is not None else 1.0)
            for k in Kl:
                r0_, r1_ = (Volume(be, dev, ft=get(hv_s[k][h])).real() for h in (0, 1))
                fd = fsc_maps((r0_ - Mr[0]) * fmask_e, (r1_ - Mr[1]) * fmask_e).nan_to_num(0).clamp(0, 0.999)
                sn = 2 * fd / (1 - fd)
                wk[k] = diff_t * sn / (1 + diff_t * sn)
                del r0_, r1_
            del Mr

        empty_ = {k: float(W[:, k].sum()) < 1 for k in Kl}

        def compose(avg_ft, mean_ft, k):
            if not diff_filter:
                return make_ref(Volume(be, dev, ft=avg_ft), fks[k])
            if empty_[k]:   # (an empty class: no reference - not the filtered mean less a difference from nothing)
                return Volume(be, dev, ft=torch.zeros_like(avg_ft))
            V = Volume(be, dev, ft=mean_ft.clone())
            V.filter_shells(filt_m)
            D = Volume(be, dev, ft=avg_ft - mean_ft)
            D.filter_shells(wk[k])
            R_ = Volume(be, dev, ft=V.ft + D.ft)
            del V, D
            _real_space_constraints(R_, rmask, positive=False, center=False)
            return R_
        mean_all = 0.5 * (Mh[0] + Mh[1]) if diff_filter else None
        for k in Kl:
            r_ = compose(0.5 * (get(hv_s[k][0]) + get(hv_s[k][1])), mean_all, k)
            refs[k] = [r_, r_]
        del mean_all
        if NF:
            fold_ctx = dict(W=W.clone(), first=first, accs=accs_s, hv=hv_s, pw=pw, compose=compose, put=put, get=get,
                            Mh=[put(m) for m in Mh] if diff_filter else None, per=3 * acc_b + 3 * ft_b)
        del Mh
        return refs, res

    def fold_refs_of(f, sel):
        """loo_folds: per class [reference for the rows of half 0, of half 1] of fold f (rows sel): each half's map
        without the fold's particles averaged with the other half's whole map (diff_filter: the mean and the class's
        filtered difference of those maps). Classes in groups that fit the GPU."""
        c = fold_ctx
        Kl = list(range(K))
        lo_ft, mean_num = {}, [None, None]
        for grp in _groups(K, c["per"], 0.5 * _free(dev)):
            out_ = backproject(c["W"], grp, be, be / 2 - 1, pad_e, False, c["first"], solve=False, rows_sel=sel)
            for k in grp:
                for h in (0, 1):
                    v = solved([(c["accs"][k][h], 1.0), (acc_of(out_[k][h]), -1.0)])
                    if diff_filter:
                        t_ = c["pw"][h][k] * v.ft
                        mean_num[h] = t_ if mean_num[h] is None else mean_num[h] + t_
                        del t_
                    lo_ft[k, h] = c["put"](v.ft)
                    del v
                out_[k] = None
            del out_
        rf = {k: [None, None] for k in Kl}
        for h in (0, 1):
            mean_f = 0.5 * (mean_num[h] + c["get"](c["Mh"][1 - h])) if diff_filter else None
            mean_num[h] = None
            for k in Kl:
                rf[k][h] = c["compose"](0.5 * (c["get"](lo_ft[k, h]) + c["get"](c["hv"][k][1 - h])), mean_f, k)
                lo_ft[k, h] = None
            del mean_f
        return rf

    def mstep(W, first=False):
        """References per class [for rows of half 0, for rows of half 1] at box be, and per-class resolution. With
        cross_half each row is compared with the other half's reconstruction: a particle is never compared with a
        reference it is part of (its own noise there pulls it into the class it is already in)."""
        if diff_filter or NF:
            return mstep_loo(W, first)
        refs, res = [None] * K, [float("nan")] * K
        per = 2 * 160 * (pad_e * be) ** 3 / 8 + 2 * 64 * (pad_e * be) ** 3 / 8
        for grp in _groups(K, per, 0.5 * _free(dev)):
            vols = backproject(W, grp, be, be / 2 - 1, pad_e, False, first)
            for k in grp:
                h0, h1 = vols[k]
                r0_, r1_ = h0.real(), h1.real()
                if float(W[:, k].sum()) >= 1:     # the sphere holds every class's density (any start)
                    grow_sphere([(r0_ + r1_) * 0.5])
                fk = fsc_maps(r0_ * fmask_e, r1_ * fmask_e)
                del r0_, r1_
                live_fsc[k] = fk                    # (the dashboard's live FSC per class)
                if float(W[:, k].sum()) >= 1:
                    res[k] = resolution_from_fsc(fk, box_a, rule="first_below")    # (alignment control)
                if cross_half:
                    refs[k] = [make_ref(Volume(be, dev, ft=h1.ft), fk, True), make_ref(Volume(be, dev, ft=h0.ft), fk, True)]
                else:
                    r_ = make_ref(Volume(be, dev, ft=0.5 * (h0.ft + h1.ft)), fk)
                    refs[k] = [r_, r_]
                vols[k] = None
            del vols
        return refs, res

    def variability_labels(n_comp: int, n_it: int = 10) -> torch.Tensor:
        """Starting labels from the main directions of variability (EM-PCA, Punjani & Fleet 2021): every
        row's residual against the consensus (scaled per row), r_i = x_i - s_i CTF P_C, and components D found one at a
        time by alternating c_i = <r_i, CTF P_D> / |CTF P_D|^2 and D = the reconstruction of c_i r_i (weights c_i^2
        CTF^2) - power iteration on the covariance of the residuals, every particle at once. The coefficients are
        clustered (k-means, K clusters). A mixture whose classes differ by little signal is found from the
        difference all particles share, where EM from random subsets has to amplify noise first: 30/70 mixture at
        noise 5, 3 seeds: 0.54-0.85 from random subsets, see tests/test_class3d.py. The residuals are computed once
        (band only, fp16) and deflated by each component as it is found, so the images are read twice whatever
        n_comp and n_it."""
        # var_res_a coarser than res_a: the components see the frequencies to var_res_a only, so the start works at
        # its own small box (Nyquist just beyond var_res_a, as be is for res_a): the same frequencies on the same
        # Fourier grid (a volume's grid step is 1 / (pad box_a) at any box), only the real-space masks are sampled
        # coarser. e10076 (80.5k, K 5, box 118 -> 54, A5000): start 64 -> 12 s, check_halves 114 -> 60 s, ARI and
        # half-set r per seed as before.
        kv = box_a / float(var_res_a) if (var_res_a and var_res_a > res_a) else kal
        small = bool(var_res_a and var_res_a > res_a and kv >= 2)     # (else the E-step box, unchanged)
        bv = min(be, 2 * int(math.ceil(kv + 6))) if small else be
        if bv == be:
            fy_, fx_, band_, shb_, fyb_, fxb_, hwb_, Fb_ = fy, fx, band, shb, fyb, fxb, hwb, Fb
        else:
            fy_, fx_ = freqs(bv, dev)
            kr_ = torch.sqrt(fy_[:, None] ** 2 + fx_[None, :] ** 2)
            band_ = (kr_ >= 1) & (kr_ <= kal) & (torch.round(kr_) <= kv)    # (= the vband below: only these count)
            shb_ = torch.round(kr_[band_]).long()
            fyb_ = fy_[:, None].expand(bv, bv // 2 + 1)[band_]
            fxb_ = fx_[None, :].expand(bv, bv // 2 + 1)[band_]
            hwb_ = half_plane_weight(fx_, band_)
            Fb_ = int(band_.sum())

        def shape_v():
            """The particle's (sphere or helical cylinder) masks at the start's box (be's edge in A)."""
            if helical is not None:
                return hx.helical_masks(bv, box_a / bv, helical.outer_a, helical.inner_a, helical.z_percentage, dev)
            sv = sphere_mask(bv, diam / 2 / (box_a / bv), 3.0 * bv / be, dev)
            return sv, sv

        def masks_v():
            """The real-space masks at the start's box: (rmask, fmask_e) (be's own when bv == be)."""
            if bv == be:
                return rmask, fmask_e
            sv, fv = shape_v()
            if fm is None:
                return sv, fv
            fmv = rebox(focus, bv, dev, values=True).clamp(0, 1)
            return fmv * sv, fmv * fv
        Wc = torch.ones((R, 1), device=dev)
        vols = backproject(Wc, [0], bv, bv / 2 - 1, pad_e, False)
        h0, h1 = vols[0]
        grow_sphere([(h0.real() + h1.real()) * 0.5], bv)
        rmask_v, fmask_v = masks_v()
        fk = fsc_maps(h0.real() * fmask_v, h1.real() * fmask_v)
        C = make_ref(Volume(bv, dev, ft=0.5 * (h0.ft + h1.ft)), fk, mask=rmask_v)
        del vols, h0, h1
        Cr = C.real()
        Vsub_ = Vsub
        if Vsub is not None and bv != be:
            Vsub_ = Volume(bv, dev)
            Vsub_.set_real(rebox(subtract, bv, dev) * (1 - rebox(focus, bv, dev, values=True).clamp(0, 1)) *
                           shape_v()[0])
        filt = _ssnr_filter(fk, 1.0)               # Wiener: a component cannot be finer than the consensus
        gD = torch.Generator().manual_seed(seed + 13)
        comps, coef = [], torch.zeros((R, n_comp), device=dev)
        prec = torch.ones((R, n_comp), device=dev)
        bp = int(max(32, min(2048, 2e8 // (bv * (bv // 2 + 1) * 8))))
        band_flat = torch.nonzero(band_.reshape(-1)).squeeze(1)
        kins = min(bv / 2 - 1, kal + 2)

        def consensus_residual(sl, isig):
            """Rows sl against the consensus at their poses (scale s_i fitted with weights isig): band only."""
            x, ctf = fetch(sl, bv, align=True)
            tt = t[sl]
            ce = ctf[:, band_] * torch.exp(-1j * ph * (fxb_ * tt[:, 0, None] + fyb_ * tt[:, 1, None]))
            xs = x[:, band_]
            del x, ctf
            if Vsub_ is not None:
                xs = xs - Vsub_.project(A[sl], band_) * ce
            m0 = C.project(A[sl], band_) * ce
            s_ = (xs.conj() * m0).real.mul(isig).sum(1) / (m0.abs() ** 2 * isig).sum(1).clamp_min(1e-20)
            return xs - s_[:, None] * m0

        ctf_keep = []                              # every row's CTF at bv, kept on the GPU when it fits (ctf_rows)

        def ctf_rows(sl):
            tt = t[sl]
            if ctf_keep:
                ctf = ctf_keep[0][sl]
            else:
                j = idx[rows[sl]]
                ctf = ctf_2d(clf.ctf_p[j].to(dev), clf.optics, fy_, fx_, box_a, bfactor=has_bfactor(clf.ctf_p))
            e_t = torch.exp(-1j * ph * (fxb_ * tt[:, 0, None] + fyb_ * tt[:, 1, None]))
            return ctf, ctf[:, band_], e_t

        # noise spectrum from the consensus residuals
        rp, rc = torch.zeros(nsh, device=dev), torch.zeros(nsh, device=dev)
        ones = torch.ones(Fb_, device=dev)
        for r0 in range(0, R, bp):
            r = consensus_residual(slice(r0, min(R, r0 + bp)), ones)
            rp.index_add_(0, shb_, (r.abs() ** 2).sum(0))
            rc.index_add_(0, shb_, torch.full_like(shb_, len(r), dtype=torch.float32))
        isig = 1.0 / (rp / rc.clamp_min(1)).clamp_min(1e-20)[shb_]
        vband = None
        if var_res_a and var_res_a > res_a:      # the components from the frequencies to var_res_a only
            vband = (shb_ <= box_a / float(var_res_a)).float()
            isig = isig * vband
            kins = min(kins, box_a / float(var_res_a) + 2)
            log(f"[class3d] variability components from the frequencies to {var_res_a:g} A (E-step to {res_a:g} A)")
        # every row's residual at these weights, kept for all the passes below (fp16, band only: on the GPU when it
        # fits, else pinned host memory) and deflated by each component once it is found - the images are read twice,
        # not 1 + n_comp (n_it + 1) times, and the consensus and earlier components are not projected again.
        # (INX-6 99.6k particles in host memory, K 4: 60 -> 35-42 s; HCN1 38.6k: 19 -> 14 s; a D2 set of 15.8k: 15 -> 11 s;
        # same starting labels, same class resolutions. What is left is the
        # n_comp x n_it insertions: at 12 A instead of res_a they were 2.4x faster, but the classes changed.)
        on_gpu = gpu.is_gpu(dev) and R * Fb_ * 4 < 0.25 * _free(dev)
        store = torch.empty((R, Fb_, 2), dtype=torch.float16, device=dev if on_gpu else "cpu",
                            pin_memory=gpu.is_gpu(dev) and not on_gpu)
        sc = None                                   # fp16 scale: rms of the first batch's residuals -> 1
        for r0 in range(0, R, bp):
            sl = slice(r0, min(R, r0 + bp))
            r = consensus_residual(sl, isig)
            if sc is None:
                sc = 1.0 / max(float((r.abs() ** 2).mean().sqrt()), 1e-30)
            store[sl].copy_(torch.view_as_real(r * sc).half())
        del r
        # the CTFs of the n_comp x n_it passes below: made once (the same numbers; e10076 80.5k rows at box 54: 0.5 GB)
        if gpu.is_gpu(dev) and R * bv * (bv // 2 + 1) * 4 < 0.15 * _free(dev):
            ck = torch.empty((R, bv, bv // 2 + 1), device=dev)
            for r0 in range(0, R, bp):
                ck[r0:r0 + bp] = ctf_rows(slice(r0, min(R, r0 + bp)))[0]
            ctf_keep.append(ck)
            del ck

        def residual(sl):
            return torch.view_as_complex(store[sl].to(dev, non_blocking=True).float()) / sc

        def power(c, Dr, n_pass, final):
            """n_pass passes of the power iteration for component c from direction Dr (each pass: coefficients of
            every row against the current direction, then that direction's reconstruction from c_i r_i); final: the
            last pass also keeps the coefficients' precision and deflates the residuals. Returns the last pass's
            direction, the next direction and the chi^2 its coefficients explain, sum_i c_i^2 |CTF P_D|^2 / sigma^2
            (the Rayleigh quotient that the power iteration maximises: the variance along the direction)."""
            D, lam = None, 0.0
            for it_ in range(n_pass):
                # project out the consensus and earlier components, unit norm, smooth like the consensus
                V = Volume(bv, dev)
                V.set_real(Dr * rmask_v)
                V.filter_shells(filt)
                Dr = V.real() * rmask_v
                for Q in [Cr] + [q.real() for q in comps]:
                    Dr = Dr - (Dr * Q).sum() / (Q * Q).sum().clamp_min(1e-30) * Q
                Dr = Dr / Dr.norm().clamp_min(1e-30)
                D = Volume(bv, dev)
                D.set_real(Dr)
                acc = Volume(bv, dev)
                last = final and it_ == n_pass - 1
                lam_t = torch.zeros((), device=dev)
                for r0 in range(0, R, bp):
                    sl = slice(r0, min(R, r0 + bp))
                    r = residual(sl)
                    ctf, cb, e_t = ctf_rows(sl)
                    M = D.project(A[sl], band_) * (cb * e_t)
                    m2 = (M.abs() ** 2 * isig).sum(1)
                    ci = (r.conj() * M).real.mul(isig).sum(1) / m2.clamp_min(1e-20)
                    coef[sl, c] = ci
                    lam_t += (ci * ci * m2).sum()
                    if last:
                        # precision of the coefficient: the masked images hold ll_scale of their coefficients
                        # independently; the half plane counts each frequency with its mate (hwb)
                        prec[sl, c] = 2 * ll_scale * (M.abs() ** 2 * isig * hwb_).sum(1)
                        if c + 1 < n_comp:           # the residual of the next components: this one taken out
                            store[sl].copy_(torch.view_as_real((r - ci[:, None] * M) * sc).half())
                        continue
                    xf = torch.zeros((len(r), bv * (bv // 2 + 1)), dtype=torch.complex64, device=dev)
                    xf[:, band_flat] = ci[:, None] * cb * e_t.conj() * (r if vband is None else r * vband)
                    acc.insert(xf.view(len(r), bv, bv // 2 + 1), (ci[:, None, None] ** 2) * ctf * ctf, A[sl], kmax=kins,
                               ops=ins_ops(acc.pad))
                lam = float(lam_t)
                if not last:
                    if ins_ops(acc.pad) is None:
                        acc.symmetrize(ops)
                    _regularise_solve(acc, 0.02)
                    acc.free_acc()
                    screw(acc, bv)
                    Dr = acc.real()
                del acc
            return D, Dr, lam

        n_probe = max(1, min(var_probe, n_it))
        for c in range(n_comp):
            # several random starts, each a few passes, the one along which the residuals vary most goes on: one
            # power iteration from one random start sometimes stayed off the main direction for all n_it passes
            # (a two-state 50/50 set, one half set: 1 start in 20 gave no split)
            starts = []
            for s_ in range(max(1, var_starts)):
                Dr0 = torch.randn((be,) * 3, generator=gD).to(dev)
                if bv != be:            # (the same random start as at be, its frequencies to bv's Nyquist)
                    Dr0 = rebox(Dr0, bv, dev)
                starts.append(power(c, Dr0, n_probe, False)[1:])
            lams = [l_ for _, l_ in starts]
            Dr = starts[int(np.argmax(lams))][0]
            del starts
            D, _, lam = power(c, Dr, n_it - n_probe + 1, True)
            if len(lams) > 1:
                log(f"[class3d] variability component {c + 1}: {len(lams)} starts, explained chi2 after {n_probe} "
                    f"passes " + " / ".join(f"{l_:.4g}" for l_ in lams) + f" -> {lam:.4g}")
            comps.append(D)
            sd = float(coef[:, c].std())
            log(f"[class3d] variability component {c + 1}: coefficient spread {sd:.3g} ({since(t0):.1f}s)")
        del store, ctf_keep                         # (free the GPU before the clustering)
        sd_ = coef.std(0).clamp_min(1e-12)
        Z = coef / sd_
        classify.last_components = dict(coef=coef.cpu(), prec=prec.cpu())             # (diagnostics, tests)
        if start_cluster == "kmeans":
            lab, best_cen = kmeans_starts(Z, K, seed + 17, log=log)
        else:
            keep_ = mixture_starts.keep_q
            mixture_starts.keep_q = keep_ or bool(start_core)
            try:
                lab, best_cen, info = mixture_starts(Z, 1.0 / (prec * sd_ ** 2).clamp_min(1e-12), K, seed + 17, log=log)
            finally:
                mixture_starts.keep_q = keep_
            classify.last_components.update(mixture=info)
        out_ = reseed_small(Z, lab, best_cen, half_r, log=log)
        if start_core and start_cluster != "kmeans":
            # the first references from each class's core only: rows whose mixture posterior of their class is below
            # start_core (and that reseed_small did not move) stay out of the first reconstruction
            q_ = mixture_starts.last_q.to(out_.device)
            conf = q_.gather(1, out_[:, None]).squeeze(1)
            core = (conf >= float(start_core)) | (out_ != lab)
            # a class whose core is too small for a first reconstruction (START_CORE_MIN) starts from all its rows:
            # with more classes than states the spare classes' posteriors are spread and their cores empty, and from
            # empty references every particle went to the one class that had a core (held-out K 4: one class of 99.8 %)
            n_min = max(START_CORE_MIN[0], int(math.ceil(START_CORE_MIN[1] * R)))
            n_core = torch.bincount(out_[core], minlength=K)
            small = (n_core < n_min)[out_]
            start_w[0] = (core | small).float()
            classify.last_start_weights = start_w[0].cpu()       # (diagnostics, tests)
        return out_

    # ---- starting references
    if anneal is None:
        anneal = z0 is None and (init_maps is not None or init != "variability" or S > 1)
    start_w = [None]                    # start_core: per row 1 / 0, in / out of the first reconstruction
    if init_maps is None and z0 is None and init == "variability" and K > 1 and S == 1:
        z0 = variability_labels(min(K - 1, 4))
        log(f"[class3d] starting labels from the variability components: {torch.bincount(z0, minlength=K).tolist()}")
        if start_w[0] is not None:
            core_n = torch.bincount(z0[start_w[0] > 0], minlength=K).tolist()
            log(f"[class3d] first references from the classes' cores (mixture posterior >= {float(start_core):g}; a "
                f"class with a core under {max(START_CORE_MIN[0], int(math.ceil(START_CORE_MIN[1] * R)))} from all its "
                f"rows): {core_n}")
    if init_maps is not None:
        grow_sphere([rebox(init_maps[0], be, dev)])
        refs = []
        for k in range(K):
            m = rebox(init_maps[k], be, dev)
            if init_noise > 0:
                nz = torch.randn(m.shape, generator=g).to(dev)
                Vn = Volume(be, dev)
                Vn.set_real(nz)
                lowpass(Vn, res_a, box_a)
                nz = Vn.real()
                sd_m = float((m * sph)[sph > 0.5].std())
                m = m + init_noise * sd_m / max(float(nz[sph > 0.5].std()), 1e-12) * nz
            r = Volume(be, dev)
            r.set_real(m)
            if init_lowpass:
                lowpass(r, res_a, box_a)
            _real_space_constraints(r, rmask, positive=False, center=False)
            refs.append([r, r])
        z_cur = torch.zeros(R, dtype=torch.long, device=dev)
        res = [float("nan")] * K
        W = torch.full((R, K), 1.0 / K, device=dev)
    else:
        z_cur = (torch.randperm(R, generator=g) % K if z0 is None else torch.as_tensor(z0).long().cpu()).to(dev)
        W = F.one_hot(z_cur, K).float()
        if start_w[0] is not None:
            W = W * start_w[0].to(dev)[:, None]
        refs, res = mstep(W, first=True)
    pi = torch.full((K,), 1.0 / K, device=dev)
    if pi_from_z0 and z0 is not None and init_maps is None:   # (a partition scored as it is: its own shares as the
        pi = torch.bincount(z_cur, minlength=K).float() / max(R, 1) + 1e-4 / K     # prior from the first E-step)
        pi = pi / pi.sum()
    log(f"[class3d] {R:,} {'rows' if R != n else 'particles'}, {K} classes, E-step to {res_a:.2f} A "
        f"(box {be}, final box {bf}), {'soft' if soft else 'hard'}, T {reg_t if reg_t is not None else '-'}"
        + (", focus mask" if fm is not None else "") + (", signal subtraction" if Vsub is not None else "")
        + (f", {sym}" if sym.upper() != "C1" else "") + f" ({since(t0):.1f}s)")

    def estep(refs, sigma2):
        """Log-likelihoods (R, K), best copy per class, residual power per shell of the best class, fit. loo_folds:
        the rows fold by fold, each against its fold's references (fold_refs_of)."""
        isig = ((1.0 / sigma2[shb]) if sigma2 is not None else torch.ones(Fb, device=dev)) * hwb
        ll = torch.empty((R, K), device=dev)
        fit = torch.empty(R, device=dev)
        rp = torch.zeros(nsh, device=dev)
        rc = torch.zeros(nsh, device=dev)
        B = int(max(16, min(8192, 0.25 * _free(dev) / (S * Fb * 8 * (6 + (Vsub is not None))))))

        def run_rows(rsel, refs_):
            n_sel = R if rsel is None else len(rsel)
            for r0 in range(0, n_sel, B):
                sl = slice(r0, min(R, r0 + B)) if rsel is None else rsel[r0:r0 + B]
                sld = sl if rsel is None else sl.to(dev)
                nb = (sl.stop - sl.start) if rsel is None else len(sl)
                x, ctf = fetch(sl, be, align=estep_mask)
                x, ctf = x[:, band], ctf[:, band]
                tt = t[sld]
                ce = ctf * torch.exp(-1j * ph * (fxb * tt[:, 0, None] + fyb * tt[:, 1, None]))     # (nb, F)
                As = A[sld] if S == 1 else (A[sld][:, None] @ X[None]).reshape(-1, 3, 3)
                xs = x[:, None].expand(nb, S, Fb)
                if Vsub is not None:
                    xs = xs - Vsub.project(As, band).reshape(nb, S, Fb) * ce[:, None]
                best = torch.full((nb,), -float("inf"), device=dev)
                best_m = torch.zeros((nb, Fb), dtype=torch.complex64, device=dev)
                best_x = torch.zeros((nb, Fb), dtype=torch.complex64, device=dev)
                ar = torch.arange(nb, device=dev)
                hb = half_r[sld]
                by_half = [torch.nonzero(hb == h).squeeze(1) for h in (0, 1)]
                def proj_k(k):
                    mdl = torch.empty((nb, S, Fb), dtype=torch.complex64, device=dev)
                    for h in (0, 1):
                        if len(by_half[h]):
                            mdl[by_half[h]] = refs_[k][h].project(As.reshape(nb, S, 3, 3)[by_half[h]].reshape(-1, 3, 3),
                                                                  band).reshape(-1, S, Fb)
                    return mdl * ce[:, None]
                a_sh = None
                if SCALE_FIT == "shared" and sigma2 is not None:   # (research) one scale per row (and copy) for
                    num = torch.zeros((nb, S), device=dev)          # every class: its least-squares scale on the
                    den = torch.zeros((nb, S), device=dev)          # classes' prior-weighted references
                    for k in range(K):
                        m_ = proj_k(k)
                        num += float(pi[k]) * ((m_.conj() * xs).real * isig).sum(-1)
                        den += float(pi[k]) * (m_.abs() ** 2 * isig).sum(-1)
                        del m_
                    a_sh = (num / den.clamp_min(1e-12)).clamp_min(0)
                    if DIAG is not None:
                        rows_ = torch.arange(sl.start, sl.stop) if rsel is None else sl.cpu()
                        DIAG.setdefault("scale", torch.zeros(R))[rows_] = a_sh[:, 0].float().cpu()
                for k in range(K):
                    mdl = proj_k(k)
                    if a_sh is not None:
                        mdl = mdl * a_sh[..., None]
                    if SCALE_FIT is True or DIAG is not None:
                        cr_ = ((mdl.conj() * xs).real * isig).sum(-1)                  # (nb, S) cross term
                        pw_ = (mdl.abs() ** 2 * isig).sum(-1)                          # the reference's power
                        xx_ = (xs.abs() ** 2 * isig).sum(-1)
                    if SCALE_FIT is True:   # (research) each particle's best scale per class: power no longer penalised
                        a_ = (cr_ / pw_.clamp_min(1e-12)).clamp_min(0)
                        d2 = xx_ - 2 * a_ * cr_ + a_ * a_ * pw_
                    else:
                        d2 = ((xs - mdl).abs() ** 2 * isig).sum(-1)                    # (nb, S)
                    v, s = (-ll_scale * d2).max(1)
                    ll[sld, k] = v
                    if DIAG is not None and sigma2 is not None:   # (research) the terms at the best copy
                        rows_ = torch.arange(sl.start, sl.stop) if rsel is None else sl.cpu()
                        for nm_, t_ in (("cross", cr_), ("power", pw_), ("self", xx_)):
                            DIAG.setdefault(nm_, torch.zeros((R, K)))[rows_, k] = t_[ar, s].float().cpu()
                    s_best[sld, k] = s
                    score = v + torch.log(pi[k]) if priors else v
                    upd = score > best
                    if sigma2 is None:                  # noise pass: the residual against the current class
                        upd = z_cur[sld] == k
                    best[upd] = score[upd]
                    best_m[upd] = mdl[ar[upd], s[upd]]
                    best_x[upd] = xs[ar[upd], s[upd]]
                    del mdl, d2
                r2 = (best_x - best_m).abs() ** 2
                rp.index_add_(0, shb, r2.sum(0))
                rc.index_add_(0, shb, torch.full_like(shb, nb, dtype=torch.float32))
                fit[sld] = ((best_x.conj() * best_m).real.sum(1)
                            / ((best_x.abs() ** 2).sum(1).sqrt() * (best_m.abs() ** 2).sum(1).sqrt()).clamp_min(1e-12))
                del x, ctf, ce, xs, best_m, best_x, r2
        if fold_ctx is not None and sigma2 is not None:
            fr_cpu = fold_r.cpu()
            for f in range(NF):
                sel = torch.nonzero(fr_cpu == f).squeeze(1)
                if len(sel):
                    rf = fold_refs_of(f, sel)
                    run_rows(sel, rf)
                    del rf
        else:
            run_rows(None, refs)
        s2 = torch.where(rc > 0, rp / rc.clamp_min(1), torch.zeros_like(rp))
        s2[rc == 0] = s2[rc > 0][-1] if (rc > 0).any() else 1.0
        return ll, fit, s2.clamp_min(1e-20)

    # ---- noise from the starting references (no assignment yet)
    _, _, sigma2 = estep(refs, None)
    history = []
    T0, T, converged, it = None, 1.0, False, 0
    z_prev = None
    fit = torch.zeros(R, device=dev)
    ll = torch.zeros((R, K), device=dev)
    for it in range(1, n_iter + 1):
        s2_used = sigma2
        ll, fit, sigma2 = estep(refs, sigma2)
        ll = unit_ll(ll)
        lp = ll + (torch.log(pi)[None] if priors else -math.log(K))     # (equal priors 1 / K: cv_loglik comparable)
        if T0 is None:
            top2 = ll.topk(2, dim=1).values if K > 1 else torch.zeros((R, 2), device=dev)
            T0 = max(1.0, float((top2[:, 0] - top2[:, 1]).nan_to_num(0).median()) / 0.4) if anneal else 1.0
        f_ = min(1.0, (it - 1) / max(1.0, n_iter / 2))
        T = T0 ** (1 - f_)
        post = torch.softmax(ll / T + (torch.log(pi)[None] if priors else 0), dim=1)
        z = lp.argmax(1)
        if classify.on_iteration is not None:         # (research / diagnostics: the labels of every iteration)
            classify.on_iteration(it, z, ll)
        W = post if soft or T > 1.0 + 1e-6 else F.one_hot(z, K).float()   # hard once annealed: hard from a random
                                                                          # start splits by the noise (0.53 vs 0.97)
        if priors:
            pi = (W.mean(0) + 1e-4 / K)
            pi = pi / pi.sum()
        moved = float((z != z_prev).float().mean()) if z_prev is not None else 1.0
        z_prev = z
        pops = torch.bincount(z, minlength=K).tolist()
        mp = float(post.max(1).values.mean())
        converged = moved < min_change and T <= 1.0 + 1e-6 and it >= 3
        last = converged or it == n_iter
        if not last:
            if MINIBATCH is not None and it <= int(MINIBATCH[0]):
                keep = torch.rand(R, generator=g).to(dev) < min(1.0, float(MINIBATCH[1]) * K / R)
                W = W * keep[:, None].float()
            refs, res = mstep(W)
        # res: each class's half-map FSC at the iteration box, so never finer than its Nyquist (res_limit_a); the
        # final maps (box bf) give the real per-class resolution
        history.append(dict(it=it, pops=pops, weights=[round(float(w), 1) for w in W.sum(0)], changed=round(moved, 4),
                            max_posterior=round(mp, 4), T=round(T, 3),
                            res=[round(r, 2) if r == r else None for r in res], res_limit_a=round(2 * box_a / be, 2),
                            seconds=round(since(t0), 1),
                            # loo_folds: the particles' log-likelihood against references without them (held out)
                            # with the Gaussian's normalisation (each run estimates its own noise spectrum): runs
                            # with other noise estimates (split_merge, final_classes' pose choice) compare on one scale
                            **({"cv_loglik": round(float(torch.logsumexp(gpu.exact(lp), 1).sum()) - R * ll_scale * float(
                                gpu.exact(hwb * torch.log(math.pi * s2_used[shb])).sum()), 1)} if NF else {})))
        log(f"[class3d] it {it}/{n_iter}: per class {pops}, {moved * 100:.1f}% changed, mean max posterior {mp:.3f}, "
            f"T {T:.1f}, res {' / '.join(f'{r:.2f}' if r == r else '-' for r in res)} A (limit {2 * box_a / be:.1f} A at "
            f"box {be}) ({since(t0):.1f}s)")
        if last:
            break
        if live:
            _live("class3d", it, n_iter, [refs[k] for k in range(K)], res, box_a / be, counts=pops, fsc=list(live_fsc),
                  box_a=box_a, poses=A)
        if fold_ctx is not None:     # (the E-step uses the folds' references: K fewer maps held through it)
            refs = None
    refs = fold_ctx = None
    if host_tok is not None:
        from . import hostmem
        hostmem.release(host_tok)
    release_cache()
    # ---- final half maps per class at the final box, as many classes per data pass as fit
    post = torch.softmax(ll + (torch.log(pi)[None] if priors else 0), dim=1)
    z = post.argmax(1)
    W = post if soft else F.one_hot(z, K).float()
    sphf = sphere_mask(bf, diam / 2 / (box_a / bf), 3.0, dev)
    fsph = fsc_sphere(bf, diam, box_a / bf, dev)
    mapm = sphf
    if helical is not None:
        mapm, fsph = hx.helical_masks(bf, box_a / bf, helical.outer_a, helical.inner_a, helical.z_percentage, dev)
    maps, halves, fscs, res_f = [None] * K, [None] * K, [None] * K, [float("nan")] * K
    pad = auto_pad(bf, 2, dev)
    gc = pad == 1
    per = 2 * (pad * bf) ** 3 * 20 + 4 * bf ** 3 * 8
    filled = [k for k in range(K) if float(W[:, k].sum()) >= 2]
    for grp in _groups(len(filled), per, 0.6 * _free(dev)):
        cls_ = [filled[i] for i in grp]
        vols = backproject(W, cls_, bf, bf / 2 - 1, pad, gc, final=True)
        for k in cls_:
            require_finite_halves([vols[k]], f"Class3D class {k + 1}", f"{int((z == k).sum())} particles")
            h0, h1 = vols[k][0].real().nan_to_num(0), vols[k][1].real().nan_to_num(0)
            # the per-class resolution and FSC weighting of the returned maps: in fsc_sphere (1.2 x the particle
            # radius), corrected by phase randomisation - the particle sphere's edge across density correlated the
            # halves by itself. The jobs re-weight a class they report by the corrected FSC in its solvent mask
            # (report_class_mask / weighted_class_map); this sphere weighting stays for what has no such mask: the
            # half-set check's maps, a start's references, a class too small for an FSC of its own
            fk = corrected_masked_fsc(h0, h1, fsph)
            res_f[k] = resolution_from_fsc(fk, box_a)
            out = Volume(bf, dev, pad=pad, ft=0.5 * (vols[k][0].ft + vols[k][1].ft), pre=vols[k][0].pre, grid_correct=gc)
            vols[k] = None
            out.filter_shells(torch.sqrt((2 * fk / (1 + fk)).clamp(0, 1).nan_to_num(0)))
            maps[k] = (out.real() * mapm).nan_to_num(0).cpu()
            halves[k] = (h0.cpu(), h1.cpu())
            fscs[k] = fk.cpu()
            del out, h0, h1
        del vols
        release_cache()
    Az = A if S == 1 else A @ X[s_best[torch.arange(R, device=dev), z]]
    log(f"[class3d] final maps (box {bf}): " + ", ".join(
        f"class {k + 1} {int((z == k).sum())} ({res_f[k]:.2f} A)" if res_f[k] == res_f[k] else f"class {k + 1} empty"
        for k in range(K)) + f" ({since(t0):.1f}s)")
    if live:        # (no resolution: res_f is the sphere's, not what the job reports - ~8 vs ~2.7 A in a focused run)
        _live("class3d", it, it, [m if m is not None else torch.zeros((bf,) * 3) for m in maps], [None] * K,
              box_a / bf, counts=torch.bincount(z, minlength=K).tolist())
    return Class3DResult(z=z.cpu(), post=post.cpu(), A=Az.cpu(), fit=fit.cpu(), maps=maps, halves=halves, fsc=fscs,
                         res=res_f, history=history, box=bf, box_iter=be, iterations=it, converged=converged,
                         envelope=mapm.cpu())
```

</details>

[celeris/class3d.py lines 450-1426 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/class3d.py#L450-L1426)

The mixture that cuts the variability coordinates: `fit` is the EM of extreme deconvolution, `Sv` is $V + N_i$, `b`
the posterior mean of a row's true coordinate, `V` the shared spread. The first start is k-means' best partition;
another replaces it only when it is better by `TIE_NATS` (10) in log-likelihood, so near-tied optima of a cloud
without groups do not flip with GPU rounding.

<details><summary><code>celeris.class3d.mixture_starts</code> · celeris/class3d.py:158 · 65 lines</summary>

```python
def mixture_starts(Z: torch.Tensor, nvar: torch.Tensor, K: int, seed: int, n_starts: int = 8, n_iter: int = 300,
                   log=print) -> tuple:
    """Labels (R,), centres (K, d) and a summary of a Gaussian mixture on the variability coordinates Z (R, d) whose
    rows carry their own measurement noise nvar (R, d, the variance of each coefficient from its particle's CTF and
    noise): each class k has a mean and a weight, the classes share one intrinsic (diagonal) spread V, and a row of
    class k is N(mu_k, V + nvar_i) (extreme deconvolution, Bovy et al. 2011). k-means on these coordinates cuts them
    into equal pieces whatever the data hold (coordinates dominated by noise are one round cloud); the mixture lets
    the classes have their own sizes. One spread for all classes: with a spread per class a wide class took the tails
    of a heavy-tailed cloud (CB1: a 0.2 % class) and starts flipped with GPU rounding. Starts: k-means' best partition,
    then n_starts - 1 k-means++ ones, each kept only when clearly better (TIE_NATS)."""
    R, d = Z.shape
    dev = Z.device
    Z = gpu.exact(Z)                  # float64 (near-tied optima: TIE_NATS); on the CPU for MPS
    nvar = gpu.exact(nvar)
    v_all = Z.var(0)
    best = None

    def fit(mu, V, pw):
        llt = None
        for _ in range(n_iter):
            Sv = V[None] + nvar[:, None]                                       # (R, K, d)
            dz = Z[:, None] - mu[None]
            lk = -0.5 * ((dz ** 2 / Sv) + torch.log(2 * math.pi * Sv)).sum(-1) + torch.log(pw)[None]
            tot = torch.logsumexp(lk, 1)
            q = torch.exp(lk - tot[:, None])
            b = mu[None] + V[None] / Sv * dz
            Bv = V[None] - V[None] ** 2 / Sv
            qs = q.sum(0).clamp_min(1e-12)
            mu = (q[..., None] * b).sum(0) / qs[:, None]
            V = ((q[..., None] * ((mu[None] - b) ** 2 + Bv)).sum((0, 1)) / R).clamp_min(1e-6 * v_all)
            V = V[None].expand(len(mu), -1)                                    # one spread, shared
            pw = (qs / R).clamp_min(1e-6)
            pw = pw / pw.sum()
            llt_new = float(tot.sum())
            if llt is not None and abs(llt_new - llt) < 1e-7 * abs(llt):
                llt = llt_new
                break
            llt = llt_new
        return mu, V, pw, q, llt

    # the first start is k-means' best partition (8 starts); another start replaces it only when clearly better
    # (> TIE_NATS): near-tied optima of a cloud without groups must not flip with the rows' order or GPU rounding
    V0 = (v_all - nvar.mean(0)).clamp_min(0.05 * v_all)[None].repeat(K, 1)
    for s_ in range(n_starts):
        _, cen = kmeans_starts(Z.float().to(dev), K, seed, log=lambda *a: None) if s_ == 0 else \
            kmeans_starts(Z.float().to(dev), K, seed + 101 * s_, n_starts=1, log=lambda *a: None)
        r_ = fit(gpu.exact(cen), V0.clone(), torch.full((K,), 1.0 / K, dtype=torch.float64, device=Z.device))
        if best is None or r_[4] > best[4] + TIE_NATS:
            best = r_
    mu, V, pw, q, llk = best
    ll1 = fit(Z.mean(0, keepdim=True), (v_all - nvar.mean(0)).clamp_min(0.05 * v_all)[None],
              torch.ones(1, dtype=torch.float64, device=Z.device))[4]
    # K classes add K - 1 means (d each) and K - 1 free weights to the one-class model; the spread is one, shared
    # (BIC_SPREADS 0). The count was (K - 1)(2 d + 1), a spread per class the model does not have: the penalty too
    # large by (K - 1) d ln R (d 4, R 20,000, K 2: 39.6). Measured: scripts/class3d_bic_eval.py, numbers at BIC_SPREADS
    dbic = 2 * (llk - ll1) - (K - 1) * ((1 + BIC_SPREADS) * d + 1) * math.log(R)
    lab = q.argmax(1)
    mixture_starts.last_q = q.float().cpu() if mixture_starts.keep_q else None   # (start_core: each row's posterior)
    info = dict(weights=[round(float(w), 4) for w in pw], loglik_gain=round(llk - ll1, 1), delta_bic=round(dbic, 1),
                noise_share=round(float((nvar.mean(0) / v_all).mean()), 3))
    # (delta_bic is no test of heterogeneity: CB1's heavy-tailed one-population coordinates read +1587 at K 4)
    log(f"[class3d] variability coordinates: mixture of {K} with weights "
        f"{', '.join(f'{w:.2f}' for w in info['weights'])} (log-likelihood {llk - ll1:+.1f} over one class; "
        f"measurement noise {info['noise_share'] * 100:.0f}% of the coordinates' spread)")
    return lab.to(dev), mu.float().to(dev), info
```

</details>

[celeris/class3d.py lines 158-222 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/class3d.py#L158-L222)

Starting classes that are too small, or empty in one half set, are filled from the nearest rows:

<details><summary><code>celeris.class3d.reseed_small</code> · celeris/class3d.py:229 · 40 lines</summary>

```python
def reseed_small(Z: torch.Tensor, lab: torch.Tensor, cen: torch.Tensor, half: torch.Tensor, min_n: int | None = None,
                 log=print) -> torch.Tensor:
    """Starting labels lab (R,) from k-means on the coordinates Z (R, d) with centres cen (K, d): a cluster with fewer
    than min_n rows (default max(20, 1 % of the rows), at most R / 2K), or with fewer than half of that in either
    gold-standard half (half (R,) 0 / 1), takes the rows nearest its centre from the clusters that can spare them
    (those above min_n), half by half. k-means on noisy coordinates puts a few outliers in a cluster of their own
    (beta-gal, 4,139 particles, K 12: a class of 2, so one of its half maps had no particles)."""
    R, K = len(lab), len(cen)
    if min_n is None:
        min_n = max(20, int(math.ceil(0.01 * R)))
    min_n = int(max(2, min(min_n, R // (2 * K))))
    need_h = int(math.ceil(min_n / 2))
    lab = lab.clone()
    half = half.to(lab.device).long()
    moved = []
    for k in range(K):
        n_before = int((lab == k).sum())
        for h in (0, 1):
            short = need_h - int(((lab == k) & (half == h)).sum())
            if short <= 0:
                continue
            counts = torch.bincount(lab, minlength=K)
            spare = (counts - min_n).clamp_min(0)
            ok = (half == h) & (lab != k) & (spare[lab] > 0)
            d = torch.where(ok, ((Z - cen[k]) ** 2).sum(1), torch.full_like(Z[:, 0], float("inf")))
            for i in torch.argsort(d).tolist():                         # nearest first, no donor below min_n
                if short <= 0 or not torch.isfinite(d[i]):
                    break
                j = int(lab[i])
                if counts[j] > min_n:
                    lab[i] = k
                    counts[j] -= 1
                    short -= 1
        n_after = int((lab == k).sum())
        if n_after != n_before:
            moved.append(f"class {k + 1} {n_before} -> {n_after}")
    if moved:
        log(f"[class3d] starting classes below {min_n} particles (or {need_h} per half set) filled from the rows "
            f"nearest their centres: " + ", ".join(moved))
    return lab
```

</details>

[celeris/class3d.py lines 229-268 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/class3d.py#L229-L268)

The test that the classes are in the data: each half set classified on its own, each half's class maps minus their
mean, correlated with the other half's and matched by the Hungarian assignment.

<details><summary><code>celeris.class3d.half_reproducibility</code> · celeris/class3d.py:366 · 81 lines</summary>

```python
def half_reproducibility(clf, idx: torch.Tensor, A: torch.Tensor, t: torch.Tensor, K: int, res_a: float,
                         half: torch.Tensor, seed: int = 0, log=print, rows: torch.Tensor | None = None,
                         final_box: int | None = None, **kw) -> dict:
    """Do the classes come back from independent particles? Each gold-standard half set is classified on its own (same
    settings, its own references: no particle of one half is in the other's), and each half's class maps, minus that
    half's mean map, are correlated with the other half's in the particle's sphere up to res_a; classes are matched
    by that correlation (Hungarian). A real difference between particles comes back in both halves (r near 1 at
    high signal); a split of one population by noise does not: hard classification freezes any first partition
    (each particle is part of the class reference it is compared with), so the maps of a noise split differ by more
    than random halves would and posteriors read ~0.8 - the main run alone cannot tell. Returns per half-class
    pair (sorted by share) r and both shares, and the number of classes with r >= REPRO_MIN. rows (symmetry-expanded
    classification, as classify's): the particle of each row, A and t per row; a row is in its particle's half, so
    every copy of a particle is classified in the same half run (the copies share the particle's noise). final_box:
    the main run's box (default clf.bmax); the half runs never work at a larger one - the main run's box may be
    capped by the GPU's memory (`working_box`), and 2 (box_a / res_a + 6) can exceed even the particles' box (a
    1024 A box at 6 A: 354 px, where the job had capped 320 to 276 and the half check ran out of memory)."""
    from dataclasses import replace
    from scipy.optimize import linear_sum_assignment
    half = torch.as_tensor(half).long().cpu()
    bi = min(2 * math.ceil(clf.box_a / res_a + 6), int(final_box or clf.bmax))
    quiet = lambda *a: None                                         # noqa: E731
    hel = kw.pop("helical", None)
    runs = []
    rows = None if rows is None else torch.as_tensor(rows).long().cpu()
    for h in (0, 1):
        sel = torch.nonzero(half == h).squeeze(1)
        rows_h, rsel = None, sel
        if rows is not None:              # this half's rows, renumbered to its own particles
            rsel = torch.nonzero(half[rows] == h).squeeze(1)
            pos = torch.full((len(half),), -1, dtype=torch.long)
            pos[sel] = torch.arange(len(sel))
            rows_h = pos[rows[rsel]]
        hh = None
        if hel is not None:       # the half set's own segments (filament / track arrays are per particle)
            sn = sel.numpy()
            hh = replace(hel, filament=None if hel.filament is None else np.asarray(hel.filament)[sn],
                         track=None if hel.track is None else np.asarray(hel.track)[sn],
                         psi_prior=None if hel.psi_prior is None else np.asarray(hel.psi_prior)[sn])
        kw_h = kw
        if isinstance(kw.get("subtract"), (list, tuple)):     # each half set subtracts its own consensus
            kw_h = dict(kw, subtract=kw["subtract"][h])
        # (live False: a check's iterations, FSC curves and sphere resolutions are not the job's history)
        r = classify(clf, idx[sel], A[rsel], t[rsel], K, res_a, rows=rows_h, seed=seed + 1000 + h, final_box=bi,
                     log=quiet, helical=hh, **dict(kw_h, live=False))
        cnt = torch.bincount(r.z, minlength=K).float()
        live = [k for k in range(K) if r.maps[k] is not None and cnt[k] >= max(20, 0.005 * len(rsel))]
        runs.append((r, cnt / cnt.sum(), live))
        log(f"[class3d] half set {h + 1} on its own: " + ", ".join(f"{int(c)}" for c in cnt.tolist()) +
            f" {'copies' if rows is not None else 'particles'} in {r.iterations} iterations")
    dev = gpu.default()
    sph = sphere_mask(bi, mask_diameter(clf) / 2 / (clf.box_a / bi), 3.0, dev)
    if hel is not None:                     # the part of a filament's box the screw was imposed from
        from .helical import helical_masks
        sph = helical_masks(bi, clf.box_a / bi, hel.outer_a, hel.inner_a, hel.z_percentage, dev)[1]
    band = (kgrid3(bi, dev) <= clf.box_a / res_a).float()
    band[..., 0] *= 0.5 ** 0.5           # (applied to both factors: the kx = 0 column counts once, the others twice)
    diffs = []
    for r, w, live in runs:
        ms = {k: r.maps[k].to(dev) * sph for k in live}
        mean = sum(float(w[k]) * ms[k] for k in live) / max(sum(float(w[k]) for k in live), 1e-12)
        diffs.append({k: torch.fft.rfftn(ms[k] - mean) * band for k in live})
    (r0, w0, l0), (r1, w1, l1) = runs
    out = dict(pairs=[], reproduced=0, classes_half1=len(l0), classes_half2=len(l1))
    if len(l0) < 2 or len(l1) < 2:
        log(f"[class3d] the half sets on their own kept {len(l0)} / {len(l1)} classes: no class difference to compare")
        return out
    C = np.zeros((len(l0), len(l1)))
    for i, k in enumerate(l0):
        for j, l in enumerate(l1):
            a, b = diffs[0][k], diffs[1][l]
            nrm = ((a.abs() ** 2).sum().sqrt() * (b.abs() ** 2).sum().sqrt()).clamp_min(1e-30)
            C[i, j] = float((a.conj() * b).real.sum() / nrm)
    ii, jj = linear_sum_assignment(-C)
    pairs = sorted((dict(r=round(float(C[i, j]), 3), share_half1=round(float(w0[l0[i]]), 4),
                         share_half2=round(float(w1[l1[j]]), 4)) for i, j in zip(ii, jj)),
                   key=lambda d: -(d["share_half1"] + d["share_half2"]))
    out.update(pairs=pairs, reproduced=sum(d["r"] >= REPRO_MIN for d in pairs))
    log("[class3d] class differences between the half sets' own classifications: " + ", ".join(
        f"r {d['r']:.2f} ({d['share_half1'] * 100:.0f} / {d['share_half2'] * 100:.0f} %)" for d in pairs) +
        f" - {out['reproduced']} of {len(pairs)} reproduced (r >= {REPRO_MIN:g})")
    return out
```

</details>

[celeris/class3d.py lines 366-446 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/class3d.py#L366-L446)

HeteroRefine's decoy reference: phases randomised beyond `res_a`, the soft sphere, then each shell's amplitude put
back (without that step the decoy's core came out 1.7 times too strong and caught the strongest particles).

<details><summary><code>celeris.jobs_hetero.decoy_map</code> · celeris/jobs_hetero.py:709 · 20 lines</summary>

```python
def decoy_map(vol: torch.Tensor, box_a: float, res_a: float, diameter_a: float, seed: int = 0) -> torch.Tensor:
    """A junk reference: vol's Fourier phases randomised beyond res_a (its low-resolution envelope and power spectrum
    kept, no structure), inside a soft sphere of the particle diameter."""
    from .abinitio import sphere_mask
    b = vol.shape[0]
    F = torch.fft.rfftn(vol.float())
    kk = kgrid3(b, vol.device)
    g = torch.Generator().manual_seed(seed)
    ph = torch.exp(2j * np.pi * torch.rand(F.shape, generator=g)).to(vol.device)
    out = torch.fft.irfftn(torch.where(kk > box_a / res_a, F.abs() * ph, F), s=vol.shape)
    out = out * sphere_mask(b, 0.5 * diameter_a * b / box_a, 3.0, vol.device).to(out.dtype)
    # the randomised power spread over the box and the sphere cut most of it: each shell's amplitude back to vol's.
    # Without this run_hetero_refine's amplitude match (40-20 A) scaled the decoy up and its low-resolution core
    # ended 1.7 x the map's (on a D2 set: 2.9 x the power), so the strongest particles fitted the decoy best
    G = torch.fft.rfftn(out)
    sh = torch.round(kk).long().reshape(-1)
    n = int(sh.max()) + 1
    gain = torch.bincount(sh, weights=F.abs().reshape(-1).to(gpu.wide(F)), minlength=n) / \
        torch.bincount(sh, weights=G.abs().reshape(-1).to(gpu.wide(G)), minlength=n).clamp_min(1e-30)
    return torch.fft.irfftn(G * gain.float()[sh].reshape(G.shape), s=vol.shape)
```

</details>

[celeris/jobs_hetero.py lines 709-728 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/jobs_hetero.py#L709-L728)

## Settings

Class3D:

| Setting | Default | What it changes |
|---|---|---|
| `n_classes` | 4 | $K$. More classes than states gives classes split by noise; check them with `check_halves`. |
| `res_a` | 8 | E-step resolution (Å). Finer compares more detail but more noise per particle; the maps are reconstructed to the full resolution regardless. |
| `init` | variability | variability (above), random (random subsets) or consensus (the consensus map plus independent noise per class). On a simulated 30 / 70 mixture at three noise levels, variability put 0.98 / 0.93 / 0.85 of the particles in the right class, against 0.97 / 0.83 / 0.59 for random subsets and 0.98 / 0.94 / 0.90 for an E-step against the true maps (3 seeds). |
| `var_res_a` | 20 | The variability start finds its components from the frequencies to this resolution only (Å), so a state held by few particles is not lost among the noise's directions; the E-step stays at `res_a`. 0, or a value not coarser than `res_a`: the start over `res_a`. Simulated mixtures of 40,000 particles at SNR 0.01, ARI (mean of 3 seeds), 0 against 20: 50 / 50 0.755 against 0.799, 80 / 20 0.605 against 0.815, 95 / 5 0.000 against 0.643, 60 / 30 / 10 0.208 against 0.596; EMPIAR-10076 against its five published classes 0.687 against 0.740, in the same job time. |
| `loo_folds` | 8 | Each particle compared with references made without its fold of the particles (0: with every particle). With `diff_filter`, ARI mean of 3 seeds on simulated mixtures at the true poses, before / after: 50 / 50 0.799 / 0.811, 80 / 20 0.815 / 0.827, 95 / 5 0.643 / 0.822, 60 / 30 / 10 0.596 / 0.645; two held-out mixtures 0.448 / 0.607 and 0.347 / 0.793; EMPIAR-10180's classes follow cryoDRGN's latent coordinates more closely (held-out kNN accuracy above the largest class's share 0.41 -> 0.48, 2 seeds); EMPIAR-10076 against its five published classes 0.758 -> 0.747 (4 seeds: two starts merge its 1.8 % class). With the folds the classification stops when fewer than 1 % of the particles change class. Not with a focus mask. |
| `diff_filter` | on | Class references as the classes' mean plus each class's difference filtered by that difference's half-set FSC (above). Not with a focus mask. |
| `split_merge` | 0 | Up to this many merge / split moves after the EM (3 or more classes), each kept only when the particles fit better held out. EMPIAR-10076 with 2: 0.825 (3 seeds; the merged 1.8 % class recovered); EMPIAR-10180 with 2: further from cryoDRGN's latent coordinates (0.37 against 0.49) at about twice the time. |
| `reg_t` | 4 | $T_{reg}$: larger keeps more detail in the references and overfits small classes more. |
| `n_iter` | 25 | At most this many iterations; a run usually stops earlier, when fewer than 1 % of the particles change class (0.5 % without `loo_folds`). |
| `soft` | off | Off: each particle in its best class; on: weighted by its posterior. Posteriors are written either way. |
| `mask` | (none) | Focus mask (a MaskCreate job or .mrc): only that region is compared. Empty: the whole particle in a soft sphere. |
| `subtract` | on | With a mask: the consensus outside the mask is removed from each particle first. Turn it off for particles that are already subtracted (a Subtract job). |
| `sym` | C1 | Point group imposed on every class map. |
| `sym_expand` | (none) | Classify every symmetry copy of every particle in C1 (then `sym` must be C1): one row per copy. |
| `check_halves` | on | Classify each half set alone too and test whether the class differences come back (about twice the time). |
| `classes` | (all) | From a classification job: only the particles of these classes (1-based). |
| `reference_class` | 0 | When the reference job has several class maps: which is the consensus (1-based); 0: the class most particles are in. |
| `max_res_a` | 0 | Finest resolution loaded and of the final maps (Å; 0: Nyquist of the particles). |
| `diameter_a` | 0 | Particle diameter for the sphere mask (Å; 0: from the extraction). |
| `seed` | 0 | Random seed of the start, the noise and the half split when the poses have none. |
| `sharpen`, `local_res`, `mtf`, `mtf_apix` | on, on, (none), 0 | Sharpen each class's half maps with the job's own mask and compute their local resolution ([Sharpen: B-factor, FSC weighting and local resolution](sharpen)); the detector MTF and its pixel size for the sharpening. |
| `keep_duplicates` | off | Keep particles picked twice. Pairs in different half sets inflate the FSC. |
| `helix`, `helical_rise_a`, `helical_twist_deg`, `helical_sym`, `helical_outer_a`, `helical_z_percentage`, `helical_classes`, `helical_class_window_a` | 0, 0, 0, C1, 0, 0.3, filament, 0 | Classification of filament segments with a helical symmetry imposed on every class (the user's, or that of a HelicalIndex or HelicalSearch job given as `helix`); `helical_classes` sets the unit that gets a class: a whole filament, a window along it, or a segment ([HelicalSearch: the helical symmetry of a map](helicalsearch)). |
| `gpus`, `scratch` | auto | The GPUs used and whether the particle stacks are copied to the scratch disk. |

HeteroRefine (the refinement core's other settings are those of [[Refine3D: gold-standard 3D refinement|refine3d]]):

| Setting | Default | What it changes |
|---|---|---|
| `references` | (none) | One map per class (`12`, `25:2`); repeat a map for several classes; `decoy` adds a junk class. |
| `start` | auto | classes (start from Class3D at the poses), references (the maps as given) or auto (classes when every reference is the same map and the poses come from a job). |
| `start_res_a` | 8 | With start classes: the classification's E-step resolution and the refinement's first resolution (Å). |
| `class_prior` | on | With start classes: the classes' populations as the prior of each particle's class. |
| `final_classes` | on | With start classes: the start classification's classes and the input poses are kept at the end (not the refinement's). |
| `global_search` | on | The first iteration searches all orientations per class (needed for references in different frames). |
| `global_res_a` | 15 | Resolution of that search (Å). |
| `res_start_a` | 20 | First alignment and comparison resolution (Å). |
| `n_iter` | 12 | Iterations. |
| `n_local` | 1 | Local search half-width: $(2n+1)^2$ tilts times $(2n+1)$ in-plane angles per iteration. |
| `min_step_deg` | auto | Finest angular step ([Refine3D: gold-standard 3D refinement](refine3d)). With several models the pose posterior is not measured, so auto keeps 0.5° in the classification; it can go finer only in the per-class refinement (`class_refine_iters`). |
| `soft` | off | Posterior-weighted classes, tempered: the final posteriors are proportional to $\exp(\ell / 2)$ of the log-likelihood $\ell$, softer than the full likelihood would make them. |
| `mask` | auto | auto (a dynamic solvent mask per class), static, none, or one mask job for all classes. This mask is also the alignment mask: a focus mask here makes the region align the particle. |
| `decoy_res_a` | 30 | The resolution beyond which a decoy's phases are randomised (Å). |
| `check_halves` | on | Half-set reproducibility of the class differences, from the job's own half maps. |
| `class_refine_iters` | 0 | After the classification, refine each class alone for this many iterations at its own resolution. 0: off. |
| `search_new` | off | Particles without a pose in the poses job join, with poses from the global search. |
| `sym`, `drop_frac`, `seed` | C1, 0, 0 | Point group; share of worst-fitting particles left out of each reconstruction; seed of the noise added to repeated references. |
| `particle_scale`, `subpixel` | off, off | Off here: with decoy classes a per-particle scale let the decoys take a real class's particles. |
| `helix`, `helical_*` | (none) | Helical classification: every class its own screw symmetry ([HelicalSearch: the helical symmetry of a map](helicalsearch)). |

## Reading the results

- **The class table**: particles and share per class, `confident` (posterior above 0.9), the histogram of the largest
  posterior, and the corrected solvent-masked resolution. A small class reads worse simply because it has fewer
  particles: compare classes by their maps and by the resolution at equal particle numbers.
- **Reproducibility** (`check_halves`): for each class the correlation $r$ between the two half sets' own class
  differences. A real difference comes back in both halves; a split of one population by noise does not. Simulated
  30 / 70 two-state sets gave $r$ 0.72 ($K = 2$), or 0.68 plus three noise splits at 0.11 to 0.13 ($K = 4$); without
  a second state 0.00 to 0.06. Classes with $r$ below 0.3 are flagged; when fewer than two classes pass, or when the
  job keeps two classes but a half set on its own keeps only one, the job warns that the classes are noise. The limit
  0.3 is an empirical rule placed between these simulated one-state and two-state values; it is not a calibrated
  significance test, and weak real differences can read below it.
- **The check and the mask.** With a focus mask and `subtract` on, both half runs subtract the same consensus, made
  from all particles, so their agreement is not fully independent and can read high for a split that a truly
  independent test rejects. To test a masked result, refine and classify each half set from its own consensus, or
  repeat the job with another seed and compare.
- **HeteroRefine's check** is computed from its own half maps (each half set is classified against its own
  references) beyond the start resolution, with no extra run; decoys are left out of it. On a simulated C4 particle
  (8,000 particles, 30 % without its four ligands) it read $r$ 0.61 at SNR 0.1 and 0.33 at SNR 0.02, and 0.00 on a
  one-state set of the same size, where the job warned.
- **Median largest posterior** below 0.6 means the classes are hardly distinguishable at this resolution or in this
  mask. High posteriors alone prove nothing: hard classification makes them high even for noise splits.
- **Figures**: map_views.png (projections and sections per class, not masked, with each class's mask outlined;
  map_views_masked.png the class maps multiplied by their masks), progress.png (populations per iteration, changes,
  posterior histogram), fsc.png (the largest classes), views_classes.png and classNN_angdist.bild (views per class: a
  class made of one view direction is a view, not a state).
- **Cleaning or splitting.** On INX-6 (EMPIAR-10291, C8, 99.6k particles), Class3D at fixed poses ($K = 4$, 6 Å) split
  off two weaker classes; refining without them (26 % of the particles) gained 0.15 Å in the map-model FSC at 0.5
  against PDB 6KFH, while the best class alone was worse than all particles. HeteroRefine with alignment on the same
  set gave no useful classes. Keep good classes together and refine them; drop the bad ones.

## Pitfalls

- **Classes from noise**: every classification returns $K$ classes. Trust a class when it reproduces in the half sets,
  when its map shows a difference that makes sense, and when it is not one view direction.
- **The class FSC is selection-dependent**: both half sets were assigned against one reference per class, so a
  class's half maps are not fully independent of that choice. Refine the chosen particles again ([[Refine3D: gold-standard 3D refinement|refine3d]]) for
  the resolution to report.
- **A `mask` in HeteroRefine** is used for alignment too; for a small region, use Class3D with the mask instead, or
  the experimental `focus_mask` (below).
- **A small region without a mask, or without subtraction**: the classification follows larger variability elsewhere
  (Figure 1) and can freeze on a split of the noise.

## Focused multi-model refinement

This mode is experimental. Its classification passed an acceptance on simulated and EMPIAR data (below); its in-job
half-set check is a diagnostic, not a validation, and is not measured when symmetry copies are registered between the
half sets (`relax_sym`).

Class3D with a focus mask keeps every particle at its consensus pose. Two errors of that pose then decide the class
for it: a particle aligned to another symmetry copy of a nearly symmetric complex has its region outside the mask,
and a particle left in a wrong orientation by the consensus refinement is compared with the wrong part of the map.
Multi-model refinement with a `focus_mask` re-aligns the particles while it classifies them and still compares the
classes only inside the mask. Each class's reference is its own map inside the focus mask and the classes' mean
outside it, so the whole particle sets the pose while the region alone sets the class; `mask` stays the alignment
mask. Start it from the classes of a focused Class3D (`references` such as `12:1`, `12:2`), with `global_search` off,
`res_start_a` near the Class3D's resolution, `prior_deg` and `prior_a` to keep the poses near the consensus,
`relax_sym` set to the symmetry the complex nearly has (the user's choice, never applied unless the user states it), and `rescue_iters` to
search the worst-fitting particles again over all orientations.

On particles simulated from PDB 6CVM (a D2 tetramer, 465 kDa) and PDB 4YG2 (an asymmetric complex, 374 kDa), 50,000
per set with the spectral SNR and views of EMPIAR-10204 and poses from a consensus refinement, it raised the adjusted
Rand index over a focused Class3D (with `sym_expand` D2 where the complex is D2) on every set: a domain of 5 % of the
mass absent in half the particles 0.536 to 0.563, 10 % 0.774 to 0.848, a 3 % partner bound in half 0.302 to 0.396,
a 7 % domain turned 10° 0.569 to 0.687 and 15° 0.765 to 0.817, 10 % absent from the asymmetric complex 0.835 to 0.947
(there the rescue searches re-aligned most of the 7 % of particles the consensus had left more than 20° off). On
EMPIAR-10076 against its five published classes it reached 0.732 against 0.720 for the focused Class3D; the Class3D
without a mask reached 0.759 there, because those classes differ in whole regions.

Its run takes 4 to 7 times as long as the focused Class3D it starts from, measured on the same GPU model (simulated
sets 3.7 to 5.2 times, EMPIAR-10076 7.0, EMPIAR-10180 4.7): the copies of the symmetry are searched, and the rescues.
It needs the whole data set: on each half of the simulated sets alone (25,000 particles) it was no better than the
focused Class3D (5 % domain 0.508 against 0.539, 10° turn 0.530 against 0.569).

On data with one state it still splits the particles: on a simulated set of the D2 tetramer alone (50,000
particles, two classes asked for) it made classes of 60 % and 40 %, and of 64 % and 36 % (two seeds; a focused
Class3D: 98 % and 2 %). The job's half-set check, a diagnostic, can tell such a split from a real one only in the
shells where the two half sets share nothing but the data. Both half sets start from the same references, and the first iteration
compares the particles with them out to $1.15 \cdot f \cdot box / res + 3$ shells ($f$: `align_res_factor`, $res$:
`res_start_a`); a `global_search` compares them out to $box / res$ at its resolution; and with `relax_sym` each
iteration turns the second half set into the first one's frame by the symmetry copy under which the two agree best,
compared over every shell to the classes' resolution. A split by noise inherits the shared pattern, or is selected
for agreement, at every frequency so compared. The check cuts each half set's classes, less the mean of that half's
classes (decoys left out), to the shells beyond all of these (2 shells of margin) up to the classes' resolution,
multiplies them by the focus mask grown by 2 pixels with a soft edge, and correlates them with the other half's.
Masking before cutting the band would carry a shared coarse difference into the band: in a simulation with a
difference shared below `res_start_a`, the correlation read 0.96 to 0.97 with the mask applied first and −0.02 to 0.02
with the band cut first (a real difference: 0.83 to 0.86).

With `relax_sym` no shell is left, so the summary reads "not measured, symmetry registered between halves" with no
verdict (`split_reproduced` empty), and the job's first warning says that the split may be noise; on the simulated D2 sets, the one-state set among them, the check measures
nothing. Without `relax_sym`, on the simulated asymmetric complex at 2 Å per pixel from a 6 Å start (a band of 4.7 to
4.2 Å), it read $r$ 0.59 on both seeds; below 0.3 the summary says the split is not reproduced (`split_reproduced`
false) and the first warning says that the split may be noise. A one-state control without `relax_sym` has not been
measured. The split is likewise not measured when the particles hold nothing beyond those shells (EMPIAR-10076,
6.55 Å Nyquist), when a class ends with almost no particles, or when no iteration ran after the start (`n_iter` 0:
both half maps are still the starting references). The half-set check of the focused Class3D the
`references` come from is then quoted as that job's verdict on its own partition, not as one on this result: the
refinement may change the partition (on EMPIAR-10076 the focused Class3D reproduced all five classes on both seeds).
In every case the classes are kept as they are. Images re-centred on a region away from the box centre by a
re-centring Subtract are refused in this mode; Class3D classifies those.

## References

1. Scheres SHW (2012) A Bayesian View on Cryo-EM Structure Determination. *Journal of Molecular Biology* 415:406-418. [doi:10.1016/j.jmb.2011.11.010](https://doi.org/10.1016/j.jmb.2011.11.010)
2. Scheres SHW (2012) RELION: Implementation of a Bayesian approach to cryo-EM structure determination. *Journal of Structural Biology* 180:519-530. [doi:10.1016/j.jsb.2012.09.006](https://doi.org/10.1016/j.jsb.2012.09.006)
3. Punjani A, Rubinstein JL, Fleet DJ, Brubaker MA (2017) cryoSPARC: algorithms for rapid unsupervised cryo-EM structure determination. *Nature Methods* 14:290-296. [doi:10.1038/nmeth.4169](https://doi.org/10.1038/nmeth.4169)
4. Tagare HD, Kucukelbir A, Sigworth FJ, Wang H, Rao M (2015) Directly reconstructing principal components of heterogeneous particles from cryo-EM images. *Journal of Structural Biology* 191:245-262. [doi:10.1016/j.jsb.2015.05.007](https://doi.org/10.1016/j.jsb.2015.05.007)
5. Punjani A, Fleet DJ (2021) 3D variability analysis: Resolving continuous flexibility and discrete heterogeneity from single particle cryo-EM. *Journal of Structural Biology* 213:107702. [doi:10.1016/j.jsb.2021.107702](https://doi.org/10.1016/j.jsb.2021.107702)
6. Bovy J, Hogg DW, Roweis ST (2011) Extreme deconvolution: Inferring complete distribution functions from noisy, heterogeneous and incomplete observations. *The Annals of Applied Statistics* 5:1657-1677. [doi:10.1214/10-AOAS439](https://doi.org/10.1214/10-AOAS439)
7. Kimanius D, Dong L, Sharov G, Nakane T, Scheres SHW (2021) New tools for automated cryo-EM single-particle analysis in RELION-4.0. *Biochemical Journal* 478:4169-4185. [doi:10.1042/BCJ20210708](https://doi.org/10.1042/BCJ20210708)
