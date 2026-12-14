# Pick and ManualPick: finding particles on micrographs

## In plain words

A micrograph is a large, grainy picture with perhaps a few hundred copies of the protein in it, each hardly darker
than its surroundings. Before anything else can be done with them, the program has to find them. This is called
**picking**.

The picker looks for spots of about the right size. It finds most of the particles, and also some things that are not
particles: ice crystals, clumps of protein, the edge of the support film. That is expected. A few wrong picks do
little harm, because the next step, 2D classification, sorts them out ([[Class2D: maximum-likelihood 2D classification|class2d]]). A particle that was never picked
is lost. So pick generously, and look at a few micrographs to check that the circles sit on particles.

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/pick.html#demo-pick) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). How a picker finds particles, on a simulated micrograph, 1,280 Å wide, with 21 copies of beta-galactosidase (PDB 5A1A) in random orientations and one ice crystal. Protein and ice are shown bright. The template is a disc inside a darker ring. It is laid on every place of the micrograph, and the score says how much brighter the disc is than the ring around it. All scores together are the correlation map. Its peaks above the threshold are the picks. Move over either picture to place the disc. The pickers of Celeris work with the same idea and several refinements, described below.


Five things to try:

1. **Press "Slide the disc over the micrograph".** The correlation map is filled in as the disc moves. The particles,
   hardly visible in the micrograph, become bright spots, because the disc averages the noise away.
2. **Move over a bright spot and over a dark place.** Below, you see what lies under the disc, and the scores along
   the yellow line. A pick is a peak that rises above the dashed line.
3. **Show the answers, and move the threshold.** At 2.0 all 21 particles are found, together with 14 false picks. At
   3.6 only one false pick is left, but two particles are missed.
4. **Find the ice crystal.** It has the highest score of all. A good score means "bright and of the right size", not
   "a particle". 2D classification removes such picks later ([[Class2D: maximum-likelihood 2D classification|class2d]]).
5. **Change the size of the disc.** If it is much too small, it finds spots of noise. If it is much too large,
   neighbouring particles melt into one peak.

## The problem

A micrograph is mostly noise at the scale of one particle: a protein of a few hundred kDa changes the recorded
intensity by a few percent, while the shot noise in each pixel is of the same order. Before a particle can be aligned,
classified or reconstructed, its position must be known. *Pick particles (automatic)* (Pick) finds candidate positions
on every micrograph by correlating it with a simple shape, a **blob**, or with **templates** (2D class averages, or
projections of a 3D map). *Pick by hand, then train* (ManualPick) starts from particles you click on a few
micrographs, turns them into templates and picks the rest the same way. Both write a table of picks, the particle
centres in Å with a score and a few features each, which [[Extract: cutting particle images out of the micrographs|extract]] reads. The quantity estimated is the set of
particle centres; the hard part is the threshold, because nothing on a micrograph says where the particles end and the
noise begins.

## The idea in simple terms

A particle is a compact object of known size. Averaged over its area, its signal adds up while the noise averages
down, so a micrograph smoothed to the particle's scale shows particles as blobs. Picking slides a disk of the
particle's size over the smoothed micrograph and records how well each position matches; the local maxima of that
score are the candidates. To decide which candidates are particles, Celeris makes a copy of the micrograph with the
same power spectrum but random phases. The copy has the same graininess at every scale, but its "particles" are
accidents of noise. Where the real micrograph has many more high-scoring peaks than the copy, those peaks are
particles.

The picture leaves out three things the sections below add: the CTF inverts the contrast of some frequencies (the
micrograph is phase-flipped first), particles of different shapes match different blobs (the micrograph chooses among
six), and many things that are not particles also match a blob (ice crystals, aggregates, carbon edges). Celeris picks
generously and leaves those to the region filter, the contamination filters and 2D classification ([[Class2D: maximum-likelihood 2D classification|class2d]]).

## The model

**Preparation.** The micrograph is Fourier-binned to a pixel of about $D/16$ ($D$ = `diameter_a`, the particle's short
dimension; $D/20$ for template picking), phase-flipped with its fitted CTF ([[The contrast transfer function|ctf]]), inverted when the particles are
darker than the background (`dark`, cryo-EM), and band-passed. With $\chi(k)$ the CTF phase and $k$ the spatial
frequency in Å⁻¹,

$$\tilde{F}(k) = F(k)\; \mathrm{sign}(\sin \chi(k))\; \left(1 - e^{-k^2 (2D)^2}\right)\, e^{-k^2 (D/8)^2}$$

The first factor gives every frequency the same sign of contrast, the second removes gradients over more than about two
diameters, the third removes noise finer than about $D/8$. The result is scaled to unit standard deviation, so the
particles are white on a grey background. A micrograph whose CTF fit failed, or a job whose MotionCtf ran with `ctf`
none, is not flipped.

**Normalised cross-correlation** (Roseman 2003). A template $t$ with zero mean and unit norm inside a window $W$ of
$n$ pixels is correlated with the prepared image $f$; at each position $x$ the sum is divided by the image's standard
deviation in the window:

$$\mathrm{ncc}(x) = \frac{\sum_{u \in W} t(u)\, f(x + u)}{\sqrt{n\, \mathrm{var}_W f(x)}}$$

This is the Pearson correlation of the template with the patch at $x$, between -1 and 1: brightness or contrast alone
does not score. All the sums are FFT convolutions. The plain disk (`blob_shape` disk) is a soft-edged disk of
diameter $D$ in a window of radius $1.4 \cdot D/2$.

**The automatic blob** (`blob_shape` auto, the default). Dividing by the patch's own variance lowers a particle's
score, because the particle itself raises the variance. The automatic blob therefore scores the raw correlation $c(x)$
against the correlation map's own statistics in a disk of radius $3D$ around $x$:

$$z(x) = \frac{c(x) - \langle c \rangle_x}{\sqrt{\langle c^2 \rangle_x - \langle c \rangle_x^2}}$$

With the same disk this raised the average precision (AP, the area under the precision-recall curve against
published particle positions) from 0.13 to 0.16 on EMPIAR-10017, from 0.18 to 0.26 on EMPIAR-10005 and from 0.45 to
0.48 on T20S proteasome (EMPIAR-10025). The best shape also differs by particle: T20S scores best with a ring of 0.75
of the radius (AP 0.54, against 0.06 for a disk of 0.6), EMPIAR-10017 the reverse (disk 0.6: 0.63; ring 0.75: 0.01).
Six shapes are tried (disks of 1.0, 0.8, 0.6 and 0.4 of the radius, rings of 0.75 and 0.5), and the micrographs choose.
For each shape, the peaks of the micrograph and of its random-phase copies are counted above every score level $t$:
$R(t)$ real peaks and $N(t)$ peaks per copy. The shape's evidence on that micrograph is the largest excess of real
peaks over the copies' in units of the Poisson spread of the two counts,

$$e = \max_t \frac{R(t) - N(t)}{\sqrt{R(t) + N(t) + 1}}$$

The evidence of the first 8 micrographs is summed per shape, and the shape with the largest sum stays for the job
(scores of different shapes are not comparable, so they are not mixed). The job's settings then name the shape. On 35
EMPIAR entries with deposited particle positions (up to 40 micrographs each, every shape picked alone with the
job's thresholds, scored on the micrographs that did not vote), the recall of the deposited particles within a
quarter of the diameter was on average 0.009 below that of each entry's best shape (largest loss 0.09). The rule used
before, a majority vote for the shape with the most peaks above the copies' at a ratio of 0.25, lost 0.026 on average
and 0.27 on the beta-galactosidase tutorial (EMPIAR-10204), where it chose the disk of 0.4: that disk sits on the
lobes of the particle, so its picks lay 24 Å from the deposited centres (median) against 10 Å for the disk of 0.6,
and it recovered 0.62 of the deposited particles within half the diameter against 0.83.

Any of the six shapes can also be set for the job (`blob_shape`, for example "disk 0.6"); the micrographs then do not
vote. A shape of one's own is worth trying when the picks sit beside the particles' centres or on parts of them.

**The random-phase copies.** A random-phase copy keeps the micrograph's amplitudes and replaces its phases with those of
white noise: the same power spectrum, no particles. The picker makes 8 copies of each micrograph and pools their peaks;
every count $N(s)$ below is per copy. Each micrograph draws its own copies, from a seed taken from its name, so the same
micrograph gets the same copies on every run and on every GPU. With one copy drawn from the same seed for every
micrograph, the number of picks of a job depended on the draw: over 20 draws the half range was 14.8 % on
beta-galactosidase (EMPIAR-10204, 24 micrographs), 14.4 % on EMPIAR-10005 and 9.6 % on one of our data sets, and the
beta-galactosidase vote chose the disk of 0.6 in 5 of the 20 draws instead of 0.4. Because the same random phases give
nearly the same copy of every micrograph, one unlucky draw moved every micrograph's threshold the same way. With 8
copies per micrograph and a seed per micrograph, the half range was at most 2.4 % on the six benchmark sets tested
(beta-galactosidase 1.9 %) and the vote did not change in 20 draws. The F1 score against the reference particles (mean
of 20 draws) changed by 0.000 to +0.011 on the other five sets; on beta-galactosidase, against the earlier draws that
chose the same disk of 0.4, it fell from 0.659 to 0.653, with 4 % fewer picks. The 5 earlier draws that chose the disk
of 0.6 had a higher F1 score on this set (0.733), so the mean over all 20 draws fell from 0.677 to 0.653: the two disks
are nearly tied in the vote, and 8 copies settle it on the disk of 0.4. The 8 copies add 9 to 27 ms per micrograph on
one RTX PRO 6000 Blackwell Max-Q (micrographs binned to at most 4 Å per pixel; 13 to 38 ms with one copy), and the 8
voting micrographs, which try all six shapes, take about 3.3 times as long as with one copy (110 to 323 ms each).
Against one copy, a job therefore takes 9 to 27 ms longer per micrograph, plus 0.6 to 1.8 s for the 8 voting micrographs
together.

**Artefacts.** A small, very dark object such as an ice crystal or an ethane drop can carry a large share of a
micrograph's power in the picking band: on eight beta-galactosidase tutorial micrographs (EMPIAR-10204) one crystal of
about 50 Å each, at 41 to 55 robust standard deviations of the prepared image, held 8 to 14 % of it on 0.1 % of the
area. A random-phase copy spreads that power over the whole image, so the copies' peaks rose and with them the
automatic threshold and the noise floor of every particle on the micrograph. Before the copies are made, the picker
therefore sets such artefacts to the background of the prepared image, in the image it scores and in the one whose
spectrum the copies take: pixels at 16 robust standard deviations or more, or whose local rms over a disk of a quarter
diameter is 8 or more, together with the pixels of 3 or more connected to them. The reference particles of six
benchmark sets (EMPIAR-10204, the CryoPPP sets of EMPIAR-10005, 10017, 10081 and 10345, and one of our data sets; up to 40
micrographs each) reach 11.3 and 6.1 at most. The contamination filters (`max_std`, `max_mean`) still measure the image
as it is, and a micrograph without such an artefact is picked exactly as before. No candidate is taken on the masked
pixels. With a dark disk of 30 Å radius (15 robust standard deviations of the micrograph) added at a random place to
each micrograph of those six sets (24 to 100 micrographs each), the share of picks more than two diameters from it that
changed fell from 0.15 to 0.33 to between 0.008 and 0.035 on five sets, and from 0.023 to 0.003 on the sixth. A
fainter, larger disk (150 Å, 6 standard deviations) is masked only in part: the changed share fell from 0.02 to 0.27 to
0.02 to 0.20. On the micrographs as they are, the recall of the reference particles within half a diameter was the same
or higher on all six sets (EMPIAR-10204: 0.828 to 0.876), the precision the same or up to 0.021 lower, and the F1 score
changed by -0.002 to +0.005 (scripts/pick_artefact_eval.py).

**The automatic threshold.** Let $R(s)$ be the number of the micrograph's peaks with score at least $s$ and $N(s)$ the
same count on the random-phase copies (per copy). The **ratio rule** takes the lowest score at which the copies'
peaks are at most a fraction $\alpha$ = 0.75 of the real ones:

$$s_{\alpha} = \min \{ s : N(s) \leq \alpha\, R(s) \}$$

The **excess rule** counts how far the real peaks outnumber the copies',

$$E = \max_s \{ R(s) - N(s) \}, \quad \mathrm{over}\ s\ \mathrm{where}\ R(s) - N(s) \geq 3 \sqrt{R(s) + N(s)}$$

and takes the score of the best $4E$ peaks. $E$ is a lower bound on the number of particles, because the copy keeps the
particles' power and so produces some particle-like peaks itself; the factor 4 scales it up. Each micrograph's
threshold is the lower of the two scores, raised to at least `min_score` (z = 1.75). On an empty or sparse micrograph
$E$ is nowhere significant and the ratio rule alone decides. A candidate must also pass `noise_floor`: its plain
correlation with the shape (before the local standardisation) must reach the 0.3 quantile of the copies' peaks. The
local standardisation lifts weak peaks of empty ice to particle scores; the floor removes those, and the `min_score`
floor stops a micrograph whose copy holds few peaks from keeping every candidate.

The threshold is generous on purpose: 2D classification removes extra junk well, but cannot recover particles that
were never picked. On beta-galactosidase (EMPIAR-10204, the 24 movies of the RELION tutorial) the map from the excess
rule's 5,100 picks reached 3.09 Å against 3.16 Å from the ratio rule's 3,980 picks. $\alpha$ is a ratio of peak counts,
not a false-discovery rate: in simulations at $\alpha$ = 0.75 the share of false picks was 0.86 to 0.89 on micrographs
of white noise and 0.05 to 0.42 with coloured noise, and 10 of 12 empty micrographs received picks.

**Picks not told from noise** (a warning only). After the threshold, the candidates are compared with the highest peak
of each of the first 4 random-phase copies. A micrograph whose best candidate does not beat all four is flagged: with noise
alone that happens with probability 4/5 (the micrograph's own maximum is the largest of 5 equally likely maxima with
probability 1/5). The flag does not change the threshold; used as a threshold it removed real particles too (on
EMPIAR-10204 up to 358 of 2,845 true picks, on 3 of 24 micrographs with about 200 particles each).

**Laplacian of Gaussian** (`blob_shape` log). The scale-normalised operator $-\sigma^2 \nabla^2 G_\sigma$ in Fourier
space,

$$K_\sigma(k) = 4\pi^2 \sigma^2 k^2\, e^{-2\pi^2 \sigma^2 k^2}$$

responds most to a disk of diameter $d$ at $\sigma = d / (2\sqrt{2})$ (Lindeberg 1998). It is applied at diameters from
`diameter_a` to `diameter_max_a` (0: 1.25 times `diameter_a`) in steps of 8 %, the best scale is kept per pixel, and
the score is that response in robust standard deviations of the map (median and 1.4826 times the median absolute
deviation); the threshold is 2. This is the operator of RELION's Laplacian-of-Gaussian autopicker (Zivanov et al. 2018).
The random-phase copy does not work here: a linear filter's peaks on the copy are as tall as on the particles.

**Templates.** Class averages of a Class2D or Select job, or 40 projections of a map spread over the sphere (a
projection and its opposite are mirror images, which in-plane rotation cannot produce), are resampled to the working
pixel, filtered as the micrograph, masked to a circle of radius $0.6 D$ and rotated in steps of one working pixel at the
particle's edge (`angle_step` 0, about 6°). With `template_ctf` on, each template is multiplied by the micrograph's
$|\mathrm{CTF}|$, so that it carries the particles' CTF amplitudes (the micrograph is phase-flipped, which fixes the sign
only). A position's score is the best normalised correlation over templates and angles. The automatic threshold is the
mode of the candidates' score histogram: below it noise maxima dominate.

**Peaks and features.** Candidates are local maxima at least `min_dist_frac` $\times D$ apart (greedy, best first),
with sub-pixel positions from a parabola through the score map. On T20S, 0.5 recovered 90.8 % of the particles and 0.4
97.2 % at 1.6 times the picks. Each candidate keeps its score, its local standard deviation relative to the
micrograph's median (`max_std`: carbon edges and ice crystals vary strongly) and its mean over two diameters in
micrograph standard deviations (`max_mean`: thick ice, carbon). Rows and columns at the border that barely differ from
their neighbours are padding from another program's motion correction; nothing is picked there.

**Region filter.** A small U-Net (Ronneberger et al. 2015) segments each micrograph, binned to about 8.5 Å per pixel,
into five regions: ice, support film, thick ice, edge and contamination. It was trained without hand labels: "ice" is
a disk around every published particle of the training sets (among them EMPIAR-10005, -10017, -10025, -10075, -10077,
-10093 and -10240), the other regions are the strong tails of the local mean intensity and local variance where no
particle is near. A candidate is dropped when its probability of ice, the maximum over half a diameter around it, is
below `region_min` (0.05). On data sets it was not trained on (EMPIAR-10081, EMPIAR-10204, EMPIAR-10345) this kept
100 % of the published particles and removed 0 to 0.1 % of the picks: it removes picks on contamination and carbon; it
is not a filter for junk particles.

**Membranes and filaments.** With `membrane` set, membranes (vesicles, enveloped particles) are traced first and the
picks are placed relative to them: *trace* only records each pick's signed distance to the membrane, *avoid* drops
picks on the bilayer, *outside* / *inside* keep picks within a distance band on one side, and *along* places candidates
at a fixed step along each membrane, for side views of proteins standing on it. With `filament_width_a` > 0, filaments
are traced instead and cut into segments; [[Filaments: tracing, drawing and learning filaments|filaments]] describes that route.

**ManualPick.** Your clicked picks are cut from the prepared micrographs, centred and aligned into a few reference-free
2D classes: these are the templates (`templates`, 4). Template picking then suggests picks on `suggest` (4) more
micrographs for you to check. Each pick is scored by templates made from the *other half* of the picks, because
in-sample scores are about 0.03 higher and made the threshold too strict (70 % recall against 98 %). The threshold is
the lowest score at the best $\mathrm{TPR} - \mathrm{FPR}$ (true minus false positive rate) between your picks and the
suggestions you removed, or, without at least 3 removals, the 10th percentile of your picks' scores. With enough
corrections a regularised discriminant on template matches and local statistics re-scores the candidates, and is
switched on only when grouped validation improves. The approach follows EMAN2's interactive boxer (Tang et al. 2007).

## A worked example

Figure 1 is a simulated micrograph: 150 different random particles of 160 Å (each six globular domains packed at
random, seen from a random direction) in a 4,096 Å field at
2 Å per pixel, imaged at 300 kV and 1.5 µm defocus, with white noise 100 times the particles' signal variance per
pixel. At this signal-to-noise ratio the particles are hard to see in the micrograph itself (left). Binning to 10 Å per pixel, flipping and band-passing (middle) bring them out, and the score map (right) shows
them as bright spots. The micrographs chose the disk of 0.4 of the radius.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/pick-blob.png"><img src="figures/pick-blob.light.png" alt="Figure 1" width="100%"></picture>

*Figure 1.* The automatic blob picker on a simulated micrograph (150 different random particles of 160 Å, each six globular domains, 2 Å per pixel, 300 kV, 1.5 µm defocus, per-pixel signal-to-noise ratio 0.01). One quarter of the field is shown. Left: the micrograph, low-passed to about 30 Å for display. Middle: the prepared micrograph (binned to $D/16$, phase-flipped, band-passed, particles white). Right: the score $z$ with the kept picks, coloured by whether a true particle lies within half a diameter. Computed with `celeris.picking.blob_auto_candidates` at Pick's default settings.


Figure 2 shows how the threshold was set. The micrograph has 666 candidate peaks and its random-phase copies 703 each
on average; above $z \approx$ 2.4 the real peaks pull away. The ratio rule gives 2.53, which would keep 150 picks, 139
of them true (precision 0.93, recall 0.93). The excess is at most $E$ = 94.5, a lower bound on the 150 particles; the
best 378 peaks reach down to 1.46. The lower of the two is raised to the floor of 1.75. At that threshold 271 picks are kept:
147 of the 150 particles are found (recall 0.98) at a precision of 0.54. The right panel shows the trade-off: a
threshold of 2.5 would give a precision of 0.92 but lose 7 % of the particles, which cannot be recovered later, while
2D classification removes the background picks.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/pick-threshold.svg"><img src="figures/pick-threshold.light.svg" alt="Figure 2" width="100%"></picture>

*Figure 2.* Left: the number of peaks with a score of at least $s$ on the micrograph of Figure 1 and on its random-phase copies (per copy), their difference, and 0.75 times the micrograph's count. Dotted lines: the ratio rule's score, the score of the best $4E$ peaks, and the floor `min_score`; the automatic threshold is the lower of the first two, raised to the floor. Right: recall and precision of the kept picks against the simulated particle positions, as functions of the threshold.


## Choosing a picker

Each picker was run at its defaults, with the stated particle diameter, on 100 micrographs of seven public data sets,
and its kept picks were matched one to one to the deposited particle coordinates within half a diameter. The deposited
sets are the authors' final selections, so many "false" picks are real particles the authors did not keep: the
precision is a lower bound, most of all on EMPIAR-10444 and EMPIAR-10671. Precision / recall:

| Data set | Blob (default) | LoG | DeepPick, general model |
|---|---|---|---|
| EMPIAR-10025, T20S proteasome | 0.37 / 0.79 | 0.42 / 0.45 | 0.37 / 0.97 |
| EMPIAR-10216, apoferritin | 0.65 / 0.91 | 0.95 / 0.39 | 0.95 / 0.98 |
| EMPIAR-10028, 80S ribosome | 0.78 / 0.99 | 0.80 / 0.99 | 0.82 / 1.00 |
| EMPIAR-10097, haemagglutinin, grids tilted 40° | 0.34 / 0.96 | 0.48 / 0.77 | 0.30 / 0.86 |
| EMPIAR-10671, CGRP receptor in a micelle | 0.12 / 0.90 | 0.15 / 0.73 | 0.10 / 0.99 |
| EMPIAR-10345, integrin with Fabs | 0.29 / 0.95 | 0.40 / 0.98 | 0.30 / 0.95 |
| EMPIAR-10444, CALHM1 | 0.10 / 0.99 | 0.20 / 0.85 | 0.15 / 1.00 |

No picker is best on every set. The blob picker has the highest recall or close to it everywhere, and is the only one
that keeps its recall on the tilted collection (EMPIAR-10097); its weakness is precision. At the automatic threshold
alone (without `noise_floor` and `min_score`) its false picks were mostly peaks on empty ice between particles (52 % of
them on EMPIAR-10345, 57 % on EMPIAR-10028) and, on crowded micrographs, picks in the gaps beside particles (92 % on
EMPIAR-10216, 48 % on EMPIAR-10025); the two floors remove much of the first kind (EMPIAR-10028: precision 0.33 to
0.78). The LoG picker is more precise on
EMPIAR-10345 and EMPIAR-10444 but loses half of the particles of the crowded sets (EMPIAR-10216, -10025). The trained
general model of [[DeepPick: learned particle picking|deeppick]] is the most precise on large or symmetric particles (EMPIAR-10216, -10028) and finds more
of the crowded T20S, but under-calls the tilted collection. Template picking, as run with the classes a user would keep
from a first 2D classification, kept more picks than the blob at lower precision on EMPIAR-10345, -10671 and -10444.
After 2D classification (Extract, then Class2D with 50 classes) the share of particles in good classes followed the
pick precision: 0.65 (blob) against 0.99 (DeepPick) on EMPIAR-10216.

## Picking on denoised micrographs

With `pick_on` denoised, Pick and [[DeepPick: learned particle picking|deeppick]] find the particles on the micrographs of the newest finished
[[Denoise: micrographs and tomograms for the eye|denoise]] job of the input, fixed when the job is made, and Extract cuts the particles from the raw micrographs.
The Denoise job's copy is the micrograph Fourier-binned to 3 Å per pixel and denoised; its spectrum is padded back to
the raw micrograph's size, so the picker works on an image of the raw shape and pixel size and every position is in
the raw micrograph's frame. Each candidate's local standard deviation and mean, which the contamination filters
`max_std` and `max_mean` test, are measured on the raw micrograph: on a denoised micrograph empty ice has little
variance, and these filters, set on raw micrographs, removed most particles of EMPIAR-10345. A job is refused when the
Denoise job lacks a copy of a micrograph it would pick; it never falls back to the raw micrograph, which would mix two
score scales under one threshold.

Measured on five EMPIAR sets (a Denoise job trained from scratch on 48 micrographs for 300 s; scored on the 50
micrographs it did not train on), average precision raw /
denoised:

| Data set | Blob | DeepPick, general model |
|---|---|---|
| EMPIAR-10028, 80S ribosome | 0.90 / 0.89 | 0.91 / 0.89 |
| EMPIAR-10216, apoferritin | 0.89 / 0.95 | 0.97 / 0.93 |
| EMPIAR-10345, integrin with Fabs | 0.67 / 0.67 | 0.58 / 0.27 |
| EMPIAR-10444, CALHM1 | 0.29 / 0.29 | 0.30 / 0.23 |
| EMPIAR-10671, CGRP receptor | 0.15 / 0.18 | 0.18 / 0.22 |

The blob picker on denoised micrographs is better on two sets and within the run-to-run spread (0.01-0.02) on three,
and keeps far fewer false picks at its
automatic threshold where it gains (EMPIAR-10216: precision 0.65 to 0.95; after 2D classification the share of
particles in good classes 0.65 to 0.98), but it kept fewer of the deposited particles on EMPIAR-10028 (recall 0.99 to
0.96) and EMPIAR-10345 (0.93 to 0.82). DeepPick's general model, trained on raw micrographs, picks worse on denoised
ones on four of the five sets; a network trained on denoised micrographs from the same 2D selection gained on one set
and lost on two. The default stays raw.

## The algorithm

For each micrograph (on several GPUs at once when `gpus` gives several):

1. Load the dose-weighted micrograph and its CTF; prepare it (bin, phase-flip, invert, band-pass).
2. Score map: the blob shapes (auto: all six until the vote is in, then the chosen one), LoG, or the templates at
   every in-plane angle.
3. Candidates: local maxima at least `min_dist_frac` $\times D$ apart, sub-pixel positions, features; only inside the
   micrograph's real area.
4. Region map and each candidate's probability of ice; the region map is saved for the page's overlay.
5. Kept: score at least the threshold (`threshold`, or the micrograph's automatic one with its `noise_floor`) and at
   most `upper_threshold`, local standard deviation at most `max_std`, absolute local mean at most `max_mean`,
   probability of ice at least `region_min`.
6. Write every candidate with its columns and a keep flag. The Pick page's threshold slider and *Apply to all* change
   the flags of the stored candidates; nothing is picked again.

A Pick job made without a diameter waits until you measure one on a micrograph.

## In the code

The preparation every picker shares (bin, phase-flip, invert, band-pass); note the two Gaussian factors of the
band-pass:

<details><summary><code>celeris.picking.prepare</code> · celeris/picking.py:111 · 20 lines</summary>

```python
def prepare(mic: torch.Tensor, apix: float, diameter_a: float, ctf=None, optics=None, dark: bool = True,
            work_apix: float | None = None):
    """Binned, phase-flipped, band-passed micrograph with white particles: (image, its pixel size: a WorkApix)."""
    ny, nx = mic.shape
    wa = max(apix, work_apix or diameter_a / 16)
    my = min(int(round(ny * apix / wa / 2)) * 2, ny // 2 * 2)    # (never past an odd image: picknet.prepare)
    mx = min(int(round(nx * apix / wa / 2)) * 2, nx // 2 * 2)
    wa = WorkApix(apix * ny / my, apix * nx / mx)
    F = crop_half(torch.fft.rfft2(mic.float(), norm="forward"), my, mx)
    if ctf is not None and optics is not None:
        F = F * ctf_sign(my, mx, wa, ctf.defocus_u, ctf.defocus_v, ctf.angle, optics, mic.device,
                         getattr(ctf, "phase_shift", 0.0) or 0.0)
    ky, kx = _grid(my, mx, wa, mic.device)
    k2 = ky * ky + kx * kx
    hp = 1 - torch.exp(-k2 * (2 * diameter_a) ** 2)                 # remove gradients beyond ~2 diameters
    lp = torch.exp(-k2 * (diameter_a / 8) ** 2)                      # smooth below ~diameter/8
    F = F * hp * lp * (-1.0 if dark else 1.0)
    F[0, 0] = 0
    img = torch.fft.irfft2(F, s=(my, mx), norm="forward")
    return img / img.std().clamp_min(1e-9), wa
```

</details>

[celeris/picking.py lines 111-130 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/picking.py#L111-L130)

The six blob shapes: a soft disk or a Gaussian ring at a fraction of the radius, zero mean in the window:

<details><summary><code>celeris.picking.blob_shape</code> · celeris/picking.py:291 · 6 lines</summary>

```python
def blob_shape(kind_f, rr, r):
    """Blob template on a centred radius grid, zero mean over its window of 1.4 r; f is a fraction of the radius r."""
    kind, f = kind_f
    t = torch.sigmoid((f * r - rr) / (0.08 * r)) if kind == "disk" else torch.exp(-0.5 * ((rr - f * r) / (0.2 * r)) ** 2)
    win = (rr <= 1.4 * r).float()
    return (t - (t * win).sum() / win.sum()) * win
```

</details>

[celeris/picking.py lines 291-296 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/picking.py#L291-L296)

The two threshold rules on the sorted scores of the micrograph's peaks and of its random-phase copies' (pooled, counted
per copy):

<details><summary><code>celeris.picking.fdr_threshold</code> · celeris/picking.py:299 · 9 lines</summary>

```python
def fdr_threshold(score: np.ndarray, null: np.ndarray, alpha: float, copies: int = 1) -> tuple[float, int]:
    """Lowest score above which null peaks are at most alpha x the real ones, and how many real peaks that keeps.
    copies: null pools the peaks of that many noise copies (its counts per copy: / copies)."""
    o = np.sort(score)[::-1]
    if not len(o):
        return float("inf"), 0
    fp = (len(null) - np.searchsorted(np.sort(null), o)) / max(1, int(copies))
    ok = np.nonzero(fp <= alpha * np.arange(1, len(o) + 1))[0]
    return (float(o[ok[-1]]), int(ok[-1]) + 1) if len(ok) else (float("inf"), 0)
```

</details>

[celeris/picking.py lines 299-307 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/picking.py#L299-L307)

<details><summary><code>celeris.picking.excess_threshold</code> · celeris/picking.py:310 · 17 lines</summary>

```python
def excess_threshold(score: np.ndarray, null: np.ndarray, keep: float | None = None, z: float | None = None,
                     copies: int = 1) -> float:
    """Score of the best keep x E real peaks, E = the most by which the real peaks above a score outnumber the null's
    (max over t of R(t) - N(t), counted only where it is z x sqrt(R + N) above zero; a lower bound on the particles:
    the null keeps their power); inf when it nowhere is (an empty or a sparse micrograph: fdr_threshold decides).
    copies: null pools the peaks of that many noise copies (N per copy: / copies; the significance test as for one)."""
    keep = BLOB_KEEP if keep is None else keep
    z = BLOB_EXCESS_Z if z is None else z
    o = np.sort(score)[::-1]
    if not len(o) or keep <= 0:
        return float("inf")
    real = np.arange(1, len(o) + 1)
    ex = real - (len(null) - np.searchsorted(np.sort(null), o)) / max(1, int(copies))
    ex = ex[ex >= z * np.sqrt(2 * real - ex)]                       # R + N = 2R - (R - N)
    if not len(ex) or ex.max() <= 0:
        return float("inf")
    return float(o[min(len(o), max(1, round(keep * float(ex.max())))) - 1])
```

</details>

[celeris/picking.py lines 310-326 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/picking.py#L310-L326)

Peaks, minimum distance and features, shared by the blob, LoG, template and learned pickers:

<details><summary><code>celeris.picking._candidates</code> · celeris/picking.py:596 · 41 lines</summary>

```python
def _candidates(img, Fi, ncc, var, rr, wa, diameter_a, min_dist_frac, keep_maps, extra=None,
                exclude=None) -> Candidates:
    """Peaks of a score map (sub-pixel, min_dist_frac x diameter apart) with their features. extra: a map whose value
    at each peak is returned as .template. exclude: pixels where no peak is taken (an artefact set to the background:
    its flat score would be a grid of peaks)."""
    dev, (h, w) = img.device, img.shape
    r = diameter_a / 2
    big = (rr <= diameter_a).float()                                # ~2 diameters across
    mean_big = _conv(Fi, big, (h, w)) / float(big.sum())
    # minimum distance between picks (min_dist_frac x diameter, circular): local maxima over the square inscribed
    # in that circle, then greedy suppression by true distance, best score first (_spaced below)
    md = min_dist_frac * diameter_a
    k = 2 * max(1, int(md / wa / math.sqrt(2))) + 1
    # A square maximum is separable: two linear passes instead of k*k comparisons per pixel.
    pooled = torch.nn.functional.max_pool2d(ncc[None, None], (1, k), 1, (0, k // 2))
    pooled = torch.nn.functional.max_pool2d(pooled, (k, 1), 1, (k // 2, 0))[0, 0]
    peak = (ncc == pooled) & (ncc > 0)
    if exclude is not None:
        peak &= ~exclude
    e = max(1, int(math.ceil(r / wa)))
    peak[:e], peak[-e:], peak[:, :e], peak[:, -e:] = False, False, False, False
    yx = torch.nonzero(peak)
    sd = var.sqrt()
    s = ncc[yx[:, 0], yx[:, 1]]
    o = torch.argsort(s, descending=True)
    yx, s = yx[o], s[o]
    # sub-pixel position: parabola through the score map
    def para(m, c, p):
        d = m - 2 * c + p
        return torch.where(d.abs() > 1e-9, 0.5 * (m - p) / d, torch.zeros_like(d)).clamp(-0.5, 0.5)
    y, x = yx[:, 0], yx[:, 1]
    oy = para(ncc[y - 1, x], s, ncc[y + 1, x])
    ox = para(ncc[y, x - 1], s, ncc[y, x + 1])
    xy = torch.stack([(x.float() + ox) * getattr(wa, "x", wa), (y.float() + oy) * wa], 1)
    keep = torch.as_tensor(dedup(xy.cpu().numpy(), -np.arange(len(xy)), md), device=dev)   # xy is best first
    xy, y, x, s = xy[keep], y[keep], x[keep], s[keep]
    inner = sd[e:-e, e:-e] if h > 2 * e and w > 2 * e else sd
    med = inner.median().clamp_min(1e-6)
    work = dict(image=img.cpu().numpy(), score=ncc.cpu().numpy(), apix=wa) if keep_maps else {}
    return Candidates(xy.cpu().numpy(), s.cpu().numpy(), (sd[y, x] / med).cpu().numpy(),
                      mean_big[y, x].cpu().numpy(), work, None if extra is None else extra[y, x].cpu().numpy())
```

</details>

[celeris/picking.py lines 596-636 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/picking.py#L596-L636)

ManualPick's threshold from your picks and your rejections:

<details><summary><code>celeris.manualpick.choose_threshold</code> · celeris/manualpick.py:584 · 20 lines</summary>

```python
def choose_threshold(pos: np.ndarray, neg: np.ndarray) -> float | None:
    """Score threshold from the scores of the user's picks (pos; -inf: not a candidate at all) and of the suggestions
    the user removed (neg): with a few negatives, the lowest threshold of the best TPR - FPR (generous: 2D cleans
    up); without, the 10th percentile of the picks' scores (keeps ~90 % of what the user would pick)."""
    p = np.asarray(pos, float)
    pf = p[np.isfinite(p)]
    if not len(pf):
        return None
    n = np.asarray(neg, float)
    n = n[np.isfinite(n)]
    if len(n) >= 3:
        cand = np.unique(np.concatenate([pf, n]))
        # Count scores >= each threshold without allocating a thresholds x picks matrix.
        tpr = (len(pf) - np.searchsorted(np.sort(pf), cand) + np.isposinf(p).sum()) / len(p)
        fpr = (len(n) - np.searchsorted(np.sort(n), cand)) / len(n)
        j = tpr - fpr
        t = float(cand[np.flatnonzero(j >= j.max() - 1e-9)[0]])
        lower = cand[cand < t]
        return 0.5 * (t + float(lower.max())) if len(lower) else t - 1e-4
    return float(np.quantile(pf, 0.1)) - 1e-4
```

</details>

[celeris/manualpick.py lines 584-603 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/manualpick.py#L584-L603)

## Settings

Pick:

| Setting | Default | What it changes |
|---|---|---|
| `diameter_a` | 0 | The particle's short dimension (Å): binning, blob size, window, spacing of picks, Extract's default box. 0: the job waits until you measure it on a micrograph. The setting that matters most. |
| `dark` | on | Particles darker than the background (cryo-EM); off for negative stain. |
| `blob_shape` | auto | auto: the micrographs choose among six disks and rings; one of the six by name (disk 1.0, disk 0.8, disk 0.6, disk 0.4, ring 0.75, ring 0.5): that shape, no vote; disk: the plain normalised disk (negative stain); log: Laplacian of Gaussian from `diameter_a` to `diameter_max_a`. |
| `diameter_max_a` | 0 | log: the largest diameter searched (Å); 0: 1.25 times `diameter_a`. |
| `threshold` | empty | Empty: the automatic threshold of each micrograph. A number: one threshold for all. Changed on the Pick page without picking again. |
| `upper_threshold` | empty | Picks scoring above this are dropped (very strong blobs: ice, aggregates). |
| `noise_floor` | 0.3 | Automatic threshold only: a candidate's plain correlation must reach this quantile of the random-phase copies' peaks. Chosen on the seven data sets above: precision rose on every set (EMPIAR-10028 0.33 to 0.74, EMPIAR-10216 0.53 to 0.64) for at most 0.9 points of recall. 0: off. |
| `min_score` | 1.75 | Automatic threshold only: its lowest value (z). Where the copy has few peaks (EMPIAR-10028, 280 Å ribosomes) the threshold otherwise fell to about 0. 0: off. |
| `min_dist_frac` | 0.5 | The closest two picks may be, times `diameter_a` (crowded particles: 0.4). |
| `max_std`, `max_mean` | 2, 3 | Contamination filters: the largest local standard deviation (relative to the micrograph's median) and the largest absolute large-scale mean (in micrograph standard deviations). |
| `region_filter`, `region_min` | on, 0.05 | Drop candidates whose probability of ice is below `region_min`. Off on negative stain. Filaments: no ice probability; traces are cut where they lie on contamination. |
| `templates` | 0 | Template picking: a Class2D or Select job (its class averages) or a Refine3D, InitialModel, HeteroRefine or Sharpen job (projections of its map). |
| `template_classes` | none | 2D templates: only these classes (1-based); HeteroRefine / Class3D: the class whose map is projected. |
| `template_file` | empty | Templates from outside the project: an .mrcs of class averages (white protein) or an .mrc map. |
| `template_ctf` | on | Templates multiplied by the magnitude of each micrograph's CTF. |
| `n_projections` | 40 | Map templates: the number of directions over the sphere. |
| `angle_step` | 0 | In-plane step of the templates (degrees); 0: one working pixel at the particle's edge. |
| `membrane` | off | trace, avoid, outside, inside or along (above). |
| `membrane_bilayer_a` | 37 | Distance between the bilayer's head-group lines (Å). |
| `membrane_min_a`, `membrane_max_a` | 0, 0 | outside / inside: the band of distances from the membrane's middle (Å); 0: from a particle touching the membrane to one diameter further. |
| `membrane_offset_a`, `membrane_step_a`, `membrane_undecided` | 0, 0, drop | along: the pick's offset along the membrane's outward normal, the step between picks (0: `min_dist_frac` times the diameter), and what to do where the curvature does not decide which side is outside. |
| `membrane_threshold`, `membrane_min_length_a` | 1, 300 | Membranes kept: saliency relative to the automatic membrane threshold, and the shortest length (Å). |
| `filament_width_a`, `filament_step_a` | 0, 0 | Filament picking ([Filaments: tracing, drawing and learning filaments](filaments)): the filament's diameter (Å) and the step between segments (0: half the width). |
| `curate` | 0 | Pick only the micrographs a Curate, Starred or BestMicrographs job accepts. |
| `pick_on` | raw | raw: the motion-corrected micrographs; denoised: the copies of the newest finished [Denoise: micrographs and tomograms for the eye](denoise) job of these micrographs (blob and template picking), fixed when the job is made. Positions are placed on the raw micrographs and Extract cuts from them (below). |
| `figures` | sample | Control figures: sample (micrographs 1, 2, 5, 10, 20, 50, then every 100th, plus outliers), all, outliers, none, or a number. |
| `gpus` | auto | GPUs the queue runs the job on; several share the micrographs. |

ManualPick: `diameter_a` (0: measured in the picker first), `dark` (on), `templates` (4: the templates trained from the
picks), `suggest` (4: micrographs picked per *Suggest* for you to check), `min_dist_frac` (0.5) and `curate` (0), each
as above.

## Reading the results

- **Picks per micrograph and the score histogram.** Expect more picks than particles: on the simulation of Figure 2,
  1.8 picks per particle; on the data sets above the blob kept 1.3 to 10 times the deposited count. 2D classification
  separates them.
- **The micrograph figure** draws the kept picks; picks along carbon edges or on contamination are what `max_std` and
  the region filter should remove. The region overlay on the Pick page shows the five regions and moves its limit
  live.
- **A region-filter warning** (more than half of the picks above the threshold removed) means the micrographs may be
  unlike those the network was trained on: lamellae, unusual supports. Check the overlay; switch `region_filter` off
  if it covers particles.
- **The noise flag** (`noise_pick_micrographs` in the summary, `pick_above` on the micrograph panel): micrographs whose
  best candidate does not beat the random-phase copies. Many flagged micrographs mean empty holes, or a diameter that
  does not match the particles.
- Next: [[Extract: cutting particle images out of the micrographs|extract]], then [[Class2D: maximum-likelihood 2D classification|class2d]]. The particles of good 2D classes are the best training set for [[DeepPick: learned particle picking|deeppick]].

## Pitfalls

- **A wrong diameter.** Too small, and the picker fires on domains or on the edge of each particle (two picks per
  particle); too large, and neighbouring particles merge into one pick. Measure the short dimension on a micrograph.
- **Crowded micrographs.** Blob picks fall into the gaps between close-packed particles (EMPIAR-10216 above). Lower
  `min_dist_frac` to 0.4, or use templates, [[DeepPick: learned particle picking|deeppick]] or [[TemplateMatch: high-resolution 2D template matching|templatematch]].
- **Precision is not the goal of the first pick.** A strict threshold looks cleaner but loses particles that 2D
  classification could have kept; raise the threshold only after looking at the classes.
- **Negative stain.** Set `dark` off, and prefer `blob_shape` disk; the region filter is off by default there.
- **Templates from a first 2D classification** carry its biases: a missing view is not picked. Keep the blob picks as
  the reference until the template picks are shown to classify as well.

## References

1. Roseman AM (2003) Particle finding in electron micrographs using a fast local correlation algorithm. *Ultramicroscopy* 94:225-236. [doi:10.1016/S0304-3991(02)00333-9](https://doi.org/10.1016/S0304-3991(02)00333-9)
2. Voss NR, Yoshioka CK, Radermacher M, Potter CS, Carragher B (2009) DoG Picker and TiltPicker: Software tools to facilitate particle selection in single particle electron microscopy. *Journal of Structural Biology* 166:205-213. [doi:10.1016/j.jsb.2009.01.004](https://doi.org/10.1016/j.jsb.2009.01.004)
3. Lindeberg T (1998) Edge detection and ridge detection with automatic scale selection. *International Journal of Computer Vision* 30:117-156. [doi:10.1023/A:1008097225773](https://doi.org/10.1023/A:1008097225773)
4. Zivanov J, Nakane T, Forsberg BO, Kimanius D, Hagen WJ, Lindahl E, Scheres SH (2018) New tools for automated high-resolution cryo-EM structure determination in RELION-3. *eLife* 7:e42166. [doi:10.7554/eLife.42166](https://doi.org/10.7554/eLife.42166)
5. Ronneberger O, Fischer P, Brox T (2015) U-Net: Convolutional Networks for Biomedical Image Segmentation. *Medical Image Computing and Computer-Assisted Intervention - MICCAI 2015, Lecture Notes in Computer Science*, 234-241. [doi:10.1007/978-3-319-24574-4_28](https://doi.org/10.1007/978-3-319-24574-4_28)
6. Tang G, Peng L, Baldwin PR, Mann DS, Jiang W, Rees I, Ludtke SJ (2007) EMAN2: An extensible image processing suite for electron microscopy. *Journal of Structural Biology* 157:38-46. [doi:10.1016/j.jsb.2006.05.009](https://doi.org/10.1016/j.jsb.2006.05.009)
7. Wagner T, Merino F, Stabrin M, Moriya T, Antoni C, Apelbaum A, Hagel P, Sitsel O, Raisch T, Prumbaum D, Quentin D, Roderer D, Tacke S, Siebolds B, Schubert E, Shaikh TR, Lill P, Gatsogiannis C, Raunser S (2019) SPHIRE-crYOLO is a fast and accurate fully automated particle picker for cryo-EM. *Communications Biology* 2:218. [doi:10.1038/s42003-019-0437-z](https://doi.org/10.1038/s42003-019-0437-z)
8. Bepler T, Morin A, Rapp M, Brasch J, Shapiro L, Noble AJ, Berger B (2019) Positive-unlabeled convolutional neural networks for particle picking in cryo-electron micrographs. *Nature Methods* 16:1153-1160. [doi:10.1038/s41592-019-0575-8](https://doi.org/10.1038/s41592-019-0575-8)
