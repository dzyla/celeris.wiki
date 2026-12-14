# Resolution: the Fourier shell correlation

## In plain words

How sharp is a map? There is no original to compare it with. So the particles are divided into two halves at random, and
each half makes its own map. Detail that is really there appears in both maps. Noise is different in each. The two maps
are compared for coarse detail, then for finer and finer detail, and the point where they stop agreeing is called the
**resolution**. A resolution of 3 Å means that the halves still agree about details of that size, which is enough to see
the side chains of a protein.

The test is only as honest as the two halves are independent. If they have something in common besides the protein, they
agree about that too, and the number looks better than the map is. The two usual ways to be fooled are halves that
"compared notes" during processing, and a mask cut so closely that both maps share its outline.

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/fsc.html#demo-fsc) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). Two simulated half maps of beta-galactosidase (PDB 5A1A). To keep it fast, one 18 Å thick layer stands for the map, so the curve compares rings instead of shells. Blue: how well the halves agree, detail size by detail size; the resolution is read where the curve falls below 0.143. Dashed: the agreement that the map's likeness to the real protein corresponds to, which is known here because the protein is known. The FSC of the masked halves is shown as it is, without the correction for the mask that Celeris applies.


Four things to try:

1. **Add particles.** The curve moves to the right and finer detail appears, but each step costs more: from 10,000 to
   100,000 particles gains less than from 1,000 to 10,000.
2. **Choose the soft mask.** The noise around the protein no longer counts, and the resolution improves. This gain is
   real: the dashed curve moves too.
3. **Choose the mask that is too tight.** The blue curve rises above the dashed one, and the halves agree about the
   edge of the mask. This is why Celeris reports a corrected curve.
4. **Let the halves share some noise.** The curve stays high to the very end, while the map is no better. A curve that
   does not come down to zero is a warning.

## The problem

A new cryo-EM map has no ground truth to be compared with, yet every map needs a resolution: the size of the finest
detail it can be trusted for. Cryo-EM therefore measures resolution by self-consistency. The particles are split into
two halves, a map is made from each, and the two maps are compared frequency by frequency. Where they agree the maps
hold signal; where they stop agreeing they hold noise. The agreement per frequency shell is the **Fourier shell
correlation** (FSC), and the resolution is read where it falls below a threshold. This page defines the FSC, explains
why the two halves must never share information, where the thresholds 0.143 and 0.5 come from, how the effect of a
mask is removed by phase randomisation, and what the directional FSC adds.

## The idea in simple terms

Imagine two people who each transcribe half of a set of recordings of the same faint speech. Where both transcripts
agree, the speech was audible; where they differ, each person was guessing. The FSC does this for detail of every
size: for coarse features the two half maps agree almost perfectly, for finer features the agreement fades, and past
some size it is no better than chance. The comparison only works if the two people never compared notes: if they
did, they would agree on their guesses too. In cryo-EM, "comparing notes" means aligning both halves to a common
reference, and the safeguard is the **gold-standard** split described below.

The picture leaves out the mask. The maps are boxes that are mostly solvent noise around the particle; how much of
the box is compared changes the number, and that effect has its own correction.

## The model

For two half maps with Fourier transforms $F_1, F_2$ ([[Fourier transforms, sampling and filters|fourier]]), the correlation over the shell of radius $k$ (all
Fourier voxels $q$, in cycles per box, with $\mathrm{round}(|q|) = k$) is

$$\mathrm{FSC}(k) = \frac{\sum_{|q| = k} \mathrm{Re}\left(F_1(q)\, \overline{F_2(q)}\right)}{\sqrt{\sum_{|q| = k} |F_1(q)|^2} \; \sqrt{\sum_{|q| = k} |F_2(q)|^2}}$$

A shell $k$ of an $L$ Å box corresponds to the resolution $d = L / k$ Å. The FSC is 1 where the halves are identical
and scatters around 0, within about $1/\sqrt{n_k}$ for $n_k$ voxels in the shell, where they are independent noise.

**What the FSC measures.** If each half is the same signal plus independent noise of equal power, with
signal-to-noise ratio $\mathrm{SNR}$ per shell in one half map, the expected FSC is

$$\mathrm{FSC} = \frac{\mathrm{SNR}}{1 + \mathrm{SNR}}, \qquad \mathrm{SNR}_{half} = \frac{\mathrm{FSC}}{1 - \mathrm{FSC}}$$

and the full map, made from twice the particles, has twice that SNR. Rosenthal and Henderson (2003) derived from this
how well the full map (the average of the two halves) correlates with the true structure:

$$C_{ref} = \sqrt{\frac{2\,\mathrm{FSC}}{1 + \mathrm{FSC}}}$$

**Thresholds.** A resolution is one number read from a curve, where the curve crosses a threshold:

- **0.143**: half-map $\mathrm{FSC} = 0.143$ gives $C_{ref} = 0.5$. The full map then correlates 0.5 with the truth,
  the criterion X-ray crystallographers use for a figure of merit (Rosenthal and Henderson 2003). It is the
  headline number of every Celeris refinement.
- **0.5**: the older, stricter half-map criterion, at which $C_{ref}$ = 0.82. It is reported alongside, and it is the
  usual reading of a map-against-model FSC (one map against an independent model, where no square root applies).

A threshold reading summarises the curve; it depends on the mask and on the correction below. Fixed thresholds have
been criticised in favour of criteria that depend on the number of voxels per shell (van Heel and Schatz 2005).
The EM Validation Task Force recommends reporting the full curve and comparing the FSC with and without the mask
(Henderson et al. 2012); Celeris reports both (below).

**The simplification.** The relation between FSC, SNR and $C_{ref}$ assumes that both halves hold the same signal and
independent noise of equal power, spread evenly over the shell. Real half maps are close to this when the halves are
refined apart and the mask is soft; the sections below deal with the cases where they are not.

$C_{ref}$ is also the weight given to each shell when a map is shown or used as a refinement reference (when local
regularisation is off, [[Local regularisation of refinement references|localreg]]): noisy shells are turned down, not cut. This is the figure-of-merit weighting of
Rosenthal and Henderson (2003). It is not the minimum-mean-square-error (Wiener) gain, $C_{ref}^2 = 2F/(1+F)$, which
turns noisy shells down more steeply.

## A worked example

Figure 1 simulates two half maps of a known structure: a density map of bovine pancreatic trypsin inhibitor (a public
PDB model of 58 residues) in a 64 Å box at 1 Å per voxel, with a B-factor fall-off of 60 Å², and white noise added
independently to each half. The FSC of the halves crosses 0.143 at 3.50 Å and 0.5 at 4.42 Å (interpolated; 3.56 and 4.57 Å by
the shell rule). Because
the truth is known here, the prediction can be checked: the correlation of the averaged halves with the truth (green)
follows $C_{ref}$ computed from the half-map FSC (dashed) and crosses 0.5 at 3.55 Å, where the half-map FSC crosses
0.143.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/fsc-halfmaps.svg"><img src="figures/fsc-halfmaps.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* Half maps of a simulated structure and their FSC. Left: a 7 Å slab of the true map and of the two half maps. Right: the FSC of the two half maps (blue), the correlation with the truth it predicts, $C_{ref} = \sqrt{2F/(1+F)}$ (dashed), and the correlation of the averaged halves with the truth (green). Box 64 at 1 Å per voxel; computed with `celeris.abinitio.fsc_maps` and `celeris.maputil.resolution_from_fsc`.


**Reading the crossing.** The resolution reported is $L / (i - 1)$ for the first shell $i$ below the threshold, that
is, the last shell at or above it (the rule of RELION's post-processing): 3.56 Å in Figure 1. Jobs also report the
crossing interpolated between the two shells (3.50 Å), which moves smoothly as the data improve. Compare runs by the
interpolated number or by the mean FSC over a band, not by the shell-quantised one: near 3 Å in a 256 Å box,
neighbouring shells are 0.035 Å apart. Shells past the last one the half maps hold data in are not a number (NaN)
and end the curve.

## Gold-standard half sets

The FSC measures what two independent reconstructions agree on. If the halves are not independent it measures
something else, and always comes out too high. The classic failure: all particles are refined against one reference
and split afterwards. The noise the particles were aligned to is then common to both halves, the FSC reads it as
signal, and with enough iterations a refinement can "resolve" detail that was never in the data. The remedy, the
**gold standard** (Scheres and Chen 2012), is to refine the two halves entirely apart: each half's particles are
aligned only against that half's map, from a start at low resolution, where the two halves would agree anyway.

Figure 2 shows the effect with the simulated maps of Figure 1. When 40 % of the noise power is the same in both halves,
their FSC never falls below 0.143, while the map itself agrees with the truth only as well as an FSC that crosses
0.143 at 3.7 Å. For independent halves the two curves coincide.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/fsc-gold-standard.svg"><img src="figures/fsc-gold-standard.light.svg" alt="Figure 2" width="100%"></picture>

*Figure 2.* What shared noise does to the FSC. Solid: the FSC of the two half maps. Dashed: the half-map FSC that the averaged map's correlation with the truth corresponds to, $F = C^2/(2 - C^2)$. Blue: independent halves (the maps of Figure 1). Orange: the same noise power, 40 % of it shared by both halves. A simple model of halves that were not refined apart.


How Celeris keeps the halves apart:

- Every particle carries its half (`half` in the poses). Refine3D, LocalRefine, CtfRefine and Polish compare each
  particle with **its own half's** map; a Reconstruct with `halves` auto keeps the split.
- A refinement that continues from another refinement starts each half from that refinement's half map. Otherwise
  both halves start from the same map low-passed to 8 Å or to the reference's resolution, whichever is coarser.
- **Filament segments** overlap their neighbours, so the split is made by filament (`jobs_sources.filament_halves`): segments
  of one filament are never in different halves.
- **Symmetry-expanded copies** of a particle are the same image, so all copies stay in that particle's half.
- **Duplicates** (overlapping picks of one particle) would put one image in both halves; the 3D jobs remove particles
  whose centres are closer than a duplicate distance before the split.
- What the halves share must carry no signal from one map into the other: the noise spectrum (one number per shell),
  the dynamic mask (made from the low-passed average), the local regularisation of the references (each half from its
  own map; only the global FSC curve is shared, [[Local regularisation of refinement references|localreg]]), density-modified references (each half modified alone).

## Masks and their correction by phase randomisation

Outside the particle the half maps hold only solvent noise, which pulls the FSC down. Multiplying both halves by a
mask that follows the particle ([[Masks, B-factors and sharpening|masks-sharpening]]) removes that noise, and the FSC rises legitimately. But a mask
also creates correlation of its own: both halves are multiplied by the same function, which convolves both spectra
with the same kernel, so neighbouring shells mix and the masked halves correlate where the maps themselves do not.
The tighter and sharper the mask, the larger the effect.

The correction (Chen et al. 2013, the "corrected" FSC) measures that effect directly:

1. Find the shell $k_r$ where the unmasked FSC falls below 0.8.
2. From $k_r$ on, replace the phases of both half maps with random ones, keeping the amplitudes, so the halves no
   longer agree there; apply the mask; the FSC of these maps, $\mathrm{FSC}_{rand}$, is the correlation the mask
   makes from uncorrelated data.
3. From shell $k_r + 1$ on, correct:

$$\mathrm{FSC}_{true} = \frac{\mathrm{FSC}_{masked} - \mathrm{FSC}_{rand}}{1 - \mathrm{FSC}_{rand}}$$

The random phases are those of a white-noise volume's transform, so the randomised maps stay real and keep their
power. $\mathrm{FSC}_{rand}$ is the mean of 4 draws at a fixed seed: with a single draw, the 0.143 crossing of a
beta-galactosidase map (EMPIAR-10204) moved between 2.99 and 3.08 Å with the seed. Shell $k_r$ itself keeps the masked
FSC: the mask spreads correlation into it from the intact shells below, the formula would dip there, and its FSC
(about 0.8) is far from 0.143.

**Dips that the curve leaves again.** Where the halves share signal past $k_r$ and the mask cuts into density, the
formula can still dip over several shells past $k_r$ and then climb back: the leakage of the intact shells and the
shared signal past $k_r$ add coherently in the real halves but not in the randomised ones. A focus mask that leaves
out a flexible domain through connected density (one of our data sets, box 256 at 1.32 Å per voxel, 17.6 % of the
low-pass-filtered density outside the mask) gave 0.52, 0.63, 0.76, 0.81, 0.84, 0.88 and 0.90 at shells $k_r + 1$ to
$k_r + 7$ (21 to 15 Å) under a masked FSC of 0.94; relion_postprocess shows the same dip one shell later. Such a dip
is not a measurement, and the curve weights the references and the final map, where it acts as a notch filter.
Shells from $k_r + 1$ up to the first local maximum of the curve (searched while $\mathrm{FSC}_{rand} \geq 0.3$) that
lie at or above 0.143 and below that maximum are raised to it, never above the masked FSC; the same is done at the
second correction's first shells $k_l$ and $k_l + 1$ (maximum searched to $k_l + 3$), never above the first
correction's curve. The value the curve recovers to is measured one or more shells further out, where an FSC that falls
with resolution is no higher, so the raised value is a lower bound of the shells it replaces. Shells below 0.143 are
never raised, so every 0.143 crossing, and with it every reported resolution, is unchanged; a real fall at $k_r$, which
does not climb back, is left as it is. The raised shells are listed in the curve's record (`dip_filled`,
`leak_dip_filled`). On the data set above the curve reads 0.908 over those seven shells and 0.494 instead of 0.297 and
0.465 at $k_l$ and $k_l + 1$ (4.0 Å); the resolution stays 3.19 Å. On phantoms (`scripts/fsc_dip_eval.py`: box 96,
four seeds, masks from loose to cutting density, a rigid core with a mask on the core alone) no crossing moved, and in a
tight mask the raised shells came closer to the truth (mean absolute error 0.068 to 0.032). A real gap of three shells
right past $k_r$ is hidden in the curve; its crossing was already read far past the gap before. Two refinements of
4,452 β-galactosidase particles from the same start, in the automatic mask and in a mask that cuts 20 % of the density,
gave the same resolution and the same map-model FSC against 6CVM (mean 4–3 Å 0.6561 and 0.6559, 0.6567 and 0.6566).
This raising is not applied by default (`abinitio.FILL_DIPS`; a caller asks for it with `fill=True`). In a
refinement the curve also sets the alignment band and the growth of the automatic mask, and there the raised curve
changed the run: a refinement of EMPIAR-10309 (A2A receptor–mini-Gs–Nb35, C1, 30 Å start, defaults) read
10.7 Å instead of 12.35 Å at its second iteration, grew its mask twice afterwards and ended with a lower map-model FSC
against the deposited model (0.231 against 0.267 in the 5.14–4.11 Å band; the spread over three seeds was 0.008). The
curves therefore keep the formula's dips; the paragraph above describes what the option does.

The mask's soft edge sets the depth of these dips. With our mask binarised at half height and given an
outward cosine edge of 2, 4, 8, 12 or 16 voxels (2.6 to 21 Å), the first dip was 0.36, 0.33, 0.21, 0.12 and 0.06 deep
and spanned 7, 7, 4, 3 and 2 shells, and the reported resolution 3.22, 3.22, 3.22, 3.28 and 3.31 Å: a wider edge
lets in more solvent noise. A focus mask through density therefore keeps the curve smoother with an edge of about
10 Å, at a small cost in reported resolution.

Figure 3 applies a deliberately tight mask (5 % of the box, with a raised-cosine edge two voxels
wide) to the half maps of Figure 1. The
unmasked FSC crosses 0.143 at 3.50 Å, the masked FSC at 2.78 Å, and the phase-randomised curve shows how much of that
the mask made by itself; the corrected FSC crosses at 2.83 Å. The gain from 3.50 to 2.83 Å is real: the mask removed
solvent noise.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/fsc-mask-correction.svg"><img src="figures/fsc-mask-correction.light.svg" alt="Figure 3" width="100%"></picture>

*Figure 3.* The mask correction on the half maps of Figure 1. Left: half map 1 with the tight mask's half-height contour. Right: the unmasked FSC, the FSC of the masked halves, the masked FSC of halves whose phases were randomised from $k_r$ on, and the corrected FSC. Computed with `celeris.abinitio.corrected_masked_fsc`.


**Leakage of shells the halves share below 0.8.** The correction above subtracts only the correlation the mask
carries from the intact shells below $k_r$. Shells between $k_r$ and the unmasked FSC's 0.143 crossing are left
intact in the randomised maps too, so the correlation the mask spreads from them past that crossing is never
subtracted. For maps whose unmasked FSC never reaches 0.8, $k_r$ is one of the first shells and nothing of that kind
is corrected. Half maps of pure-noise particles refined from a shared 15 Å start (box 64, a mask of 3 % of the box)
reported 10.5 Å this way, with an unmasked FSC of 14.8 Å. A second correction therefore randomises from $k_l$, the
first shell where the unmasked FSC falls below 0.143, and from $k_l$ on each shell keeps the lower of the two
corrected values. As at $k_r$, the mask spreads the correlation of the intact shells into the first randomised shells
$k_l$ and $k_l + 1$, where the second curve can dip below 0.143 although the halves share signal there. A dip of one
of these shells that the next two shells leave again (both at or above 0.143) is therefore not taken; a dip further
out, or one the curve does not leave, is.

A dip spanning both shells is not taken only when the curve recovers clearly after it: the two shells that follow it
must lie above 0.143 by more than 1.6 times the spread that an FSC without common signal has in that mask and shell.
The spread is the larger of two estimates: that of the FSC of the halves' difference against their sum in the mask
(the data's own noise), and that of the FSC of two white-noise maps in the same mask, computed from the mask's own
spectrum (no random draws; it agrees with the spread of Monte-Carlo pairs to within a few per cent). The test is needed because in
masks with few independent Fourier samples per shell (a small mask at a coarse resolution), noise alone produces the
same pattern. The spread is never below that of white noise but can be above it: compared with Monte-Carlo spreads
of white-noise halves in the same masks, it is 0.94 to 1.0 times that spread at box 64 and up to 2.2 times at box 256
in the first shells, where the halves' own null reads high. The threshold of 1.6 is therefore about 1.6 standard
deviations at box 64, where it was chosen, and stricter at large boxes, where a genuine dip that it rejects is judged
by the one-shell rule.

The decision is made on the second correction's curve from 16 phase-randomisation draws instead of the usual 4. With 4
draws, the two recovery shells of a half-map pair moved by about 0.02 from one random seed to the next, which was the
whole margin, so whether the dip was left out depended on the seed. The extra draws are computed only when the curve
of the usual draws shows the two-shell pattern. If the dip passes the test, the 16-draw curve is the one reported; if
it does not, the curve of the usual draws is kept with the one-shell rule. On half maps where no dip passes, the
result is therefore identical to that of the one-shell rule.

The extra draws continue the job's own noise sequence; they are drawn once and kept, so a map whose curve shows the
pattern pays most of the cost only on its first call, although the pattern recurs on every call for that map and mask
(each refinement iteration, each mask of the FSC set, sharpening). On 16 CPU threads of a shared machine, a corrected
FSC with both corrections took about 0.55, 1.6 to 1.9 and 6.4 to 6.7 s at boxes 192, 256 and 360; a curve with the
pattern added about 1.2, 3.7 and 10 to 11 s on the first call and 0.5 to 0.65, 1.5 to 1.6 and 4.6 to 4.7 s on later
calls, so that a later call cost 1.7 to 2.2 times a call without the pattern. On an RTX 5090 at box 360 a call
without the pattern took 1.3 to 1.5 s, and one with it 6.3 s the first time (the draws are made on the CPU) and 1.48 s
after.

The threshold was chosen on synthetic half maps of box 64 that share nothing past a 15 or 12 Å low-pass, in soft
spherical masks of 0.3 to 3 % of the box (8 conditions, 2 × 100 seeds each; in one condition only 69 and 73 of the
seeds reached the second correction). The count of maps read more than one shell finer than the curve without the dip
rule was up to 15 of 100 when every two-shell dip was taken, against at most 13 for the one-shell rule; with the test
it equalled the one-shell rule's count in all 16 sets. On held-out synthetic data (other seeds; soft spheres, an
elongated ellipsoid, a mask shaped from the particle and a hard-edged sphere; 16 null conditions at boxes 64 and 96)
the counts again equalled those of the one-shell rule in every condition. Two-shell dips of these null halves
recovered to at most 0.77 (tuning) and 1.30 (held out) spreads above 0.143. On halves that share signal to Nyquist in
a mask of 0.7 % of the box (60 seeds), the one-shell rule read 46 maps as RELION's correction alone does (within one
shell), and the two-shell rule 57. On the held-out signal sets (317 maps at boxes 64 to 128), the maps read more than
one shell coarser than with RELION's correction alone fell from 24 with the one-shell rule to 7 with the two-shell
rule. The smallest recoveries of signal dips were 1.39 (tuning) and 1.56 (held out) spreads, both rejected. The
margin on both sides of the threshold is therefore narrow.

A half-map pair in a tight mask (box 192 at 2.149 Å per pixel, a mask of 2.2 % of the box), whose second curve reads
0.037, 0.139, 0.186 and 0.217 at shells $k_l$ to $k_l + 3$, read 7.80 Å without the second correction (interpolated
crossings). With the one-shell rule it read 9.65 Å on 8 of 10 random seeds that share no draws. With the two-shell
rule it read 7.93 to 8.05 Å on all 10, and on 17 of 17 seeds in all; its dips recovered by 1.71 to 2.63 spreads and
were all left out. Before the 16-draw decision, the two-shell rule read 9.65 Å on 3 of these 10 seeds. The remaining
difference of about 0.2 Å from 7.80 Å is the second correction itself at shells $k_l + 2$ onwards (0.186 and 0.217
against 0.334 and 0.322 from RELION's correction alone), not the dip. `scripts/fsc_leak_dip_eval.py` repeats the
synthetic measurements.

On half maps with signal in their own masks, the second correction left the reported resolution unchanged on 10 of 12
sets and coarsened two maps in masks of 1.1 % of the box, from 2.965 to 2.987 Å and from 2.882 to 2.902 Å. The sets
were beta-galactosidase at 5,000 to 153,000 particles, T20S, our C3 data set before and after CTF refinement,
and its four 3D classes, in masks of 0.9 to 3.4 % of the box. The two-shell rule gave the same numbers as the
one-shell rule on all 12.

The job parameter `fsc_leakage` records which rule a job uses: 0 none (jobs made before the second correction), 1 the
one-shell rule, 2 the current rule. A job keeps its value when it is run again, restarted, or made again with other
inputs, so jobs made before the current rule, including those still queued, keep version 1. Resolutions of jobs made
with different versions can therefore differ for that reason alone. This applies to the rounds of a Live session or a
RefineChain begun before the change, whose best round is chosen by resolution, so compare such jobs knowing their
`fsc_leakage`.

**The phase-randomisation-only number.** relion_postprocess makes the first correction only. So that a map can be
compared with RELION's numbers, jobs also report the first correction alone on the same half maps and mask
(job parameter `fsc_relion`): the curve `corrected_relion` in fsc.json, drawn dotted in the FSC card as *Phase
randomisation only (Chen et al. 2013)* and hidden until chosen in the legend, and `resolution_relion_a` / `resolution_relion_interp_a`
in the summary. It is never the resolution, and the loops inside a refinement do not use it. When it reads more than
0.3 Å finer than the reported resolution, the card notes that the mask is tight. Jobs made before this curve was added have none.
On five half-map pairs with their masks, the phase-randomisation-only curve against relion_postprocess 5.0.1 (resolutions in Å,
shell rule / interpolated crossing; band = mean FSC from 1.3 times RELION's crossing to the crossing):

| Half maps and mask | relion_postprocess | Phase randomisation only | Reported (leakage-corrected) | Band, RELION / phase randomisation only |
|---|---|---|---|---|
| HIV-1 capsid, RELION's tutorial refinement, tutorial FSC mask (4.4 % of the box) | 3.32 / 3.30 | 3.32 / 3.28 | 3.32 / 3.31 | 0.428 / 0.431 |
| HIV-1 capsid, Celeris refinement of 8,997 particles, same mask | 3.32 / 3.30 | 3.32 / 3.30 | 3.32 / 3.31 | 0.474 / 0.471 |
| β-galactosidase (EMPIAR-10204), 4,802 particles, automatic mask (2.0 %) | 2.91 / 2.89 | 2.91 / 2.89 | 2.91 / 2.89 | 0.428 / 0.426 |
| β-galactosidase, an earlier refinement in the same project, automatic mask | 2.99 / 2.99 | 3.02 / 2.99 | 3.02 / 3.00 | 0.390 / 0.390 |
| EMPIAR-13735 ribosomes (tomography), the job's FSC mask (17 %) | 9.38 / 9.26 | 9.38 / 9.19 | 9.38 / 9.19 | 0.354 / 0.358 |

The shell-rule numbers agree on four pairs; on the fourth the curve lies on 0.143 at that shell. The largest
difference of a single shell, 0.12, lay just past $k_r$. The phase-randomisation-only curve randomises the phases of every
coefficient whose exact radius is $k_r$ or more, keeps the masked FSC through shell $k_r + 1$ and corrects it from
shell $k_r + 2$.
Against relion_postprocess with four random seeds on three pairs (our focus mask above, β-galactosidase in its
automatic mask and in a mask cutting 20 % of the density) the largest difference of a shell is 0.027 to 0.051, 0.014
to 0.023 and 0.015 to 0.024 (RELION uses one phase-randomisation draw, Celeris the mean of four), and the resolution
is that of RELION's seeds. Before, on the focus mask, the two curves were 0.42 apart at shell $k_r + 1$. The
phase-randomisation-only curve keeps RELION's own dip at $k_r + 2$; the reported curve does not.

**Why the reported number keeps the second correction.** The two curves were compared with the truth on phantoms
(`scripts/fsc_leakage_truth_eval.py`: box 96 at 2 Å per voxel, a particle of Gaussian blobs, 8 noise seeds per
condition, masks from a soft sphere of 19-24 % of the box to one of 1 % that cuts density). The truth is the half-map
FSC implied by the correlation of the masked average with the true map, $F = C^2 / (2 - C^2)$. Crossings in Å:

| Phantom | Mask (share of the box) | Truth | RELION's correction alone | With the second correction |
|---|---|---|---|---|
| B-factor 300 Å², smooth fall through 0.143 | loose (19 %) | 8.67 | 8.64 | 8.64 |
| | tight (3.2 %) | 7.47 | 7.59 | 7.59 |
| | cutting density (1.1 %) | 7.15 | 6.78 | 6.90 |
| hard low-pass at 7.8 Å | loose (24 %) | 7.76 | 7.73 | 7.75 |
| | tight (3.4 %) | 7.78 | 7.04 | 7.73 |
| | cutting density (0.9 %) | 7.88 | 6.61 | 7.75 |
| 15 Å low-pass under strong noise | loose (24 %) | 14.10 | 13.84 | 13.92 |
| | tight (3.4 %) | 14.38 | 11.40 | 13.85 |
| | cutting density (0.9 %) | 14.81 | 13.28 | 13.83 |

Where the signal falls smoothly, the two curves agree. Where the halves share nothing past a frequency, RELION's
correction alone reads finer than the truth in tight masks, because the mask spreads the shared shells' correlation
past the cut; the second correction removes most of it and did not subtract more than the leakage in any condition
(its mean difference from the truth over the band that sets the resolution was -0.018 to +0.15, against -0.017 to
+0.41 for RELION's correction alone). A refinement of pure noise under the dynamic mask (the test
`test_noise_with_the_dynamic_mask_reports_nothing_past_the_start_small`) read 13.93 Å with RELION's correction
alone as the headline, finer than the 14.96 Å its start allows. The reported resolution therefore keeps the second
correction; when comparing with RELION, read the phase-randomisation-only number.

**A mask too tight to correct.** In the shells just past $k_r$ a very tight mask can still correlate the randomised
halves strongly. Where $\mathrm{FSC}_{rand} \geq 0.66$, the formula divides a small difference by
$1 - \mathrm{FSC}_{rand} \leq 1/3$, and the corrected value is not a measurement: a few hundredths of disagreement
become 0.1 to 0.2 of corrected FSC, and a dip below 0.143 there would be read as a resolution of 20 Å or worse. When
the corrected curve dips below 0.143 in those shells, the mask is flagged "mask too tight for the mask correction",
and the unmasked FSC is used instead: for the reported resolution and for a refinement's alignment band, FSC weights
and Wiener weights alike (RELION's post-processing falls back to the unmasked FSC in the same situation). The masked
curve is shown beside it as secondary, with the advice to use a looser mask. The fallback is always recorded: in the
summary (`fsc_dip`, and `resolution_from` names the unmasked FSC), on the FSC card and in the methods text; outside a
job (a script, the Python API) it raises a `FscFallbackWarning`.

## The FSC set every refinement reports

Every 3D refinement writes the same five curves, all from the same two unfiltered half maps, and one secondary curve
(the last row; next section):

| Curve | Mask | What it says |
|---|---|---|
| corrected | the job's mask, phase-randomisation corrected | the resolution |
| tight | the job's mask, uncorrected | close to the corrected curve for a mask of suitable softness; clearly finer than it: the mask is too sharp |
| loose | the tight mask's half-height region grown by 19 Å, then a 15 Å cosine edge | less of the mask's own correlation |
| spherical | a soft sphere, 1 out to 1.2 times the particle radius, corrected too | independent of any shape mask |
| unmasked | none | the most pessimistic: all the solvent noise |
| regularised (secondary) | the job's mask, corrected, after each half was locally regularised | comparable with programs that report regularised half maps; not the resolution |
| mask core, mask edge shell (check) | the job's mask split into its core and the rest, corrected | the mask-edge check (next section); not the resolution |

The expected order of the 0.143 resolutions is corrected ≈ tight, then loose, spherical and unmasked coarser. A
corrected (or loose) curve that rises again well past its crossing gets a warning: something correlates the halves at
high resolution (a mask edge that cuts density, shared noise, duplicated particles). A subtomogram refinement
(TomoRefine3D) with an automatic mask measures the set in a mask made from the whole final map, saved as fsc_mask.mrc.

## The mask-edge check: core and edge shell

The phase-randomisation correction removes the correlation that a mask creates by convolving both spectra with the
same kernel. It cannot remove correlation that the two half maps really share. One source of shared correlation is the
mask itself during refinement. Each half set is aligned against its own reference, but both references are multiplied
by the same tight mask and so have the same sharp boundary. The noise in each particle image is aligned, slightly, to
the strongest features of its reference, and the mask's edge is one of them. Both half maps then carry an imprint of
the same edge: correlation at high resolution, located at the mask's surface, which the masked FSC counts as signal and
the correction leaves in place.

The check splits the job's tight mask $m$ into two parts and measures the corrected FSC in each.

- The depth $x$ of a voxel: the Euclidean distance transform of the region where $m > 0.5$, on a grid of about 2 Å
  voxels, interpolated back to the map's grid. The transform measures from the voxel's centre to the centre of the
  nearest voxel outside the region, so $x$ is about half a grid voxel (about 1 Å) larger than the distance to the
  half-height surface itself.
- The width of the mask's own soft edge, $e = 2\,\mathrm{median}(x)$ over the voxels where $0.5 < m < 0.99$ (a cosine
  edge holds those voxels evenly between $x = 0$ and $x = e$), and the core's depth $D = e + \max(8\ \mathrm{Å},\ d)$,
  with $d$ the reported resolution.
- The core $c$: a raised-cosine step in $x$ centred on $D$, 0 below $x = D - 2.5$ Å and 1 above $x = D + 2.5$ Å,
  never above the mask ($c \leq m$).
- The edge shell $s = m - c$, so that $c + s = m$ in every voxel.

Both curves are corrected by phase randomisation with the draws of the reported curve. They are never replaced by the
unmasked FSC, and they are computed without the second (leakage) correction, whose "lower of the two values" rule held
both curves at the unmasked crossing in thin masks (4 of 10 real refinements). The job warns that its resolution comes
from the mask's edge when four conditions hold together:

1. the edge shell crosses 0.143 at a resolution at least 1.25 times finer (in Å) than the core;
2. the two crossings are at least 3 Fourier shells apart;
3. over the shells between the two crossings, the edge shell's FSC exceeds the core's by at least 3 standard errors;
4. the core's crossing is also at least 1.25 times coarser than the reported resolution.

The standard error comes from the half maps themselves. Their difference $h_1 - h_2$ holds only their noise, which is
independent of their sum $h_1 + h_2$ when both carry the same noise power, and both are symmetrised as the half maps
are. The FSC of $(h_1 - h_2)\,c$ against $(h_1 + h_2)\,c$ is therefore an FSC without common signal in the same mask
and with the same symmetry: a point group or a helical screw holds each Fourier coefficient several times, and on C4
and D2 phantoms its spread is about twice that of white noise in the same mask. When the two halves carry unequal
noise power $P_1 \neq P_2$, the difference and the sum correlate, and this FSC has a mean of about
$(P_1 - P_2)/(P_1 + P_2)$ where the signal is weak; the spread is therefore taken about its own mean over $\pm 3$
shells (the sample standard deviation, divided by $1 - \bar\rho^2$ with $\bar\rho$ that mean, because a correlation
about $\rho$ spreads by $(1 - \rho^2)/\sqrt{n}$). Rescaling one half to equal noise power instead would rescale its
signal as well, which the difference would then no longer cancel. A mask correlates neighbouring shells over about
the box size divided by the mask's diameter, so part of the noise moves with that local mean; point-group and helical
operators keep $|k|$, so this coupling is the mask's alone. Pairs of white-noise maps in the same mask measure it:
the ratio of their rms about zero to their spread about the local mean (averaged over $\pm 6$ shells, at least 1)
multiplies the data's spread. On a small core in a C4 phantom the spread without it read 0.49 times the observed one
at one shell, with it 0.84 to 1.67 times. On small cores whose shells the mask couples strongly (a C4 phantom with the core at 7 % of the mask's weight) the null reads 1.3 to 2 times the observed spread, so the check loses sensitivity there; it does not give false warnings. The value is never below the white-noise rms in the same mask. The spread is divided by
$1 - f_r$ beyond the randomisation shell, where $f_r$ is the FSC of the phase-randomised maps in that mask, because the
correction $(f - f_r)/(1 - f_r)$ scales the noise in the same way. The difference between the two curves is averaged over the shells with weights inversely
proportional to the sum of the two variances, and neighbouring shells count as half an independent sample each. A
core with less than 2 % of the mask's weight, or one whose noise reaches 0.15 at the finer crossing, is reported as
"not measured" with the reason, and no warning is made; the reason also names the correction's factor $1/(1 - f_r)$
when that crossing lies just past the randomisation shell and the factor is 2 or more, first when it is the cause.
The key number's tooltip gives the band difference in standard errors (band z), noting when the white-noise floor
set the noise of most of that band.

Condition 4 keeps a focus mask whose edge crosses better-ordered density next to the region of interest from warning
when the reported resolution is the core's. The consequence is that an imprint which does not change the reported
number (a core at or near the reported resolution) is not flagged, even when the edge shell reads finer.

Calibration on the half maps and masks of finished jobs (corrected FSC 0.143, RELION's shell rule; the reported
number is the job's own corrected curve, for the first four rows the corrected FSC computed again in the same mask; z
is the band difference in standard errors):

| Data | Job, mask | Reported | Core | Edge shell | z | Warns |
|---|---|---|---|---|---|---|
| a tomography sub-particle set, box 80 at 2.149 Å/px | TomoRefine3D, tight mask of 6 % of the box | 7.16 Å | 14.33 Å | 5.93 Å | 12.5 | yes |
| the same | the same settings from a reference turned by 90° (control) | 7.47 Å | 12.28 Å | 5.93 Å | 11.2 | yes |
| the same settings at sites without particles (decoy) | TomoRefine3D, the same mask | 6.88 Å | 13.22 Å | 5.54 Å | 15.0 | yes |
| the same particles at lattice poses | TomoReconstructParticle, the same mask | 11.46 Å | 9.05 Å | 11.46 Å | – | no (not measured) |
| beta-galactosidase (EMPIAR-10204), box 256 and 450, three refinements | Refine3D, automatic masks | 2.90-2.99 Å | 2.72-2.82 Å | 3.09-3.16 Å | – | no |
| HCN1 (EMPIAR-10081), box 256 | Refine3D, automatic masks (two runs) | 3.74-3.78 Å | 3.62-3.66 Å | 4.16-4.32 Å | – | no |
| the same | LocalRefine, a focus mask on part of the channel (four runs) | 3.66-3.96 Å | 3.36-3.47 Å | 3.66-4.27 Å | – | no |
| a C3 membrane protein from our laboratory, box 360 | Refine3D, automatic masks (four runs) | 2.88-3.03 Å | 2.69-2.88 Å | 2.88-3.15 Å | – | no |
| the same | LocalRefine, a focus mask on the detergent belt | 17.05 Å | 18.60 Å | 6.20 Å | 7.4 | no (condition 4) |
| the same, box 86 | the same, a second run | 19.49 Å | 17.05 Å | 9.52 Å | – | no (not measured) |
| the same, box 142 | InitialModel, C3 | 6.71 Å | 13.20 Å | 13.20 Å | – | no |
| the same, box 274 | Class3D, three classes of about 1,100 particles | 7.31-7.87 Å | 4.31-5.68 Å | 7.18-7.87 Å | – | no |
| the same, box 218 | HeteroRefine with decoy references, three classes | 3.90-10.77 Å | 3.75-21.54 Å | 4.26-21.54 Å | – | no (one not measured) |
| beta-galactosidase, box 96 | InitialModel, D2 | 7.08 Å | 7.08 Å | 7.08 Å | – | no |
| HIV-1 capsid (RELION tomography tutorial), box 128 at bin 2 | TomoRefine3D, C6 | 5.40 Å | 5.40 Å | 5.40 Å | – | no |
| EMPIAR-10988, box 96 at 6.74 Å/px (two refinements) | TomoRefine3D | 22.31, 26.96 Å | 21.57, 107.8 Å | 29.41, 35.95 Å | – | no (not measured) |
| hand-picked tomography particles, box 32 at 13.48 Å/px (two refinements) | TomoRefine3D | 26.96, 43.14 Å | 35.95, 33.18 Å | 35.95, 35.95 Å | – | no (one not measured) |

On refinements of ordered particles the core reads finer than the edge shell: the surface of a particle is more
flexible than its interior. On coarse maps the two read alike, or the core is too small to measure against its
noise. A hollow particle (a capsid, a ring) has its core in the protein wall, because the core is cut from the mask's
half-height region. TomoClass3D and TomoModes run the check per class through their class FSC files. The check takes
0.6 s at box 256 and 1.7 s at box 450 on one GPU (2 and 9 s on 16 CPU cores).

## The regularised-halves FSC

Some programs report the FSC of half maps that were filtered before the comparison; cryoSPARC's non-uniform
refinement, for example, reports the FSC of adaptively regularised half maps. Such a number is not comparable with
the FSC of raw half maps. Every refinement therefore reports one more curve, labelled *regularised halves*: the FSC
of the two half maps after each was locally regularised **from its own statistics** ([[Local regularisation of refinement references|localreg]], the regulariser of
Refine3D's `local_reg` at its defaults), in the same mask and with the same correction as the corrected curve. It is
never the resolution.

Each half's regularisation depends on that half and on one global per-shell curve, the corrected FSC of the raw
halves, which is the same for both and has no spatial content. One half's noise therefore cannot shape the other's.
For halves with independent errors and a known structure $s$, per shell

$$\mathrm{FSC}(r_1, r_2) \approx \mathrm{FSC}(r_1, s)\; \mathrm{FSC}(r_2, s)$$

and shared noise would show as an excess of the left side. On a phantom with an ordered core, a disordered belt and
noise (box 64, four noise draws) the mean excess between 8 and 2.2 Å was $-0.004$ to $0.003$ for the raw halves and
$0.000$ to $0.019$ for halves regularised alone, against $0.019$ to $0.038$ for halves regularised with gains taken from
their average. In two Refine3D runs of public data (box 256), beta-galactosidase (EMPIAR-10204) read 3.06 Å raw and
2.92 Å regularised, HCN1 (EMPIAR-10081) 3.78 Å and 3.54 Å. The calculation takes about 1.3 s at box 300 on one GPU and
works on copies of the maps; `CELERIS_REGULARISED_FSC=0` turns it off.

## Directional FSC, cFAR and SCF

One global FSC averages over all directions of Fourier space. If the particles prefer a few views, some directions are
sampled densely and others hardly at all, and the map is sharp in one direction and smeared in another. Three numbers
detect this:

- **Directional (conical) FSC** (3DFSC, Tan et al. 2017): the FSC per shell counting only the Fourier voxels within
  20° of each of 300 directions, corrected for the mask cone by cone like the global curve. From it come the
  resolution per direction; the **sphericity** of the surface at radius $1/d(u)$ (1 for an isotropic map, below about
  0.9 for a clear missing cone); and the **cFAR**, the conical FSC area ratio: per cone the area $\sum_r r^2 C_r$ from
  the origin to the shell where that cone's FSC first falls below 0.143, and the smallest area over the largest
  (below 0.5 warns of preferred orientation). A synthetic map with a 30° missing cone, resolved to 12 Å, reads a cFAR
  of 0.081. INX-6 (EMPIAR-10291, C8) reads a sphericity of 0.993, beta-galactosidase (EMPIAR-10204, D2) 0.973. The
  300 cones overlap (their axes are about 12° apart), so neighbouring cones are not independent.
- **SCF**, the sampling compensation factor (Baldwin and Lyumkis 2020), from the poses alone: each view fills the
  central plane perpendicular to it ([[Projections and the central slice|projection]]). With $S(k)$ the number of planes through Fourier direction $k$,
  normalised to 1 for uniform views,

$$\mathrm{SCF} = \frac{1}{\langle S \rangle\, \langle 1/S \rangle}$$

  over the sphere: 1 for uniform sampling, towards 0 when some directions are barely sampled. Symmetry copies of every
  view count.
- The **anisotropy**, the worst cone's resolution over the best's. Above 2.5 the warning adds that the map may be
  wrong: the half maps of a wrong start agree along the directions its views constrain and not across them, so a clean
  half-set split can still report a fine global resolution. On a tilted collection (grids tilted on purpose against
  preferred views) the anisotropy cannot tell unfilled views from a wrong map; the summary then carries a note asking
  for a check against a model or a refinement from an independent start. The tilt is read from the micrographs'
  local-defocus planes ([[MotionCtf: from movies to micrographs with a fitted CTF|motionctf]]); EMPIAR-10097, collected on 40° tilted grids, reads 42°.

A cone's FSC is noisy when few independent Fourier samples fall in it, and past $k_r$ the mask correction multiplies
that noise where the cone's own $\mathrm{FSC}_{rand}$ is near 1. Celeris predicts the noise of each cone and shell,

$$\sigma = 0.75\,\frac{1 - \rho^2}{\sqrt{N f^{2/3}}}\,(1 - f_r)^{-3/2}$$

($N$ the cone's voxels in the shell, $f$ the share of the box the mask keeps, $\rho$ the global FSC, $f_r$ the cone's
randomised FSC), fitted to isotropic surrogate half maps of nine real maps. A shell whose correction multiplies the
noise at least fivefold and leaves $\sigma > 0.15$ sets no crossing; a cone whose median $\sigma$ near its crossing
exceeds 0.055 is not measured. With fewer than half of the cones measured the summary reports the directional numbers
as not measured. Half maps of a symmetric refinement are symmetrised, so their directional FSC shows the anisotropy
of the map, which symmetry may already have filled in, not that of the raw views.

## In the code

The FSC of two spectra: cross term and powers summed per shell, divided by the product of the square roots.

<details><summary><code>celeris.abinitio._fsc_spectra</code> · celeris/abinitio.py:1166 · 17 lines</summary>

```python
def _fsc_spectra(fa: torch.Tensor, fb: torch.Tensor, sh: torch.Tensor, m: torch.Tensor,
                 weight: str | None = None) -> torch.Tensor:
    """fsc_maps from the two maps' rfftn spectra and _fsc_shells; weight: fsc_weight_mode."""
    n = fa.shape[0]
    fa, fb = fa.reshape(-1)[m], fb.reshape(-1)[m]
    nb = n // 2 + 1
    cr, a2, b2 = (fa * fb.conj()).real, fa.abs() ** 2, fb.abs() ** 2
    if fsc_weight_mode(weight) == "full":
        w = _full_weights(n, m, fa.device)
        cr, a2, b2 = cr * w, a2 * w, b2 * w
    # (spread: ROCm's float atomics on few bins serialise; the sums in the terms' dtype: float64 maps stay float64)
    cross = gpu.bin_add(torch.zeros(nb, dtype=cr.dtype, device=fa.device), 0, sh, cr)
    pa = gpu.bin_add(torch.zeros(nb, dtype=a2.dtype, device=fa.device), 0, sh, a2)
    pb = gpu.bin_add(torch.zeros(nb, dtype=b2.dtype, device=fa.device), 0, sh, b2)
    # sqrt(pa) sqrt(pb), not sqrt(pa pb): the float32 product overflows for maps of large values (~1e6 at 64^3:
    # the low shells read 0 and the resolution 21 A instead of 4.3 A)
    return cross / (torch.sqrt(pa) * torch.sqrt(pb)).clamp_min(1e-30)
```

</details>

[celeris/abinitio.py lines 1166-1182 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L1166-L1182)

The two readings of a curve: the shell rule and the interpolated crossing.

<details><summary><code>celeris.maputil.resolution_from_fsc</code> · celeris/maputil.py:58 · 17 lines</summary>

```python
def resolution_from_fsc(f, box_a: float, thr: float = 0.143, rule: str | None = None) -> float:
    """Resolution (A) of an FSC curve (one value per shell of a box_a box; tensor or array). rule (default FSC_RULE):
    "relion" - box_a / (i - 1) for the first shell i >= 1 below thr, i.e. the last shell at or above it (RELION
    postprocess); "first_below" - box_a / i (one shell finer; the refinement loops' alignment control). Either way a
    NaN shell (past the half maps' content) ends the curve at the shell before it (RELION would read NaN as not below
    and run on), a curve that never falls below thr gives the last shell, and one below thr at shell 1 gives box_a
    (RELION: infinite)."""
    rule = rule or FSC_RULE
    if rule not in FSC_RULES:
        raise ValueError(f"FSC rule {rule!r}: one of {FSC_RULES}")
    c = _curve(f)
    for i in range(1, len(c)):
        if np.isnan(c[i]):
            return box_a / max(i - 1, 1)
        if c[i] < thr:
            return box_a / (max(i - 1, 1) if rule == "relion" else i)
    return box_a / max(len(c) - 1, 1)
```

</details>

[celeris/maputil.py lines 58-74 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/maputil.py#L58-L74)

<details><summary><code>celeris.maputil.fsc_crossing</code> · celeris/maputil.py:660 · 11 lines</summary>

```python
def fsc_crossing(f, thr: float = 0.143) -> float:
    """Shell (fractional, linear between the last shell at or above thr and the first below) where f first falls
    below thr; the last shell if it never does; a NaN shell ends the curve (the shell before it, at least 1)."""
    f = _curve(f)
    for i in range(1, len(f)):
        if np.isnan(f[i]):
            return float(max(i - 1, 1))
        if f[i] < thr:
            a, b = f[i - 1], f[i]
            return i - 1 + (a - thr) / max(a - b, 1e-9) if a >= thr else float(i)
    return float(len(f) - 1)
```

</details>

[celeris/maputil.py lines 660-670 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/maputil.py#L660-L670)

The phase-randomisation correction, with the tight-mask check:

<details><summary><code>celeris.abinitio.corrected_masked_fsc</code> · celeris/abinitio.py:1459 · 174 lines</summary>

```python
def corrected_masked_fsc(h1: torch.Tensor, h2: torch.Tensor, mask: torch.Tensor, seed: int = 0, parts: bool = False,
                         k_r: int | None = None, n_rand: int = 4, weight: str | None = None, bridge=True,
                         info: dict | None = None, fallback_window: torch.Tensor | None = None, note: bool = True,
                         leakage=None, relion: bool = False, fill: bool | None = None):
    """Masked FSC of two real half maps corrected for the correlation a (tight) mask creates by itself (RELION
    PostProcess): from the shell k_r where the unmasked FSC drops below 0.8, the half maps' phases are randomised
    (whole shells, as the FSC counts them), the maps masked again, and FSC_true = (FSC_masked - FSC_random) /
    (1 - FSC_random) from shell k_r + 1 on. Shell k_r keeps the masked FSC (RELION also leaves its first randomised
    shell): the mask spreads correlation from the intact shell below into it, FSC_random is close to FSC_masked there
    and the formula dips (beta-gal: 0.97 -> 0.72); that shell's FSC is ~0.8, far from 0.143. Correcting from k_r + 3
    instead reported a simulated map whose FSC falls from 1 to 0 at k_r 3 shells too fine (RELION's k_r + 2 reads it
    one shell too fine: tests/test_wpa_fsc.py).
    The formula still dips right past k_r where the masked halves share signal there and the mask cuts into density
    (the leakage of the intact shells and the shared signal past k_r add coherently in the real halves, not in the
    randomised ones): a dip that the curve then leaves again, above 0.143, is not a measurement. fill_recovering
    raises such shells (k_r + 1 up to the shell with the largest value before f_r falls below DIP_FR) to the value
    the curve recovers to, never above the masked FSC, and lists them in the info as dip_filled (comment above
    DIP_FR: numbers); shells below 0.143 are never raised. fill: apply it (None: FILL_DIPS, off - inside a
    refinement the filled curve changed the run: comment at FILL_DIPS).
    relion: relion_postprocess's correction (fscset.relion_curve): the coefficients relion_randomised(n, k_r)
    randomised, the correction from shell relion_corrected_from(k_r) on (the masked FSC below it), no second
    correction and no fill.
    Against relion_postprocess 5.0.1 (4 random seeds) on the same halves and mask: the focus mask above DIP_FR, beta-gal
    4,452 in its auto mask and in a mask cutting 20 % of the density: largest difference per shell 0.027 - 0.051 /
    0.014 - 0.023 / 0.015 - 0.024 (0.021 / 0.016 / 0.015 against RELION's 4-seed mean: its one draw per run), the same
    resolution as RELION's seeds (3.188 vs 3.188 - 3.218; 3.063 vs 3.034 - 3.124; 3.034 vs 3.034 A); before (the
    headline's first correction) 0.42 apart at shell k_r + 1 on the focus mask.
    The random phases are those of white noise's transform (Hermitian: the kz = 0 plane of independent random phases
    lost 64 % of its power in irfftn), and FSC_random is the mean of n_rand draws (seeds seed, seed + 1, ...): one draw
    put the 0.143 crossing of a beta-gal map (EMPIAR-10204) at 2.99 / 2.99 / 2.99 / 3.08 A for seeds 0-3 (the corrected FSC near
    the crossing varied by 0.004-0.01 between draws).
    Past k_r, where the mask alone still correlates the randomised halves strongly (FSC_random >= maputil.F_R_SKIP
    0.66), the formula divides a small difference by 1 - FSC_random <= 1/3 and does not measure: with a tight mask cut
    into strong density it dipped to 0.142 one shell past k_r (22.5 A) on a 3.25 A map, which was read as the
    resolution and set the refinement's alignment band. bridge: the FSC bridge rule (maputil.bridge_dip) - True:
    the rule in force (maputil.bridge_rule(): the job's own, else BRIDGE_RULE 2), 1 / 2: that rule, False: none.
    Rule 1 replaces such a run, when one of its shells is below 0.143 and the first two measured shells after it are
    at or above it, by the line from shell k_r to the first measured shell. Rule 2 never bridges: such a dip flags
    the mask (maputil.TIGHT_MASK) and the curve returned is the unmasked FSC - for the reported resolution and for a
    refinement's alignment band and weights alike (RELION's postprocess falls back the same way) - with the computed
    masked curve in the info (computed_curve, computed_shell) and the masked FSC of the halves high-passed at k_r over
    the dip as a diagnostic (computed for a flagged dip only). The decision travels with the curve: the returned curve carries it
    as attribute fsc_info (maputil.bridge_dip's info: rule, k_r, span, status, high_passed_fsc; fsc_info_of reads
    it; reports use it instead of a correction of their own), and info (a dict) receives it too. parts' f_m and f_r
    are unchanged (maputil.bridged_shells finds rule 1's bridged shells from them). fallback_window: a broad soft
    window (a helix: fscset.face_taper - its untapered FSC reads the box faces' step as signal) whose own corrected FSC
    is rule 2's fallback instead of the unmasked one.
    parts: also return (masked, randomised, unmasked FSC, k_r). k_r: randomise from this shell instead (e.g. one shell
    for two maps compared in one mask: the unmasked FSC of a whole map says little about a small masked region).
    On a GPU without room for its arrays (~40 n^3 bytes: shells, both spectra, one randomisation draw) it runs on the
    CPU with the same numbers (the phases are drawn on the CPU anyway): a box-450 Refine3D on a 24 GB Apple M4 Pro
    failed here at iteration 5 with 11.6 GB of its own state on the GPU. weight: fsc_weight_mode (half / full).
    note: record a rule-2 fallback (maputil.note_fallback; False: a trial whose caller records it or measures in
    another mask instead - measurable_mask). leakage: the second (LEAK_TH) correction's version for this call
    (maputil.leakage_version: 0 / False none, True / a number / text that version); None: the one in force
    (maputil.fsc_leakage_version: a job's own, FSC_LEAKAGE outside any job; fscset.relion_curve asks for 0)."""
    n = h1.shape[0]
    dev = h1.device
    if gpu.is_gpu(dev) and 40 * n ** 3 > _free(dev):
        cpu = torch.device("cpu")
        r = corrected_masked_fsc(h1.to(cpu), h2.to(cpu), mask.to(cpu), seed, parts, k_r, n_rand, weight, bridge=bridge,
                                 info=info, fallback_window=None if fallback_window is None else fallback_window.to(cpu),
                                 note=note, leakage=leakage, relion=relion, fill=fill)
        if parts:
            out = tuple(x.to(dev) if torch.is_tensor(x) else x for x in r)
            return (keep_fsc_info(out[0], r[0]),) + out[1:]
        return keep_fsc_info(r.to(dev), r)
    sh, m, full = _fsc_shells(n, h1.device)     # (the shells and the half maps' spectra made once for all the FSCs here)
    shells = (sh, m)
    weight = fsc_weight_mode(weight)
    fill = FILL_DIPS if fill is None else bool(fill)
    fts = [torch.fft.rfftn(h) for h in (h1, h2)]
    f_un = _fsc_spectra(*fts, *shells, weight=weight)
    if k_r is None:
        k_r = randomise_from(f_un)
    rand = relion_randomised(n, k_r, h1.device) if relion else (full >= k_r)
    del full
    f_m = _fsc_spectra(torch.fft.rfftn(h1 * mask), torch.fft.rfftn(h2 * mask), *shells, weight=weight)
    # the phases drawn on the CPU: the same numbers on every device (a CUDA generator's stream differs from the CPU's
    # for one seed, and with 3 draws a count's ParticleCurve resolution moved across low_res_a: B 135 on the CPU, 145 on
    # CUDA from the same images)
    noise = phase_noise(tuple(h1.shape), seed, 2 * max(1, int(n_rand)))
    f_r = torch.zeros_like(f_m)
    for i in range(max(1, int(n_rand))):
        out = []
        for j, ft in enumerate(fts):
            ph = torch.fft.rfftn(noise[2 * i + j].to(h1.device))
            ph = ph / ph.abs().clamp_min(1e-30)
            out.append(torch.fft.irfftn(torch.where(rand, ft.abs() * ph, ft), s=h1.shape) * mask)
            del ph
        f_r += _fsc_spectra(torch.fft.rfftn(out[0]), torch.fft.rfftn(out[1]), *shells, weight=weight)
        del out
    f_r /= max(1, int(n_rand))
    f = f_m.clone()
    hi = torch.arange(len(f), device=f.device) >= (relion_corrected_from(k_r) if relion else k_r + 1)
    f[hi] = (f_m[hi] - f_r[hi]) / (1 - f_r[hi]).clamp_min(1e-6)
    binfo = {}
    if relion:
        leakage = 0
    elif fill:
        f, filled = fill_recovering(f, f_m, k_r + 1, first_dip_end(f_r, k_r))
        if filled:
            binfo["dip_filled"] = filled
    if bridge is not False and bridge is not None:
        rule = bridge_rule() if bridge is True else int(bridge)
        f_hp = None
        if rule != 1 and tight_mask_dip(f, f_r, k_r) is not None:
            # a diagnostic beside the flag: the masked FSC of the halves high-passed at k_r (the shells the
            # randomisation replaces), without the correlation the mask carries up from below k_r
            hp = [torch.fft.rfftn(torch.fft.irfftn(ft * rand, s=h1.shape) * mask) for ft in fts]
            f_hp = _fsc_spectra(*hp, *shells, weight=weight)
            del hp
        f_fb = f_un
        if rule != 1 and fallback_window is not None and tight_mask_dip(f, f_r, k_r) is not None:
            # the window is a broad soft mask of its own: its FSC corrected too (the window alone spreads a sharp
            # fall's signal past it - a helix band-limited at 4.2 A read 3.45 A tapered, 4.2 A corrected in it)
            f_fb = corrected_masked_fsc(h1, h2, fallback_window, seed=seed, n_rand=n_rand, weight=weight, bridge=False,
                                        leakage=leakage)
            binfo["fallback"] = FALLBACK_WINDOW_TEXT
        c, span = bridge_dip(f, f_r, k_r, rule=rule, f_hp=f_hp, info=binfo, f_un=f_fb)
        if span is not None or binfo.get("source") == "unmasked":
            f = torch.as_tensor(c, dtype=f.dtype, device=f.device)
        if binfo.get("source") == "unmasked" and note:     # never silent (maputil.note_fallback)
            from .maputil import note_fallback
            note_fallback(binfo, n)
    else:
        binfo.update(rule=0, k_r=k_r, span=None, status=None)
    from .maputil import leakage_version
    leak_ver = leakage_version(leakage)
    if binfo.get("source") != "unmasked" and leak_ver:
        # leakage of the shells the halves share down to the unmasked FSC's LEAK_TH crossing: randomised again from
        # the first shell below it (k_l), each shell past k_l keeps the lower of the two corrected values
        below = torch.nonzero(f_un[k_r + 1:] < LEAK_TH)
        k_l = int(below[0]) + k_r + 1 if len(below) else None
        if k_l is not None and k_l > k_r + 1:
            rand2 = _fsc_shells(n, h1.device)[2] >= k_l
            f_r2 = torch.zeros_like(f_m)
            for i in range(max(1, int(n_rand))):
                out = []
                for j, ft in enumerate(fts):
                    ph = torch.fft.rfftn(noise[2 * i + j].to(h1.device))
                    ph = ph / ph.abs().clamp_min(1e-30)
                    out.append(torch.fft.irfftn(torch.where(rand2, ft.abs() * ph, ft), s=h1.shape) * mask)
                    del ph
                f_r2 += _fsc_spectra(torch.fft.rfftn(out[0]), torch.fft.rfftn(out[1]), *shells, weight=weight)
                del out
            del rand2
            f_r2 /= max(1, int(n_rand))
            f2 = (f_m - f_r2) / (1 - f_r2).clamp_min(1e-6)
            drop_kept_noise(noise)                  # (not held beside the judge's own draws)
            dinfo, judged = {}, []
            dip = leak_dip(f2, k_l, leak_ver,
                           null=lambda: leak_null_rms(h1, h2, mask, shells, weight, at=(k_l + 2, k_l + 3)),
                           judge=lambda: leak_judge_curve(f_m, f_r2, n_rand, fts, k_l, mask, shells, weight, seed,
                                                          tuple(h1.shape)),
                           info=dinfo, judged=judged)
            if judged:                                  # (a two-shell dip passed on LEAK_DIP_DRAWS draws: that curve)
                f2 = judged[0]
            filled2 = []
            if FILL_DIPS if fill is None else fill:
                f2, filled2 = fill_recovering(f2, f, k_l, min(k_l + LEAK_RECOVER, len(f2) - 1), stop=k_l + 2)
            low = (torch.arange(len(f), device=f.device) >= k_l) & (f2 < f) & ~dip
            if bool(low.any()):
                f = torch.where(low, f2, f)
            binfo.update(leak_k=k_l, leak_shells=int(low.sum()), **dinfo)
            if filled2:
                binfo["leak_dip_filled"] = filled2
    binfo["leak_version"] = leak_ver if binfo.get("source") != "unmasked" else 0
    if info is not None:
        info.update(binfo)
    f.fsc_info = binfo
    f.fsc_random = f_r           # (the randomised-phase and masked FSCs behind it, for measurable_mask: not in the
    f.fsc_masked = f_m           # info, a dict)
    return (f, f_m, f_r, f_un, k_r) if parts else f
```

</details>

[celeris/abinitio.py lines 1459-1632 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L1459-L1632)

The set of curves, the regularised halves, and the directional numbers:

<details><summary><code>celeris.fscset.fsc_set</code> · celeris/fscset.py:201 · 79 lines</summary>

```python
def fsc_set(h1, h2, tight, apix: float, diameter_a: float | None = None, corrected=None, device=None,
            k_end: int | None = None, helical: bool = False, bridge_note: bool = False,
            bridged: list | None = None, corrected_info: dict | None = None) -> dict:
    """The curves of the module docstring (numpy, per shell of the n^3 box) for two half maps and the tight mask.
    corrected: a corrected curve the job measured its own way (LocalRefine: from its own randomisation shell) - kept
    instead of computing one (then no 'randomised'). k_end: the last shell the half maps hold data in (default: found,
    content_shell); every curve is NaN after it. helical: the unmasked curve with the z faces tapered (face_taper).
    bridge_note (with corrected): bridged - the shells the calculation that made the given curve bridged (from its
    own parts, maputil.bridged_shells; [] none) - come back as "_bridged"; without them a correction is made here in
    this mask and the shells it bridged come back as "_bridged_diagnostic": a separate check, which says nothing of
    whether the given curve was bridged. The bridge decision of the reported curve (maputil.bridge_dip's info: rule,
    k_r, span, status) comes back as "_bridge": the one the given curve carries (corrected_info, else its fsc_info
    attribute: abinitio.corrected_masked_fsc's own, no correction made here), else that of the correction made here;
    a separate check's (a given curve without its decision) as "_bridge_diagnostic" - both with bridge_note only.
    For set_warnings' note (report_halves pops them all)."""
    from .abinitio import corrected_masked_fsc, fsc_maps, require_finite_halves
    dev = torch.device(device) if device is not None else (h1.device if torch.is_tensor(h1) else torch.device("cpu"))
    a = torch.as_tensor(np.asarray(h1) if not torch.is_tensor(h1) else h1).float().to(dev)
    b = torch.as_tensor(np.asarray(h2) if not torch.is_tensor(h2) else h2).float().to(dev)
    # a NaN / inf voxel is a failed reconstruction: refused, never zeroed (nan_to_num gave a finite, near-perfect curve)
    require_finite_halves([(a, b)], "FSC set")
    m = torch.as_tensor(np.asarray(tight) if not torch.is_tensor(tight) else tight).float().to(dev).clamp(0, 1)
    n = a.shape[0]
    k_end = content_shell(a, b) if k_end is None else int(k_end)
    out = {}
    bridged_diag = None
    bridged = None if corrected is None or not bridge_note or bridged is None else list(bridged)
    from .abinitio import fsc_info_of
    binfo, binfo_diag = {}, {}
    given_info = corrected_info if corrected_info is not None else (fsc_info_of(corrected) if corrected is not None
                                                                     else None)
    if corrected is None:
        fw_ = face_taper(n, apix, dev) if helical else None     # (rule 2's unmasked fallback as the unmasked curve)
        f_c, f_m, f_r, f_un, _ = corrected_masked_fsc(a, b, m, parts=True, info=binfo, fallback_window=fw_)
        out.update(corrected=f_c, tight=f_m, randomised=f_r, unmasked=f_un)
        del fw_
    elif given_info is not None:
        binfo = dict(given_info)            # the curve's own decision (no correction made here)
    elif bridge_note and bridged is None:
        # the job's own corrected curve without its calculation's bridge record: whether this mask's correction needs
        # a bridge is read from one made here - a separate check (only for the note; its curves are not written)
        from .maputil import bridged_shells
        f_c, f_m, f_r, _, _ = corrected_masked_fsc(a, b, m, parts=True, info=binfo_diag)
        bridged_diag = bridged_shells(f_c, f_m, f_r)
        del f_c, f_m, f_r
    if corrected is not None:
        out.update(corrected=torch.as_tensor(np.asarray(corrected.cpu() if torch.is_tensor(corrected) else corrected,
                                                        np.float32)), tight=fsc_maps(a * m, b * m),
                   unmasked=fsc_maps(a, b))
    lk = relion_curve(a, b, m, binfo if corrected is None else given_info)
    if lk is not None:
        out["corrected_relion"] = lk
    if helical:
        ft = face_taper(n, apix, dev)
        out["unmasked"] = fsc_maps(a * ft, b * ft)
        del ft
    lm = loose_mask(m, apix)
    out["loose"] = fsc_maps(a * lm, b * lm)
    del lm
    d = diameter_a or mask_diameter(m, apix)
    sm = spherical_mask(n, apix, d, dev)
    # corrected by phase randomisation, as the tight curve is (an edge across density correlates the halves); its own bridge decision beside it
    out["spherical"] = corrected_masked_fsc(a, b, sm)
    sph_info = fsc_info_of(out["spherical"])
    del sm, a, b, m
    out = {k: (v.cpu().numpy() if torch.is_tensor(v) else np.asarray(v)).astype(np.float64) for k, v in out.items()}
    for v in out.values():                  # no data past k_end: the mask's leakage only, in every curve alike
        v[k_end + 1:] = np.nan
    if bridged is not None:
        out["_bridged"] = [k for k in bridged if k <= k_end]
    if bridged_diag:
        out["_bridged_diagnostic"] = [k for k in bridged_diag if k <= k_end]
    if bridge_note and (sph_info or {}).get("status"):
        out["_bridge_spherical"] = sph_info
    if bridge_note and binfo.get("status"):
        out["_bridge"] = binfo
    if bridge_note and binfo_diag.get("status"):
        out["_bridge_diagnostic"] = binfo_diag
    return out
```

</details>

[celeris/fscset.py lines 201-279 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/fscset.py#L201-L279)

<details><summary><code>celeris.fscset.regularised_halves</code> · celeris/fscset.py:313 · 19 lines</summary>

```python
def regularised_halves(h1, h2, tight, apix: float, fsc, fsc_info: dict | None = None, **opts) -> list:
    """The two half maps, each locally regularised alone (localreg.local_regularise with the Refine3D / Reconstruct
    local_reg defaults: noise level per band from the masked half and the global FSC, gains from the half's own local
    power, the low band at the global weight). tight: the solvent mask (n^3, 0..1); fsc: the raw corrected FSC per shell
    (NaN = no data: 0). Nothing of one half's map enters the other's regularisation - only the one global curve fsc,
    the same for both. fsc_info: fsc's bridge decision when fsc no longer carries it (an array): a fallback curve
    (FSC bridge rule 2) sets no noise level (localreg). opts: local_regularise's keyword arguments (tests)."""
    from . import localreg as lreg
    from .maputil import resolution_from_fsc
    n = int(h1.shape[0])
    from .abinitio import keep_fsc_info
    f = keep_fsc_info(torch.as_tensor(np.nan_to_num(np.asarray(fsc.detach().float().cpu() if torch.is_tensor(fsc)
                                                               else fsc, np.float32), nan=0.0)), fsc)
    if fsc_info is not None:
        f.fsc_info = fsc_info
    res = max(resolution_from_fsc(f, n * apix, rule="first_below"), 2.2 * apix)
    m = torch.as_tensor(tight).float()
    return [lreg.local_regularise(torch.as_tensor(h).float(), apix, res, mask=m.to(torch.as_tensor(h).device), fsc=f,
                                  **opts) for h in (h1, h2)]
```

</details>

[celeris/fscset.py lines 313-331 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/fscset.py#L313-L331)

The mask-edge check: the core and the edge shell of a tight mask, the corrected FSC of several masks from one set of
randomised maps (with the null of each from the halves' difference against their sum), and that null's spread per
shell.

<details><summary><code>celeris.fscset.core_shell_masks</code> · celeris/fscset.py:973 · 38 lines</summary>

```python
def core_shell_masks(tight, apix: float, depth_a: float, soft_a: float = MASK_EDGE_SOFT_A) -> tuple:
    """(core, shell, info) of a tight mask (n^3, 0..1). d = the distance (A) inside the mask's half-height surface
    (exact Euclidean distance on a grid of ~2 A voxels, as loose_mask, interpolated back); edge_in = how far inside it
    the mask reaches 0.99: twice the median of d over its 0.5 - 0.99 voxels (a cosine edge's inner half holds d evenly
    from 0 to edge_in; a median, as dips of the mask deep inside it - mask_tighten, a graded membrane - put a tail of
    such voxels far inside: the 95th percentile read 11.4 A on a membrane protein's auto mask whose edge is 5 A; 0 for
    a binary mask). core = a cosine
    step from 0 to 1 over soft_a centred at d = edge_in + depth_a, never above the mask; shell = mask - core (>= 0), so
    core + shell = mask. info: edge_in_a, depth_a (from the half-height surface), deepest_a (the deepest point of the
    mask), core_share (core weight / mask weight), core_box_share (core > 0.5, share of the box)."""
    from scipy import ndimage
    t = torch.as_tensor(tight).float().clamp(0, 1)
    n = t.shape[0]
    nb = min(n, max(32, int(math.ceil(n * apix / 2.0 / 2)) * 2))
    vox = n * apix / nb
    small = F.interpolate(t[None, None], size=(nb, nb, nb), mode="trilinear", align_corners=False)[0, 0] \
        if nb != n else t
    s = small.cpu().numpy()
    inside = s > 0.5
    info = dict(edge_in_a=0.0, depth_a=None, deepest_a=0.0, core_share=0.0, core_box_share=0.0)
    if not inside.any():
        z = torch.zeros_like(t)
        return z, t.clone(), info
    d = ndimage.distance_transform_edt(inside) * vox
    ramp = inside & (s < 0.99)
    edge_in = 2.0 * float(np.median(d[ramp])) if ramp.any() else 0.0
    at = edge_in + float(depth_a)
    x = np.clip((d - (at - soft_a / 2)) / max(soft_a, 1e-6), 0, 1)
    c = torch.as_tensor((0.5 * (1 - np.cos(np.pi * x))).astype(np.float32), device=t.device)
    if nb != n:
        c = F.interpolate(c[None, None], size=(n, n, n), mode="trilinear", align_corners=False)[0, 0]
    core = torch.minimum(c.clamp(0, 1), t)
    shell = (t - core).clamp_min(0)
    tw = float(t.sum())
    info.update(edge_in_a=round(edge_in, 2), depth_a=round(at, 2), deepest_a=round(float(d.max()), 2),
                core_share=round(float(core.sum()) / max(tw, 1e-9), 4),
                core_box_share=round(float((core > 0.5).float().mean()), 5))
    return core, shell, info
```

</details>

[celeris/fscset.py lines 973-1010 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/fscset.py#L973-L1010)

<details><summary><code>celeris.abinitio.corrected_masked_fscs</code> · celeris/abinitio.py:1997 · 112 lines</summary>

```python
def corrected_masked_fscs(h1: torch.Tensor, h2: torch.Tensor, masks: list, seed: int = 0, n_rand: int = 4,
                          weight: str | None = None, bridge=1, infos: list | None = None,
                          leakage: bool | int | str | None = None, nulls: list | None = None,
                          fill: bool | None = None) -> list:
    """corrected_masked_fsc for several masks of the same two half maps, sharing what does not depend on the mask: the
    half maps' spectra, the unmasked FSC and its randomisation shell k_r, and each draw's phase-randomised maps (and
    the leakage correction's). Each curve is the one corrected_masked_fsc(h1, h2, mask, seed, n_rand=n_rand,
    weight=weight, bridge=bridge) returns (tests/test_mask_edge.py checks it); bridge 1 (rule 1) or False only: rule
    2's unmasked fallback is never made, so every curve is measured in its own mask (fscset.mask_edge_check: the FSC
    of a region). infos: a list that receives each curve's bridge decision (dict). leakage: the second (LEAK_TH)
    correction on / off or its version (maputil.leakage_version: True = the version in force, else FSC_LEAKAGE); None:
    the version in force, as corrected_masked_fsc. nulls: a list that receives, per mask,
    dict(fsc = the FSC of (h1 - h2) x mask against (h1 + h2) x mask, f_r = the randomised maps' FSC in the mask (the
    draws' mean), k_r): the difference holds the halves' noise only, independent of the sum when both halves carry
    the same noise power, and both are symmetrised as the half maps are, so its spread per shell is the null of an FSC
    in that mask for any point group or helical screw (fscset.mask_edge_check). On a GPU without room for ~48 n^3
    bytes it runs on the CPU (the curves come back on h1's device, the nulls stay on the CPU)."""
    if bridge not in (1, False, None):
        raise ValueError("corrected_masked_fscs: bridge 1 or False (rule 2 replaces the curve by the unmasked FSC)")
    n = h1.shape[0]
    dev = h1.device
    if gpu.is_gpu(dev) and 48 * n ** 3 > _free(dev):
        cpu = torch.device("cpu")
        r = corrected_masked_fscs(h1.to(cpu), h2.to(cpu), [m.to(cpu) for m in masks], seed, n_rand, weight, bridge,
                                  infos, leakage, nulls, fill=fill)
        return [keep_fsc_info(x.to(dev), x) for x in r]
    sh, m_, full = _fsc_shells(n, dev)
    shells = (sh, m_)
    weight = fsc_weight_mode(weight)
    nr = max(1, int(n_rand))
    fts = [torch.fft.rfftn(h) for h in (h1, h2)]
    f_un = _fsc_spectra(*fts, *shells, weight=weight)
    k_r = randomise_from(f_un)
    noise = phase_noise(tuple(h1.shape), seed, 2 * nr)
    from .maputil import leakage_version
    k_l = None
    leak_ver = leakage_version(leakage)
    if leak_ver:                                        # (corrected_masked_fsc's second correction, the same shell)
        below = torch.nonzero(f_un[k_r + 1:] < LEAK_TH)
        k_l = int(below[0]) + k_r + 1 if len(below) else None
        if k_l is not None and k_l <= k_r + 1:
            k_l = None

    def randomised(k0):
        """[FSC of the phase-randomised halves in each mask] for phases randomised from shell k0, the mean of the
        draws corrected_masked_fsc makes (the same noise volumes)."""
        rand = full >= k0
        acc = [torch.zeros(len(f_un), device=dev) for _ in masks]
        for i in range(nr):
            r = []
            for j, ft in enumerate(fts):
                ph = torch.fft.rfftn(noise[2 * i + j].to(dev))
                ph = ph / ph.abs().clamp_min(1e-30)
                r.append(torch.fft.irfftn(torch.where(rand, ft.abs() * ph, ft), s=h1.shape))
                del ph
            for q, mk in enumerate(masks):
                acc[q] += _fsc_spectra(torch.fft.rfftn(r[0] * mk), torch.fft.rfftn(r[1] * mk), *shells, weight=weight)
            del r
        return [a / nr for a in acc]

    f_rs = randomised(k_r)
    f_r2s = randomised(k_l) if k_l is not None else [None] * len(masks)
    del full
    if nulls is not None:
        dif, tot = h1 - h2, h1 + h2
        for mk, f_r in zip(masks, f_rs):
            nulls.append(dict(fsc=_fsc_spectra(torch.fft.rfftn(dif * mk), torch.fft.rfftn(tot * mk), *shells,
                                               weight=weight), f_r=f_r, k_r=k_r))
        del dif, tot
    out = []
    for mk, f_r, f_r2 in zip(masks, f_rs, f_r2s):
        f_m = _fsc_spectra(torch.fft.rfftn(h1 * mk), torch.fft.rfftn(h2 * mk), *shells, weight=weight)
        binfo = {}
        f = f_m.clone()
        hi = torch.arange(len(f), device=f.device) > k_r
        f[hi] = (f_m[hi] - f_r[hi]) / (1 - f_r[hi]).clamp_min(1e-6)
        if FILL_DIPS if fill is None else fill:                                   # (as corrected_masked_fsc)
            f, filled = fill_recovering(f, f_m, k_r + 1, first_dip_end(f_r, k_r))
            if filled:
                binfo["dip_filled"] = filled
        if bridge == 1:
            c, span = bridge_dip(f, f_r, k_r, rule=1, info=binfo)
            if span is not None:
                f = torch.as_tensor(c, dtype=f.dtype, device=f.device)
        else:
            binfo.update(rule=0, k_r=k_r, span=None, status=None)
        if f_r2 is not None:
            f2 = (f_m - f_r2) / (1 - f_r2).clamp_min(1e-6)
            drop_kept_noise(noise)                  # (not held beside the judge's own draws)
            dinfo, judged = {}, []
            dip = leak_dip(f2, k_l, leak_ver,
                           null=lambda mk=mk: leak_null_rms(h1, h2, mk, shells, weight, at=(k_l + 2, k_l + 3)),
                           judge=lambda mk=mk, f_m=f_m, f_r2=f_r2: leak_judge_curve(f_m, f_r2, nr, fts, k_l, mk, shells,
                                                                                    weight, seed, tuple(h1.shape)),
                           info=dinfo, judged=judged)
            if judged:                                  # (as corrected_masked_fsc)
                f2 = judged[0]
            filled2 = []
            if FILL_DIPS if fill is None else fill:
                f2, filled2 = fill_recovering(f2, f, k_l, min(k_l + LEAK_RECOVER, len(f2) - 1), stop=k_l + 2)
            low = (torch.arange(len(f), device=f.device) >= k_l) & (f2 < f) & ~dip
            if bool(low.any()):
                f = torch.where(low, f2, f)
            binfo.update(leak_k=k_l, leak_shells=int(low.sum()), **dinfo)
            if filled2:
                binfo["leak_dip_filled"] = filled2
        binfo["leak_version"] = leak_ver
        f.fsc_info = binfo
        if infos is not None:
            infos.append(binfo)
        out.append(f)
    return out
```

</details>

[celeris/abinitio.py lines 1997-2108 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L1997-L2108)

<details><summary><code>celeris.fscset.null_rms</code> · celeris/fscset.py:1044 · 25 lines</summary>

```python
def null_rms(null: dict, white=None, halfwidth: int = MASK_EDGE_NULL_HW, gain: bool = True,
             coupling=None) -> np.ndarray:
    """The rms per shell of an FSC in a mask without common signal, as the corrected curve reads it: from
    corrected_masked_fscs' null (the FSC of the halves' difference against their sum in the mask: the data's own noise,
    symmetrised as the half maps are - a point group or helical screw holds each Fourier coefficient several times, so
    its spread is up to ~sqrt(|G|) above that of white noise), its spread over +-halfwidth shells about its own mean
    there (_local_spread). About its mean: with unequal noise power in the two halves (P1 != P2) the difference and the
    sum correlate, so the null has a mean (P1 - P2) / sqrt((P1 + P2)(P1 + P2 + 4 S)) that varies slowly with the shell -
    left in an rms about 0 it read 9 x the observed spread at noise 1.0 / 1.5; rescaling one half to
    equal noise power instead would rescale its signal too, which the difference then no longer cancels. coupling
    (white_null: per shell >= 1) puts back what the local mean takes away: a mask couples neighbouring shells (over
    ~ box / mask diameter shells), so part of the noise moves with the local mean - a small core in a C4 map read 0.49
    x the observed spread without it; point-group and helical operators keep |k|, so the coupling is
    the mask's alone and white noise in the same mask measures it. Never below `white` (white_null's rms: independent
    white noise in the same mask, a lower bound that steadies the single realisation); with gain, past k_r divided by
    1 - f_r: the correction (f - f_r) / (1 - f_r) scales the noise too."""
    g = np.nan_to_num(null["fsc"].detach().cpu().double().numpy())
    rms = _local_spread(g, halfwidth)
    if coupling is not None:
        rms = rms * np.asarray(coupling, np.float64)[:len(rms)]
    if white is not None:
        rms = np.maximum(rms, np.asarray(white, np.float64)[:len(rms)])
    if gain:
        rms = rms / null_gain(null)
    return rms
```

</details>

[celeris/fscset.py lines 1044-1068 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/fscset.py#L1044-L1068)

<details><summary><code>celeris.diagnostics.directional_numbers</code> · celeris/diagnostics.py:499 · 45 lines</summary>

```python
def directional_numbers(out: dict, thresholds=(0.143, 0.5)) -> dict:
    """The numbers of a directional FSC from its curves (out: directions, fsc (cones, shells), fsc_global, shells,
    box_a, apix, half_angle_deg; optional counts, mask_share, fsc_random, k_r for the noise model): per-cone
    resolution, sphericity, anisotropy, cFAR (in place; returned). Also for curves combined from several directional
    FSCs (DensityModify's cross-validated one).
    A cone's shell whose predicted noise (cone_noise) exceeds SHELL_SD_MAX does not set its crossing (the line between
    its measured neighbours stands in; `fsc` keeps the raw curves, `fsc_used` these); a cone whose band is noisier
    than CONE_SD_MAX is not measured, and the cFAR, sphericity, anisotropy and the worst / best cone come from the
    measured cones only. With fewer than MEASURED_MIN of them measured, `status` is "not measured" and cFAR,
    sphericity and anisotropy are None (no anisotropy call either way).
    With out["cone_limit"] (the last shell each cone holds a value at) a cone whose curve has not fallen below the first
    threshold by its limit has no crossing of its own: censored there, it is not measured (`cone_crossed` False) and
    counts against MEASURED_MIN like a noisy one."""
    u, glob, box_a = out["directions"], global_curve(out), out["box_a"]
    shell_ok, cone_ok, band_sd, band = _measured(out, min(thresholds))
    curves = _fill_unmeasured(out["fsc"], shell_ok)
    if out.get("cone_limit") is not None:
        lim = np.asarray(out["cone_limit"], int)
        x = np.arange(curves.shape[1])[None, :]
        crossed = ((curves < min(thresholds)) & (x >= 1) & (x <= lim[:, None])).any(1)
        out["cone_crossed"] = crossed
        cone_ok = cone_ok & crossed
    valid = np.isfinite(_cone_areas(curves, min(thresholds)))    # (a non-finite shell before a cone's crossing: that
    cone_ok = cone_ok & valid                                    # cone is not measured - coverage, sphericity, cFAR)
    measured = float(cone_ok.mean())
    status = "measured" if measured >= MEASURED_MIN else "not measured"
    out.update(fsc_used=curves, cone_measured=cone_ok, cone_valid=valid,     # (an invalid cone's shells: not measured)
               shell_measured_share=round(float((shell_ok[:, 1:] & valid[:, None]).mean()), 4),
               measured_share=round(measured, 3), status=status, band_shells=list(band),
               band_sd=None if band_sd is None else round(float(np.median(band_sd)), 4))
    use = cone_ok if status == "measured" else (valid if valid.any() else np.ones(len(u), bool))
    out.update(res_a={}, global_res_a={}, sphericity={})
    for t in thresholds:
        s = np.array([fsc_crossing(c, t) for c in curves])
        out["res_a"][t] = box_a / np.maximum(s, 1e-3)
        out["global_res_a"][t] = box_a / max(fsc_crossing(glob, t), 1e-3)
        out["sphericity"][t] = _star_sphericity(u[use], s[use]) if status == "measured" else None
    r0 = out["res_a"][thresholds[0]][use]
    out.update(min_res_a=float(r0.min()), median_res_a=float(np.median(r0)), max_res_a=float(r0.max()),
               anisotropy=float(r0.max() / r0.min()) if status == "measured" else None)
    if out.get("cone_limit") is not None and status != "measured":
        # (censored cones' "crossings" are their limits: no per-direction resolution to report)
        out.update(min_res_a=None, median_res_a=None, max_res_a=None)
    out["cfar"] = cfar_of(curves[use]) if status == "measured" else None
    return out
```

</details>

[celeris/diagnostics.py lines 499-543 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/diagnostics.py#L499-L543)

<details><summary><code>celeris.diagnostics.scf</code> · celeris/diagnostics.py:55 · 21 lines</summary>

```python
def scf(directions: torch.Tensor, ops: torch.Tensor | None = None, n_k: int = 2000, width_deg: float = 2.0,
        n_max: int = 20000, seed: int = 0) -> tuple[float, float]:
    """(SCF, fraction of Fourier directions with almost no sampling). directions: (n, 3) unit viewing directions in the
    map frame; ops: symmetry operators (S, 3, 3), applied as d @ S."""
    d = torch.as_tensor(directions, dtype=torch.float32)
    if len(d) > n_max:
        d = d[torch.randperm(len(d), generator=torch.Generator().manual_seed(seed))[:n_max]]
    if ops is not None and len(ops) > 1:
        d = (d[:, None, None, :] @ torch.as_tensor(ops, dtype=torch.float32)[None]).reshape(-1, 3)
    dev = gpu.default()
    d = d.to(dev)
    k = torch.as_tensor(_fibonacci(n_k), dtype=torch.float32, device=dev)
    eps = math.sin(math.radians(width_deg))
    S = torch.zeros(n_k, device=dev)
    for i in range(0, len(d), 8192):
        S += ((k @ d[i:i + 8192].T).abs() < eps).float().sum(1)
    S = S / (len(d) * eps)                      # 1 everywhere for a uniform distribution
    floor = 0.02
    empty = float((S < floor).float().mean())
    Sc = S.clamp_min(floor)
    return float(1.0 / (Sc.mean() * (1.0 / Sc).mean())), empty
```

</details>

[celeris/diagnostics.py lines 55-75 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/diagnostics.py#L55-L75)

## Settings

The FSC has no job of its own; it is computed by every 3D job. What changes it:

| Setting | Default | What it changes |
|---|---|---|
| `mask` (Refine3D, HeteroRefine, Class3D) | auto | The solvent mask of the corrected and tight curves: a dynamic mask made from the map, a static one, none (a mask made from the final map then gives the reported resolution), or a MaskCreate job. |
| `diameter_a` | 0 (from the extraction) | The particle diameter, which sets the spherical mask. |
| `CELERIS_FSC_RULE` (environment) | relion | relion: the last shell at or above the threshold; first_below: the first shell below it, one shell finer. |
| `CELERIS_FSC_WEIGHT` (environment) | half | half: every stored coefficient of the real-to-complex transform counts once, as RELION counts it; full: each coefficient and its Friedel mate, the same for any axis order. On five real maps the 0.143 resolutions agree to 0.006 Å. |
| `CELERIS_REGULARISED_FSC` (environment) | on | 0 turns the regularised-halves curve off. |
| `CELERIS_MASK_EDGE_CHECK` (environment) | on | 0 turns the mask-edge check (core and edge-shell curves) off. |

## Reading the results

The job page's FSC card shows the set of curves with the 0.143 and 0.5 lines, and the cFAR card the directional FSC.

- A corrected curve that falls smoothly through 0.143 and stays near 0 is the normal case.
- Tight far ahead of corrected: the mask is too sharp. Make it softer ([[MaskCreate: soft masks from a map|maskcreate]]).
- A "mask too tight for the mask correction" flag: the reported number is the unmasked FSC; use a looser mask.
- A curve that rises again past its crossing: shared noise or duplicates between the halves, or a mask edge in
  density.
- The key number *Mask core / edge* and the mask-edge warning: the corrected FSC in the mask's core and in its edge
  shell. An edge shell far finer than the core means the reported resolution rests on the mask's edge, where both half
  maps can carry the same imprint of the mask. Read the core's number, refine again with a looser mask, or refine the
  same way at sites without particles: an imprint gives such a decoy a similar resolution.
- Sphericity well below 1, a cFAR below 0.5 or an anisotropy above 2.5: preferred orientation, or a wrong map.

## Pitfalls

- **Shared particles** (duplicates from overlapping picks, a particle in both halves after two jobs were merged)
  inflate the FSC. The 3D jobs remove particles whose centres are closer than a duplicate distance, and the log says
  how many.
- **A good FSC is not a good map.** A correct, well-resolved map of a contaminant, or of the wrong hand, has the same
  FSC. Check the map itself, the directional FSC and, when one exists, the FSC against an independent model.
- **Small subsets are noisy.** The FSC of a few thousand particles moves by a shell between random splits;
  differences of about 0.05 Å near 3 Å are within that noise.
- **A tight mask during refinement.** The correction removes what the mask does to the final FSC, not what it did to
  the alignment: both half sets aligned their noise to the same masked edge. The mask-edge check measures that; a
  looser alignment mask avoids it.
- **Comparing programs.** Compare FSCs in the same mask, with the same correction, and raw against raw: the
  regularised-halves number is the like-for-like comparison for programs that report regularised half maps.

## References

1. Rosenthal PB, Henderson R (2003) Optimal Determination of Particle Orientation, Absolute Hand, and Contrast Loss in Single-particle Electron Cryomicroscopy. *Journal of Molecular Biology* 333:721-745. [doi:10.1016/j.jmb.2003.07.013](https://doi.org/10.1016/j.jmb.2003.07.013)
2. Henderson R, Sali A, Baker ML, Carragher B, Devkota B, Downing KH, Egelman EH, Feng Z, Frank J, Grigorieff N, et al. (2012) Outcome of the First Electron Microscopy Validation Task Force Meeting. *Structure* 20:205-214. [doi:10.1016/j.str.2011.12.014](https://doi.org/10.1016/j.str.2011.12.014)
3. van Heel M, Schatz M (2005) Fourier shell correlation threshold criteria. *Journal of Structural Biology* 151:250-262. [doi:10.1016/j.jsb.2005.05.009](https://doi.org/10.1016/j.jsb.2005.05.009)
4. Scheres SHW, Chen S (2012) Prevention of overfitting in cryo-EM structure determination. *Nature Methods* 9:853-854. [doi:10.1038/nmeth.2115](https://doi.org/10.1038/nmeth.2115)
5. Chen S, McMullan G, Faruqi AR, Murshudov GN, Short JM, Scheres SHW, Henderson R (2013) High-resolution noise substitution to measure overfitting and validate resolution in 3D structure determination by single particle electron cryomicroscopy. *Ultramicroscopy* 135:24-35. [doi:10.1016/j.ultramic.2013.06.004](https://doi.org/10.1016/j.ultramic.2013.06.004)
6. Tan YZ, Baldwin PR, Davis JH, Williamson JR, Potter CS, Carragher B, Lyumkis D (2017) Addressing preferred specimen orientation in single-particle cryo-EM through tilting. *Nature Methods* 14:793-796. [doi:10.1038/nmeth.4347](https://doi.org/10.1038/nmeth.4347)
7. Baldwin PR, Lyumkis D (2020) Non-uniformity of projection distributions attenuates resolution in Cryo-EM. *Progress in Biophysics and Molecular Biology* 150:160-183. [doi:10.1016/j.pbiomolbio.2019.09.002](https://doi.org/10.1016/j.pbiomolbio.2019.09.002)
