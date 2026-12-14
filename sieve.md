# Sieve: particles ranked by their agreement with the map

## In plain words

Even after careful sorting, not all particles are equally good. Some are damaged or were lined up slightly wrong. They
still look right from afar, but they add only noise to the fine detail.

This step ranks the particles by how much fine detail they contribute, removes the worst, computes the map again and
repeats. It stops when the map begins to suffer. Often a much smaller set gives an equally good map, and sometimes a
better one. A particle is never judged by a map that it helped to make, because every particle agrees with its own
noise.

## The problem

A refined particle stack holds particles of very different value: well-preserved, correctly posed particles; damaged,
partly unfolded or mis-posed ones; and some junk that 2D and 3D classification let through because it agrees with
the map at low resolution. At low resolution all of them look alike. Above the map's mid frequencies the bad ones add
noise and no signal, so the map may get *better* when they are removed, and at the least it often stays the same with
far fewer particles, which makes later jobs faster. *Particle sieve* takes a finished refinement, ranks its particles
by how much high-resolution signal of the map each one carries at its pose, removes the worst share, reconstructs,
measures, and repeats; at the end it keeps the round whose map was best, or the smallest set whose map is as good as
all of them. The poses are never changed: it is a selection job built on [[Reconstruct: a 3D map from images at known poses|reconstruct]]. The idea follows CryoSieve
(Zhu et al. 2023); the score, the splits and the stopping rule are described below.

The hard part is to rank particles without fooling oneself. A particle always agrees with its own noise, so scoring
it against a map that contains it rewards noise. Scoring it against the other half set's map couples the two halves:
half 1's kept set then follows half 2's noise, and the half-map FSC reads too fine. The job is built around avoiding
both.

## The idea in simple terms

A sieve with a mesh that gets finer each round: first only the particles that carry almost nothing of the map's medium
detail fall through, later those that carry little of its fine detail. After every round the map is rebuilt from what
is left and measured, so the sieving stops when it starts to lose good material. The one rule that must not be broken
is that a particle is never judged by a map that contains it, or by the map of the other half set, because either
would reward noise and make the FSC read too fine.

## The model

### The score

At its pose $A_i$ and shift $t_i$, the particle spectrum $X_i$ is modelled as the reference's projection $P_i$ times
the CTF $c_i$ times a scale $a$, plus Gaussian noise of variance $\sigma^2(k)$ per shell ([[Maximum likelihood and expectation-maximisation|likelihood]]). The score is
the log-likelihood gain of that model over "the image is only noise", summed over a high-pass band:

$$s_i = \sum_{k\ \in\ \mathrm{band}} \frac{w(k)}{\sigma^2(k)} \left( 2\,\mathrm{Re}\left[\bar{X}_i(k)\, a\, c_i(k) P_i(k)\right] - a^2 c_i(k)^2 |P_i(k)|^2 \right)$$

This is the score $|X|^2 - |X - aP|^2$ of Zhu et al. (2023) (how much of the image the projection explains), but noise-whitened by
$\sigma^2(k)$ and CTF-weighted, exactly as the 3D refinement's own likelihood terms. $w(k)$ is the half-plane weight
(the $k_x = 0$ column of a half spectrum holds each frequency and its mate, so it counts half). Two quantities are
fitted per reference on a sample of up to 3,000 of the particles it scores:

- the scale $a$: least squares of the images on $c P$ over the shells from 2 up to where the reference's FSC falls
  below 0.8 (where it is a reliable signal estimate);
- the noise $\sigma^2(k)$: the mean residual $|X - a c P|^2$ per Fourier pixel in each shell.

### The reference: the other quarter of the same half

Each gold-standard half set (Scheres and Chen 2012) is split once, at random by particle uid, into two **quarters**. A particle in quarter
$q$ is scored against the map of the *other quarter of its own half*, never against a map that holds it and never
against the other half's map. So each half's selection uses that half's images only, the two half maps stay
independent, and every round's FSC is still a gold-standard FSC.

The reference is masked with the job's fixed mask and Wiener-filtered by the FSC of the two quarter maps of that
half (for two maps of equal quality, the FSC per shell is the best linear filter of one of them). An unfiltered map
would add its own noise power to $|P|^2$, most of all in sparsely sampled views.

Why this matters, measured on a simulated set of particles and junk with a known structure: scoring against the
other half's map raised the half-map FSC in the band from 0.23 to 0.40 over five rounds, while the map's FSC to the
truth *fell* from 0.701 to 0.683 and 30 % of the good particles went.

### The band

The band's low edge is a high-pass that rises over the rounds, linear in frequency from `highpass_start_a` to
`highpass_end_a`:

$$\frac{1}{h_r} = \frac{1 - f_r}{h_{start}} + \frac{f_r}{h_{end}}$$

with $f_r = (r - 1)/(R - 1)$ in round $r$ and $R$ = `max_rounds`. The default start is 10 times the full set's
resolution (at least 20 Å), the default end 1.25 times the current round's resolution. The band's top is the shell the 3D refinement would align to at the current
resolution $d$, $k = 1.15\, L / d + 3$ ($L$ the box in Å): a round never scores past what refinement itself uses.
The start matters: on the simulated set, where 11 % of the particles were junk, the particles removed in round 2 were
46 % junk with a start at 15 Å, 57 % at 30 Å and 77 % at 60 Å.

### The choice of round

Every round's two half maps are measured with the corrected masked FSC (Chen et al. 2013, [[Resolution: the Fourier shell correlation|fsc]]) in **one** mask (the refinement's,
or one made once from the full set's map): a mask that followed each round's map would move the numbers by itself.
Two numbers per round: $d$, the interpolated 0.143 crossing, and the mean FSC over the top band, 1.25 $d_0$ to
$d_0$ ($d_0$ the full set's resolution).

- `choose` best: a round becomes the kept one when its band mean beats the kept round's by more than 0.001 and its
  crossing is not coarser (within 0.5 %) than the kept round's or the full set's.
- `choose` smallest: the latest (smallest) round whose crossing is within 0.5 % of the full set's and whose band mean
  is within 0.003 of it, the "finest subset" of Zhu et al. (2023).

## A worked example

Each set below was refined by the same Refine3D and compared with the deposited model; a random subset of the kept
size shows what fewer particles alone do.

| Data set | Set | Particles | Resolution | Mean map-model FSC, top band |
|---|---|---|---|---|
| beta-galactosidase (EMPIAR-10204), PDB 6CVM | all | 30,000 | 2.775 Å | 0.739 |
| | sieve, best | 18,424 | 2.745 Å | 0.749 |
| | random | 18,424 | 2.842 Å | 0.680 |
| | sieve, smallest | 11,314 | 2.810 Å | 0.728 |
| | random | 11,314 | 2.954 Å | 0.616 |
| CB1-Gi (EMPIAR-10288), PDB 6N4B | all | 90,983 | 4.171 Å | 0.375 |
| | sieve, best | 40,370 | 4.175 Å | 0.372 |
| | sieve, `keep_views` | 29,362 | 4.165 Å | 0.381 |
| | random | 40,370 | 4.338 Å | 0.292 |

The sieve kept the map's quality with 40 to 60 % of the particles; a random subset of that size lost clearly. The kept
maps' real-space correlation in the mask (CC_mask) against the model was lower (beta-galactosidase 0.938 against
0.951, CB1-Gi 0.806 against 0.857), though their map-model FSC was not; fewer particles leave more noise at low
frequency, where the sieve's band does not look.

## The algorithm

1. Read the refinement's particles, poses and half sets (a CtfRefine / Polish / Select input: those images at the
   poses of the refinement behind them). Without half sets a random split is made, with a warning: those halves share
   the poses' history.
2. Load the images to Nyquist at `max_res_a` (by default 0.75 times the refinement's resolution). Split each half into two
   quarters by uid.
3. Round 0: back-project every particle into four running accumulators, one per quarter. Half map = the sum of its two
   quarters' accumulators, solved on a copy. Make or load the fixed mask; measure $d_0$ and the band.
4. Each round: solve the four quarter maps; for each quarter build the scorer from the other quarter of its half
   (masked, FSC-filtered, cropped to the band's box), fit $a$ and $\sigma^2$, score its current particles.
5. In every group - a quarter, or with `keep_views` a quarter's viewing-direction bin - remove the round(share × n)
   lowest scores.
6. Subtract the removed particles from the running accumulators (inserted with weight -1: no re-reading of the rest),
   solve the halves, measure $d$, the band mean and, with `directional`, the cFAR and sphericity.
7. Update the kept round; stop after `patience` rounds in a row without one, when a round would leave fewer than
   `min_particles`, or at `max_rounds`.
8. The kept round's half maps become the job's maps: FSC set, an FSC-weighted map, the directional FSC, view plots,
   sharpening; its particles become the job's particle table with their poses and half sets.

## In the code

The score: the log-likelihood gain per particle over the band, with the fitted scale and noise. Look for the
`2 * a * (x.conj() * P).real - a * a * P.abs() ** 2` term and the weight `w` (half-plane weight over sigma2).

<details><summary><code>celeris.sieve._Scorer.score</code> · celeris/sieve.py:384 · 11 lines</summary>

```python
    def score(self, rows: np.ndarray, batch: int = 512) -> np.ndarray:
        from .abinitio import half_plane_weight
        sh = torch.round(self.kr[self.band]).long()
        w = half_plane_weight(self.fx, self.band) / self.sigma2[sh.clamp(max=len(self.sigma2) - 1)]
        a = self.alpha
        out = []
        for i in range(0, len(rows), batch):
            x, P = self._terms(rows[i:i + batch], self.band)
            s = (w * (2 * a * (x.conj() * P).real - a * a * P.abs() ** 2)).sum(1)
            out.append(s.cpu().double())
        return torch.cat(out).numpy() if out else np.zeros(0)
```

</details>

[celeris/sieve.py lines 384-394 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/sieve.py#L384-L394)

The scale and the noise, fitted on a sample: `a` from the shells below the FSC-0.8 shell `k_fit`, the residual per
shell as `sigma2`.

<details><summary><code>celeris.sieve._Scorer.fit</code> · celeris/sieve.py:361 · 22 lines</summary>

```python
    def fit(self, rows: np.ndarray, batch: int = 512):
        """The map's scale a to the images (least squares where the FSC > 0.8) and the residual noise per shell
        (mean |x - a c P|^2 per Fourier pixel) from these rows."""
        sh = torch.round(self.kr[self.all]).long()
        ns = int(sh.max()) + 1
        xx = torch.zeros(ns, device=self.dev, dtype=gpu.wide(self.dev))
        xp, pp = torch.zeros_like(xx), torch.zeros_like(xx)
        for i in range(0, len(rows), batch):
            x, P = self._terms(rows[i:i + batch], self.all)
            xx.index_add_(0, sh, (x.abs() ** 2).sum(0).to(xx.dtype))
            xp.index_add_(0, sh, (x.conj() * P).real.sum(0).to(xx.dtype))
            pp.index_add_(0, sh, (P.abs() ** 2).sum(0).to(xx.dtype))
        cnt = torch.bincount(sh, minlength=ns).to(xx.dtype) * len(rows)
        low = (torch.arange(ns, device=self.dev) >= 2) & (torch.arange(ns, device=self.dev) <= self.k_fit)
        a = float(xp[low].sum() / pp[low].sum().clamp_min(1e-30))
        self.alpha = a if math.isfinite(a) and a > 0 else 1.0
        res = (xx - 2 * self.alpha * xp + self.alpha ** 2 * pp) / cnt.clamp_min(1)
        res = torch.where(res > 0, res, xx / cnt.clamp_min(1))
        good = res[1:][res[1:] > 0]
        floor = float(good.median()) * 1e-3 if len(good) else 1e-12
        self.sigma2 = res.clamp_min(floor).float()
        return self.alpha
```

</details>

[celeris/sieve.py lines 361-382 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/sieve.py#L361-L382)

The quarters, drawn by uid so that every row of one particle goes together:

<details><summary><code>celeris.sieve.quarters</code> · celeris/sieve.py:209 · 4 lines</summary>

```python
def quarters(uid: np.ndarray, seed: int = 0) -> np.ndarray:
    """Each particle's sub-half (0 / 1) inside its half set, by uid (a particle's rows go together), random."""
    uu, inv = np.unique(np.asarray(uid, np.int64), return_inverse=True)
    return (np.random.default_rng([int(seed), 29]).permutation(len(uu)) % 2)[inv].astype(np.int64)
```

</details>

[celeris/sieve.py lines 209-212 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/sieve.py#L209-L212)

The removal: in each group, the lowest-scoring share of its current rows.

<details><summary><code>celeris.sieve.removal</code> · celeris/sieve.py:286 · 10 lines</summary>

```python
def removal(score: np.ndarray, current: np.ndarray, groups: np.ndarray, share: float) -> np.ndarray:
    """The rows to remove this round: in every group (a half set, or a half set's view bin) the round(share x n) lowest
    scores of its current rows."""
    out = []
    for g in np.unique(groups[current]):
        rows = np.flatnonzero(current & (groups == g))
        k = int(round(share * len(rows)))
        if k:
            out.append(rows[np.argsort(score[rows], kind="stable")[:k]])
    return np.sort(np.concatenate(out)) if out else np.zeros(0, np.int64)
```

</details>

[celeris/sieve.py lines 286-295 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/sieve.py#L286-L295)

Whether a round becomes the kept one (the "best" and "smallest" rules):

<details><summary><code>celeris.sieve.better</code> · celeris/sieve.py:194 · 10 lines</summary>

```python
def better(row: dict, best: dict, r0: dict, how: str = "best") -> bool:
    """Whether a round becomes the kept one. best: its band's mean FSC above the kept round's by GAIN, its crossing not
    coarser than the kept round's or the full set's; smallest: as good as the full set (the latest such round is the
    smallest set). Never a round measured by another FSC than the full set's (same_measure)."""
    if not same_measure(row, r0):
        return False
    if str(how).lower() == "smallest":
        return as_good(row, r0)
    return (row["band"] > best["band"] + GAIN and row["d"] <= best["d"] * (1 + RES_TOL)
            and row["d"] <= r0["d"] * (1 + RES_TOL))
```

</details>

[celeris/sieve.py lines 194-203 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/sieve.py#L194-L203)

The running sums are shared with [[ParticleCurve: particles against resolution|particlecurve]]: a half map is the sum of its quarters' accumulators, solved on a
copy so that particles can still be taken out afterwards.

<details><summary><code>celeris.particlecurve._Curve.half_maps</code> · celeris/particlecurve.py:528 · 22 lines</summary>

```python
    def half_maps(self, vols: list, groups=None):
        """The real half maps of running sums: each solved on a copy, so the sums can go on (solve completes the x = 0
        plane in place, and inserting after that would count it twice). groups: per map the indices of the sums added
        for it (sieve.py: a half = its two quarters)."""
        from . import abinitio as ab
        from .reconstruct import solve_halves
        t0 = time.perf_counter()
        out = []
        for g in (groups or [(i,) for i in range(len(vols))]):
            v = vols[g[0]]
            w = ab.Volume(self.b, self.dev, pad=self.pad, ft=torch.zeros(0, device=self.dev), grid_correct=self.gc)
            w.acc, w._open = v.acc.clone(), any(vols[i]._open for i in g)
            for i in g[1:]:
                w.acc += vols[i].acc
            if self.resample:
                w.symmetrize(self.ops)
            solve_halves([w])
            w.free_acc()
            out.append(w.real())
            w.ft = None
        self.seconds["solve"] += time.perf_counter() - t0
        return out
```

</details>

[celeris/particlecurve.py lines 528-549 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/particlecurve.py#L528-L549)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `cls` | 0 | For a classification input: the class (1-based) whose particles are sieved. |
| `remove_share` | 0.15 | Share of each quarter's remaining particles removed per round (CryoSieve's default is 0.2). Smaller steps find the best set more precisely and take more rounds. |
| `max_rounds` | 8 | Rounds at most (0.85⁸: 27 % of the particles left); also the length of the high-pass schedule. |
| `patience` | 2 | Stop after this many rounds in a row without a better map (with `choose` smallest: without one as good as all). |
| `choose` | best | best: each round against the kept one so far (band mean higher by more than 0.001, crossing at most 0.5 % coarser than the kept round's and the full set's, the same FSC as the full set's); smallest: the fewest particles still as good as all. |
| `highpass_start_a` | 0 | The score band's low edge in round 1 (Å); 0 = 10 times the full set's resolution, at least 20 Å. A higher start removes junk sooner. |
| `highpass_end_a` | 0 | The low edge in the last round (Å); 0 = 1.25 times the current resolution. |
| `keep_views` | off | Remove the same share from every viewing-direction bin, so that rare views are not thinned more than common ones. Use it when the rounds' cFAR falls. |
| `view_bin_deg` | 15 | The spacing of those bins (degrees). |
| `mask` | refine | The one mask of every round's FSC: the refinement's, auto (made once from the full set), none (a sphere) or a MaskCreate job. A round whose corrected FSC fell back to the unmasked FSC (a mask too tight for the mask correction) while the full set's did not, or the reverse, is not compared with the full set and is never kept; the summary warns. |
| `min_particles` | 1000 | Stop before a round would leave fewer particles. |
| `sym` | (empty) | Point group of every round's map; empty = the refinement's. |
| `max_res_a` | 0 | Images and maps to Nyquist at this resolution (Å); 0 = 0.75 times the refinement's resolution. |
| `directional` | on | Measure the cFAR and sphericity every round ([Resolution: the Fourier shell correlation](fsc)). |
| `pad` | 0 | Padding of the 3D spectra: 0 = automatic (2 if it fits the GPU, else 1), 1 or 2. |
| `diameter_a` | 0 | Particle diameter for the sphere and the mask (Å); 0 = from the extraction. |
| `sharpen` | on | Sharpen the kept round's half maps with the job's mask ([Sharpen: B-factor, FSC weighting and local resolution](sharpen)). |
| `local_res` | off | Also compute the local resolution of the kept map. |
| `mtf` | (empty) | The detector MTF for the sharpening: a RELION .star file, auto or ideal; empty = none. |
| `mtf_apix` | 0 | The pixel size the MTF refers to (Å); 0 = the map's. |
| `seed` | 0 | Random seed for the half split when the poses carry none, and for the noise sample. |
| `gpus` | auto | The GPUs to use. |
| `scratch` | auto | Copy the particle stacks to the scratch disk first. |

## Reading the results

- **sieve.png**: per round, against the particles left, the interpolated 0.143 crossing, the band's mean FSC and the
  cFAR; the full set is the square, the kept round the diamond. A good sieve shows the band FSC rising for a few rounds
  and then falling as real particles go; a flat curve says the stack has little to remove.
- The summary gives `particles` / `particles_in`, `chosen_round`, the full and the kept interpolated resolution and
  band FSC, and the `rounds` table. "No round's map was better than the full set's" means every particle is kept.
- A falling-cFAR warning means the sieve removed some views more than others (rare views are often the weaker ones);
  run again with `keep_views`.
- Tables: "rejected" (the removed uids, for example to look at in 2D) and "sieve" (every particle: the round it left,
  0 = kept to the end, and its last score). [[MapScore: particles against a map and against controls|mapscore]] ranks particles a different way, against phase-randomised
  controls, as real or not; on the two sets above it kept more particles with a worse map.

## Pitfalls

- **What the FSC can claim.** The halves stay independent, but the round is chosen by that same FSC: the best of several
  looks, so a small optimism of the size of the round-to-round FSC noise. And the poses were found with every particle.
  Refine the kept set again (a Refine3D from this job, which holds poses, half sets and half maps), and judge by a
  map-model FSC against an independent model when there is one.
- **Compare with a random subset of the same size**: that is what fewer particles alone do.
- **Rare views.** Weak views lose more particles than strong ones; watch the cFAR, and use `keep_views` when it falls.
- **Poses from template matching.** At the poses of a TemplateMatch job (directly, or through a Reconstruct of them)
  the half maps share the template's signal within the search's band, and the sieve's criterion is that band FSC: the
  round it chooses cannot separate the data's signal from the template's, and the job warns. In a small-protein study
  the band FSC fell with every round and the sieve kept round 0, on phase-randomised micrographs as on real ones; with
  `choose` smallest it can keep a later round. Use an omitted region or a refinement from an independent start to
  judge such picks.

## References

1. Zhu J, Zhang Q, Zhang H, Shi Z, Hu M, Bao C (2023) A minority of final stacks yields superior amplitude in single-particle cryo-EM. *Nature Communications* 14:7822. [doi:10.1038/s41467-023-43555-x](https://doi.org/10.1038/s41467-023-43555-x)
2. Scheres SHW, Chen S (2012) Prevention of overfitting in cryo-EM structure determination. *Nature Methods* 9:853-854. [doi:10.1038/nmeth.2115](https://doi.org/10.1038/nmeth.2115)
3. Chen S, McMullan G, Faruqi AR, Murshudov GN, Short JM, Scheres SHW, Henderson R (2013) High-resolution noise substitution to measure overfitting and validate resolution in 3D structure determination by single particle electron cryomicroscopy. *Ultramicroscopy* 135:24-35. [doi:10.1016/j.ultramic.2013.06.004](https://doi.org/10.1016/j.ultramic.2013.06.004)
