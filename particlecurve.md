# ParticleCurve: particles against resolution

## In plain words

Should you collect more data? More particles give a finer map, but each further improvement costs more particles than
the one before.

This step computes maps from a small part of your particles, then from more and more of them, and draws how the detail
improves. If the line keeps rising steadily, more particles will help, and you can estimate how many you need. If it
flattens, something else is holding the map back, such as movement of the protein or bad particles, and more of the
same data will help little.

## The problem

*Particles vs resolution* measures how a refinement's resolution grows with its number of particles. It
reconstructs random subsets of the particles, from a few hundred up to all of them, at their fixed poses, measures
each one's resolution in one mask, and fits the line of Rosenthal and Henderson (2003) through them. Its slope is the B-factor of the data; its shape says whether more particles of the same kind
are still buying resolution, and its table says how many a target resolution would take.

"Should I collect more data?" has a quantitative answer if resolution follows a known law in the number of particles.
It does, as long as what limits the map is noise that averages away. When something else limits it (flexibility,
junk, mixed states, pose errors, a wrong CTF), adding particles helps less and less and the curve bends. The job turns
one refinement into that curve, with error bars, and says which regime the data are in.

## The idea in simple terms

Averaging more noisy copies of the same picture brings out finer detail, but each finer level of detail is fainter
than the one before, so it takes ever more copies to lift it above the noise. If the faintness grows in a known way
with fineness (it does, as a Gaussian fall-off for proteins past about 10 Å), the number of copies needed for each
level follows a simple law: every doubling of the particles buys the same step in $1/d^2$. Plotting $1/d^2$ against
the logarithm of the particle number then gives a straight line, and its slope tells how fast the signal fades.

The picture assumes the particles are identical copies whose only flaw is noise. Flexibility, mixed states and pose
errors break it; the bending of the curve is how the job detects them.

## The model

The signal of one particle image falls with spatial frequency $k$ ($k = 1/d$) as an envelope $e^{-Bk^2/4}$ in
amplitude, so its signal-to-noise ratio in power goes as $e^{-Bk^2/2}$. $B$ gathers everything that damps the high
frequencies: the microscope's envelopes, motion, radiation damage, and the errors of the poses and the CTF. Averaging
$N$ particles multiplies the SNR by $N$, and a shell is resolved when the averaged SNR reaches a fixed value (the
FSC 0.143 threshold, [[Resolution: the Fourier shell correlation|fsc]]). Hence $\ln N - Bk^2/2 = \mathrm{const}$ at the resolution limit:

$$\ln N = \frac{B}{2 d^2} + c \qquad \Longleftrightarrow \qquad \frac{1}{d^2} = m \ln N + c^{\prime}, \quad m = \frac{2}{B}$$

Here $N$ is the total number of particles, both half sets together. So $1/d^2$ against $\ln N$ is a straight line
of slope $m = 2/B$. The job fits it by least squares, with $d$ from the
*fractional* 0.143 crossing (interpolated between shells: the shell-quantised resolution would make the points
staircase). $B$ and its standard error follow from the slope:

$$B = \frac{2}{m} \qquad \sigma_B = \frac{2\,\sigma_m}{m^2}$$

$\sigma_m$ adds in quadrature the scatter of the counts' means about the line and the spread of the slopes of the
separate draws. A target resolution $d^{*}$ is read off the line, $\ln N^{*} = (1/d^{*2} - c^{\prime})/m$, with the
standard error of an inverse prediction ($s$ the residual scatter, $n$ the counts, $\bar{y}$ their mean $1/d^2$):

$$\sigma_{\ln N^{*}} = \frac{1}{m} \sqrt{\frac{s^2}{n} + \left(\frac{1}{d^{*2}} - \bar{y}\right)^2 \frac{\sigma_m^2}{m^2}}$$

The table gives $N^{*}$ with a $\pm 2\sigma$ range, says whether $d^{*}$ lies inside the measured range
(interpolation) or outside it (extrapolation: never a measurement) and whether it is past the particles' own Nyquist
(not reachable with these images whatever $N$).

### Where the line holds

The law needs a protein spectrum that falls as an exponential in $k^2$, which is true only past ~10 Å (`low_res_a`):
below that the spectrum has its own shape. And an FSC crossing near the box's edge is capped there, not measured
(`nyquist_margin`, 0.85 × Nyquist). A count enters the fit only if *every* draw at that count crossed inside both
limits; the others are drawn as crosses and listed with the reason. A count is also left out when its curve was not
measured as the full set's was: for a mask that is too tight for the mask correction the corrected FSC falls back to
the unmasked FSC, which reads coarser, and whether it does depends on the subset's noise. Such counts are listed with
that reason and the summary carries a warning; a looser mask removes the cause.

### Straight, flattening, flat

The used counts are split into a low-N and a high-N half (the middle count in both when their number is odd) and a
line fitted to each. With $\rho = m_{high}/m_{low}$:

- $\rho < 0.7$ (and the slopes differ by at least 2 standard errors): **flattening**: each new particle helps less
  than the first ones; below 0.25 **flat**: more particles are not helping at all;
- $\rho > 1/0.7$: **steepening**: the small subsets read finer than the line, as fixed poses make them (below);
- else **straight**.

A second test looks at the last doubling inside the fit: if it gained less than half of the $m \ln 2$ the line
promises, by at least 2 standard errors of the draws, the curve is called flattening at its high end even when the
two halves' slopes agree.

### Fixed poses

Every subset keeps the poses found with *all* particles, so a small subset's map is better than a refinement of that
subset alone could make it. `refine_subsets` measures the effect: beta-galactosidase (EMPIAR-10204, 5,143 particles) at 250 particles 3.82 Å
fixed vs 4.09 Å refined, B 115 ± 3 vs 98 ± 3 Å²; HCN1 (EMPIAR-10081, 39,352 particles) at 5,465 particles 5.85 vs
6.68 Å, at 10,553 4.66 vs 5.97 Å, B 233 ± 25 vs 221 ± 37 Å². The curve is optimistic at small counts; B moves less.

### Counting

$N$ counts particles (uids). The copies of a symmetry-expanded particle (SymExpand rows, a symmetry-expanded
Subtract) are one particle and go together into a subset. Counting asymmetric units instead, $N |G|$, would only add
$\ln |G|$ to every $x$: the line shifts, its slope and B do not.

## A worked example

The beta-galactosidase set above reads $B = 115$ Å² with all 5,143 particles at 2.9 Å. The slope is
$m = 2/B = 0.0174$ Å⁻², so each doubling of the particles adds $m \ln 2 = 0.0121$ Å⁻² to $1/d^2$. From
$1/2.9^2 = 0.1189$ Å⁻², twice the particles give $0.1310$ Å⁻², that is 2.76 Å; four times 2.64 Å; ten times 2.51 Å.
For HCN1, with $B = 233$ Å², each doubling adds only $0.0060$ Å⁻²: half as much, so the same step in resolution
costs the square of the particle factor. Both predictions past the largest count are extrapolations and are marked as
such in the table.

Figure 1 shows the fit itself on simulated subset resolutions that follow the law with $B$ = 120 Å²: the job's fit
returns $120 \pm 2$ Å².

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/particlecurve-slope.svg"><img src="figures/particlecurve-slope.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* The line of Rosenthal and Henderson fitted by `celeris.particlecurve.fit_curve` to simulated subset resolutions: eight counts from 500 to 50,000 particles, three random draws each, following $1/d^2 = (2/B) \ln N + c$ with $B$ = 120 Å² plus a small scatter. The right axis reads the same values as resolution.


## The algorithm

1. Read the particles and poses (matched by uid; duplicates removed) and the half sets. A particle whose rows lie in
   both halves is refused (subsets of it would join the halves). Without half sets: a random split, with a warning
   that every crossing can then read too fine.
2. Load the images to Nyquist at `max_res_a` (default 0.75 × the poses job's resolution).
3. The ladder: `n_counts` log-spaced counts from `min_particles` (default 1 % of the set, at least 250) to all of them.
4. The full set first, once: its half maps give the one mask of every point (`mask` auto: made from this map as
   Reconstruct does) and the top point of the curve.
5. Each draw: a random order of the particles within each half, cut so that every count takes its share from each
   half. The subsets are nested, so the running accumulators only take the particles new at each count; each point
   solves a copy (symmetrised, solved, FSC in the mask, fractional crossing). A draw costs one pass over its largest
   count.
6. Optional (`refine_subsets`, first draw only): each subset refined locally from its own half maps, starting from
   poses moved at random by `refine_perturb_deg`; otherwise the poses would not move (beta-galactosidase: median
   0.06°).
7. The fit, the straightness test, the last doubling, the target table, the figure; the map's Guinier B from
   Sharpen, when the refinement has one, is reported beside it.

## In the code

One draw: each particle's first ladder step, with each half cut in proportion so the halves stay balanced at every
count.

<details><summary><code>celeris.particlecurve.draw_levels</code> · celeris/particlecurve.py:129 · 18 lines</summary>

```python
def draw_levels(half_units: np.ndarray, counts: list[int], draw: int, seed: int = 0) -> np.ndarray:
    """One draw: for each particle the first ladder step (index into counts) whose subset holds it. Random order within
    each half, every count takes its share from each half, so subsets are nested and the halves stay in proportion."""
    rng = np.random.default_rng([int(seed) + 11, int(draw)])
    h = np.asarray(half_units)
    n = len(h)
    level = np.zeros(n, np.int64)
    for k in (0, 1):
        idx = np.flatnonzero(h == k)
        order = idx[rng.permutation(len(idx))]
        want = [_share(c, len(idx), n) for c in counts]
        prev = 0
        for lv, w in enumerate(want):
            w = max(w, prev)
            level[order[prev:w]] = lv
            prev = w
        level[order[prev:]] = len(counts)       # (never: the last count is the full set when it is given)
    return level
```

</details>

[celeris/particlecurve.py lines 129-146 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/particlecurve.py#L129-L146)

The half maps of running sums: each solved on a copy, because `solve` completes the $k_x = 0$ plane in place and
inserting into it afterwards would count that plane twice.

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

The line: which counts enter (the two limits), the slope, B and its error, and the low-N / high-N parts.

<details><summary><code>celeris.particlecurve.fit_curve</code> · celeris/particlecurve.py:197 · 54 lines</summary>

```python
def fit_curve(points: list[dict], box_a: float, box: int, low_res_a: float = 10.0, nyquist_margin: float = 0.85) -> dict:
    """The line through a curve. points: dict(n, draw, shell (fractional crossing)[, source]). A count is used when
    every draw crossed inside the limits and was measured by the same FSC as the largest count (source "masked" /
    "unmasked": the corrected masked FSC, or its unmasked fallback for a mask too tight for the mask correction - which
    of the two came back depends on the subset's noise, and the two are not one scale); rows say which were left out
    and why. Returns the counts' rows, the slope m, B = 2 / m
    with its standard error (None without a positive slope or with < MIN_FIT_COUNTS counts), and the slopes of the low-N
    and high-N parts (the middle count in both when their number is odd)."""
    nyq_k = box / 2.0
    lim_k = nyquist_margin * nyq_k
    counts = sorted({int(p["n"]) for p in points})
    table = dict(y={}, n_draws=max(1, max((sum(p["n"] == c for p in points) for c in counts), default=1)))
    rows = []
    src_full = {p.get("source", "masked") for p in points if p["n"] == counts[-1]} if counts else set()
    for c in counts:
        ks = np.array([p["shell"] for p in points if p["n"] == c], float)
        ds = box_a / np.maximum(ks, 1e-6)
        y = 1.0 / ds ** 2
        table["y"][c] = list(y)
        why = ""
        if {p.get("source", "masked") for p in points if p["n"] == c} != src_full:
            why = OTHER_FSC
        elif (ks >= lim_k).any():
            why = "near Nyquist"
        elif (ds > low_res_a).any():
            why = "too low resolution"
        rows.append(dict(n=c, d_a=float(box_a / math.sqrt(float(np.mean(ks ** 2)))), d_min_a=float(ds.min()),
                         d_max_a=float(ds.max()), d_each_a=[float(v) for v in ds], y=float(y.mean()),
                         y_sd=float(y.std(ddof=1)) if len(y) > 1 else 0.0, draws=len(ks), used=not why, excluded=why))
    use = [r["n"] for r in rows if r["used"]]
    out = dict(rows=rows, used_counts=use, left_out=[dict(n=r["n"], d_a=r["d_a"], why=r["excluded"]) for r in rows if not r["used"]],
               low_res_a=low_res_a, nyquist_a=2 * box_a / box, nyquist_limit_a=box_a / lim_k, m=None, b_a2=None, b_se_a2=None)
    if len(use) < MIN_FIT_COUNTS:
        out["why_no_fit"] = (f"only {len(use)} of {len(rows)} counts crossed between {low_res_a:g} A and "
                             f"{box_a / lim_k:.2f} A; a line needs {MIN_FIT_COUNTS}")
        return out
    y_of = {r["n"]: r["y"] for r in rows}
    x = [math.log(n) for n in use]
    line = _ols(x, [y_of[n] for n in use])
    se = _slope_se(table, use, line)
    out.update(m=line["m"], c=line["c"], se_m=se, r2=line["r2"], s=line["s"], xm=line["xm"], ym=line["ym"], sxx=line["sxx"],
               n_fit=len(use), y_lo=min(y_of[n] for n in use), y_hi=max(y_of[n] for n in use))
    if line["m"] > 0:
        out["b_a2"] = 2.0 / line["m"]
        out["b_se_a2"] = 2.0 * se / line["m"] ** 2
    else:
        out["why_no_fit"] = "1/d^2 does not rise with the number of particles over these counts"
    if len(use) >= 4:
        h = (len(use) + 1) // 2
        for name, part in (("low", use[:h]), ("high", use[-h:])):
            ln = _ols([math.log(n) for n in part], [y_of[n] for n in part])
            out[f"{name}_n"] = dict(counts=part, m=ln["m"], c=ln["c"], se_m=_slope_se(table, part, ln), xm=ln["xm"], ym=ln["ym"],
                                    b_a2=2.0 / ln["m"] if ln["m"] > 0 else None)
    return out
```

</details>

[celeris/particlecurve.py lines 197-250 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/particlecurve.py#L197-L250)

The slope's standard error: the residual scatter and the spread of the draws' own slopes in quadrature.

<details><summary><code>celeris.particlecurve._slope_se</code> · celeris/particlecurve.py:187 · 5 lines</summary>

```python
def _slope_se(table: dict, use: list[int], line: dict) -> float:
    """Standard error of a slope: the scatter about the line and the draws' spread, added in quadrature."""
    sl = _draw_slopes(table, use)
    se_d = float(sl.std(ddof=1)) / math.sqrt(len(sl)) if len(sl) > 1 else 0.0
    return math.sqrt(line["se_m"] ** 2 + se_d ** 2)
```

</details>

[celeris/particlecurve.py lines 187-191 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/particlecurve.py#L187-L191)

The predictions: $N$ per target with its $\pm 2\sigma$ range, interpolation or extrapolation.

<details><summary><code>celeris.particlecurve.target_table</code> · celeris/particlecurve.py:262 · 24 lines</summary>

```python
def target_table(fit: dict, n_full: int, targets=TARGETS_A, target_a: float = 0.0, nyquist_a: float | None = None) -> list[dict]:
    """Per target: N on the whole line with a +- 2 standard error range, N on the line of the high-N part, and whether
    the target is inside the measured range (interpolation) or outside it (extrapolation; never a measurement). Standard
    targets coarser than the smallest subset are left out (the data pass them at once). nyquist_a: the particles' own
    (past it: not reachable with these images, whatever N); default this job's box."""
    if not fit.get("m") or fit["m"] <= 0:
        return []
    m, se_m, n_fit = fit["m"], fit["se_m"], fit["n_fit"]
    hi = fit.get("high_n")
    out = []
    nyq = float(nyquist_a or fit["nyquist_a"])
    for d in sorted({float(v) for v in targets} | ({float(target_a)} if target_a else set()), reverse=True):
        y = 1.0 / d ** 2
        if y < fit["y_lo"] and d != float(target_a or 0):
            continue
        ln = predict(fit, d)
        se = math.sqrt((fit["s"] ** 2 / n_fit + (y - fit["ym"]) ** 2 * (se_m / m) ** 2)) / m
        ln_hi = predict(fit, d, hi) if hi else None
        out.append(dict(d_a=d, user=bool(target_a) and d == float(target_a), n=_exp(ln), n_lo=_exp(ln - 2 * se), n_hi=_exp(ln + 2 * se),
                        log10_n=round(ln / math.log(10), 2), n_high_part=_exp(ln_hi) if ln_hi is not None else None,
                        times_full=_exp(ln - math.log(n_full)),
                        kind="interpolation" if fit["y_lo"] <= y <= fit["y_hi"] else "extrapolation",
                        beyond_nyquist=d < nyq))
    return out
```

</details>

[celeris/particlecurve.py lines 262-285 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/particlecurve.py#L262-L285)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `sym` | empty | Point group of every subset's map, the same for all; empty: the poses job's (C1 for symmetry-expanded poses). Never detected. |
| `classes` | empty | Poses from a classification: only these classes' particles (1-based). |
| `mask` | auto | The one mask of every FSC: auto (made once from the full set's map), none (soft sphere), or a mask job / .mrc. |
| `target_a` | 0 | A target resolution (Å) added to the table and marked on the plot; 0: none. |
| `n_counts` | 8 | How many counts on the ladder, log-spaced up to the full set. |
| `min_particles` | 0 | The smallest count; 0: 1 % of the set, at least 250. |
| `draws` | 3 | Random subsets per count: each point's spread, and part of B's error. More draws, a tighter B. |
| `seed` | 0 | Seed of the random subsets (and of the half split when the poses carry none). |
| `max_res_a` | 0 | Images and maps to Nyquist here (memory); 0: 0.75 × the poses job's resolution. If the full set crosses too near Nyquist it drops out of the fit: set it finer. |
| `low_res_a` | 10 | Counts crossing coarser than this (Å) stay out of the fit. |
| `nyquist_margin` | 0.85 | Counts crossing beyond this share of Nyquist stay out. |
| `refine_subsets` | off | Also refine the first draw's subsets locally, to measure how much fixed poses flatter small subsets (slow). |
| `refine_iters` | 6 | Iterations of each such refinement. |
| `refine_perturb_deg` | 3 | Each such refinement starts from poses moved at random by about this angle (and shifts by half that in Å). |
| `pose_defocus` | on | Use the poses job's per-particle defocus (TemplateMatch), as Reconstruct does. |
| `pad` | 0 | Padding of the 3D spectra: 0 automatic (2 if it fits the GPU, else 1), 1 or 2. |
| `diameter_a` | 0 | Particle diameter for the sphere and mask (Å); 0: from the extraction. |
| `gpus` | auto | The GPUs: auto, or a list such as 0,2. |
| `scratch` | auto | Copy the particle stacks to the scratch disk: auto, on, off. |

## Reading the results

- **particle_curve.png**: every draw's point (dots), each count's mean and range, the fitted line (solid) and its
  extrapolation (dashed), the low-N and high-N part lines, the counts left out (crosses) and the two fit limits as
  dotted lines; the right axis reads in Å. With `refine_subsets`, the refined subsets as squares.
- **B ± its error.** For scale: beta-galactosidase (EMPIAR-10204, 5,143 polished particles, 2.9 Å) gave
  115 ± 3 Å², HCN1 (EMPIAR-10081, 39,352 particles of a membrane channel) 233 ± 25 Å². A larger B means each particle carries less high-resolution
  signal (motion, damage, pose or CTF errors, flexibility), so each resolution step costs more particles. The B here is the data's
  "particle B"; Sharpen's Guinier B (reported beside it, `guinier`) is the fall-off of the final map's amplitudes. Both
  are B-factors but they are fitted to different things, so they need not agree.
- **straightness**: straight: more of the same data should keep helping as the line says. Flattening or flat:
  something other than particle number limits the map; clean, classify, or refine locally before collecting more.
  Steepening usually means the fixed-pose optimism at small counts: trust the high-N part.
- **targets**: read extrapolations as orders of magnitude. A line that needs 10 times the data for 0.3 Å is a useful
  answer; a single-digit precision on it is not.
- **left_out** / "No line fitted": too few counts crossed between the limits. A very small or very good set may
  cross near Nyquist at every count (finer `max_res_a`); a poor one may stay coarser than 10 Å (larger subsets).
- Helical segments: overlapping segments count as separate particles and the maps lack the screw symmetry, so the B is
  not comparable with single-particle values (the job warns).

## Pitfalls

- **Reading small counts as refinements of small sets.** Every subset keeps the poses of the full set, so its map is
  better than a refinement of that subset alone would be. Use the curve for the slope and the high-N part, or measure
  the effect with `refine_subsets`.
- **Halves that are not independent.** Without stored half sets the job splits at random and warns; every crossing
  can then read too fine.
- **Extrapolating far.** A target outside the measured range assumes that nothing but noise limits the larger set.
  Flexibility or heterogeneity that a larger set would reveal is not in the line.
- **A mask that changes between counts.** The job uses one mask for every point on purpose; comparing curves made
  with different masks compares the masks as much as the data.

## References

1. Rosenthal PB, Henderson R (2003) Optimal Determination of Particle Orientation, Absolute Hand, and Contrast Loss in Single-particle Electron Cryomicroscopy. *Journal of Molecular Biology* 333:721-745. [doi:10.1016/j.jmb.2003.07.013](https://doi.org/10.1016/j.jmb.2003.07.013)
2. Scheres SHW, Chen S (2012) Prevention of overfitting in cryo-EM structure determination. *Nature Methods* 9:853-854. [doi:10.1038/nmeth.2115](https://doi.org/10.1038/nmeth.2115)
3. Chen S, McMullan G, Faruqi AR, Murshudov GN, Short JM, Scheres SHW, Henderson R (2013) High-resolution noise substitution to measure overfitting and validate resolution in 3D structure determination by single particle electron cryomicroscopy. *Ultramicroscopy* 135:24-35. [doi:10.1016/j.ultramic.2013.06.004](https://doi.org/10.1016/j.ultramic.2013.06.004)
