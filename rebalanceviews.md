# RebalanceViews: preferred orientation and thinning the crowded views

## In plain words

Proteins often prefer to lie on one side in the ice, as a coin rarely stands on its edge. Then there are many pictures
from one direction and few or none from the others. This is called **preferred orientation**, and it stretches and
distorts the map.

This step removes some of the pictures from the crowded directions, so that all directions count about equally. It
cannot bring back views that were never photographed; only new data can, for example from a tilted sample. Its use is
to find out whether the uneven views are what spoils your map. Compare the result with a map from the same number of
particles picked at random.

## The problem

*Balance viewing directions* takes particles with 3D poses, bins their viewing directions on the sphere and caps every
bin, so the over-full views give up particles and the rare ones keep all of theirs. Nothing is refined: each kept
particle keeps its pose and its half set, and the job makes a Select job of them for a [[Reconstruct: a 3D map from images at known poses|reconstruct]] or a
[[Refine3D: gold-standard 3D refinement|refine3d]]. This page is also about **preferred orientation** in general: what it does to a map, what Celeris
measures, and why no reweighting or thinning can put back information the images do not hold.

Particles often lie on the grid or the air-water interface in a few favoured orientations. By the central slice
theorem ([[Projections and the central slice|projection]]) an image viewed along the unit direction $v$ measures the plane of the map's Fourier space
perpendicular to $v$, the frequencies $k$ with $k \cdot v = 0$. A Fourier direction is therefore measured only by the
views whose planes contain it, the views perpendicular to it:

- only top views ($v$ near $z$): every plane is near the $k_x k_y$ plane, nothing measures the frequencies along $z$,
  and the map is smeared along $z$;
- views within 60° of $\pm z$: no plane comes closer than 30° to the $z$ axis, so a **missing cone** of half-angle 30°
  about $z$ stays unmeasured;
- 80 % of the particles in one view, the rest spread out: every direction is measured, but unevenly; the dense planes
  have many images, the other directions few.

The first two lose information outright. The third has it all, at a lower signal-to-noise ratio in the thin
directions. A map from such data has a resolution that depends on direction; the global FSC averages over directions
and hides it.

## The idea in simple terms

Imagine a survey in which 800 of 1,000 answers come from one town. The other towns are not described better if most
of the 800 answers are thrown away: their own answers stay as few as they were. What thinning does give is a fair
comparison: if a survey of 200 answers spread evenly over the towns tells a different story from 200 answers picked at
random, the imbalance was the cause. RebalanceViews makes the evenly spread set; the map it gives is for that
comparison, not a better map.

The picture leaves out one effect that is real: when a map is computed, a few rarely measured Fourier voxels can have
their noise amplified by the regulariser. That is fixed by the right regulariser (below), not by removing particles.

## The model

### Measuring the anisotropy

Every 3D refinement in Celeris reports it ([[Resolution: the Fourier shell correlation|fsc]], which defines the numbers): the directional FSC in 300 cones of
20°, the cFAR and the sphericity from it, and the **sampling compensation factor** (SCF) from the poses. Here the SCF
counts, for each Fourier direction $\hat{k}$, the views whose plane passes within 2° of it, as $S(\hat{k})$ scaled to 1
for uniform views (with a floor of 0.02), and

$$\mathrm{SCF} = \frac{1}{\langle S \rangle\, \langle 1/S \rangle}$$

which is 1 for uniform sampling and falls as the sampling gets uneven. Below 0.5, or with more than 1 % of the
directions nearly empty, the job warns. The angular distribution plot (views.png) adds the occupied share of about
10° bins (a bin counts when it holds a quarter of what uniform views would put there) and the share of particles in
the busiest 10 % of bins.

### Why weights and thinning add nothing

At fixed poses a map voxel $q$ is the weighted least-squares solution of the images that pass through it
([[Reconstruct: a 3D map from images at known poses|reconstruct]]). Give each image $i$ a weight $u_i$ (a reweighting; thinning is $u_i \in \{0, 1\}$). With each
image one measurement $c_i \hat{V} + n_i$ of the voxel ($c_i$ its CTF value), with the same noise variance $\sigma^2$
for every image:

$$\hat{V}_u(q) = \frac{\sum_i u_i c_i X_i}{\sum_i u_i c_i^2}$$

$$\mathrm{Var}\,\hat{V}_u = \sigma^2 \frac{\sum_i u_i^2 c_i^2}{\left(\sum_i u_i c_i^2\right)^2} \geq \frac{\sigma^2}{\sum_i c_i^2}$$

The bound (Cauchy-Schwarz) is reached at equal weights. With unequal noise the best weights are $u_i \propto
1/\sigma_i^2$: weights set by each image's noise, not by its viewing direction. So:

- a voxel in a thin direction, reached only by the few rare-view images, gets the same estimate and the same noise
  whatever their common weight: it gains nothing;
- a voxel reached by crowded and rare views alike only gets noisier when the crowded ones are down-weighted or
  dropped;
- a direction no image measured stays unmeasured. Only new views fill it: tilted collection, another grid, a
  detergent or additive.

Thinning evens the directional FSC by bringing the good directions down to the bad ones: the thin directions do not
gain, the good ones fall. What RebalanceViews is good for is the comparison: if a thinned set's map is far more even
than a random subset of the same size, the anisotropy came from the view distribution and not from something else
(flexibility, a mis-posed subset).

### A regulariser for uneven sampling

What can go wrong under preferred orientation is the regularisation, not the weighting. The per-voxel solution is
$num / (den + \lambda)$. With $\lambda$ a fixed 2 % of the shell's mean weight, the shell mean is set by the dense
planes, and the sparse voxels just above that floor have their noise amplified by roughly $1/den$: the streaks of a
preferred-orientation map. The Wiener choice is $\lambda = c / \tau^2$ (noise constant over signal power), measured
from the two half maps' voxel estimates $x_1 = num_1 / den_1$, $x_2 = num_2 / den_2$, every voxel counted where both
halves sampled it:

$$\tau^2 = E\left[\mathrm{Re}(x_1 \bar{x}_2)\right] \qquad c = E\left[\frac{|x_1 - x_2|^2}{1/den_1 + 1/den_2}\right]$$

The cross term has no noise bias (the halves' noise is independent) and the difference measures the noise constant,
so this holds however unevenly the shell is sampled; a Wiener term computed from the FSC through the shell's mean
weight under-estimates $\tau^2$ many-fold here. It shrinks the poorly measured voxels towards zero instead of
amplifying them; it does not invent data either (the worst cone is unchanged). It is `regulariser` sampling in
Reconstruct and Refine3D (fixed by default). On particles simulated from a beta-galactosidase map at their true poses
(four sets of 10,000 to 40,000 particles with 85 to 97 % of the views within 20° of one, SNR 0.005 to 0.03), the
real-space correlation with the truth went from 0.66-0.77 with the fixed regulariser to 0.76-0.81 with this one, and
the median cone's FSC 0.5 from 6.8-9.6 Å to 4.6-8.5 Å (ranges over the four sets); with uniform views the two agreed
(0.859 and 0.866).

### The bins

The bins are Fibonacci points on the whole sphere, about `bin_deg` apart (10°: 413 bins of equal area). A direction
and its opposite give the same central section, and with point group $G$ (`sym`, the user's choice, never applied unless the user states it)
the $|G|$ symmetry-related directions are the same view ([[Symmetry and the asymmetric unit|symmetry]]). So every particle is counted at all $2|G|$ of
its equivalent directions: the counts are symmetric over the sphere and a bin at the edge of an asymmetric unit sees
its neighbours across the edge. Counting only one copy per particle would give bins of unequal effective area, and a
cap would then remove uniform data unevenly by view.

The **cap** is the `cap_percentile`-th percentile of the occupied bins' counts (or `cap_count`). A particle whose own
bin is over the cap is kept with the share

$$f_i = \min\left(1,\ \frac{\mathrm{cap}}{\bar{n}_i}\right)$$

where $\bar{n}_i$ is the mean count over the bins of its $2|G|$ copies (the Fibonacci bins do not line up with the
symmetry copies, so one bin also holds copies of particles from emptier or fuller bins). Each own bin keeps
$\lfloor \sum_i f_i \rfloor$ particles, split over the two half sets in proportion to their counts in the bin, the
best by fit or posterior first (`keep` best) or at random.

## A worked example

6,000 particles were simulated from a known map (box 64 at 3 Å per pixel), 80 % of them within 12° of one view, and
reconstructed at their true poses. Each arm's map was compared with the truth: the mean FSC from 20 to 8 Å, the
real-space correlation, and the mean FSC to two thirds of Nyquist in the cones within 30° of the crowded view's axis
("thin") and in the others ("rest").

| arm | particles | mean FSC 20-8 Å to the truth | cc to the truth | thin / rest | cFAR reported |
|---|---|---|---|---|---|
| all | 6,000 | 0.523 | 0.958 | 0.779 / 0.801 | 0.600 |
| reweighted, exponent 0.5 / 1 | 6,000 | 0.514 / 0.508 | 0.951 / 0.947 | 0.776 / 0.793, 0.776 / 0.788 | 0.591 / 0.585 |
| RebalanceViews, percentile 85 | 1,179 | 0.495 | 0.938 | 0.773 / 0.776 | not measured |
| random, same size | 1,179 | 0.400 | 0.872 | 0.674 / 0.716 | not measured |

All particles give the best map. The thinned set is slightly worse than all particles and clearly better than a random
subset of its size: the comparison the job is for. The reweighted maps (each particle weighted by the median view
density over its view's, to the power given) fall between the two, as the variance bound predicts. The two maps of
1,179 particles report no cFAR: at box 64 and about 11 Å each cone's FSC is a noisy number, and for more than half
of the cones its predicted noise is above the limit a cone is measured at, so the directional FSC is "not
measured". Before that rule (a cFAR from every cone, including the noisy ones) the columns read 0.588, 0.513 / 0.529,
0.502 and 0.379, isotropic half maps at these shells read about 0.45, and over 12 noise seeds the rebalanced map read
the higher cFAR than the full set in 7 and a higher one than the random subset in 11.

Three settings of other jobs reweight by view instead of thinning: Reconstruct `reweight` (with `reweight_gamma`) and
Refine3D `rebalance` weight each particle by the median view density over its view's, raised to a power, and Refine3D
`anti_trap` adds a prior against poses in crowded views to the search. All three are off by default. The first two
behave as the reweighted arm above: they even the directional numbers at a small cost in agreement with the truth. The
prior moves poses away from crowded views, which helps only when particles were wrongly assigned to them; on
simulated particles with biased views it raised the share of poses more than 10° from the truth from 0.2 % to 6 %
(strength 0.5). The jobs warn when these settings are on.

## The algorithm

1. Read the particles' poses (one row per particle; symmetry-expanded rows: the best copy), their half sets and a
   score (fit, else maxprob; none: random choice). A Select input keeps only its uids.
2. Bin every particle's $2|G|$ equivalent viewing directions; count copies per bin.
3. The cap from the percentile of the occupied bins; each particle's keep share from the mean count of its copies'
   bins; the quota per own bin.
4. In every own bin over its quota: keep the quota, halves in proportion (largest remainders), best first.
5. A last pass drops the worst kept particles from any bin whose copies still exceed the cap after the rounding.
6. Angular statistics (SCF, occupied share, top-10 % share) before and after, two figures, and a Select job of the
   kept particles made from the poses job (so it holds the poses, shifts and half sets).

## In the code

The job's core: the copies' bins, the cap, the per-particle share and the exact-cap pass.

<details><summary><code>celeris.rebalance.rebalance_views</code> · celeris/rebalance.py:345 · 53 lines</summary>

```python
def rebalance_views(rot, tilt, half, score, s: RebalanceSettings, sym: str = "C1") -> dict:
    """The particles RebalanceViews keeps. Every particle counts at all 2 |G| of its equivalent directions
    (_view_density, as the continuous weights), so a view's count is the same whichever symmetry copy its pose was
    stored in; a bin over the cap keeps cap / count of the particles whose own direction falls in it (half sets in
    proportion, best first). The lowest-index copy alone (view_bins) gave bins of unequal area: uniform poses read up
    to 2.4 / 3.1 / 2.9 x the median bin in D2 / D7 / O, and the 70th-percentile cap removed 7 - 9 % of uniform data
    unevenly by view (simulated uniform poses). Returns keep (indices), cap, counts / kept_counts per bin (symmetric
    scale, one canonical bin's), own bins, number of bins."""
    from .abinitio import sphere_directions, symmetry_ops
    r, t = sphere_directions(s.bin_deg)
    Bt = torch.as_tensor(directions(r.numpy(), t.numpy()), dtype=torch.float32)
    D = torch.as_tensor(directions(np.asarray(rot), np.asarray(tilt)), dtype=torch.float32)
    ops = symmetry_ops(sym).float()
    nb = len(Bt)
    cb = torch.empty((len(D), 2 * len(ops)), dtype=torch.long)       # the bin of every equivalent direction
    for i in range(0, len(D), 65536):
        x = D[i:i + 65536]
        cb[i:i + 65536] = torch.stack([((sg * x @ S) @ Bt.T).argmax(1) for S in ops for sg in (1.0, -1.0)], 1)
    cb = cb.numpy()
    counts = np.bincount(cb.ravel(), minlength=nb).astype(np.float64)
    own = cb[:, 0]
    cap = cap_for(counts, s)
    # each particle thinned by the mean count over its copies' bins (the Fibonacci bins are not aligned with the
    # opposite / symmetry copies, so a bin also holds copies of particles whose own bin is emptier or fuller; the
    # densest copy instead biased the Poisson noise upward and thinned uniform views too: 73 % of a uniform background
    # kept vs 77 %); the pass below makes the cap exact
    f = np.minimum(1.0, cap / np.maximum(counts[cb].mean(1), 1e-9))
    quota = np.floor(np.bincount(own, weights=f, minlength=nb) + 1e-9).astype(np.int64)
    keep = rebalance(own, half, score, quota, s.seed, s.keep if score is not None else "random")
    # the rounding inside each own bin can leave a bin a few copies over the cap: drop its worst kept particles (by
    # score, else at random) until none is over
    kept = np.zeros(len(own), bool)
    kept[keep] = True
    rank = (np.asarray(score, np.float64) if score is not None and s.keep == "best"
            else np.random.default_rng(s.seed + 1).random(len(own)))
    for _ in range(50):
        kc_ = np.bincount(cb[kept].ravel(), minlength=nb)
        over = np.flatnonzero(kc_ > cap)
        if not len(over):
            break
        for k in over:
            mem = np.flatnonzero(kept & (cb == k).any(1))
            n_in = (cb[mem] == k).sum(1)                 # a particle can have several copies in one bin
            excess = int(n_in.sum()) - cap
            if excess > 0:                               # the worst first, until their copies cover the excess
                o = np.argsort(rank[mem])
                n_drop = int(np.searchsorted(np.cumsum(n_in[o]), excess)) + 1
                kept[mem[o[:n_drop]]] = False
    else:
        raise RuntimeError("rebalance: bins still over the cap after 50 passes")
    keep = np.flatnonzero(kept)
    _, _, kc, _ = _view_density(np.asarray(rot)[keep], np.asarray(tilt)[keep], sym, s.bin_deg, smooth_deg=0.0)
    return dict(keep=keep, cap=cap, counts=counts, kept_counts=kc, own=own, bins=nb)
```

</details>

[celeris/rebalance.py lines 345-397 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/rebalance.py#L345-L397)

The quota per bin: sorted by bin, half and score, then each over-full bin cut with the halves in proportion.

<details><summary><code>celeris.rebalance.rebalance</code> · celeris/rebalance.py:82 · 34 lines</summary>

```python
def rebalance(bins: np.ndarray, half: np.ndarray | None, score: np.ndarray | None, cap, seed: int = 0,
              keep: str = "best") -> np.ndarray:
    """Indices of the particles kept: each bin at most cap (an int, or an array: the most each bin keeps), split over
    the half sets in proportion to their counts in the bin (largest remainders), the best by score first (keep best
    with a score), else a seeded random choice."""
    cap_of = (lambda k: int(cap[k])) if isinstance(cap, np.ndarray) else (lambda k: int(cap))
    n = len(bins)
    rng = np.random.default_rng(seed)
    h = np.zeros(n, np.int64) if half is None else np.asarray(half).astype(np.int64)
    # order inside a bin: best score first, a random key for ties (and for keep random)
    rk = rng.random(n)
    key = -np.asarray(score, np.float64) if keep == "best" and score is not None else np.zeros(n)
    order = np.lexsort((rk, key, h, bins))
    b, hh = bins[order], h[order]
    keepm = np.zeros(n, bool)
    starts = np.flatnonzero(np.r_[True, b[1:] != b[:-1]])
    ends = np.r_[starts[1:], n]
    for s0, e0 in zip(starts, ends):
        m = e0 - s0
        c = cap_of(b[s0])
        if m <= c:
            keepm[order[s0:e0]] = True
            continue
        hs = hh[s0:e0]
        groups = np.flatnonzero(np.r_[True, hs[1:] != hs[:-1]])
        gends = np.r_[groups[1:], m]
        sizes = gends - groups
        want = c * sizes / m
        q = np.floor(want).astype(np.int64)
        for j in np.argsort(-(want - q))[:c - int(q.sum())]:
            q[j] += 1
        for g0, qq in zip(groups, q):
            keepm[order[s0 + g0:s0 + g0 + qq]] = True
    return np.flatnonzero(keepm)
```

</details>

[celeris/rebalance.py lines 82-115 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/rebalance.py#L82-L115)

The view density with every equivalent direction counted (the cap, the reweighting settings and the class-view
matching use it):

<details><summary><code>celeris.rebalance._view_density</code> · celeris/rebalance.py:139 · 28 lines</summary>

```python
def _view_density(rot, tilt, sym: str = "C1", bin_deg: float = 10.0, smooth_deg: float = 10.0):
    """Smoothed density of viewing directions over the whole sphere: (bin directions B (nb, 3), smoothed density per
    bin, raw count per bin, each particle's own bin (n,)). Every particle is counted at all 2 |G| of its equivalent
    directions (the opposite one and the symmetry copies), so the density is symmetric and a bin at the edge of an
    asymmetric unit sees its neighbours across that edge. Counting the lowest-index copy only, with smoothing over the
    empty copies, read simulated uniform poses as 0.86 - 3.04 x the median density (D2 0.60 - 3.65); counting every
    copy: 0.92 - 1.07. A bin's count is on the scale of one canonical bin's (each copy adds 1)."""
    from .abinitio import sphere_directions, symmetry_ops
    r, t = sphere_directions(bin_deg)
    B = directions(r.numpy(), t.numpy())
    Bt = torch.as_tensor(B, dtype=torch.float32)
    D = torch.as_tensor(directions(np.asarray(rot), np.asarray(tilt)), dtype=torch.float32)
    ops = symmetry_ops(sym).float()
    counts = torch.zeros(len(B), dtype=torch.float64)
    own = torch.empty(len(D), dtype=torch.long)
    for i in range(0, len(D), 65536):
        x = D[i:i + 65536]
        own[i:i + 65536] = (x @ Bt.T).argmax(1)
        for S in ops:                                   # the direction of A @ S is d @ S
            for sg in (1.0, -1.0):
                counts += torch.bincount(((sg * x @ S) @ Bt.T).argmax(1), minlength=len(B)).double()
    counts = counts.numpy()
    if smooth_deg > 0:
        kernel = np.exp(-np.maximum(0.0, 1.0 - B @ B.T) / max(1e-6, 1.0 - np.cos(np.deg2rad(smooth_deg))))
        smoothed = (kernel / kernel.sum(axis=1, keepdims=True)) @ counts
    else:
        smoothed = counts
    return B, smoothed, counts, own.numpy()
```

</details>

[celeris/rebalance.py lines 139-166 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/rebalance.py#L139-L166)

The sampling compensation factor: the views' planes counted per Fourier direction.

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

The Wiener regulariser measured from the halves (Reconstruct / Refine3D `regulariser` sampling): look for the
`cross` and `diff` terms and `reg = c / tau2`.

<details><summary><code>celeris.abinitio.sampling_wiener</code> · celeris/abinitio.py:2573 · 75 lines</summary>

```python
def sampling_wiener(v1: Volume, v2: Volume, min_frac: float = 1e-3, floor_frac: float = 0.0, calibrate: bool = True):
    """The Wiener regulariser of two half-set accumulators from the data themselves, whatever the Fourier sampling
    (preferred orientation). Per voxel x_i = num_i / den_i estimates the signal S with noise of variance c / den_i, so
    per shell the signal power tau2 = E Re(x1 conj x2) (cross term: no noise bias) and the noise constant
    c = E |x1 - x2|^2 / (1 / den1 + 1 / den2), each voxel counted where both halves sampled it; every voxel is then
    solved as num / (den + c / tau2). With uniform sampling this is the FSC-based Wiener term (_regularise_solve(fsc=));
    with a few dense planes and sparse directions that inversion (mean den of the shell) under-estimated tau2 many-fold
    and the fixed fraction (0.02 x mean den) left the sparse voxels' noise amplified ~1 / den - the streaks of a
    preferred-orientation map. Returns (reg per shell, tau2, c, voxel share sampled) as tensors; both volumes are
    solved in place. floor_frac: the regulariser is at least that fraction of each shell's mean den."""
    for v in (v1, v2):
        v._acc()
        v._finish()
    G, H, dev = v1.G, v1.G // 2, v1.dev
    sh_all = v1.acc_shells()                    # (G, G, H)
    n = int(sh_all.max()) + 1
    wx = torch.full((H,), 2.0, device=dev)
    wx[0] = 1.0
    acc = [torch.zeros(n, device=dev, dtype=gpu.wide(dev)) for _ in range(7)]   # m1, m2, cnt, tw, tws, cw, cws
    d1v, d2v = v1.den.view(G, G, H), v2.den.view(G, G, H)
    n1v, n2v = v1.num.view(G, G, H, 2), v2.num.view(G, G, H, 2)
    cx = max(1, int(16e6 // (G * G)))
    for x0 in range(0, H, cx):                  # pass 1: mean den per shell
        x1_ = min(H, x0 + cx)
        s = sh_all[:, :, x0:x1_].reshape(-1)
        w = wx[x0:x1_].expand(G, G, -1).reshape(-1)
        acc[0].index_add_(0, s, (d1v[:, :, x0:x1_].reshape(-1) * w).to(acc[0].dtype))
        acc[1].index_add_(0, s, (d2v[:, :, x0:x1_].reshape(-1) * w).to(acc[0].dtype))
        acc[2].index_add_(0, s, w.to(acc[0].dtype))
    cnt = acc[2].clamp_min(1)
    m1, m2 = acc[0] / cnt, acc[1] / cnt
    m1f, m2f = m1.float(), m2.float()
    for x0 in range(0, H, cx):                  # pass 2: tau2 and c per shell
        x1_ = min(H, x0 + cx)
        s = sh_all[:, :, x0:x1_].reshape(-1)
        w = wx[x0:x1_].expand(G, G, -1).reshape(-1)
        d1 = d1v[:, :, x0:x1_].reshape(-1)
        d2 = d2v[:, :, x0:x1_].reshape(-1)
        ok = (d1 > min_frac * m1f[s]) & (d2 > min_frac * m2f[s]) & (d1 > 0) & (d2 > 0)
        d1c, d2c = d1.clamp_min(1e-30), d2.clamp_min(1e-30)
        a = n1v[:, :, x0:x1_].reshape(-1, 2) / d1c[:, None]
        bb = n2v[:, :, x0:x1_].reshape(-1, 2) / d2c[:, None]
        cross = (a * bb).sum(1)
        diff = ((a - bb) ** 2).sum(1) / (1 / d1c + 1 / d2c)
        wt = w * ok * (d1c * d2c / (d1c + d2c))
        wc = w * ok
        acc[3].index_add_(0, s, wt.to(acc[0].dtype))
        acc[4].index_add_(0, s, (wt * cross).to(acc[0].dtype))
        acc[5].index_add_(0, s, wc.to(acc[0].dtype))
        acc[6].index_add_(0, s, (wc * diff).to(acc[0].dtype))
        del a, bb, cross, diff
    tau2 = acc[4] / acc[3].clamp_min(1e-30)
    c = acc[6] / acc[5].clamp_min(1e-30)
    m = 0.5 * (m1 + m2)
    big = 1e6 * m.max()
    good = (acc[5] > 0) & (tau2 > 0) & (c > 0)
    reg = torch.where(good, c / tau2.clamp_min(1e-300), big)
    reg = torch.maximum(reg, floor_frac * m + 1e-6 * m.max()).float()
    share = (acc[5] / cnt).float()
    keep_on = v1.acc.device if v1.acc.numel() * 4 < 512e6 else "cpu"     # big boxes: the copies in host memory
    acc1, acc2 = (v1.acc.to(keep_on, copy=True), v2.acc.to(keep_on, copy=True)) if calibrate else (None, None)
    for v in (v1, v2):
        v.solve(reg + 1e-30)
    if calibrate:
        # the per-voxel statistics live on the padded grid; the map is cut back to b^3 in real space, which averages
        # neighbouring padded voxels' noise but not the signal: measure noise and signal again on the cut half maps
        # (b grid), each voxel's shrinkage den / (den + reg) known, and solve once more with that regulariser
        reg_b = _calibrated_reg(v1, v2, reg)
        if reg_b is not None:
            reg = torch.maximum(SAMPLING_WIENER_SCALE * reg_b, floor_frac * m.float() + 1e-6 * float(m.max()))
            for v, a_ in ((v1, acc1), (v2, acc2)):
                v.acc = a_.to(v.dev)
                v._open = False
                v.solve(reg + 1e-30)
    return reg, tau2.float(), c.float(), share
```

</details>

[celeris/abinitio.py lines 2573-2647 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L2573-L2647)

Matching 2D class averages to the views of a map (see Pitfalls):

<details><summary><code>celeris.classviews.match</code> · celeris/classviews.py:110 · 54 lines</summary>

```python
def match(vol, apix: float, classes, capix: float, step_deg: float = 4.0, psi_step_deg: float = 5.0,
          lowpass_a: float = 18.0, max_shift_px: int = 4, radius: float = 0.45, dev=None, nonradial: bool = False) -> dict:
    """Each class average against the map's projections (directions about step_deg apart, in-plane angle every
    psi_step_deg, shifts up to +-max_shift_px): normalised correlation of the low-passed, masked images. Returns cc,
    rot / tilt (RELION, deg: the projection's direction), psi (deg), direction (K, 3) unit view vectors. nonradial:
    the images' rotational averages are taken out first (the cc of what a ball of the particle's size cannot match),
    and the result also holds the share of each image's power that is angular structure (radial_residual's squared
    norm): ang_class per class, ang_proj of the projection each class matched, ang_proj_median over all projections."""
    from . import abinitio as ab
    from . import gpu
    dev = torch.device(dev or gpu.default())
    v = torch.as_tensor(np.asarray(vol, np.float32), device=dev)
    b = v.shape[0]
    V = ab.Volume(b, dev)
    V.set_real(v)
    rot, tilt = ab.sphere_directions(step_deg)
    A = ab.euler_to_matrix(rot, tilt, torch.zeros_like(rot)).to(dev).float()
    P = torch.cat([torch.fft.irfft2(V.project(A[i:i + 512]), s=(b, b), norm="forward") for i in range(0, len(A), 512)])
    del V
    C = _to_grid(torch.as_tensor(np.asarray(classes, np.float32), device=dev), capix, b, apix)
    P, C = _prepare(P, b, apix, lowpass_a, radius), _prepare(C, b, apix, lowpass_a, radius)
    ang = {}
    if nonradial:
        yP, yC = radial_residual(P), radial_residual(C)
        ang = dict(ang_proj_all=(yP * yP).sum((-1, -2)), ang_class=(yC * yC).sum((-1, -2)))
        del yP, yC
        P, C = _without_radial(P), _without_radial(C)
    PF = torch.fft.rfft2(P)
    K = len(C)
    best = torch.full((K,), -2.0, device=dev)
    bj = torch.zeros(K, dtype=torch.long, device=dev)
    bpsi = torch.zeros(K, device=dev)
    s = max_shift_px
    for a in torch.arange(0.0, 360.0, psi_step_deg):
        th = math.radians(float(a))
        M = torch.tensor([[math.cos(th), -math.sin(th), 0.0], [math.sin(th), math.cos(th), 0.0]], device=dev)
        g = F.affine_grid(M[None].expand(K, 2, 3), (K, 1, b, b), align_corners=False)
        R = torch.fft.rfft2(F.grid_sample(C[:, None], g, align_corners=False)[:, 0])
        for k in range(K):
            cc = torch.fft.fftshift(torch.fft.irfft2(PF * R[k].conj(), s=(b, b)), dim=(-2, -1))
            cc = cc[:, b // 2 - s:b // 2 + s + 1, b // 2 - s:b // 2 + s + 1].amax((-1, -2))
            val, j = cc.max(0)
            if val > best[k]:
                best[k], bj[k], bpsi[k] = val, j, a
    j = bj.cpu()
    r_, t_ = rot[j].numpy(), tilt[j].numpy()
    d = np.stack([np.sin(np.radians(t_)) * np.cos(np.radians(r_)), np.sin(np.radians(t_)) * np.sin(np.radians(r_)),
                  np.cos(np.radians(t_))], 1)
    out = dict(cc=best.cpu().numpy().astype(np.float64), rot=r_, tilt=t_, psi=bpsi.cpu().numpy(), direction=d)
    if ang:                         # (nonradial: the share of each image's power that is angular structure)
        pa = ang["ang_proj_all"].cpu().numpy().astype(np.float64)
        out.update(ang_class=ang["ang_class"].cpu().numpy().astype(np.float64), ang_proj=pa[j.numpy()],
                   ang_proj_median=float(np.median(pa)))
    return out
```

</details>

[celeris/classviews.py lines 110-163 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/classviews.py#L110-L163)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `bin_deg` | 10 | Bin spacing on the sphere (degrees; 10° gives 413 bins). Smaller bins follow the distribution more closely and count fewer particles each (more Poisson noise in the cap). |
| `cap` | percentile | percentile: each bin keeps at most a percentile of the occupied bins' counts; count: at most `cap_count`. |
| `cap_percentile` | 70 | The percentile: lower is flatter and keeps fewer particles; 50 is the median bin. |
| `cap_count` | 0 | The fixed cap per bin (with `cap` count). |
| `keep` | best | best: a full bin keeps its best-fitting particles (by fit or posterior; random when the poses have neither); random: a seeded random set. |
| `sym` | C1 | The map's point group: symmetry-related views count as one. Give the group the map was refined in. |
| `classes` | empty | Poses from a classification: only these classes (1-based). |
| `seed` | 0 | The random choice (`keep` random, and ties). |

## Reading the results

- **rebalance.png**: the viewing directions before and after; **rebalance_bins.png**: the bin counts before and after
  with the cap. The summary has `kept` / `particles`, the cap, the busiest bin before and after, SCF, occupied share
  and top-10 % share before and after.
- The job's own numbers only describe the view distribution. Its effect on a map needs the map: reconstruct the
  Select (Reconstruct from poses keeps the poses and halves) and compare its directional FSC and resolution with the
  full set's **and with a random subset of the same size**. The random subset shows what the smaller number alone
  costs; only the gap between the two is the view distribution's doing.
- Judge the maps against something independent (a deposited model, a map from tilted data), not by cFAR: thinning
  and weighting can raise cFAR by lowering the good directions, and on a small, noisy map cFAR is set by noise.
- "only N % kept": the map may lose more in signal than it gains in evenness; raise `cap_percentile`.
- "nothing was removed": no bin is over the cap.

## Pitfalls

- **Expecting a better map.** Thinning removes data; it cannot fill a direction no image measured. Use the thinned
  map for the comparison with a random subset, and the `regulariser` sampling setting of Reconstruct or Refine3D for
  the streaks of uneven sampling.
- **Views missing from the selection, not from the data.** A map refined from a 2D selection of one view family is
  smeared along the missing directions, and it can no longer recall the missing views: their particles, added back,
  settle at the views the smeared map fits best. Comparing a map with its own reprojections is circular, so check the
  rejected 2D classes against an independent map (a fitted model's map, an [[InitialModel: an ab initio 3D map|initialmodel]] from all classes). The
  class-view matching above projects a map over the sphere in 4° steps, searches the in-plane angle (5°) and shift
  (±4 px), and gives each class average its best view and correlation of the low-passed (18 Å), masked images. A
  rejected class that matches a view far from the crowded one with a high correlation is a candidate for the missing
  views. Rebalancing cannot help in that case: the side views are not over-full, they are missing from the
  selection. Put those classes back and start their poses from an independent map.
- **The wrong symmetry.** `sym` is never applied unless the user states it; a group the map was not refined in merges views that differ.

## References

1. Tan YZ, Baldwin PR, Davis JH, Williamson JR, Potter CS, Carragher B, Lyumkis D (2017) Addressing preferred specimen orientation in single-particle cryo-EM through tilting. *Nature Methods* 14:793-796. [doi:10.1038/nmeth.4347](https://doi.org/10.1038/nmeth.4347)
2. Baldwin PR, Lyumkis D (2020) Non-uniformity of projection distributions attenuates resolution in Cryo-EM. *Progress in Biophysics and Molecular Biology* 150:160-183. [doi:10.1016/j.pbiomolbio.2019.09.002](https://doi.org/10.1016/j.pbiomolbio.2019.09.002)
