# FitModel: placing an atomic model in a map

## In plain words

You have a map of your protein, and an atomic model of it from a database or a prediction. The model does not know
where in the map it belongs or how it should be turned.

This step tries all positions and all ways of turning it, and keeps the one that fits best. It also tells you how
clearly that place beats all the others, how many copies of the model the map holds, and whether the map is a mirror
image of the real protein. If the best place is hardly better than the next one, do not trust it yet.

## The problem

A map from single-particle analysis arrives in its own frame. An atomic model of the same protein, from the PDB, a
structure prediction or another state, is in another frame. Before the model can be compared with the map, refined in
it or used to interpret it, it has to be moved there: six numbers, a rotation and a shift. The score of a placement
has many local maxima (wrong domains, wrong registers, the other copies of a subunit, symmetry mates), so an optimiser
started at one guess finds the nearest maximum, not the right one. *Fit model into map* searches every orientation and
every position, judges how far the best placement stands above the wrong ones, decides how many copies of the model
the map holds and which hand the map has, and refines the result as a rigid body. It then runs the full
[[ModelValidate: how well an atomic model explains a map|modelvalidate]] report on the placed model. When no model of the protein exists, one can be built from the map
([[From a map to a protein model: how Structor is built|map-to-model]]).

## The idea in simple terms

Think of a stencil cut in the shape of the model, slid over a photograph of the map. At each turn of the stencil it is
moved to every position, and at each position one asks how well the photograph inside the stencil matches the stencil's
own pattern. The best match over all turns and positions is the placement. Two details make this work: the comparison
counts only what lies inside the stencil, so an empty region or a dense neighbour does not decide the score; and the
photograph is blurred first, so that a placement a little off still scores well and the search can afford a coarse
grid of turns.

The picture leaves out three questions the job answers too: whether the best match stands clearly above the second
best, how many copies the map holds, and whether the map fits the model better in its mirror image.

## The model

**Frames.** Positions are in Å about the map's centre voxel $n/2$. A placement $(R, T)$ moves the model's atom
coordinates $x$ about their centroid $c$: $p = R(x - c) + T$. In the map's own frame this is $x_{map} = R x + d$, the
matrix written to transform.json.

**The global score: local correlation** (Roseman 2000). The model map $M$ (five-Gaussian atoms, as in [[ModelMap: a map computed from an atomic model|modelmap]];
Peng et al. 1996) and the map $V$ are low-passed to the search resolution $d_s$ (`search_res_a`) on a grid of pixel
$d_s/3$. The model's envelope $W$ is the region where $M$ exceeds 2 % of its maximum, $N_W$ its number of voxels. For a
rotation $R$, the rotated model map $M_R$, with its mean $\mu_M$ inside the envelope subtracted, is correlated with the
map at every translation $t$:

$$\mathrm{LCC}(t) = \frac{\sum_x W(x)\,(M_R(x) - \mu_M)\,V(x + t)}{\sqrt{\sum_x W\,(M_R - \mu_M)^2}\ \sqrt{\sum_x W(x)\,V(x + t)^2 - \frac{1}{N_W}\left(\sum_x W(x)\,V(x + t)\right)^2}}$$

The denominator's second factor is the spread of the map under the envelope at that translation: a placement is not
rewarded for sitting on the densest region, only for matching the model's pattern there. All three sums over $x$ are
correlations of a fixed map with a moving template, so the convolution theorem ([[Fourier transforms, sampling and filters|fourier]]) gives each at every
translation at once: the transforms of $V$ and $V^2$ are computed once, and each rotation needs two forward
transforms (of the rotated, centred template and of its envelope) and three inverse ones (one per sum). Correlation by FFT is circular, so
the map is cut to the region the model's centre may take plus half the model's box on each side, which keeps a model
near one face from reading the density at the opposite face. The variance term is floored at 5 % of the density's own
variance, so that a translation onto almost empty solvent cannot divide by nearly zero.

**Rotations.** A super-Fibonacci spiral (Alexa 2022) spreads $n$ rotations evenly over all of rotation space. For an
angular step $\theta$ the grid has

$$n = \left\lceil \frac{\pi}{\theta - \sin\theta} \right\rceil$$

rotations. The default step moves the model's outermost atom, at radius $r_{max}$ from the centroid, by about 1.2
search resolutions when $d_s$ = 8 Å, and by relatively less at coarser search resolutions, where a weak map needs a
finer grid:

$$\theta = \mathrm{clip}\left(\frac{k\, d_s}{r_{max}},\ 6°,\ 15°\right) \qquad k = 1.2 \min\left(1, (8\,\mathrm{Å}/d_s)^2\right)$$

Each rotation keeps its 3 best local maxima over translations (peaks at least about the resolution apart).

**Symmetry.** In a map with point group $G$ about its centre, a placement $(R, T)$ and $(SR, ST)$ for $S \in G$ are the
same placement. Only the rotations of one asymmetric unit ([[Symmetry and the asymmetric unit|symmetry]]) are then searched: those that no $SR$ brings
nearer the identity, $\mathrm{tr}(SR) \leq \mathrm{tr}(R)$ for every $S$, which is $1/|G|$ of the grid. The other
copies are the best placement's symmetry mates. This needs the map to hold the group about its centre voxel: each
operator's copy of the map must correlate at least 0.5 with the map, else every rotation is searched and the job says
why. In the mirrored map the group is $DSD$, with $D$ the mirror $z \to -z$.

**The local score: correlation about the mean.** For refinement the model map at the level that encloses 1.5 times the
model's volume (18 Å³ per heavy atom) gives points $y_j$ (Å about the centroid) with values $w_j$. The map is read
there by trilinear interpolation and correlated about the means, as ChimeraX's fitmap does (Goddard et al. 2018):

$$\mathrm{cc}(R, T) = \frac{\sum_j (v_j - \bar{v})(w_j - \bar{w})}{\sqrt{\sum_j (v_j - \bar{v})^2}\ \sqrt{\sum_j (w_j - \bar{w})^2}} \qquad v_j = V(R y_j + T)$$

It is maximised over the six parameters by gradient ascent (Adam). The rotation is a rotation vector divided by the
model's radius of gyration, so that one unit moves the surface atoms by about 1 Å, as one unit of shift does. The step
falls on a cosine from $0.25\,d$ to $0.004\,d$. The refinement runs coarse to fine: at $d_s$, at the intermediate
$\sqrt{d_s d}$ when $d_s > 1.3\,d$, and at the map's resolution $d$.

**The noise and z.** A refined score means little alone: the same model refined at a wrong place also reaches a local
maximum. The job therefore refines 32 random starts (random rotations of the grid at their best translation) exactly as
it refines the candidates, drops those that ended on a copy or a symmetry mate, and draws more batches of 32 (at most
three in all) until at least 8 wrong placements remain; otherwise it falls back to the per-rotation grid scores and
says so. Their median $m$ and robust spread $\sigma = 1.4826\,\mathrm{MAD}$ (the median absolute deviation, scaled to
a standard deviation for normal data) are the noise. A placement's

$$z = \frac{s - s_{ref}}{\sigma}$$

with $s$ its score and $s_{ref}$ the score of the best placement that is not a copy (or $m$ when there is none).

**Same, overlapping, copies.** Two placements are *the same* when their C-alphas lie on each other: a mean
nearest-neighbour distance (both ways) below $t = \max(2\,\mathrm{Å}, 0.3\,d_s)$. A homo-oligomer with its chains
permuted is then one placement. Two placements *overlap* when more than 10 % of one's C-alphas lie within 3.5 Å of the
other's. The placements that overlap none before them, in score order, form a list $L = (s_1, s_2, \ldots)$. With
`copies` auto, the number of copies $k$ is the split of $L$ at which the last copy stands most clearly above what
follows it,

$$z_k = \frac{s_k - n_{k+1}}{\sigma}$$

where $n_{k+1} = s_{k+1}$ if that placement itself stands out of the noise ($s_{k+1} \geq m + 3\sigma$), else $m$. The
job takes the $k$ with the largest $z_k \geq 3$, among copies that score at least 0.6 of the best. The copies are chosen
first against the noise of the grid scores and then again against the refined wrong placements, at most four times
until the choice no longer changes: a "wrong" placement that is in fact a copy not yet found would widen $\sigma$.

**Confidence** is the gap between the best placement and the best one that is neither a copy nor a symmetry mate, in
units of $\sigma$: *unique* at 3 or more, *probable* at 1.5 or more, else *ambiguous*.

**The hand.** A single-particle reconstruction cannot tell a structure from its mirror image: the projections of the
mirrored structure, at mirrored angles, are the same images. A map can therefore come out of an ab initio
reconstruction with the wrong hand ([[InitialModel: an ab initio 3D map|initialmodel]]). An atomic model has a definite hand (L-amino acids, right-handed
α-helices), so it fits only one of the two. With `check_hand` the whole search runs a second time in the map mirrored
in $z$ about its centre voxel, and the better hand wins. The hands count as decided when their scores differ by at
least $3\sigma$ of the refined wrong placements (0.03 in cc when no such noise was measured).

## A worked example

How many rotations does the search try? A model whose outermost atom lies $r_{max}$ = 45 Å from its centroid,
searched at $d_s$ = 8 Å: $k = 1.2$, $\theta = 1.2 \times 8 / 45 = 0.213$ rad = 12.2°, and the grid has
$\lceil \pi / (0.213 - \sin 0.213) \rceil$ = 1,946 rotations. Each rotation is compared at every translation of a
grid of 2.67 Å pixels by five FFTs. In a map searched at 12 Å, $k = 1.2 \times (8/12)^2 = 0.53$ and the step becomes
8.2°, 6,560 rotations: the finer step costs about as much as it saves, because the translation grid at a 4 Å pixel has
$(12/8)^3 = 3.4$ times fewer voxels. A small model (radius 30 Å or less at 8 Å) reaches the 15° limit, 1,055 rotations;
the 6° limit is 16,424.

Measured on public maps, 42 runs from random poses with 1 Å of coordinate noise: chain A of beta-galactosidase
(PDB 6CVM) in EMD-7770 (D2, searched as C1) and chain A of INX-6 (PDB 6KFH) in EMD-9973 (C8), each whole and as a
trimmed poly-alanine model, with the map at its own resolution and low-passed to 8 and 12 Å, three seeds each (36
runs), and the beta-galactosidase TIM barrel alone (6 runs). The search placed 38 of 42 within the deposited model's
copies. 6CVM chain A found all 4 copies in all 18 of its runs (C-alpha RMSD 0.04, 0.33 and 0.6 Å at 1.9, 8 and 12 Å);
6KFH chain A found all 8 copies in 13 of 18 runs, and the poly-alanine model at 12 Å found 7 copies twice, 6 once and
1 twice. ChimeraX's fitmap from 100 random placements (correlation about the mean) placed 4 of the 42. The search fails
where a wrong place genuinely scores higher at the search resolution: the TIM barrel alone at 12 Å. With the point
group given, on the 36 runs of the whole chains and poly-alanine models, the search over every rotation and the
asymmetric-unit search each placed 35 of 36, the asymmetric-unit search in half the time (4.8 against 10.2 s for the
6CVM chain on one GPU). The copy counts differed only for the poly-alanine 6KFH model at 12 Å: with every rotation one
run found 1 of the 8 copies and the other placed one copy wrongly; with the asymmetric unit one run placed 4 copies
wrongly in the mirrored hand, and the other found the 8 right copies and a false ninth.

FitModel is experimental. On 19 public EMDB entries of seven kinds (single-particle maps at 2.58 - 3.64 Å released
May - August 2026, scored against their deposited models), the whole model was placed correctly in 35 of 38 runs (19
entries in both hands) and the hand was right in 38 of 38, but only 75 of 98 copies of the probe subunits were found,
and four jobs placed a copy wrongly without a warning. Check copy counts and every placement against the map.

## The algorithm

1. Read the model (`model`, `assembly`, `chains`, `drop_chains`) and the map: the map input (its class `cls`) or
   `map_path`, with its resolution, symmetry, helical rise and twist, and half maps.
2. For each hand (the map, and with `check_hand` its mirror image): the global search over the rotation grid and all
   translations inside the density's bounding box plus half the model's radius (inside `region` when one is given).
   The best `candidates` distinct peaks are refined at the search resolution, and 32 random starts with them.
3. Group the refined candidates into distinct placements. The best few of each hand (up to 6, within 90 % of the hand's
   best) are refined to the map's resolution; the best of all decides the hand.
4. In the winning hand, every distinct placement (search peaks, random starts and, with a point group, the best one's
   symmetry mates) gets its z against the noise.
5. Copies: the first `copies` non-overlapping placements, or auto as above. While copies are missing (or after auto found
   more than one) the copies found are taken out of the map (their surroundings set to the solvent level) and the search
   runs again, at most 6 rounds; new placements are scored in the whole map.
6. All copies are refined together at the map's resolution, each kept 3.5 Å from the others' C-alphas by a quadratic
   penalty. A copy that then overlaps another, or (auto) falls below 0.6 of the first copy's score, is dropped. With one
   copy, `per_chain` refines each chain as its own rigid body, and `refine_scale` a scale factor.
7. Optionally `morph` and `truncate` (below). Write fitted.cif and .pdb (the chains of the copies renamed A, B, ...),
   transform.json, solutions.json (every placement, for the page's preview), map_fitted_into.mrc (the map, or its mirror
   image), search.png and, with `validate`, the model report.

## In the code

The global search. Look for the three correlations by FFT, `num`, `s1` and `s2`, the variance under the envelope `vt`
with its floor, and the local maxima kept per rotation:

<details><summary><code>celeris.modelfit.global_search</code> · celeris/modelfit.py:247 · 137 lines</summary>

```python
def global_search(V: torch.Tensor, apix: float, model, res_a: float, step_deg: float = 0.0, region=None,
                  per_rot: int = 3, point_ops=None, log=print) -> dict:
    """Every rotation of the grid, every translation by FFT (local correlation in the model map's envelope).
    V: the map (n^3, background subtracted or not) on the device. Returns rotations (n_r, 3, 3), score (n_r,), T (n_r, 3:
    the model centroid's position, A about V's centre voxel), the search's pixel and step, seconds; per_rot > 1: also
    the best per_rot local maxima over translations of each rotation (score_all (n_r, per_rot), T_all (n_r, per_rot, 3):
    copies of a subunit at several sites, a site the best translation of a rotation missed). point_ops: the map's
    point-group rotations other than the identity (about the map's centre): only the rotations of one asymmetric unit
    are searched (asymmetric_unit); the other copies are their symmetry mates."""
    from .engine import gpu_free
    from .voltools import edge_value
    t0 = time.perf_counter()
    dev = V.device
    keep = _heavy(model)
    xyz = model.xyz[keep]
    c = xyz.mean(0)
    y = xyz - c
    rad = float(np.linalg.norm(y, axis=1).max())
    a0 = max(apix, res_a / 3.0)
    Vg, a = _resized(V - edge_value(V), apix, a0)
    Vg = lowpass(Vg, a, res_a)
    Ng = Vg.shape[0]
    M, m = _model_cube(model, model.xyz - c, a, res_a, 0.6 * res_a, dev)
    W = (M > 0.02 * M.max()).float()
    # the part of the map the model can lie in: the density's bounding box (+ the model's radius), on a grid that fits
    # the model map; the rest of a big box is solvent
    thr = float(Vg.mean() + 1.5 * Vg.std())
    occ = Vg > thr
    if region is not None:
        rg = _resized(region.float(), apix, a0)[0]
        occ = occ & (rg > 0.5)
    lo, hi = np.zeros(3, int), np.full(3, Ng - 1)
    if bool(occ.any()):
        idx = torch.nonzero(occ)
        lo, hi = idx.min(0).values.cpu().numpy(), idx.max(0).values.cpu().numpy()        # z, y, x
    margin = int(math.ceil(0.5 * rad / a)) + 2
    lo, hi = np.maximum(lo - margin, 0), np.minimum(hi + margin, Ng - 1)
    # the crop: no correlation may wrap around (the FFT's correlation is circular; a template at the crop's edge read the
    # density on the other side - up to 112 px the whole map was the crop, beyond it the density's box). The map content a
    # template centred in lo..hi sees, C0..C1 (within its half width h of them, inside the map: outside it, zeros - the
    # solvent level, the map's edge value taken off), starts the crop; N > hi + h - C0 and > C1 - lo + h on every axis
    # keeps an aliased position off that content. Then a 2-3-5-7-smooth size
    from .tm2d import smooth_sizes
    h = m // 2 + 1
    C0, C1 = np.maximum(lo - h, 0), np.minimum(hi + h, Ng - 1)
    N = smooth_sizes(max(int(np.max(np.maximum(hi + h - C0, C1 - lo + h))) + 1, m))[0]
    o = C0.astype(int)                                      # crop start (z, y, x) in the full grid
    Vc = torch.zeros((N, N, N), device=dev)
    src = [slice(max(0, o[k]), min(Ng, o[k] + N)) for k in range(3)]
    dst = [slice(s.start - o[k], s.stop - o[k]) for k, s in enumerate(src)]
    Vc[tuple(dst)] = Vg[tuple(src)]
    allowed = torch.zeros((N, N, N), dtype=torch.bool, device=dev)
    inner = [slice(max(0, lo[k] - o[k]), min(N, hi[k] - o[k] + 1)) for k in range(3)]
    allowed[tuple(inner)] = True
    if region is not None:
        rc = torch.zeros((N, N, N), device=dev)
        rc[tuple(dst)] = rg[tuple(src)]
        allowed &= rc > 0.5
    FT = torch.fft.rfftn(Vc)
    FT2 = torch.fft.rfftn(Vc * Vc)
    vin = Vc[Vc > thr]
    var_ref = float(vin.var()) if vin.numel() > 10 else float(Vc.var())
    W_sum = float(W.sum())
    floor = 0.05 * W_sum * var_ref
    # rotations
    # the step that moves the outermost atom by ~1.2 x the search resolution at 8 A; finer below 8 A (k (8 / res)^2:
    # weaker maps need it - INX-6 at 12 A: 1 of 3 starts missed every subunit at 15 deg, none at 8 deg), at about the
    # same cost (the grid shrinks as res^3 while the rotations grow as res^3)
    k = 1.2 * min(1.0, (SEARCH_RES_A / res_a) ** 2)
    step = step_deg or float(np.clip(math.degrees(k * res_a / max(rad, 1.0)), 6.0, 15.0))
    nr = rotations_for_step(step)
    Rs = rotation_grid(nr).float().to(dev)
    n_full = nr
    if point_ops:
        Rs = Rs[asymmetric_unit(Rs, point_ops)]
        nr = len(Rs)
    k = torch.fft.fftfreq(N, device=dev) * N
    kh = torch.arange(N // 2 + 1, device=dev, dtype=torch.float32)
    ramp = torch.exp(2j * math.pi * (m // 2) * (k[:, None, None] + k[None, :, None] + kh[None, None, :]) / N)
    P = _points(m, dev)
    per = int(max(1, min(256, (0.5 * gpu_free(dev) if gpu.is_gpu(dev) else 2e9) // (72 * N ** 3 + 40 * m ** 3))))
    per_rot = max(1, int(per_rot))
    pool = 2 * max(1, int(round(0.5 * res_a / a))) + 1          # local maxima at least ~ the resolution apart
    best = torch.empty(nr, per_rot, device=dev)
    arg = torch.empty(nr, per_rot, dtype=torch.long, device=dev)
    M5, W5 = M[None, None], W[None, None]
    neg = torch.tensor(-2.0, device=dev)

    def scores(i, B):                                       # rotations i..i+B-1: the best per_rot of each
        R = Rs[i:i + B]
        q = P[None] @ R                                     # (B, m^3, 3): R^T p, as rows
        g = ((q + m // 2 + 0.5) / m * 2 - 1).reshape(B, m, m, m, 3)
        Tm = F.grid_sample(M5.expand(B, 1, m, m, m), g, align_corners=False)[:, 0]
        Wm = F.grid_sample(W5.expand(B, 1, m, m, m), g, align_corners=False)[:, 0]
        del q, g
        sw = Wm.sum((1, 2, 3), keepdim=True).clamp_min(1e-6)
        mu = (Tm * Wm).sum((1, 2, 3), keepdim=True) / sw
        Tn = Wm * (Tm - mu)
        dm = torch.sqrt((Tn * (Tm - mu)).sum((1, 2, 3))).clamp_min(1e-12)
        del Tm
        Fm = torch.fft.rfftn(Tn, s=(N, N, N)) * ramp
        Fw = torch.fft.rfftn(Wm, s=(N, N, N)) * ramp
        del Tn, Wm
        num = torch.fft.irfftn(FT[None] * Fm.conj(), s=(N, N, N))
        del Fm
        s1 = torch.fft.irfftn(FT[None] * Fw.conj(), s=(N, N, N))
        s2 = torch.fft.irfftn(FT2[None] * Fw.conj(), s=(N, N, N))
        del Fw
        vt = (s2 - s1 * s1 / sw).clamp_min(floor)
        del s1, s2
        lcc = num / (dm[:, None, None, None] * torch.sqrt(vt))
        del num, vt
        lcc = torch.where(allowed[None], lcc, neg)
        if per_rot > 1:                                     # local maxima only
            mx = F.max_pool3d(lcc[:, None], pool, 1, pool // 2)[:, 0]
            lcc = torch.where(lcc >= mx, lcc, neg)
            del mx
        return lcc.reshape(B, -1).topk(per_rot, dim=1)

    def keep(i, B, bj):
        best[i:i + B], arg[i:i + B] = bj
    # a batch that runs out of memory anyway (other allocations on the card since it was sized): halved
    done = gpu.in_batches(scores, keep, nr, per)
    if done < per:
        log(f"[fit] global search: out of GPU memory with {per} rotations per batch, continued with {done}")
    arg = arg.cpu().numpy()
    tz, ty, tx = np.unravel_index(arg, (N, N, N))
    full = np.stack([tx, ty, tz], -1) + o[::-1][None, None]  # x, y, z index in the resized map
    T_all = (full - Ng // 2) * a
    sc = best.cpu().double().numpy()
    out = dict(R=Rs.cpu().double(), score=sc[:, 0], T=T_all[:, 0], score_all=sc, T_all=T_all, pixel_a=a, step_deg=step,
               rotations=nr, rotations_grid=n_full, grid=N, res_a=res_a, centroid=c,
               seconds=round(time.perf_counter() - t0, 2))
    log(f"[fit] global search: {nr:,} rotations ({step:.1f} deg"
        + (f"; one asymmetric unit of {n_full:,}" if point_ops else "") + f") x {N}^3 translations at {res_a:.1f} A "
        f"({a:.2f} A/px): best local correlation {best.max():.3f} ({out['seconds']} s)")
    return out
```

</details>

[celeris/modelfit.py lines 247-383 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelfit.py#L247-L383)

The rotation grid and its size for a step:

<details><summary><code>celeris.modelfit.rotation_grid</code> · celeris/modelfit.py:110 · 9 lines</summary>

```python
def rotation_grid(n: int) -> torch.Tensor:
    """n rotations spread evenly over SO(3): super-Fibonacci spirals (Alexa 2022), (n, 3, 3) float64."""
    s = torch.arange(n, dtype=torch.float64) + 0.5
    r = torch.sqrt(s / n)
    R = torch.sqrt(1.0 - s / n)
    a = 2 * math.pi * s / PHI_SF
    b = 2 * math.pi * s / PSI_SF
    q = torch.stack([r * torch.sin(a), r * torch.cos(a), R * torch.sin(b), R * torch.cos(b)], 1)
    return quat_to_matrix(q)
```

</details>

[celeris/modelfit.py lines 110-118 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelfit.py#L110-L118)

<details><summary><code>celeris.modelfit.rotations_for_step</code> · celeris/modelfit.py:121 · 5 lines</summary>

```python
def rotations_for_step(step_deg: float) -> int:
    """Grid size whose covering radius is about step_deg / 2 ... step_deg (the measured largest distance of a random
    rotation to the grid is ~0.75 step): pi / (t - sin t) rotations lie within t of one another on average."""
    t = math.radians(step_deg)
    return int(math.ceil(math.pi / (t - math.sin(t))))
```

</details>

[celeris/modelfit.py lines 121-125 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelfit.py#L121-L125)

The rotations of one asymmetric unit:

<details><summary><code>celeris.modelfit.asymmetric_unit</code> · celeris/modelfit.py:233 · 12 lines</summary>

```python
def asymmetric_unit(Rs: torch.Tensor, ops) -> torch.Tensor:
    """The rotations of a grid in one asymmetric unit of a point group acting on the left (a placement (R, T) and
    (S R, S T) are one placement in a map with that symmetry about its centre): those no S R of which lies nearer the
    identity (trace larger), the Voronoi cell of the identity in each orbit - 1 / |G| of the grid."""
    if not ops:
        return torch.ones(len(Rs), dtype=torch.bool, device=Rs.device)
    tr = Rs.diagonal(dim1=1, dim2=2).sum(-1)
    keep = torch.ones(len(Rs), dtype=torch.bool, device=Rs.device)
    for S in ops:
        St = torch.as_tensor(np.asarray(S), dtype=Rs.dtype, device=Rs.device)
        keep &= torch.einsum("ij,nji->n", St, Rs) <= tr + 1e-6
    return keep
```

</details>

[celeris/modelfit.py lines 233-244 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelfit.py#L233-L244)

One level of the local refinement: the envelope points and the correlation about the mean.

<details><summary><code>celeris.modelfit.Level</code> · celeris/modelfit.py:410 · 47 lines</summary>

```python
class Level:
    """One resolution of the local refinement: the map on its grid, the model map's envelope points (A about the
    model centroid) with their values. score(R, T) = correlation about the mean of the model map's values with the map
    sampled at R y + T (ChimeraX fitmap: envelope, correlation about the mean)."""

    def __init__(self, V: torch.Tensor, apix: float, model, y: np.ndarray, res_a: float, pixel_a: float = 0.0,
                 max_points: int = 1_500_000, cache: dict | None = None, seed: int = 0):
        from .voltools import edge_value
        dev = V.device
        a0 = pixel_a or max(apix, res_a / 3.0)
        key = (round(res_a, 3), round(a0, 4))
        if cache is not None and key in cache:
            self.V, self.a = cache[key]
        else:
            Vl, a = _resized(V - edge_value(V), apix, a0)
            self.V, self.a = lowpass(Vl, a, res_a), a
            if cache is not None:
                cache[key] = (self.V, self.a)
        self.N = self.V.shape[0]
        self.res = res_a
        M, m = _model_cube(model, y, self.a, res_a, 0.5 * res_a, dev)
        n_heavy = int(_heavy(model).sum())
        want = int(1.5 * 18.0 * n_heavy / self.a ** 3)
        flat = M.reshape(-1)
        want = max(64, min(want, int(flat.numel() * 0.9)))
        level = float(torch.topk(flat, want).values[-1])
        sel = torch.nonzero(flat >= level).squeeze(1)
        if len(sel) > max_points:
            gen = torch.Generator(device="cpu").manual_seed(seed)
            sel = sel[torch.randperm(len(sel), generator=gen)[:max_points].to(dev)]
        self.y = _points(m, dev)[sel] * self.a                 # A about the centroid
        self.w = flat[sel]
        self.wc = self.w - self.w.mean()
        self.wn = self.wc / self.wc.norm().clamp_min(1e-12)
        self.rg = float(torch.sqrt((self.y * self.y).sum(1).mean()))
        self.V5 = self.V[None, None]

    def sample(self, R: torch.Tensor, T: torch.Tensor, scale=None) -> torch.Tensor:
        y = self.y if scale is None else self.y[None] * scale[:, None, None]
        p = (y @ R.transpose(1, 2) if scale is not None else self.y[None] @ R.transpose(1, 2)) + T[:, None]
        g = ((p / self.a + self.N // 2 + 0.5) / self.N * 2 - 1).reshape(len(R), 1, 1, -1, 3)
        return F.grid_sample(self.V5.expand(len(R), 1, self.N, self.N, self.N), g, align_corners=False)[:, 0, 0, 0]

    def score(self, R: torch.Tensor, T: torch.Tensor, scale=None) -> torch.Tensor:
        v = self.sample(R, T, scale)
        vc = v - v.mean(1, keepdim=True)
        return (vc @ self.wn) / vc.norm(dim=1).clamp_min(1e-12)
```

</details>

[celeris/modelfit.py lines 410-456 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelfit.py#L410-L456)

Distinct placements, with chains permuted or symmetry mates merged:

<details><summary><code>celeris.modelfit.group_solutions</code> · celeris/modelfit.py:529 · 33 lines</summary>

```python
def group_solutions(cands: list, ca: np.ndarray, sym_ops, thr_a: float) -> list:
    """cands: dicts with R, T, cc, flipped (sorted best first) -> groups [dict(best=cand, members=[...], sym_copies=k)]:
    a candidate joins a group when its C-alphas lie on the group best's (directly: chains permuted, or after one of
    the map's symmetry operators about the centre: (S, t), p -> S p + t)."""
    ops = [(np.eye(3), np.zeros(3))] + [(np.asarray(S, np.float64), np.asarray(t, np.float64)) for S, t in (sym_ops or [])
                                        if not (np.allclose(S, np.eye(3)) and np.allclose(t, 0))]
    Ss = np.stack([o[0] for o in ops])
    ts = np.stack([o[1] for o in ops])
    groups = []
    for c in cands:
        pc = placed(ca, c["R"], c["T"])
        cen = pc.mean(0)
        moved_c = Ss @ cen + ts                       # where each operator puts the candidate's centroid
        hit = None
        for g in groups:
            if g["best"]["flipped"] != c["flipped"]:
                continue
            pb = g["xyz"]
            # the same atom set has the same centroid: only operators that bring the centroids together are tried
            near = np.flatnonzero(np.linalg.norm(moved_c - pb.mean(0), axis=1) < 2 * thr_a)
            for k in near:
                if chamfer(pc @ Ss[k].T + ts[k], pb) < thr_a:
                    hit = (g, int(k))
                    break
            if hit:
                break
        if hit:
            hit[0]["members"].append(c)
            if hit[1] > 0:
                hit[0]["sym_copies"] += 1
        else:
            groups.append(dict(best=c, members=[c], sym_copies=0, xyz=pc))
    return groups
```

</details>

[celeris/modelfit.py lines 529-561 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelfit.py#L529-L561)

## Settings

The map comes from the map input (any job with a map), or from `map_path`.

| Setting | Default | What it changes |
|---|---|---|
| `model` | (empty) | The atomic model: a PDB id (downloaded from the RCSB or PDBe) or a .pdb / .cif file. |
| `assembly` | (empty) | For a PDB id: a biological assembly (1, 2, ...) instead of the deposited model. |
| `chains` | (empty: all) | Fit only these chains. Fit the smallest part that is rigid. |
| `drop_chains` | (empty) | Leave these chains out (partners the map does not hold). auto: dock the whole model, measure each placed chain against the map (correlation, atom inclusion, Q-score), then dock again without the chains that are absent in every copy. The per-chain numbers are reported either way. |
| `cls` | 0 | For a map input with classes: the class (1-based); 0: the class with most particles. |
| `map_path` | (empty) | An .mrc file instead of the map input. |
| `resolution_a` | 0 | The map's resolution $d$ for the final refinement and the report. 0: the map job's, else 4 Å. |
| `search` | global | global: every orientation and position. local: the model is already about in place in the map's frame; refine only. |
| `copies` | auto | auto (every distinct placement far above the noise that overlaps none taken), or a number. One chain of an octamer: 8; the whole complex: 1. |
| `from_fit` / `solutions` | 0 / (empty) | Place these solutions (numbers in its list) of an earlier Fit model job instead of searching: the page's *Fit ticked*. |
| `search_res_a` | 0 | The search resolution $d_s$. 0: 8 Å, or the map's resolution when that is coarser. The search never runs finer than the map's resolution; a search much coarser than the map loses small domains and subunits. |
| `angular_step_deg` | 0 | The rotation step. 0: from the model's size, 6 - 15° (above). |
| `check_hand` | on | Search the mirrored map too: says which hand the map has. |
| `sym` | auto | The map's point group (auto: the map job's, with a helical map's screw), so that symmetry mates count as one placement and only one asymmetric unit of rotations is searched. |
| `region` | (empty) | A mask (a Create mask job or an .mrc file): place the model inside it only, for one subunit of a large map. |
| `per_chain` | off | After the whole model, each chain refined as its own rigid body (one copy only). |
| `refine_scale` | off | Also refine a scale factor of the model: a map pixel size off by a few percent is reported. |
| `candidates` | 0 | Search peaks refined per hand. 0: 16 for one copy, more for several. More helps a small subunit in a big map. |
| `validate` / `q_scores` | on / on | The full model report of the fitted model ([ModelValidate: how well an atomic model explains a map](modelvalidate)), with Q-scores. |
| `morph` | off | Change the model's shape after docking, with [RefineModel: real-space refinement of an atomic model](refinemodel)'s morph: rigid bodies (structural domains, then chains) with a translation search, then a smooth shift field (after Terwilliger et al. 2012), at the morph resolution. refine: the morph followed by RefineModel's full refinement; morph: the morph with the geometry relaxed; off: rigid only. fitted.cif is then the result, fitted_rigid.cif the docked model. |
| `morph_resolution_a` | 0 | The morph's resolution. 0: the larger of 8 Å and $2d$. |
| `morph_domains` | auto | The morph's rigid bodies: auto (structural domains across chains, then each chain and the domains of large chains), chains, domains, none (the shift field only). |
| `morph_half` | auto | The map the morph fits. auto: half map 1 when the map job has half maps, so that half map 2 measures overfitting (CC_mask, Q and the masked FSC on the work and the free half); 1 or 2: that half; full: the full map, not cross-validated. The rigid docking always uses the full map. |
| `morph_final_full` | on | After the cross-validated morph, morph (and refine) the docked model again against the full map and write that model. A half map carries half the signal, so the half fit alone is less accurate; the work and free numbers remain those of the half fit (written as fitted_halfN.cif), a test of the procedure rather than of the written model. |
| `truncate` | off | After the fit and morph: cb removes side chains past CB, ca leaves a CA trace (fitted_untruncated.cif keeps the whole model). |
| `truncate_res_a` | 0 | Truncate only residues whose local resolution (the map job's local-resolution map) is coarser than this. 0: every residue. |

## Reading the results

- **cc** is the correlation about the mean at the map's resolution. Below 0.4 the job warns: wrong model, wrong
  resolution or wrong pixel size; after a morph that brought the model's CC_mask to 0.5 or more, the warning says
  instead that the model's conformation differs from the map's.
- **The hand.** When the model fits the mirrored map better, the job says so and places the model in the mirrored map
  (map_fitted_into.mrc). Flip the map's hand ([[VolumeTools: operations on a map|volumetools]]) before going on. When the hands differ by less than
  $3\sigma$ (summary `hand_z`), the hand is not decided at this resolution.
- **The search figure.** search.png is the histogram of the per-rotation search scores of both hands; the vertical
  lines are the best placements after refinement at the search resolution (refinement moves them to the right of the
  grid's own scores).
- **Confidence.** *ambiguous* means a different placement scores nearly as well: restrict the search (`region`,
  `chains`) or look at the solutions in the 3D preview. If one copy was asked for but several non-overlapping
  placements score as well, the job suggests `copies` auto.
- **Copies** lists each copy's cc, z and its overlap with the others after the joint refinement, which should be about
  0. transform.json holds each copy's matrix (with `refine_scale` the scale is in it) and `from_chains`, the input chain
  each renamed chain came from.
- **Work and free after a morph.** A morph against half map 1 that raises CC_mask on half 1 and lowers it on half 2 has
  fitted half 1's noise, and the job warns. As a calibration: 6CVM chain A with one domain turned 10° and 0.5 Å of
  noise (3.23 Å C-alpha RMSD from the deposited chain), morphed and refined into the EMD-7770 half maps at 1.9 Å, came
  to 0.195 Å against the full map and 0.201 Å against half map 1 alone; CC_mask on the free half was 0.828 and 0.826.

## Pitfalls

- **A rigid fit of a flexible model.** A model in another conformation fits only as well as its rigid parts allow. Fit
  the domains separately (`chains`, `per_chain`) or switch `morph` on.
- **Partners the map does not hold.** A model with extra chains (an antibody, a partner of another state) pulls the
  placement toward density that is not its own; use `drop_chains` (or auto).
- **A shifted symmetry axis.** The asymmetric-unit search assumes the point group about the box centre. A map that was
  shifted or cropped after a symmetric refinement does not hold it; the job then searches every rotation and warns.
- **A wrong pixel size** lowers cc and can move small parts; `refine_scale` reports the scale that fits.
- **The search resolution.** A search much coarser than the map loses small domains and subunits (at 14 Å, the 8 Å maps of
  INX-6 and beta-galactosidase lost a subunit and a domain that an 8 Å search placed). The default is the larger of 8 Å and the map's resolution; set
  `search_res_a` coarser only for a large, featureless model.

## References

1. Roseman AM (2000) Docking structures of domains into maps from cryo-electron microscopy using local correlation. *Acta Crystallographica Section D* 56:1332-1340. [doi:10.1107/S0907444900010908](https://doi.org/10.1107/S0907444900010908)
2. Alexa M (2022) Super-Fibonacci Spirals: Fast, Low-Discrepancy Sampling of SO(3). *2022 IEEE/CVF Conference on Computer Vision and Pattern Recognition (CVPR)*, 8281-8290. [doi:10.1109/CVPR52688.2022.00811](https://doi.org/10.1109/CVPR52688.2022.00811)
3. Goddard TD, Huang CC, Meng EC, Pettersen EF, Couch GS, Morris JH, Ferrin TE (2018) UCSF ChimeraX: Meeting modern challenges in visualization and analysis. *Protein Science* 27:14-25. [doi:10.1002/pro.3235](https://doi.org/10.1002/pro.3235)
4. Peng LM, Ren G, Dudarev SL, Whelan MJ (1996) Robust Parameterization of Elastic and Absorptive Electron Atomic Scattering Factors. *Acta Crystallographica Section A* 52:257-276. [doi:10.1107/S0108767395014371](https://doi.org/10.1107/S0108767395014371)
5. Terwilliger TC, Read RJ, Adams PD, Brunger AT, Afonine PV, Grosse-Kunstleve RW, Hung LW (2012) Improved crystallographic models through iterated local density-guided model deformation and reciprocal-space refinement. *Acta Crystallographica Section D* 68:861-870. [doi:10.1107/S0907444912015636](https://doi.org/10.1107/S0907444912015636)
