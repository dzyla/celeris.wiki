# Subtomogram 3D classification

## In plain words

Copies of a protein found in a cell are not all the same. Some are in a different shape, some lack a partner, and some
are not the protein at all. Averaged together, they blur the map.

This step sorts them into a few groups and makes a map of each. Every copy is compared with the map of every group and
goes to the ones it resembles; then the maps are made again, and so on. The direction of each copy is already known
and is not searched again, which makes the sorting fast. Groups can also form from noise alone, so the program sorts
two halves of the data separately and checks whether both find the same differences.

## The problem

*Subtomogram 3D classification* (TomoClass3D) sorts refined subtomograms into several 3D classes at the poses a
subtomogram refinement ([[Subtomogram reconstruction and refinement on tilt stacks|tomorefine]]) gave them. It is RELION's 3D classification without alignment (Scheres 2012b) applied to
pseudo-subtomograms: each particle is its stack of 2D tilt images (Zivanov et al. 2022), and every tilt image of a
particle is scored together. The single-particle counterpart is [[Class3D and HeteroRefine: sorting particles into 3D classes|class3d]]. The job is marked experimental in the
dashboard.

A refinement averages every particle into one map. Some particles are not the structure: a lattice edge, a
membrane patch without the protein, a neighbour that took the pick, or a second conformation. They blur the map and
cost resolution. Their poses are usually right where the particle is right, so the question is only which map each
particle's images look like, given its pose. A classification at fixed poses answers that at a fraction of the cost
of a search, because the projections of each class are needed once per image, not once per candidate pose.

## The idea in simple terms

Imagine sorting photographs of cars, all taken from known angles, into a few piles by model. For each pile there is a
current average car; each photograph is compared with every pile's average seen from the photograph's own angle, and
goes, in proportion to how well it fits, to the piles it resembles. Then the averages are rebuilt from their piles and
the sorting is repeated. Because the angles are known, only the comparison is needed, not a search over angles. The
picture leaves out a danger: with noisy data, a random first sorting can hold itself in place. The job therefore sorts
the two half sets separately and checks that they agree on what makes the piles different.

## The model

The particles keep their poses: for image $t$ of particle $p$ the composite orientation $C_{pt} = A_t M_s M_p$ and
the model shift (the phase factor $e_{pt}$), as in [[Subtomogram reconstruction and refinement on tilt stacks|tomorefine]]. The images are premultiplied, $x = w^2 P + w n$, with
$w$ the CTF times the dose weight at the particle's depth. Under class $k$ (map $V_k$, projection $P_k = $ the slice
of $V_k$ at $C_{pt}$) the score of particle $p$ is

$$\ell_{pk} = \sum_t \sum_{\mathbf{k}} \frac{\mathrm{Re}(\bar{x}\, e\, P_k) - w^2 |P_k|^2 / 2}{\sigma^2(|\mathbf{k}|)}$$

over the frequencies of the band (to the resolution compared, `res_a`), the same score [[Subtomogram reconstruction and refinement on tilt stacks|tomorefine]] maximises,
half the Gaussian log-likelihood. The class posteriors are

$$\gamma_{pk} = \frac{\pi_k \exp(\beta\, \ell_{pk})}{\sum_j \pi_j \exp(\beta\, \ell_{pj})}$$

with $\pi_k$ the class's share and $\beta$ = 1: since $\ell$ is half the log-likelihood, these posteriors are tempered,
at a temperature of 2 against the full likelihood, as in the other 3D jobs. Each class map is the posterior-weighted
reconstruction from all particles,

$$V_k = \frac{\sum_p \gamma_{pk} \sum_t x_{pt}}{\sum_p \gamma_{pk} \sum_t w_{pt}^2}$$

(inserted at $C_{pt}$, shifted back, regularised), low-passed to `res_a`, symmetrised with the user's point group,
and multiplied by the comparison mask. The noise power $\sigma^2$ per shell is the residual at each particle's most
likely class.

## A worked example

The scale of $\ell$ explains why the posteriors are sharp. Suppose two classes differ by a domain whose projection carries
a signal-to-noise ratio of 0.01 per Fourier component in each tilt image, over 2,000 components in the band and 35 tilts:
the difference of the scores between the right and the wrong class is about half of
$0.01 \cdot 2000 \cdot 35 / 2$ = 350, so $\gamma$ of the wrong class is $e^{-175}$. Each particle sits firmly in one
class, and the classes cannot correct a poor random start on their own; the half-set check does the testing.

On a [[Place molecules: molecules at their poses in their tomograms|placemolecules]] check of EMPIAR-10164 TS_01 (the RELION 5 tutorial data, HIV-1 capsid), a two-class
classification of 5,051 refined particles gave one class of 3,749 particles whose placed copies agreed with the
tomogram ($z$ = 3.3 against random rotations) and one of 1,302 that did not ($z$ = 0.4): particles on the capsid lattice
and the rest.

## The algorithm

1. Load the particles at their poses (and local per-image shifts) from the refinement; working box with Nyquist a
   little beyond `res_a`.
2. Put every particle in a random class (`seed`).
3. Iterate: reconstruct the $K$ maps from the posteriors, compute every particle's $\ell_{pk}$, the new posteriors and
   $\sigma^2$. A class that falls below max(20, 0.5 %) of the particles is refilled with a random half of the largest.
   Stop when fewer than 0.2 % of the particles change class, or after `n_iter`.
4. Each class's half maps from the particles whose most likely class it is, at the full box, and their corrected FSC
   in the mask.
5. `check_halves`: each half set is classified alone, from its own random start, and each half's class maps minus its
   mean are correlated with the other half's (classes matched by the Hungarian assignment). Classes are kept in one
   map of both halves while they are made, so their FSC does not test them: with sharp posteriors any first partition
   freezes, because each particle sits in the class reference it is compared with. A split of one population by noise
   gives classes that differ, with posteriors near 1, but the differences of the two halves' classes do not
   correlate. On simulated tilt series (121 particles, two states, one with an extra domain): r = 0.87 for both
   classes; one state split in two: r = 0.00, and the job warns.

By default the poses stay fixed, because the classes are meant to separate states at the refinement's alignment.
With `local_step_deg` above 0, each particle's pose is also searched under every class from the third iteration on (the
first references of a random start are mixtures of the states): TomoRefine3D's local grid of in-plane and out-of-plane
turns of that step about the class's current pose, times 3 × 3 × 3 origins, origins within `local_offset_a` of the
refinement's. The class's score $\ell_{pk}$ is that of its best candidate, each class keeps its own pose of each
particle, and the class maps are reconstructed at those poses; the poses written are those of each particle's most
likely class. Each half set's particles are searched against class maps made from that half set's particles alone: the
poses go into the classes' half maps and their FSC, and references pooled from both halves would let one half's noise
steer the other's alignment. The class scores at fixed poses use the maps of both halves. With `n_iter` at or below 2
the search would never start, and such a job is refused. On simulated tilt series (121 particles, two states, poses off by 4° and 4 Å, CPU) the classes were
recovered as at fixed poses (all particles right), the median angle error fell from 4.0° to 1.6° and the position
error from 4.0 to 2.1 Å, each half set searched against its own class maps.

## In the code

<details><summary><code>celeris.tomo_class3d.classify</code> · celeris/tomo_class3d.py:140 · 193 lines</summary>

```python
def classify(S, n_classes: int, n_iter: int, res_a: float, sym: str = "C1", diameter_a: float = 0.0,
             mask: torch.Tensor | None = None, seed: int = 0, dev=None, log=print, half: int | None = None,
             local_step_deg: float = 0.0, local_offset_a: float = 0.0) -> dict:
    """EM over n_classes maps at the particles' fixed poses (module docstring). mask: (c, c, c) at the stacks' box
    (None: the sphere). half 0 / 1: that half set's particles alone. local_step_deg > 0: from iteration LOCAL_FROM
    on, each particle's pose under each class searched on TomoRefine3D's local grid about that class's current pose
    (in-plane and out-of-plane turns of the step x 3 x 3 x 3 origins of apix x max(0.5, step / 3), origins within
    local_offset_a of the input's - 0: two origin steps), the class's score its best candidate; S is not changed.
    Returns dict(post (n, K), cls (n,), maps (the last references, K x (b, b, b) real, in the mask), mask (b^3), b,
    history; with the local search Mp (n, 3, 3), off (n, 3): every particle of S at its class's pose (the other half
    set's, half given, as S has them), moved (n,) deg / shift (n,) Å of those from S's)."""
    from .progress import Steps
    dev = dev or gpu.default()
    K = int(n_classes)
    b = S.box_for(0.8 * res_a)                                  # Nyquist a little finer than the band
    box_a = S.box_a
    apix = box_a / b
    diam = diameter_a or 0.8 * box_a
    ops = ab.symmetry_ops(sym).to(dev)
    sphere = tf.sphere_for(S, b, diam, dev)
    if mask is not None:
        from .jobs import map_to_box
        cm = torch.as_tensor(map_to_box(mask.cpu().numpy(), S.box_a / mask.shape[-1], b, apix)).to(dev).float()
        cmask = cm.clamp(0, 1) if float(cm.max()) > 0.5 else sphere
    else:
        cmask = sphere
    fy, fx = freqs(b, dev)
    kr = torch.sqrt(fy[:, None] ** 2 + fx[None, :] ** 2)
    k_al = min(b / 2 - 1, box_a / res_a)
    band = (kr >= 1) & (kr <= k_al)
    bix = torch.nonzero(band.reshape(-1)).squeeze(1)
    fxb = fx[None, :].expand(b, b // 2 + 1)[band]
    fyb = fy[:, None].expand(b, b // 2 + 1)[band]
    shb = torch.round(kr[band]).long()
    hw = ab.half_plane_weight(fx, band)
    ph = TWO_PI / box_a
    sigma2 = tf._noise_start(S, b, dev)
    q0, q1 = (0, S.n) if half is None else S.half_range(half)
    n = q1 - q0
    rng = np.random.default_rng(seed)
    g = torch.zeros((n, K))
    g[torch.arange(n), torch.as_tensor(rng.integers(K, size=n))] = 1.0
    kmax = min(b / 2 - 1, box_a / res_a + 4)
    sym_after = len(ops) > 1
    beta = ab.posterior_scale()
    F = len(fxb)
    # per image: the band's products (K projections + 4 more) and the full-box load before the crop (float16 copy,
    # float32 image, its rfft2) and the cropped spectrum + weights at the working box - the full-box part was missing:
    # at 2 x the refinement's resolution (b ~ c / 3) it is ~4x the band's, and a K 4 run on 12,703 bin-1 particles
    # (box 256) asked for 2.8 GB over a 7 GB share of the card (EMPIAR-11983)
    per_img = F * 8 * (K + 4) + S.c * S.c * 6 + S.c * (S.c // 2 + 1) * 8 + b * (b // 2 + 1) * 16
    history = []
    cls_prev = g.argmax(1)
    t0 = time.time()
    n_iter = max(1, int(n_iter))                # at least one E-step: the classes returned are always scored ones
    local = local_step_deg > 0
    poses = None
    if local:                                   # per class a pose of every particle, from the input's
        Rc = ((ab.rotz(torch.arange(-1, 2, dtype=torch.float32) * local_step_deg)[:, None]
               @ ab.local_rotations(local_step_deg, 1)[None]).reshape(-1, 3, 3)).to(dev)     # (J, 3, 3)
        J = len(Rc)
        ds = apix * max(0.5, local_step_deg / 3)
        g1 = torch.tensor([-1.0, 0.0, 1.0], device=dev) * ds
        sg = torch.stack(torch.meshgrid(g1, g1, g1, indexing="ij"), -1).reshape(-1, 3)
        Sn = len(sg)
        lim = local_offset_a if local_offset_a > 0 else 2 * ds
        off_in = S.off.clone()
        poses = [(S.Mp.clone(), S.off.clone()) for _ in range(K)]
        per_img = max(per_img, F * 8 * (3 * J + 3 * Sn + 4) + S.c * S.c * 6 + S.c * (S.c // 2 + 1) * 8)
        log(f"[tomo class3d] local search from iteration {LOCAL_FROM + 1}: {J} rotations of {local_step_deg:g}° x "
            f"{Sn} origins {ds:.2f} Å apart, origins within {lim:.1f} Å of the input's")
    log(f"[tomo class3d] {n:,} particles, {K} classes at fixed poses, compared to {res_a:.1f} Å (box {b} at "
        f"{apix:.2f} Å), random start (seed {seed})")
    for it in range(n_iter):
        # ---- M-step: the class maps from the posteriors (both half sets), references in the mask
        def class_refs(a0, a1):
            vs = [ab.Volume(b, dev, pad=2, grid_correct=True, spectrum=False) for _ in range(K)]
            _insert_classes(S, vs, g[a0 - q0:a1 - q0], b, kmax, dev, p0=a0, p1=a1, poses=poses)
            for v in vs:
                if sym_after:
                    v.symmetrize(ops)
                ab._regularise_solve(v, 0.02)
                v.free_acc()
                ab.lowpass(v, res_a, box_a)
                ab._real_space_constraints(v, cmask, positive=False, center=False)
            return vs
        refs = class_refs(q0, q1)
        vols = refs
        searching = local and it >= LOCAL_FROM
        # the local search moves poses that go into the class half maps: each half set's particles are searched
        # against references of that half set's particles alone (gold standard); the classes' scores at fixed
        # poses keep the references of both
        segs = [(q0, q1, None)]
        if searching:
            segs = [(max(q0, a0), min(q1, a1), h) for h, (a0, a1) in ((h, S.half_range(h)) for h in (0, 1))
                    if min(q1, a1) > max(q0, a0)]
            own = {h: (refs if (a0, a1) == (q0, q1) else class_refs(a0, a1)) for a0, a1, h in segs}
        pi = g.mean(0).clamp_min(1e-6)
        # ---- E-step: each particle's log-likelihood under each class at its fixed pose
        ll = torch.zeros((n, K))
        rp = torch.zeros(len(sigma2), device=dev)
        rc = torch.zeros(len(sigma2), device=dev)
        isig = (1.0 / sigma2[shb.clamp(max=len(sigma2) - 1)]) * hw
        free = gpu_free(dev) if gpu.is_gpu(dev) else 4e9
        bt = max(1, int(min(20000, 0.3 * free / per_img) / max(1.0, S.m / max(n, 1))))
        steps = Steps(n, f"classification {it + 1}/{n_iter}", log=log, tag="[tomo class3d]", what="particle")
        done = 0
        for p0, p1, h_ in ((p0, min(s1, p0 + bt), h_) for s0, s1, h_ in segs for p0 in range(s0, s1, bt)):
            refs_s = own[h_] if searching else refs
            i0, i1 = int(S.start[p0]), int(S.start[p1])
            lp = (S.pid[i0:i1] - p0).to(dev)
            x = S.spectra(i0, i1, dev, b).flatten(1)[:, bix]
            w = S.weights(i0, i1, dev, b).flatten(1)[:, bix]
            w2i = w * w * isig
            llb = torch.zeros((p1 - p0, K), device=dev)
            if searching:
                mdls = []
                for k in range(K):
                    ll_k, Mb, ob, mdl_k = _local_best(S, refs_s[k], poses[k], p0, p1, i0, i1, lp, x, w, w2i, isig, Rc,
                                                      sg, off_in, lim, band, fxb, fyb, ph, dev)
                    llb[:, k] = ll_k
                    poses[k][0][p0:p1], poses[k][1][p0:p1] = Mb.cpu(), ob.cpu()
                    mdls.append(mdl_k)
                best = llb.argmax(1)
                mdl = torch.stack(mdls, 1)[torch.arange(i1 - i0, device=dev), best[lp]] * (w * w)
                del mdls
            else:
                Mp_0, off_0 = (None, None) if poses is None else poses[0]
                C = S.composite(i0, i1, dev, Mp=Mp_0)
                t = S.shifts(i0, i1, dev, off=off_0)
                e = torch.exp(-1j * ph * (fxb[None] * t[:, 0, None] + fyb[None] * t[:, 1, None]))
                xe = (x.conj() * e) * isig
                P = [r.project(C, band) for r in refs]                       # K x (m, F)
                for k in range(K):
                    s_k = (xe * P[k]).real.sum(1) - 0.5 * (torch.view_as_real(P[k]).pow(2).sum(-1) * w2i).sum(1)
                    llb[:, k].index_add_(0, lp, s_k)
                best = llb.argmax(1)
                mdl = torch.stack(P, 1)[torch.arange(i1 - i0, device=dev), best[lp]] * (w * w) * e
                del C, e, xe, P
            r2 = (x - mdl).abs() ** 2
            rp.index_add_(0, shb, r2.sum(0))
            rc.index_add_(0, shb, (w * w).sum(0))
            ll[p0 - q0:p1 - q0] = llb.cpu()
            del x, w, w2i, mdl, r2, llb
            done += p1 - p0
            steps(done)
        sigma2 = torch.where(rc > 0, rp / rc.clamp_min(1e-30), sigma2)
        g = torch.softmax(beta * ll + torch.log(pi)[None], dim=1)
        cls = g.argmax(1)
        sizes = torch.bincount(cls, minlength=K)
        changed = float((cls != cls_prev).float().mean())
        mp = float(g.max(1).values.median())
        history.append(dict(it=it + 1, pops=[int(v) for v in sizes], changed=round(changed, 4),   # (classstats.js)
                            max_posterior=round(mp, 4), seconds=round(since(t0), 1)))
        log(f"[tomo class3d] it {it + 1}/{n_iter}: classes {' / '.join(f'{int(v):,}' for v in sizes)}, "
            f"{changed:.1%} changed class, median largest posterior {mp:.3f} ({since(t0):.0f} s)")
        last = it + 1 == n_iter or (it >= 4 and changed < 0.002)
        if last:                                   # the scored posteriors are returned: no refill after them
            maps = [r.real() for r in refs]
            del refs, vols
            own = None
            if it + 1 < n_iter:
                log(f"[tomo class3d] fewer than 0.2 % changed class: stopped after {it + 1} iterations")
            break
        del refs, vols
        own = None
        small = max(20, int(0.005 * n))
        for k in range(K):                         # an empty class: refilled from a random half of the largest, then
            if int((g[:, k] > 0.5).sum()) < small:   # scored by the next iteration
                big = int(torch.argmax(sizes))
                idx = torch.nonzero(cls == big).squeeze(1).numpy()
                take = rng.choice(idx, len(idx) // 2, replace=False) if len(idx) > 1 else idx
                g[take] = 0.0
                g[take, k] = 1.0
                log(f"[tomo class3d] it {it + 1}: class {k + 1} had {int(sizes[k])} particles: refilled from class "
                    f"{big + 1} ({len(take):,})")
                cls = g.argmax(1)
                sizes = torch.bincount(cls, minlength=K)
        cls_prev = cls
    out = dict(post=g, cls=g.argmax(1).numpy(), b=b, history=history, maps=maps, mask=cmask)
    if local:                                  # every particle at its class's pose (outside the half: S's own)
        cl = torch.as_tensor(out["cls"])
        Mp, off = S.Mp.clone(), S.off.clone()
        idx = torch.arange(q0, q1)
        for k in range(K):
            sel = idx[cl == k]
            Mp[sel], off[sel] = poses[k][0][sel], poses[k][1][sel]
        Q_ = S.Mp.transpose(1, 2) @ Mp
        out.update(Mp=Mp, off=off, moved_deg=torch.rad2deg(torch.arccos(
            ((Q_.diagonal(dim1=-2, dim2=-1).sum(-1) - 1) / 2).clamp(-1, 1))), moved_a=(off - S.off).norm(dim=1))
        log(f"[tomo class3d] local search: poses moved median {float(out['moved_deg'][q0:q1].median()):.2f}° "
            f"(90 %: {float(out['moved_deg'][q0:q1].quantile(0.9)):.2f}°), origins {float(out['moved_a'][q0:q1].median()):.2f} Å")
    return out
```

</details>

[celeris/tomo_class3d.py lines 140-332 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_class3d.py#L140-L332)

<details><summary><code>celeris.tomo_class3d.half_reproducibility</code> · celeris/tomo_class3d.py:387 · 57 lines</summary>

```python
def half_reproducibility(S, n_classes: int, n_iter: int, res_a: float, sym: str, diameter_a: float, mask, seed: int,
                         dev, log=print, full_cls=None, **local) -> dict:
    """Do the classes come back from independent particles? Each half set classified alone (no particle of one half
    in the other's references); each half's class maps minus that half's weighted mean correlated with the other
    half's in the mask, classes matched by Hungarian assignment (class3d.half_reproducibility for tilt stacks). A split
    of one population by noise freezes into equal classes with sharp posteriors (each particle sits in the reference
    it is compared with): only this check tells it from real states. Returns dict(pairs [{r, share_half1,
    share_half2, cls}], reproduced). full_cls (S.n,): the classification of all particles (0-based, S's order); each
    half's classes are then tied to its classes by their particles (tie_classes: Hungarian on the half's contingency
    table, majority overlap both ways), and a pair whose two half classes both go to the same class carries its
    number (cls, 1-based; None when they go to different classes, either has no tie, or full_cls is not given)."""
    from scipy.optimize import linear_sum_assignment
    quiet = lambda *a: None                                         # noqa: E731
    runs = []
    for h in (0, 1):
        r = classify(S, n_classes, n_iter, res_a, sym, diameter_a, mask, seed + 1000 + h, dev, log=quiet, half=h,
                     **local)
        cnt = np.bincount(r["cls"], minlength=n_classes).astype(float)
        live = [k for k in range(n_classes) if cnt[k] >= max(10, 0.005 * len(r["cls"]))]
        runs.append((r, cnt / max(cnt.sum(), 1), live))
        log(f"[tomo class3d] half set {h + 1} on its own: " + " / ".join(f"{int(c):,}" for c in cnt) +
            f" particles in {len(r['history'])} iterations")
    diffs = []
    for r, w, live in runs:
        ms = {k: r["maps"][k] * r["mask"] for k in live}
        mean = sum(float(w[k]) * ms[k] for k in live) / max(sum(float(w[k]) for k in live), 1e-12)
        diffs.append({k: (ms[k] - mean).flatten() for k in live})
    (_, w0, l0), (_, w1, l1) = runs
    out = dict(pairs=[], reproduced=0)
    if len(l0) < 2 or len(l1) < 2:
        return out
    Cm = np.zeros((len(l0), len(l1)))
    for i, k in enumerate(l0):
        for j, l in enumerate(l1):
            a, b = diffs[0][k], diffs[1][l]
            Cm[i, j] = float((a * b).sum() / ((a * a).sum().sqrt() * (b * b).sum().sqrt()).clamp_min(1e-30))
    ii, jj = linear_sum_assignment(-Cm)
    to_full = [None, None]                         # each half's class -> the full classification's class
    if full_cls is not None:
        fc = np.asarray(full_cls, np.int64)
        for h, (r, _, _) in enumerate(runs):
            q0, q1 = S.half_range(h)
            to_full[h] = tie_classes(r["cls"], fc[q0:q1], n_classes)
    def full_of(i, j):
        if to_full[0] is None:
            return None
        k0, k1 = to_full[0].get(l0[i]), to_full[1].get(l1[j])
        return k0 + 1 if k0 is not None and k0 == k1 else None
    pairs = sorted((dict(r=round(float(Cm[i, j]), 3), share_half1=round(float(w0[l0[i]]), 4),
                         share_half2=round(float(w1[l1[j]]), 4), cls=full_of(i, j)) for i, j in zip(ii, jj)),
                   key=lambda d: -(d["share_half1"] + d["share_half2"]))
    out.update(pairs=pairs, reproduced=sum(d["r"] >= REPRO_MIN for d in pairs))
    log("[tomo class3d] class differences between the half sets' own classifications: " + ", ".join(
        (f"class {d['cls']} " if d["cls"] else "") +
        f"r {d['r']:.2f} ({d['share_half1'] * 100:.0f} / {d['share_half2'] * 100:.0f} %)" for d in pairs) +
        f" - {out['reproduced']} of {len(pairs)} reproduced (r >= {REPRO_MIN:g})")
    return out
```

</details>

[celeris/tomo_class3d.py lines 387-443 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_class3d.py#L387-L443)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `n_classes` | 3 | Number of classes. |
| `n_iter` | 25 | Most iterations at the fixed poses. |
| `res_a` | 0 | Finest resolution compared (Å; 0: twice the refinement's, at least 3 pixels). Classes differ at low resolution; noise beyond it only blurs them. |
| `sym` | C1 | Point group imposed on every class (the user's choice; [Symmetry and the asymmetric unit](symmetry)). |
| `diameter_a` | 0 | Particle diameter for the soft sphere (Å; 0: 0.8 × the box). |
| `mask` | auto | Where the classes are compared: auto (the refinement's mask, else the sphere), none (the sphere), or a mask job or file (a focus mask compares one part). |
| `seed` | 0 | The random start. |
| `check_halves` | on | The half-set check (twice the time). |
| `local_step_deg` | 0 | Above 0: a local pose search under every class from the third iteration on, with this angular step (°); 0: fixed poses. |
| `local_offset_a` | 0 | With the local search: origins at most this far from the refinement's (Å; 0: two origin steps). |
| `scratch` | auto | Copy the stacks to the scratch disk when they are on another file system. |
| `gpus` | auto | The GPU the queue runs it on. |

A later Subtomogram refinement or Reconstruct subtomograms takes some classes with its `classes` setting (1-based class
numbers), or a class chosen on the classification's page.

## Reading the results

The class table gives each class's particles, share, the median of its largest posteriors and its resolution; the
figure classes.png shows three projections of every class map. The summary's `reproducibility` lists the half-set
check, each pair tied to the class it stands for (`cls`; the class table's `reproducibility_r`, shown as Halves r):
a class whose difference does not come back (r below 0.3), or with no pair tied to it, is not evidence of a second
state, however different its map looks. A junk class is usually small, featureless and of poor resolution; refine the good classes
again from their own poses.

## Pitfalls

- **Classes of noise.** A class whose difference does not come back in the two half sets (reproducibility below 0.3) is
  not evidence of a second state, however different its map looks.
- **Comparing at too fine a resolution.** Noise beyond the differences only blurs the classes; leave `res_a` at its
  default or coarser.
- **A heterogeneous region diluted by the whole particle.** A focus mask (`mask`) on the part that varies compares only
  that part.

## References

1. Scheres SHW (2012) RELION: Implementation of a Bayesian approach to cryo-EM structure determination. *Journal of Structural Biology* 180:519-530. [doi:10.1016/j.jsb.2012.09.006](https://doi.org/10.1016/j.jsb.2012.09.006)
2. Zivanov J, Otón J, Ke Z, von Kügelgen A, Pyle E, Qu K, Morado D, Castaño-Díez D, Zanetti G, Bharat TA, et al. (2022) A Bayesian approach to single-particle electron cryo-tomography in RELION-4.0. *eLife* 11:e83724. [doi:10.7554/eLife.83724](https://doi.org/10.7554/eLife.83724)
3. Burt A, Toader B, Warshamanage R, von Kügelgen A, Pyle E, Zivanov J, Kimanius D, Bharat TAM, Scheres SHW (2024) An image processing pipeline for electron cryo-tomography in RELION-5. *FEBS Open Bio* 14:1788-1804. [doi:10.1002/2211-5463.13873](https://doi.org/10.1002/2211-5463.13873)
