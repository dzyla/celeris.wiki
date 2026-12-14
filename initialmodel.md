# InitialModel: an ab initio 3D map

## In plain words

To find out from which side each picture was taken, the program compares it with a 3D map. But at the beginning there
is no map. This step makes the first one, from the pictures alone.

It begins with a shapeless cloud and lets small groups of pictures reshape it again and again. A shape that only a few
pictures agree with does not last, while the right shape fits one group after another and grows clearer. The result is
coarse, like a figure seen through fog, but it is enough for the refinement to start from ([[Refine3D: gold-standard 3D refinement|refine3d]]). Compare it
with your 2D classes before you go on: a wrong first map can lead the later steps astray. It may also come out as the
mirror image of the real protein, which can be corrected later.

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/initialmodel.html#demo-abinitio) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). The inside of one ab initio round, with 300 simulated, noisy pictures of beta-galactosidase (PDB 5A1A). Computed in your browser. Top row: one picture is compared with the map from 127 directions, and the rings mark where it is inserted, the larger the more of it. Bottom row: what the slices of this round do to the map; in the first rounds negative values in the new map are also set to zero. The curve shows how many pictures are placed right (within 15° of their true direction, relative to each other), which only a simulation can tell. Switch the method to see what a refinement does differently with the same pictures.


What the two methods do differently:

| In each round | Ab initio | Refinement |
|---|---|---|
| Compares with | random blobs at first | a map with about the right shape |
| Uses | a small random group of pictures | every picture |
| Inserts each picture | at several directions, by probability | at its best direction |
| Makes the new map from | half the old map, half the new slices | the new slices alone |
| Is good at | finding the shape | the fine detail |

Five things to try:

1. **Press "One round" a few times.** The map of the round (B) comes from 30 to 80 random pictures only. It is mixed
   half and half with the map so far (A), so no single group decides the shape.
2. **Look at the rings on the globe.** A map of random blobs gives no reliable answer. The program therefore does not
   trust a single direction. It shares the picture among up to eight, by their probability, and each share becomes a
   slice of its own.
3. **Press "Run".** Shapes that only a few pictures support are washed out by the next groups. What many groups agree
   on stays and grows, until the protein appears.
4. **Change the method to "Refinement" and run it from the same blobs.** Every picture now gets one direction only,
   and the new map replaces the old one. This start was chosen because the refinement gets stuck: about 30 % of the
   pictures are placed right, against more than 80 %. From the other five starts here it works as well (75 to 90 %,
   against 63 to 85 % for ab initio), but you cannot know beforehand which start you have.
5. **Keep "Refinement" and start from "A rough map".** Now it reaches almost 90 %. This is the usual order: ab initio
   finds the shape, and the refinement makes it exact ([[Refine3D: gold-standard 3D refinement|refine3d]]).

## The problem

Refinement ([[Refine3D: gold-standard 3D refinement|refine3d]]) improves a map by small steps, so it needs a start in the right basin: a map at 10-20 Å
that has the right shape, and an orientation for every particle. Without one, the space to search is every possible
3D density, and the images are too noisy to align to each other. *Ab initio 3D* makes that first map from nothing but
the particles, or from the particles and their 2D classes. With several models it also sorts the particles among
different structures. The map's hand is arbitrary: nothing in projection images tells a structure from its mirror
image ([[Symmetry and the asymmetric unit|symmetry]]).

## The idea in simple terms

Two facts make the problem solvable. First, by the central slice theorem ([[Projections and the central slice|projection]]) every image is a plane
through the centre of the map's 3D Fourier transform, and any two such planes cross along a common line; a set of
images at different angles therefore constrains the structure. Second, a wrong map is not a stable answer for
thousands of particles: if the map is refined against small random batches of particles, each batch pushes it a
little, and only a map that every batch agrees with stops moving. Starting from a random map of blobs, the batches
shape it into the structure, much as a sculptor's many small cuts, each guided by a different view, converge on a
shape. The noise of small batches is what lets a wrong start escape.

Celeris uses both routes. The **particle route** grows a map from a random start by stochastic projection matching on
the particles themselves; the **class route** first fits a map to the 2D class averages, which hold far more signal
than single images, and then lets the particles correct it. The picture leaves out symmetry and several structures in
one sample; the sections below add them.

## The model

### Stochastic projection matching

Each round takes a random batch of particles. Every particle is compared with projections of the current map $V$
over a grid of orientations (and, in the particle route, shifts), its best $k$ = 8 orientations get posterior weights
from the likelihood of [[Maximum likelihood and expectation-maximisation|likelihood]] (the noise from the batch's own power spectrum), and the particles are
back-projected at those orientations into a batch map $V_{batch}$. The map moves part of the way towards it:

$$V \leftarrow (1 - \eta)\, V + \eta\, V_{batch}, \qquad \eta = 0.5$$

This is the stochastic gradient descent of Punjani et al. (2017) in its simplest form; Kimanius et al. (2021) describe
a gradient-driven variant. The resolution rises over the rounds, and real-space constraints (inside the particle's
sphere, centred, positive in the first rounds) keep the map physical.

### The particle route (start particles)

A random map of 40 Gaussian blobs of random size and weight inside the particle's sphere (Figure 1, left), then
`sgd_rounds` (80) rounds whose batches grow from `sgd_batch_start` (300) to `sgd_batch_end` (1,000) particles, from
the diameter / 8 (between 25 and 40 Å) to `sgd_res_end_a` (10 Å). Every particle is searched over orientations and a
grid of shifts within `sgd_shift_a` of the box centre (nothing has centred the particles yet). This runs from
`sgd_starts` (3) random starts. In C1 the starts are compared with each other: every pair is aligned at 15 Å in either
hand, the start with the highest mean correlation with the others (the medoid) and every start within 0.05 of the
medoid's mean are averaged on the medoid's frame. With a group above C1, the start that 2,000 held-out particles fit
best is kept instead, because there wrong starts can agree with each other: on apoferritin (EMPIAR-10216, O) two of
three starts found the same wrong map, correlation 0.958 with each other, and the held-out fit chose the third, right
one. In C1 the agreement rule did better: on EMPIAR-10671 (7 runs of 3 starts, scored against the deposited map) the
start the held-out fit chose correlated 0.772 with the deposited map on average, the medoid 0.810 and the mean of the
agreeing starts 0.818.

### Symmetry: C1 first, and the fallback

For a group Cn or Dn the particle route first solves in C1, finds the axes of the chosen group in that map, puts the
map in the group's frame and continues with the symmetry imposed (T, O and I are imposed from the random start). The
group is the user's choice; it is never applied unless the user states it.

A C1 map may not show the group at all. When every particle looks alike (near-top views of a channel, for example),
the C1 search can end in a featureless shell. The test is the correlation $\rho(\alpha)$ of the C1 map with itself
turned by $\alpha$ about the axis that best shows the $n$-fold (searched over all directions), compared at the
$n$-fold angle and at 5/12 of it, the control:

$$\Delta = \rho(360°/n) - \rho(150°/n)$$

The control is not half the $n$-fold angle because a turn by $180°/n$ is itself a symmetry of any map with a true or
pseudo $2n$-fold; 5/12 lies at least 1/12 of a turn from the symmetries of a $2n$-, $3n$-, $4n$- or $6n$-fold.

A map that holds the group scores high at the $n$-fold angle and lower at the control; a shell scores the same at
both. When $\Delta < 0.02$ for a Cn group (`sgd_sym_fallback`, on by default), the route runs a second time with the
group imposed from the first round, on a finer schedule (0.6 and 0.7 times the first and last resolution) and from
up to 3 random starts, on the same training particles. The held-out particles then choose between the two maps.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/abinitio-symmetry.svg"><img src="figures/abinitio-symmetry.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* The particle route's random start and the symmetry test. Left: a 13.5 Å slab of the random start of 40 blobs (box 64 at 1.5 Å per voxel). Middle: two C1 maps, a C4 assembly of four copies of a small protein and a featureless shell. Right: each map's correlation with itself turned about the axis, computed as the symmetry search computes it; the assembly scores 0.98 at the 4-fold angle and 0.65 at the 37.5° control, the shell 1.00 at both, so its difference is below 0.02 and the fallback runs.


### The class route (start classes)

Each class average $C_j$ is taken as a projection of the map at an unknown orientation $A_j$. Starting from random
orientations, the class stage alternates:

- **Match**: every class, at every in-plane angle, against projections $P_d V$ of the current map over a near-uniform
  sphere of directions $d$, by the normalised correlation over a band of frequencies,
  $\rho_{jd} = \mathrm{Re} \langle C_j, P_d V \rangle / (\| C_j \|\, \| P_d V \|)$.
- **Weigh**: each class enters the map at its 16 best orientations with weights
  $w \propto \exp(\beta\, (\rho - \rho_{max}) / (\rho_{max} - \rho_{med}))$, the inverse temperature rising as
  $\beta = 3 + 60 f^2$ ($f$ the fraction of the run done) and hard (the best orientation only) in the last third; each
  class also weighs by its particle count.
- **Reconstruct** by back-projection with the point group imposed, low-pass to the current resolution, and impose the
  real-space constraints.

The resolution goes from 40 to 15 Å over 30 iterations, from 8 random starts; the start whose classes agree best with
their projections is kept. The particles' poses then come from their classes, $A_i = R_z(\psi_i)\, A_{j(i)}$ with
$\psi_i$ the particle's 2D in-plane angle, and 30 rounds of stochastic projection matching on batches of 2,000
particles (at most a quarter of them), from 30 to 12 Å, let the particles correct the class-stage map.

### The gold-standard finish

Both routes end the same way: every particle is placed in the map, and the particles are refined locally with
gold-standard half sets (the engine of [[Refine3D: gold-standard 3D refinement|refine3d]]) for 12 iterations from 15 Å, the first 3 also with a global
orientation search at 12 Å or coarser. When the working box is larger than one whose Nyquist is near 5 Å, all but the
last 4 iterations run on that smaller box. The worst-fitting 10 % of the particles are left out of each reconstruction.

### Several models

With `n_models` > 1, `seeds` chooses how the maps start:

- **independent** (default): the class stage builds each model from its own random share of the 2D classes; then,
  twice, each model is refined by stochastic projection matching on its particles and every particle moves to the
  model it fits best; then a soft refinement of all models (each particle in every model, weighted by its posterior).
- **consensus**: one map, then a 3D classification of the particles at its poses ([[Class3D and HeteroRefine: sorting particles into 3D classes|class3d]]), every class starting
  from the same structure.
- **joint**: every map grows from its own random start, all at once on the same particle batches, each particle
  weighted by its posterior over the maps; this always uses the particle route.

On simulated mixtures of two structures, independent sorted 94, 56 and 59 % of the particles correctly (three seeds)
against 55, 52 and 55 % for consensus, where 50 % is chance. The spread between seeds is large; it comes from how the
class stage splits the classes.

## The algorithm

1. Read the input. From a Class2D job (or a Select of its classes), the chosen classes and their particles, with
   their classes, in-plane angles and offsets, without classifying again; from particles alone, at most
   `max_particles` at random. Duplicates (centres closer than the duplicate distance) are dropped before any half
   split.
2. Choose the route: `start` auto takes the particle route, except for filament segments and for several models with
   `seeds` independent or consensus, which take the class route.
3. Choose the working box (the largest that fits; `max_box`).
4. Particle route: the random starts, the C1 stage and, for a group, its continuation and the fallback. Class route:
   the class stage (8 starts), then stochastic projection matching of the particles; with `start_check`, also a map
   from the particle route, and the particles decide between the two after a short refinement of each. With `band`
   high the particle route runs twice: the standard band to 10 Å first (it finds the fold), then from its map at 5 to
   3.5 Å in equal frequency steps, each round's map solved from the decayed sums of the batches' accumulators
   (weight 0.9 per round) instead of the running average, the orientations searched coarse to fine in the last fifth of
   the rounds, and 40 rounds more at 3.5 Å; every particle is then placed coarse to fine at 3.5 Å, and the refinement
   starts there without global searches. The particles are loaded to 3.5 / 1.2 Å and aligned without the alignment
   circle.
5. Several models: the independent rounds before step 6, or a 3D classification after it (consensus).
6. The gold-standard local refinement: small box, then the full box, each half from its own half map.
7. Write the map (masked by the automatic solvent mask), the unmasked map, the mask, the half maps, per-particle poses,
   the FSC set and the views; for the class route also the map of the class stage alone (from_classes.mrc) and a
   figure of the class averages beside the map's reprojections.

## In the code

The particle route from a random start: the shift grid, the growing batches and the step `V.ft = (1 - eta) * V.ft +
eta * Vb.ft`.

<details><summary><code>celeris.sgd3d.sgd_from_random</code> · celeris/sgd3d.py:703 · 194 lines</summary>

```python
def sgd_from_random(clf, idx: torch.Tensor, sym: str = "C1", rs: RandomStart | None = None, seed: int = 0,
                    init: ab.Volume | None = None, rounds: int | None = None, tag: str = "", log=print) -> ab.Volume:
    """The SGD rounds on particles idx: from a random map, or from init (at its final resolution, a further stage of
    several maps; with rs.split_a a pair of half maps, each half going on from its own). Returns the map (a Volume on
    the SGD's small box)."""
    rs = overrides(rs or RandomStart())
    dev = clf.dev
    box_a, diam = clf.box_a, clf.p.diameter_a
    res_start, res_end = schedule(diam, box_a / clf.bmax, rs)
    bs = _sgd_box(clf, res_end)
    apix = box_a / bs
    n = len(idx)
    rounds = rs.rounds if rounds is None else rounds
    ops = ab.symmetry_ops(sym).to(dev)
    mask = ab.sphere_mask(bs, diam / 2 / apix, 2.0, dev)
    fold_v = None
    if rs.fold is not None and init is None and not rs.init_map:     # the fold at low resolution first (band high)
        import dataclasses
        frs = dataclasses.replace(rs.fold, split_a=rs.split_a, fold=None, overridden=True,
                                  trace=rs.trace or rs.fold.trace)
        fv = sgd_from_random(clf, idx, sym, frs, seed, tag=f"{tag} fold", log=log)
        fold_v = tuple(fv.halves) if rs.split_a > 0 and getattr(fv, "halves", None) is not None else (fv,)
    V = ab.Volume(bs, dev)
    if init is None and fold_v is not None:          # (scaled as a random start: the batches set the data's scale)
        fold_v = [ab._to_box(x, bs, dev) for x in fold_v]
        fold_sc = float(random_blobs(bs, diam / 2 / apix, seed, dev).std()) / float(fold_v[0].std().clamp_min(1e-12))
        V.set_real(fold_v[0] * fold_sc * mask)
        ab.lowpass(V, res_start, box_a)
        log(f"[3d] SGD{tag} {res_start:.1f} -> {res_end:.1f} A from the fold stage's map")
    elif init is None and rs.init_map:                # (the first stage: C1 in a c1_first run, else the group)
        from .jobs import map_to_box
        from .maputil import read_mrc
        m0, a0 = read_mrc(rs.init_map)
        v0 = map_to_box(m0, a0, bs, apix).to(dev)
        V.set_real(v0 / v0.std().clamp_min(1e-12) * float(random_blobs(bs, diam / 2 / apix, seed, dev).std()) * mask)
        ab.lowpass(V, res_start, box_a)
        log(f"[3d] SGD{tag} from {rs.init_map} (diagnostic start)")
    elif init is None:
        V.set_real(random_blobs(bs, diam / 2 / apix, seed, dev) * mask)
        ab.lowpass(V, res_start, box_a)
    else:
        init_h = init if isinstance(init, (tuple, list)) else None
        V.set_real(ab._to_box(init_h[0] if init_h is not None else init, bs, dev))
        res_start = res_end * 1.3
    fy, fx = freqs(bs, dev)
    ph = TWO_PI / box_a
    g = torch.Generator().manual_seed(seed + 11)
    sigma2 = _noise_model(clf, idx, bs, g)
    r_s = rs.shift_a or 0.1 * diam
    vp = ViewPrior(ops, rs.view_prior) if rs.view_prior > 0 else None
    S = None                                          # rs.sums: the decayed Fourier sums, one per half set
    gold = rs.split_a > 0                             # gold-standard halves: one running map per half set
    if gold and init is not None and isinstance(init, (tuple, list)):
        V1_ = ab.Volume(bs, dev)
        V1_.set_real(ab._to_box(init[1], bs, dev))
        Vh = [V, V1_]
    elif gold and fold_v is not None and len(fold_v) == 2:     # each half from its own fold-stage half
        V1_ = ab.Volume(bs, dev)
        V1_.set_real(fold_v[1] * fold_sc * mask)
        ab.lowpass(V1_, res_start, box_a)
        Vh = [V, V1_]
    else:                                             # (one init map in both halves: the several-model routes,
        Vh = [V, ab.Volume(bs, dev, ft=V.ft.clone())] if gold else [V]     # whose halves no record uses)
    low = _low_band(V, box_a, rs.split_a) if gold else None
    half_of = getattr(clf, "_sgd_half_of", None)
    trace_h, best_q, best_it, stop_at = [], float("inf"), 0, None
    total = rounds + max(0, int(rs.extra_rounds))
    t0 = time.time()
    for it in range(total):
        f = min(1.0, it / max(rounds - 1, 1))
        res = round_res(f, res_start, res_end, rs)
        unit = ops if rs.sym_search and len(ops) > 1 and (init is not None or it >= 3) else None
        step = ab.global_step(res, diam, max_hyp=rs.max_hyp, n_ops=1 if unit is None else len(unit))
        nb = min(n, int(round(rs.batch_start + (rs.batch_end - rs.batch_start) * f)))
        j = idx[torch.randperm(n, generator=g)[:nb]]
        if rs.sums > 0 or gold:                      # each particle's half set, half 0 first
            hj = _half_split(j, half_of)
            j = torch.cat([j[hj == 0], j[hj == 1]])
            cuts = (0, int((hj == 0).sum()), nb)
        else:
            cuts = (0, nb)
        sh = shift_grid(r_s, rs.shift_step * res if rs.shift_step > 0 else max(res / 3, 2 * apix))
        prior = vp if vp is not None and vp.active else None
        c2f = rs.coarse > 0 and f >= rs.coarse_from
        if c2f:                                       # (the screen's grid and shifts: the log's, _polish's)
            step = ab.global_step(res * rs.coarse, diam, max_hyp=rs.max_hyp, n_ops=1 if unit is None else len(unit))
            sh = shift_grid(r_s, res * rs.coarse * rs.screen_shift)
        parts = []
        for h, (lo, hi) in enumerate(zip(cuts[:-1], cuts[1:]) if gold else [(0, nb)]):
            jj = j[lo:hi]
            if c2f:
                Ab_, ll_, tb_ = _search_c2f(clf, jj, Vh[h], res, sigma2, rs, r_s, ops, max(1, rs.topk), rs.max_hyp,
                                            unit=unit, ori_prior=prior)
            else:
                Ab_, ll_, _, tb_ = ab.global_search(clf, jj, torch.eye(3).expand(len(jj), 3, 3), torch.zeros(len(jj), 2),
                                                    [Vh[h], Vh[h]], torch.zeros(len(jj), dtype=torch.long), res, step,
                                                    sigma2=sigma2, box=bs, topk=rs.topk, shifts=sh, scaled=True, ops=unit,
                                                    log=lambda *a: None, ori_prior=prior)
            if Ab_.dim() == 3:                       # topk 1: global_search returns one pose per particle, no k axis
                Ab_, ll_, tb_ = Ab_[:, None], ll_[:, None], tb_[:, None]
            if rs.polish:
                Ab_, ll_, tb_ = _polish(clf, jj, Vh[h], Ab_, tb_, res, step, sigma2)
            parts.append((Ab_, ll_, tb_))
        Ab, ll, tb = (torch.cat([p_[q] for p_ in parts]) for q in range(3)) if len(parts) > 1 else parts[0]
        del parts
        w = torch.softmax(ll, 1)
        if vp is not None and it >= rs.view_prior_from * rounds:
            vp.update(Ab, w)
        if rs.drop > 0 and it >= rounds // 4:        # (once the map has some structure to fit)
            w = w * _fits_well(clf, j, ll, res, bs, sigma2, rs.drop)[:, None]
        Vbs = [ab.Volume(bs, dev) for _ in cuts[1:]]                    # (one per half set with rs.sums / split_a)
        for Vb, lo, hi in zip(Vbs, cuts[:-1], cuts[1:]):
            for i in range(lo, hi, 512):
                sl = slice(i, min(i + 512, hi))
                jj = j[sl]
                x = clf._fetch(jj, dev, bs)
                ctf = ctf_2d(clf.ctf_p[jj].to(dev), clf.optics, fy, fx, box_a, bfactor=has_bfactor(clf.ctf_p))
                for q in range(Ab.shape[1]):
                    tt = tb[sl, q]
                    xs = x * torch.exp(1j * ph * (fx[None, None, :] * tt[:, 0, None, None] + fy[None, :, None] * tt[:, 1, None, None]))
                    wq = w[sl, q, None, None]
                    Vb.insert(xs * ctf * wq, ctf * ctf * wq, Ab[sl, q], kmax=min(bs / 2 - 1, box_a / res + 2), ops=ops)
        if rs.sums > 0:
            # (the sums S stay in their frame when the map is re-centred below - centre of mass - or by center_shift: a
            # batch aligned to a moved map adds to sums from before the move. Harmless once the centre settles; band
            # high starts from the fold stage's centred map, and with HIGH_SUMS 0.9 a batch weighs 0.35 ten rounds
            # later. Rolling S by the same phase ramp was not tried)
            S = _decayed_sums(S, Vbs, rs.sums, total=not gold)
        if not gold:                                  # (the halves' total in Vbs[0])
            Vbs = Vbs[:1]
        for Vb in Vbs:
            ab._regularise_solve(Vb, 0.05)
            Vb.free_acc()
            ab.lowpass(Vb, res, box_a)
        if gold:                                      # the constraints of the halves' mean, the same for both halves
            v_ = [Vb.real() * mask for Vb in Vbs]
            if f < rs.positive:
                v_ = [x.clamp_min(0) for x in v_]
            if rs.center:
                com = torch.round(ab.center_of_mass(0.5 * (v_[0] + v_[1]))).long()
                v_ = [torch.roll(x, shifts=(-int(com[2]), -int(com[1]), -int(com[0])), dims=(0, 1, 2)) * mask for x in v_]
            for Vb, x in zip(Vbs, v_):
                Vb.set_real(x)
            del v_
            _share_low(Vbs, low)
        else:
            ab._real_space_constraints(Vbs[0], mask, positive=f < rs.positive, center=rs.center)
        eta = rs.eta * (rs.eta_end / rs.eta) ** f if rs.eta_end > 0 else rs.eta
        for V_, Vb in zip(Vh, Vbs):
            V_.ft = Vb.ft if rs.sums > 0 else (1 - eta) * V_.ft + eta * Vb.ft
        del Vb, Vbs
        if rs.center_shift:
            d_ = _shift_offset(Ab, tb, w, sym) / apix
            moved = [_roll_running(V_, d_) for V_ in Vh]
            if moved[0] and it % 10 == 0:
                log(f"[3d] SGD{tag} round {it + 1}: map moved to the particles' centre")
        V = Vh[0] if not gold else ab.Volume(bs, dev, ft=0.5 * (Vh[0].ft + Vh[1].ft))
        q_ = None
        if gold:
            _, q_ = _halves_res(Vh[0], Vh[1], box_a)
            trace_h.append(round(q_, 2))
            if it >= rounds - 1:                      # the stop rule: after the schedule, at its last resolution
                if q_ < best_q * (1 - STOP_GAIN):
                    best_q, best_it = q_, it
                elif it - best_it >= rs.patience:
                    stop_at = it
        ab._live("sgd", it + 1, total, [V], [res], apix)
        if rs.trace and (it % 20 == 0 or it == total - 1 or stop_at is not None):
            log(f"[3d] SGD{tag} round {it + 1}: {res:.1f} A, cc with {os.path.basename(rs.trace)} {_trace_cc(V, rs.trace, apix):.3f}")
        if it % 10 == 0 or it == total - 1 or stop_at is not None:
            log(f"[3d] SGD{tag} round {it + 1}/{total}: {res:.1f} A, {nb} particles, step {step:.1f} deg, {len(sh)} shifts, "
                f"best pose weight {float(w.max(1).values.mean()):.2f}"
                + (f", views: busiest 10% of directions {vp.concentration() * 100:.0f}%" if vp is not None else "")
                + (f", halves' FSC 0.143 at {q_:.2f} A" if q_ is not None else "")
                + f" ({since(t0):.0f}s)")
        if stop_at is not None:
            log(f"[3d] SGD{tag}: the halves' FSC no better by {STOP_GAIN * 100:g} % in {rs.patience} rounds: stopped "
                f"after round {it + 1} ({it + 1 - rounds} after the schedule)")
            break
    if gold:
        V.halves = (Vh[0], Vh[1])
        V.halves_record = dict(split_a=float(rs.split_a), fsc0143_a=round(float(trace_h[-1]), 2),
                               rounds=len(trace_h), schedule_rounds=int(rounds), trace=trace_h[::5] + trace_h[-1:])
        log(f"[3d] SGD{tag}: gold-standard halves (shared coarser than {rs.split_a:g} A) FSC 0.143 at "
            f"{trace_h[-1]:.2f} A after {len(trace_h)} rounds")
    elif S is not None:
        h0, h1 = half_maps(S, bs, dev, res_end, box_a)
        c = ab.fsc(h0, h1).cpu()
        cut = [box_a / k for k in range(1, len(c)) if float(c[k]) < 0.143]
        log(f"[3d] SGD{tag}: its half sets' maps (decayed sums; aligned against one map, so not independent) FSC 0.143 at "
            f"{cut[0] if cut else box_a / max(1, len(c) - 1):.1f} A")
        del h0, h1
    gpu.synchronize()
    return V
```

</details>

[celeris/sgd3d.py lines 703-896 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/sgd3d.py#L703-L896)

The random start itself:

<details><summary><code>celeris.sgd3d.random_blobs</code> · celeris/sgd3d.py:365 · 17 lines</summary>

```python
def random_blobs(b: int, radius_px: float, seed: int, dev, n: int = 40) -> torch.Tensor:
    """A random start: n Gaussian blobs of random size and weight inside the particle's sphere. The first search needs a
    map with some asymmetric low-resolution structure; which one does not matter."""
    g = torch.Generator().manual_seed(seed + 1000)
    d = torch.randn(n, 3, generator=g)
    p = d / d.norm(dim=1, keepdim=True) * (torch.rand(n, 1, generator=g) ** (1 / 3)) * radius_px * 0.8
    s = (0.08 + 0.12 * torch.rand(n, generator=g)) * radius_px
    a = 0.3 + 0.7 * torch.rand(n, generator=g)
    r = torch.arange(b, device=dev, dtype=torch.float32) - b // 2
    v = torch.zeros((b, b, b), device=dev)
    p, s, a = p.to(dev), s.to(dev), a.to(dev)
    for i in range(n):
        gx = torch.exp(-(r - p[i, 0]) ** 2 / (2 * s[i] ** 2))
        gy = torch.exp(-(r - p[i, 1]) ** 2 / (2 * s[i] ** 2))
        gz = torch.exp(-(r - p[i, 2]) ** 2 / (2 * s[i] ** 2))
        v += a[i] * gz[:, None, None] * gy[None, :, None] * gx[None, None, :]
    return v
```

</details>

[celeris/sgd3d.py lines 365-381 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/sgd3d.py#L365-L381)

The class stage. `rotate_images` makes every class at every in-plane angle once, the projections run over
`sphere_directions`, the soft weights are `w = torch.softmax((top - top[:, :1]) / spread * beta, dim=1)`, and `hard`
switches on after two thirds.

<details><summary><code>celeris.abinitio.classes_to_volume</code> · celeris/abinitio.py:2715 · 111 lines</summary>

```python
def classes_to_volume(cls_ft: torch.Tensor, pops: torch.Tensor, box_a: float, diameter_a: float, sym: str = "C1",
                      n_starts: int = 8, res_start: float = 40.0, res_end: float = 15.0, n_iter: int = 30,
                      seed: int = 0, n_models: int = 1, keep_top: int = 1, log=print):
    """Initial model(s) from 2D class averages (spectra (K, b, bh) at the classification box; populations (K,)).
    With n_models > 1 every class is also assigned to the model that explains it best (soft, then hard).
    Returns (list of Volumes at box b1, class orientations (M, K, 3, 3) in every model's frame,
    per-class correlation (K,), model of each class (K,), the keep_top best starts as a list of (score, Volumes,
    orientations))."""
    dev = cls_ft.device
    K, b0 = cls_ft.shape[0], cls_ft.shape[1]
    M = max(1, int(n_models))
    b1 = min(b0, int(math.ceil(2 * box_a / res_end / 2)) * 2 + 2)
    from .engine import ft_resize
    X = ft_resize(cls_ft, b1)
    bh1 = b1 // 2 + 1
    ops = symmetry_ops(sym).to(dev)
    mask = sphere_mask(b1, diameter_a / 2 / (box_a / b1), 2.0, dev)
    w_cls = (pops / pops.max()).float().to(dev)
    g = torch.Generator().manual_seed(seed)
    best = None
    starts = []                                               # (score, vols, Ak) of every start
    t0 = time.time()
    # rotated copies of the classes for the finest step used (coarser steps take every n-th)
    step_min = max(2.0, math.degrees(res_end / diameter_a))
    R = int(round(360 / step_min))
    angles = torch.arange(R, dtype=torch.float32) * 360 / R
    Xr = rotate_images(X, b1, angles)                         # (K, R, b1, bh)
    kk_all = torch.arange(K, device=dev)
    for start in range(n_starts):
        zk = (torch.randperm(K, generator=g) % M).to(dev)     # balanced random split of the classes
        A0 = euler_to_matrix(torch.rand(K, generator=g) * 360, torch.rand(K, generator=g) * 180,
                             torch.rand(K, generator=g) * 360).to(dev)
        vols = []
        for m in range(M):
            vol = Volume(b1, dev)
            sel = zk == m
            vol.insert(X[sel] * w_cls[sel, None, None], w_cls[sel, None, None].expand(-1, b1, bh1).contiguous(),
                       A0[sel], kmax=box_a / res_start, ops=ops)
            _regularise_solve(vol)
            lowpass(vol, res_start, box_a)
            _real_space_constraints(vol, mask, positive=True, center=True)
            vols.append(vol)
        wz = torch.full((M, K), 1.0 / M, device=dev)
        for it in range(n_iter):
            f = it / max(n_iter - 1, 1)
            res = res_start * (res_end / res_start) ** min(1.0, f * 1.3)
            step = max(step_min, math.degrees(res / diameter_a))
            rot, tilt = sphere_directions(step)
            Ad = euler_to_matrix(rot, tilt, torch.zeros_like(rot)).to(dev)
            band = _band(b1, dev, box_a, 2 * res_start, res)
            every = max(1, int(round(step / (360 / R))))
            ri = torch.arange(0, R, every, device=dev)
            Xb = Xr[:, ri][:, :, band]                        # (K, R', F)
            Xb = (Xb / Xb.abs().pow(2).sum(-1, keepdim=True).sqrt().clamp_min(1e-12)).reshape(-1, Xb.shape[-1]).conj()
            tops, tis, meds = [], [], []
            for m in range(M):
                Pb = vols[m].project(Ad, band)
                Pb = Pb / Pb.abs().pow(2).sum(1, keepdim=True).sqrt().clamp_min(1e-12)
                ccf = (Xb @ Pb.T).real.reshape(K, -1)         # (K, R' * D)
                top, ti = ccf.topk(16, dim=1)
                tops.append(top); tis.append(ti); meds.append(ccf.median(1).values)
            top_m = torch.stack(tops)                         # (M, K, 16)
            beta = 3.0 + 60.0 * f ** 2
            hard = f > 0.66
            if M > 1:                                         # which model explains each class
                bm = top_m[:, :, 0]                           # (M, K)
                spread_z = (bm.max(0).values - torch.stack(meds).mean(0)).clamp_min(1e-4)
                wz = torch.softmax((bm - bm.max(0).values) / spread_z * beta * 2, dim=0)
                if hard:
                    wz = F.one_hot(bm.argmax(0), M).T.float()
            for m in range(M):
                top, ti = tops[m], tis[m]
                spread = (top[:, :1] - meds[m][:, None]).clamp_min(1e-4)
                w = torch.softmax((top - top[:, :1]) / spread * beta, dim=1)
                if hard:
                    w = torch.zeros_like(w); w[:, 0] = 1
                w = w * wz[m][:, None]
                kk = kk_all[:, None].expand_as(ti)
                r_i, d_i = ri[ti // len(Ad)], ti % len(Ad)
                tis[m] = (ti, r_i, d_i)                       # (also for a model no class chose this iteration)
                sel = w > 1e-3
                if int(sel.sum()) == 0:                       # no class chose this model: it keeps its last map
                    continue
                vols[m].clear()
                imgs = Xr[kk[sel], r_i[sel]]
                ww = (w[sel] * w_cls[kk[sel]])[:, None, None]
                vols[m].insert(imgs * ww, ww.expand(-1, b1, bh1).contiguous(), Ad[d_i[sel]], kmax=box_a / res, ops=ops)
                _regularise_solve(vols[m])
                lowpass(vols[m], res, box_a)
                _real_space_constraints(vols[m], mask, positive=it < n_iter // 2, center=True)
        zk = top_m[:, :, 0].argmax(0)                         # (K,)
        cc_k = top_m[zk, kk_all, 0]
        score = float((cc_k * w_cls).sum() / w_cls.sum())
        sizes = torch.bincount(zk, weights=w_cls * float(pops.max()), minlength=M).round().long().tolist()
        log(f"[3d] start {start + 1}/{n_starts}: class agreement {score:.3f}"
            + (f", particles per model {sizes}" if M > 1 else "") + f" ({since(t0):.1f}s)")
        if M > 1 and min(sizes) == 0:
            score -= 1.0                                      # a start that left a model empty is not a split
        Ak = torch.empty((M, K, 3, 3), device=dev)           # each class's best orientation in every model
        for m in range(M):
            _, r_i, d_i = tis[m]
            Ak[m] = rotz(-angles[r_i[:, 0].cpu()]).to(dev) @ Ad[d_i[:, 0]]   # class = P(rotz(-a) Ad)
        starts.append((score, vols, Ak))
        if best is None or score > best[0]:
            best = (score, vols, Ak, cc_k.clone(), zk.clone())
        _live("classes", start + 1, n_starts, vols, [res_end] * M, box_a / b1, counts=sizes if M > 1 else None,
              poses=Ak[zk, torch.arange(K, device=zk.device)], pose_w=w_cls)
    log(f"[3d] best start: class agreement {best[0]:.3f} (per class {' '.join(f'{x:.2f}' for x in best[3].tolist())})"
        + (f"; classes per model {torch.bincount(best[4], minlength=M).tolist()}" if M > 1 else ""))
    starts.sort(key=lambda x: -x[0])
    return best[1], best[2], best[3], best[4], starts[:keep_top]
```

</details>

[celeris/abinitio.py lines 2715-2825 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L2715-L2825)

How a 2D pose becomes a 3D one: the particle is its class turned in plane.

<details><summary><code>celeris.abinitio.particle_poses</code> · celeris/abinitio.py:9075 · 3 lines</summary>

```python
def particle_poses(cls_A: torch.Tensor, labels: torch.Tensor, psi: torch.Tensor) -> torch.Tensor:
    """Particle orientation from its class orientation and 2D in-plane angle: particle = rot_psi(class)."""
    return rotz(psi.float()).to(cls_A.device) @ cls_A[labels.to(cls_A.device)]
```

</details>

[celeris/abinitio.py lines 9075-9077 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L9075-L9077)

Stochastic projection matching from the class-stage map: the batch's soft poses (`topk`), its reconstruction `Vb`, and
the step.

<details><summary><code>celeris.abinitio.particle_sgd</code> · celeris/abinitio.py:4089 · 72 lines</summary>

```python
def particle_sgd(clf, idx: torch.Tensor, t: torch.Tensor, init: Volume, sym: str = "C1", n_iter: int = 30,
                 res_start: float = 30.0, res_end: float = 12.0, batch: int = 2000, eta: float = 0.5, seed: int = 0,
                 topk: int = 1, positive: float = 0.5, log=print):
    """positive: the share of the first rounds whose batch map is clamped to >= 0 (AbinitioParams.sgd_positive).
    Stochastic projection matching on the particles (Punjani et al. 2017; Kimanius et al. 2021): each round, a random
    batch of particles is searched over all orientations against the current map, the map is moved part of the way
    (eta) towards the batch's reconstruction, and the resolution goes from res_start to res_end. Thousands of
    particles constrain the structure far more than a few class averages, and batch noise lets it leave a wrong
    start. Runs on a small box (Nyquist ~ res_end / 2). Returns (Volume, orientations of all particles (n, 3, 3))."""
    dev = clf.dev
    box_a, diam = clf.box_a, clf.p.diameter_a
    bs = min(clf.bmax, int(math.ceil(2 * box_a / (res_end / 1.2) / 2)) * 2)
    n = len(idx)
    ops = symmetry_ops(sym).to(dev)
    mask = sphere_mask(bs, diam / 2 / (box_a / bs), 2.0, dev)
    V = Volume(bs, dev)
    V.set_real(_start_at(init, bs, dev))
    lowpass(V, res_start, box_a)
    fy, fx = freqs(bs, dev)
    ph = TWO_PI / box_a
    g = torch.Generator().manual_seed(seed + 11)
    t = t.to(dev).float()
    zeros = torch.zeros(n, dtype=torch.long)
    kr_i = torch.round(torch.sqrt(fy[:, None] ** 2 + fx[None, :] ** 2)).long().reshape(-1)
    nsh = int(kr_i.max()) + 2
    sh_i, cnt_i = kr_i, torch.bincount(kr_i, minlength=nsh).float().clamp_min(1)
    sigma2 = None
    t0 = time.time()
    for it in range(n_iter):
        f = it / max(n_iter - 1, 1)
        res = res_start * (res_end / res_start) ** f
        step = global_step(res, diam)
        sel = torch.randperm(n, generator=g)[:batch]
        j = idx[sel]
        if topk > 1:
            # soft poses: the batch's own power spectrum as the noise model (at low SNR a particle is mostly noise),
            # each particle inserted at its topk orientations weighted by their posterior probability
            if sigma2 is None:
                xs_ = clf._fetch(j[:1024], dev, bs)
                sigma2 = torch.bincount(sh_i, weights=(xs_.abs() ** 2).mean(0).reshape(-1), minlength=nsh)
                sigma2 = (sigma2 / cnt_i).clamp_min(1e-12)
                del xs_
            Ab, llb, _ = global_search(clf, j, torch.eye(3).expand(len(j), 3, 3), t[sel.to(dev)], [V, V],
                                       zeros[:len(j)], res, step, sigma2=sigma2, box=bs, topk=topk)
            wb = torch.softmax(llb, 1)                                                  # (nb, topk)
        else:
            Ab, _, _ = global_search(clf, j, torch.eye(3).expand(len(j), 3, 3), t[sel.to(dev)], [V, V],
                                     zeros[:len(j)], res, step, box=bs)
            Ab, wb = Ab[:, None], torch.ones(len(j), 1, device=dev)
        Vb = Volume(bs, dev)
        for i in range(0, len(j), 1024):
            jj = j[i:i + 1024]
            x = clf._fetch(jj, dev, bs)
            ctf = ctf_2d(clf.ctf_p[jj].to(dev), clf.optics, fy, fx, box_a, bfactor=has_bfactor(clf.ctf_p))
            tt = t[sel[i:i + 1024].to(dev)]
            xs = x * torch.exp(1j * ph * (fx[None, None, :] * tt[:, 0, None, None] + fy[None, :, None] * tt[:, 1, None, None]))
            for q in range(Ab.shape[1]):
                wq = wb[i:i + 1024, q, None, None]
                Vb.insert(xs * ctf * wq, ctf * ctf * wq, Ab[i:i + 1024, q], kmax=min(bs / 2 - 1, box_a / res + 2), ops=ops)
        _regularise_solve(Vb, 0.05)
        Vb.free_acc()
        lowpass(Vb, res, box_a)
        _real_space_constraints(Vb, mask, positive=f < positive, center=True)
        V.ft = (1 - eta) * V.ft + eta * Vb.ft
        lowpass(V, res, box_a) if it == 0 else None
        _live("sgd", it + 1, n_iter, [V], [res], box_a / bs, poses=Ab[:, 0])
    # every particle's orientation in the final map
    A, _, _ = global_search(clf, idx, torch.eye(3).expand(n, 3, 3), t, [V, V], zeros, res_end,
                            global_step(res_end, diam), box=bs)
    log(f"[3d] particle SGD: {n_iter} rounds of {min(batch, n)} particles, {res_start:.0f} -> {res_end:.0f} A "
        f"({since(t0):.1f}s)")
    return V, A
```

</details>

[celeris/abinitio.py lines 4089-4160 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L4089-L4160)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `sym` | C1 | The point group imposed (your choice; never applied unless the user states it). A wrong group gives a symmetric but wrong map. |
| `classes` | all | Which 2D classes (1-based; empty: all populated classes). Include classes of every view you have: missing views leave the map smeared along them, and junk classes can pull the class stage into a wrong model. |
| `start` | auto | particles: the particle route; classes: the class route; auto: particles, except classes for filament segments and for several models with `seeds` independent or consensus. With its defaults the particle route found PfCRT with a Fab in a nanodisc (EMPIAR-10330, 16,905 particles) where the class start gave a wrong map, and a map from raw T20S proteasome picks before any 2D cleaning (EMPIAR-10025); on T20S, apoferritin and INX-6 (EMPIAR-10291) it gave the same refined maps as the class route. At very low signal-to-noise ratio the class averages can find a fold that the particles alone do not: use classes for such data. |
| `start_check` | off | Class route, one model: also make a map by the particle route and let the particles decide between the two (cross-validated fit after a short refinement of each). The class averages can agree with a wrong map when there are few views, junk classes or a near-spherical particle. |
| `n_models` | 1 | > 1: that many maps, the particles classified among them (3D classes). |
| `seeds` | independent | With several models: independent, consensus or joint (above). |
| `max_box` | 0 | Largest map in pixels (0: the 2D run's box). Smaller: less GPU memory, faster, Nyquist coarser. |
| `mask` | auto | auto: a dynamic solvent mask in the refinement once better than 15 Å, as in Refine3D; none: the particle sphere only (the reported resolution is then the corrected FSC in a mask made from the final map). |
| `seed` | 0 | Random seed: run a second seed to see whether the answer repeats. |
| `keep_duplicates` | off | Keep particles picked twice. Off removes them before the half split, since duplicates in different halves inflate the FSC. |
| `gpus` | auto | auto (one free GPU), any:2, all, or a list such as 0,2. |
| `scratch` | auto | Copy the particle stacks to the scratch disk: auto, on, off. |
| `diameter_a` | 0 | Particle route: the particle diameter for the mask and the schedule (0: from the extraction). |
| `band` | standard | Particle route: the resolution band the map is grown in. standard: from diameter / 8 to `sgd_res_end_a`; high: the standard band first, then 5 to 3.5 Å from its map (step 4), for small particles (about 30-100 kDa) whose low-resolution shape does not fix their orientation. One model only. On simulated 41.9 kDa kinase images (20,000 particles at 1.117 Å/px, signal-to-noise ratio 0.01, three random starts per run) the map agreed with the true map to 3.1-3.2 Å (FSC 0.143, five seeds) against 5.5 Å with the standard band (three seeds); at 0.005, 4.3-4.5 Å (three of three seeds) against 6.2-6.8 Å; at 0.003 neither band found the fold. |
| `max_res_a` | 0 | Particle route: the finest resolution loaded (0: Nyquist, but not finer than 6 Å; `band` high: the band's last resolution / 1.2, and a value coarser than that last resolution is refused). |
| `max_particles` | 100,000 | Particle route: at most this many particles at random; enough for a first map, and faster to load. A Refine3D from this job still refines all of the input. |
| `sgd_rounds` | 80 | Particle route: rounds of stochastic projection matching. |
| `sgd_batch_start`, `sgd_batch_end` | 300, 1,000 | Particles per round at the start and at the end. A small batch is the noise that leaves a wrong basin. |
| `sgd_res_start_a`, `sgd_res_end_a` | 0, 10 Å | The resolution of the first round (0: diameter / 8, between 25 and 40 Å) and of the last. |
| `sgd_shift_a` | 0 | How far from the box centre particles are looked for (0: a tenth of the diameter). |
| `sgd_starts` | 3 | Random starts, combined by agreement (C1) or chosen by the held-out fit (above C1). |
| `sgd_positive` | 0.1 | Share of the first rounds in which each batch map is clamped to positive values. Some clamping early helps a random start; on noisy data a long clamp adds positive density everywhere inside the mask and pulls the map towards a round blob. |
| `sgd_center` | mass | How the map is kept centred: mass (each batch map rolled to its centre of mass), shift (moved to where the particles' fitted shifts put it; C1 and Cn only) or none. |
| `sgd_sym_fallback` | on | A Cn run whose C1 map does not show the group also runs with the group imposed from the first round; held-out particles choose (above). |

## Reading the results

- **The map** is a starting model, not a result: expect 8-20 Å.
- **The resolution** is the FSC of two half maps that both grew from one start: the particle route's map at its last
  resolution (`sgd_res_end_a`, 10 Å by default; `band` high: 3.5 Å, and the refinement starts there from that one map,
  so the shared band reaches past it, to 1.15 times its frequency plus three Fourier shells: 2.9 Å at a 143 Å box) or
  the class stage's map. The record takes the resolutions that ran, not the settings. When the FSC crossing lies in
  that shared band, the job says so ("not a test: the halves share the start") and keeps the number for reference
  only: on 6,000 simulated images of pure noise the job reported 10.7-14.8 Å while the maps matched nothing (FSC 0.5
  against the simulated structure at 101-111 Å). The refinement after it ([[Refine3D: gold-standard 3D refinement|refine3d]]) inherits that shared band: its
  half maps are independent only at resolutions finer than the band, and its validation record checks the new
  crossing against it. A refinement that reaches well past the shared band, with a record that does not flag it, is
  the test. With `band` high the band reaches 2.9 Å, so a refinement continued from the job's orientations cannot pass
  it; a refinement of the particles without poses, with the job's map as its reference, searches the orientations
  again and starts a record of its own (EMPIAR-10250, hemoglobin, 20,000 particles: the continued refinement reported
  4.1 Å with the status "unknown", the searched one 9.3 Å, "verified").
- **Reprojections against class averages** (class route): each class average beside the map's projection at its
  orientation. They should match class by class; a class that matches nothing is junk or a view the map gets wrong.
- **The class check** (summary `class_check`, also on every 3D refinement): each 2D class the job used is compared with
  the map's projections over the sphere, after the part that a ball of the particle's size would match is taken out.
  Below 0.6, weighted by particles, the job warns that the map may be wrong. A right map is expected to reach
  $\sqrt{a_p / a_c}$, with $a_p$ and $a_c$ the shares of the matched projection's and of the class's power that are
  angular structure; when that expectation is below 0.6, the check abstains and the job notes that it could not judge
  the map. Near-spherical particles in crowded classes read low on right maps too (apoferritin, EMPIAR-10216, classes
  made during collection: 0.43 measured, 0.38 expected).
- **from_classes.mrc** (class route) is the class stage's map alone: if it already looks like the final map, the
  particles confirmed it; if they differ a lot, the particles corrected it.
- **The symmetry record**: for a Cn run, the log and the summary give the $n$-fold and control scores of the C1 map and,
  when the fallback ran, the held-out fit of both maps and which one was kept.
- **The view distribution** and its warning: under 30 % of directions occupied, or the busiest 10 % of directions
  holding over 60 % of the particles, means a narrow range of views, and the map is smeared along the missing ones.

## Pitfalls

- **A wrong map can look plausible.** Check that a second `seed` gives the same structure, that the symmetry is right
  (a C1 run should show it), and that the refinement after it reaches the resolution the data should allow.
  Pseudo-symmetric particles are the classic trap: solved with the symmetry imposed, they look fine while the
  asymmetric part is averaged away.
- **The hand** is arbitrary; a model or a known feature decides it later ([[VolumeTools: operations on a map|volumetools]] flips it).
- **Junk in the input** pulls both routes towards blobs. Clean the particles in 2D first, or choose good classes.
- **Missing views** cannot be invented: add classes or particles with other views if there are any.

## References

1. Punjani A, Rubinstein JL, Fleet DJ, Brubaker MA (2017) cryoSPARC: algorithms for rapid unsupervised cryo-EM structure determination. *Nature Methods* 14:290-296. [doi:10.1038/nmeth.4169](https://doi.org/10.1038/nmeth.4169)
2. Kimanius D, Dong L, Sharov G, Nakane T, Scheres SHW (2021) New tools for automated cryo-EM single-particle analysis in RELION-4.0. *Biochemical Journal* 478:4169-4185. [doi:10.1042/BCJ20210708](https://doi.org/10.1042/BCJ20210708)
3. Scheres SHW (2012) RELION: Implementation of a Bayesian approach to cryo-EM structure determination. *Journal of Structural Biology* 180:519-530. [doi:10.1016/j.jsb.2012.09.006](https://doi.org/10.1016/j.jsb.2012.09.006)
4. Scheres SHW, Chen S (2012) Prevention of overfitting in cryo-EM structure determination. *Nature Methods* 9:853-854. [doi:10.1038/nmeth.2115](https://doi.org/10.1038/nmeth.2115)
5. Rosenthal PB, Henderson R (2003) Optimal Determination of Particle Orientation, Absolute Hand, and Contrast Loss in Single-particle Electron Cryomicroscopy. *Journal of Molecular Biology* 333:721-745. [doi:10.1016/j.jmb.2003.07.013](https://doi.org/10.1016/j.jmb.2003.07.013)
