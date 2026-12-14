# ModelMorph: an atomic model along a motion

## In plain words

Proteins move, and some analyses produce a short film of such a movement as a series of maps. But the film shows only
soft shapes. It does not say which part turns, around which hinge, or by how much.

This step puts an atomic model into the first frame and lets it follow the film, frame by frame, like a jointed wooden
figure following a flip-book. Larger parts move as a whole, so that noise in one frame cannot bend them. In the end
you can read off which parts moved, how far they turned and where the hinges are.

## The problem

A mode of variation ([[Modes3D and ModeMaps: modes of variation at fixed poses|modes3d]]) is a difference map, usually at 6 to 12 Å. It says *that* density moves and roughly
where, but reading "domain 5 turns 8° about an axis through residue 736" from a sequence of blobs is guesswork. An
atomic model fitted into the consensus map knows the chain, the domains and the hinges; fitted into each frame of the
motion, it turns the blob motion into numbers. **ModelMorph** (*Model along a motion*) takes the frames of a motion (a
series along a mode, the reconstructions in bins along it, or a path drawn through the particles' coordinates in the
volume explorer) and refines your atomic model into each frame, one after the other, each starting from its
neighbour's fit. What comes out is the motion in atomic terms: a multi-model file that plays in ChimeraX with the
maps, how far every residue moves, the rigid bodies of the motion with their rotation angles and screw axes, the hinge
residues, and how well each frame supports the model.

Two things make this hard: the frames are low resolution and noisy, so an unrestrained model follows every bump; and
a domain that turns as a body is a large coordinated move that a local, atom-by-atom refinement makes only slowly.
Flexible fitting of a model into one map is an established technique; here it is done frame by frame along a motion,
with restraints that keep domains whole.

## The idea in simple terms

Think of the frames as the pages of a flip-book drawn in soft pencil, and the model as a jointed wooden figure. On the
first page the figure is posed to match the drawing; on each next page it is moved only as far as the drawing asks,
first by turning its limbs as wholes, then by small adjustments, with springs between neighbouring parts so that a
smudge on the page cannot bend a limb. Reading the figure's poses page by page gives the angles of its joints.

## The model

For each frame the model's coordinates $x$ minimise an energy of three terms:

$$E(x) = E_{\mathrm{geom}}(x) + w_e \sum_{(i,j)} \left(|x_i - x_j| - d_{ij}\right)^2 - w_{\mathrm{map}} \sum_a z_a\, \rho(x_a)$$

- $E_{\mathrm{geom}}$ are the geometry restraints of [[RefineModel: real-space refinement of an atomic model|refinemodel]] (bonds, angles, planes, chirality,
  Ramachandran, clashes).
- The elastic network (Tirion 1996; the Cα network of Atilgan et al. 2001, used here as a restraint as in
  real-space refinement with reference-model restraints) ties every pair of residue atoms (C-alpha; P of nucleic
  acids) closer than `elastic_cutoff_a` to a reference distance $d_{ij}$. Where the frame's density is weak a domain
  then moves as a body with its neighbours; a hinge costs only the few pairs across it.
- The map term is the frame's density, z-scored at the atoms and blurred to the working resolution, weighted by
  each atom's atomic number $z_a$ (relative to the mean), as RefineModel's target (after Phenix real-space
  refinement, Afonine et al. 2018).

The frames' resolution $r$ (`resolution_a`; by default the coarsest resolution at which the modes the frames move
along reproduce between half sets, for bins the coarsest bin's FSC resolution) sets the blur: the fit runs at
$2r$, $1.4r$ and $r$. Bins are reconstructions of their own particles, so their FSC resolution is used even when it
is finer than the Modes3D filter; every frame is fitted at the coarsest bin's resolution, so that the fits and the
displacements between frames are compared at one blur (each bin's own resolution is listed in the frames table, and
the summary's `frames_res_source` states which rule set $r$). Bins that ModelMorph queues itself (`frame_kind` bins)
are loaded to the Modes3D filter, as ModeMaps' `max_res_a` 0 does, so their maps stop near it. The map weight is chosen once, on the first frame fitted, by RefineModel's trials (the largest
whole-model weight that keeps bond and angle deviations and the Ramachandran, clash and rotamer statistics at their
targets), then kept for every frame so the frames are comparable. No rotamer search and no B-factor refinement:
side chains are not defined at these resolutions.

**The rigid stage.** Before the flexible fit of each frame, the model's own compact domains are moved as rigid
bodies. They come from spectral clustering of the C-alpha contact graph (Gaussian weights $e^{-(d/6)^2}$ within
10 Å, sequence neighbours tied strongly; Ng-Jordan-Weiss on the first k eigenvectors of the normalised adjacency) at
the granularities in `rigid_bodies` (2, then 4). Each piece $p$ turns about its centre $c_p$ and shifts:

$$y_a = \exp([\omega_p]_{\times})\,(x_a - c_p) + c_p + t_p$$

with the covalent bonds between pieces as soft springs (sd 0.25 Å) instead of stiff restraints, a weak network
(0.1) and the map blurred to $2r$, by L-BFGS. The flexible fit then mends the links. The stage is undone when the fit
at the frame's own resolution got worse (at 8 Å, bodies fitted to the 16 Å map drifted apart). [[StatePathway: free-energy landscape and pathway|statepathway]] tries
every level in every frame and undoes each level on its own instead. Why it is needed: on simulated frames of
beta-galactosidase (PDB 6CVM) with domain 5 turned by 7.5° at 6 Å, the flexible fit alone recovered 1.6° of it.

**The motion analysis** then reads the fitted trajectory, one point per residue per frame. Between the two most
different frames:

- *Rigid bodies* (after DynDom, Hayward and Berendsen 1998): each residue's local rotation (its 10 Å neighbourhood
  superposed by the Kabsch least-squares fit), clustered by k-means for k = 2 .. `max_domains`; the largest k whose
  bodies all hold >= 5 % of the residues (and >= 12) and turn by at least 2° relative to each other. Each residue is
  then reassigned to the body whose rigid motion moves it best, and labels smoothed over space.
- *Screw motion* of each body relative to the largest (that body superposed first): a rotation $R$ with angle
  $\theta$ about unit axis $u$, a translation $\tau = t \cdot u$ along it, and the axis point $p$ solving

$$(I - R)\, p = t - \tau u$$

- *Strain* per residue: the rms deviation of its neighbourhood after that neighbourhood's own best superposition (0
  in a rigid body). Strained residues are those above median + 4 x 1.4826 x MAD (at least 0.5 Å). A *hinge* is a
  strained residue within 6 residues along its chain of a change of body (between runs of >= 8 residues each);
  strain elsewhere is listed as *flexible*; at 6 Å much of it is the fit's own noise (on the simulated
  beta-galactosidase hinge, about 120 such residues against 3 to 7 at the true hinge).

## The algorithm

1. The frames from the `frames` input: a Modes3D job (a series along `mode`, `n_frames` frames over
   ±`series_range` sd), a ModeMaps series or path (mean + $\sum_k z_k s_k u_k$ at each point, modes low-passed to
   where their halves agree) or ModeMaps bins (the bins' reconstructions). Clusters are refused: they have no order.
2. The model: the `model_job`'s (FitModel / RefineModel) or `model` (a PDB id or file), optional `chains`, waters
   removed; shifted from the map it was fitted to into the frames' frame (box centres put on each other), the frames
   mirrored if the fit placed the model in the mirrored map. A `model` file given with a `model_job` keeps its own
   hand; its frame is the consensus map's or the fit's map's, whichever it fits better in the frame nearest the mean.
3. **Placement check and docking** (`dock`). Before anything is fitted, the model's fit to the frame nearest the mean
   is measured: CC_mask at the frames' resolution (about a second, even for a ribosome). With `dock` auto, a model
   under 0.3 there is docked into that frame by [[FitModel: placing an atomic model in a map|fitmodel]]'s global search (every orientation on a
   super-Fibonacci grid, FFT over translations, both hands); when the mirrored hand wins, every frame is mirrored (z
   about the centre voxel) so that model and maps agree, and the job says so. `always` docks any model; `off` takes it
   as given. A model still under 0.2 is refused with what to do. After the first frame's fit the check is repeated:
   CC_mask under 0.2, or the model moved as one body by more than twice the resolution (rms), stops the job there.
   This matters because a PDB entry is in its deposition's frame, not the frames': a model that is not placed in
   the map (the mitoribosome model PDB 6YWE as deposited, CC_mask $-0.05$ in the mean map of a Modes3D job of
   EMPIAR-10489) is otherwise dragged through empty density in every frame. On that data the global search found the
   placement of a Fit model job (CC_mask 0.76, in the mirrored hand).
4. The order: the frame nearest the mean (latent point 0, the consensus the model was fitted to) first, then
   outwards in both directions, each frame from its neighbour's fitted model.
5. Per frame, at the blurs $2r$, $1.4r$ and $r$: on the first frame a geometry-only start and the weight trials;
   at the first blur the rigid stage (every level in the first frame, the coarsest alone after it), kept only if it
   helped; then L-BFGS on the full energy (`iters` per blur). The frames after the first start from their neighbour's
   fit, already close, so their flexible fit at $2r$ is left out (the rigid stage at $2r$ stays). The network's
   reference distances are those of this frame's rigid-body fit (`elastic_to` fit), of the input model (start) or of
   the previous frame (previous). The input model's helix and strand backbone hydrogen bonds (N to O at 2.9 Å) are
   kept by a robust restraint of fixed weight (a large change costs a bounded amount); restraints on all of a chain's
   atom pairs within 5 Å exist but are off, because at 8 Å they raised the Cα rmsd (1.16 to 1.57 Å) and the
   Ramachandran outliers (0.29 to 1.37 %) on a simulated hinge. The history records the share of the input's hydrogen
   bonds still under 3.5 Å in each frame.
6. Geometry statistics per frame; with `validate`, CC_mask at the frame's resolution, mean Q-score (Pintilie et al. 2020) and per-residue CC
   ([[ModelValidate: how well an atomic model explains a map|modelvalidate]]).
7. The motion analysis (domains found, `chains`, or your residue ranges in `domains`), the files and warnings.

## In the code

One frame after another, each from its neighbour: look for `frame_order`, the blur `levels`, the rigid stage under
`if k == 0 and doms:` with its keep-or-undo test (`gain`), and the flexible `mr.lbfgs`:

<details><summary><code>celeris.modelmorph.morph</code> · celeris/modelmorph.py:714 · 200 lines</summary>

```python
def morph(model, frames: list, res_a: float, anchor: int = 0, w_elastic: float = 1.0, elastic_to: str = "start",
          cutoff_a: float = ELASTIC_CUTOFF_A, map_weight: float | None = None, iters: int = 200, trial_iters: int = 25,
          weight_grid=None, rigid_levels=RIGID_LEVELS, rigid_iters: int = 100, coarse_steps: bool = True,
          link_sigma: float = LINK_SIGMA_A, rigid_blur: float = 2.0, link_max_a: float = LINK_MAX_A,
          rigid_check: bool = True, min_cc: float | None = MIN_CC, device=None, min_body_res: int = 0,
          rigid_per_level: bool | None = None, stop_a: float | None = None, skip_coarse: bool | None = None,
          ss_weight: float | None = None, reference_weight: float | None = None, log=print) -> dict:
    """The model (a modelval.Model, hydrogens dropped) refined into each frame: frames = [(map (z, y, x), apix,
    origin_a)], every map in the model's frame. Each frame, from the input (the anchor) or its neighbour's fit:
    (1) the model's structural domains (structural_domains at the granularities rigid_levels, coarse to fine) moved as
    rigid bodies against the map blurred to 2x the resolution - soft links between bodies, a weak network, no clashes;
    every level in the first frame (from the input: perhaps a large jump), the coarsest alone in the frames after it
    (coarse_steps: small steps, where the finer bodies only bent the static part - RIGID_LEVELS' numbers; False: every
    level in every frame, for large steps such as StatePathway's state - saddle - state); the stage is undone when it
    lowers the fit at the frame's own resolution (rigid_check) - level by level, the others kept, with rigid_per_level
    (default: when coarse_steps is off); levels after the first whose bodies would average fewer than min_body_res
    residues are left out (MIN_BODY_RES);
    (2) the flexible fit (geometry + elastic network + map) at 2x, 1.4x and 1x the resolution (in pieces of
    STOP_CHUNK iterations, stopped once a piece moves the C-alphas less than stop_a A rms; skip_coarse: the frames
    after the first without the 2x level). The network's
    distances: elastic_to "fit" (this frame's rigid-body fit: the bodies keep their shape, their interfaces may
    change), "start" (the input model) or "previous" (the frame it starts from). Returns {xyz: [F arrays (n, 3)],
    model (the atoms, frame 0's coordinates), weight, pairs, history, domains}."""
    from . import gpu
    from . import modelrefine as mr
    from . import modelval as mv
    from . import restraints as rs
    t0 = time.perf_counter()
    dev = device or mv._dev()
    if gpu.is_gpu(dev):
        from .engine import cap_memory
        cap_memory(dev)
    if mv.has_alternates(model):                   # (restraints.build takes one position per atom: run_model_morph
        model = mv.one_conformer(model)            #  has chosen already; other callers get the same choice)
    T = rs.build(model)
    log(f"[morph] {rs.describe(T)}")
    res = residue_atoms(mv.subset(T.model, np.arange(T.n)))
    energy = mr.Energy(T, dev)
    x_start = torch.as_tensor(T.x0, device=dev)
    pairs = _elastic(energy, x_start, res["idx"][res["poly"]], cutoff_a, w_elastic) if w_elastic > 0 else 0
    log(f"[morph] elastic network: {pairs:,} pairs of {int(res['poly'].sum()):,} residues within {cutoff_a:g} A, "
        f"weight {w_elastic:g}, to the {elastic_to}")
    w_ss = SS_WEIGHT if ss_weight is None else float(ss_weight)
    w_rf = REFERENCE_WEIGHT if reference_weight is None else float(reference_weight)
    energy.extra, rcount = restraint_terms(T, x_start, dev, w_ss, w_rf)
    from .modelrestr import ss_hbonds
    hb0 = [(o, n) for o, n, _d in ss_hbonds(T.x0, mv.subset(T.model, np.arange(T.n)))]   # the input's, measured per frame
    if energy.extra is not None:
        log(f"[morph] restraints of the input model: {rcount['ss_hbonds']:,} helix / strand H-bonds (weight {w_ss:g}), "
            f"{rcount['reference_pairs']:,} reference pairs (weight {w_rf:g})")
    t_map = dict(bond=mr.TARGET_BOND, angle=mr.TARGET_ANGLE, rama_loss=mr.RAMA_LOSS)
    doms = structural_domains(T.x0[res["idx"]], res["chain"], tuple(rigid_levels)) if rigid_levels and rigid_iters > 0 else []
    small = [d for d in doms[1:] if len(d) / (int(d.max()) + 1) < min_body_res]
    if small:
        log(f"[morph] rigid stage: {', '.join(str(int(d.max()) + 1) for d in small)} bodies left out (under "
            f"{min_body_res} residues a body)")
        doms = [doms[0]] + [d for d in doms[1:] if len(d) / (int(d.max()) + 1) >= min_body_res]
    if elastic_to == "fit" and pairs and not doms:
        log("[morph] no rigid stage: the network's distances are each frame's start (elastic_to fit = previous; a fit as "
            "one body changes no distance)")
    if doms:
        log(f"[morph] rigid stage: the model's structural domains, {' then '.join(str(d.max() + 1) for d in doms)} bodies "
            f"(sizes {', '.join('/'.join(str(c) for c in np.bincount(d)) for d in doms)} residues)")
    xyz = [None] * len(frames)
    hist = []
    w = map_weight
    ca_idx = torch.as_tensor(res["idx"][res["poly"]], device=dev)
    from . import progress
    steps = progress.Steps(len(frames), "frames", tag="[morph]", what="frame")

    def stage(f, what):                     # a frame of a ribosome takes many minutes: say where it is
        log(f"[morph] frame {f + 1}/{len(frames)}: {what} ({time.perf_counter() - t0:.0f} s)")
    for i_f, (f, src) in enumerate(frame_order(len(frames), anchor)):
        v, apix, origin = frames[f]
        x = x_start if src < 0 else torch.as_tensor(xyz[src], device=dev, dtype=torch.float32)
        if elastic_to in ("previous", "fit") and src >= 0 and pairs:
            _set_reference(energy, x)
        # what the network's distances are this frame: "fit" without a kept rigid stage is the frame's start (a fit as
        # one body moves no distance: the network's pairs are rigid-invariant) - the previous frame, the input's for
        # the first
        ref_kind = elastic_to if elastic_to != "fit" else ("previous" if src >= 0 else "start")
        levels = [2 * res_a, 1.4 * res_a, res_a]
        skip0 = bool(SKIP_COARSE if skip_coarse is None else skip_coarse) and src >= 0
        if src < 0:
            stage(f, f"geometry alone ({T.n:,} atoms)")
            x = mr.lbfgs(energy, x, None, 0.0, trial_iters * 2)          # geometry alone first (RefineModel's start)
        h = dict(frame=f, start=src)
        last = None
        for k, lres in enumerate(levels):
            t_l = time.perf_counter()
            level = mr.MapLevel(v, apix, origin, lres, x, dev)
            h["map_level_s"] = round(h.get("map_level_s", 0.0) + time.perf_counter() - t_l, 2)
            if w is None or (src < 0 and map_weight is None):
                grid = tuple(weight_grid or mr.WEIGHT_GRID) if last is None else tuple(last * q for q in mr.NEAR)
                stage(f, f"map weight: {len(grid)} trials at {lres:.1f} A")
                last, tr = mr._pick_weight(energy, x, level, grid, t_map, trial_iters, None, None)
                h.setdefault("trials", []).append(dict(res=round(lres, 2), weight=last, trials=tr))
                if k == len(levels) - 1:
                    w = last
                wk = last
            else:
                wk = w
            if k == 0 and doms:
                saved = (energy.ref, energy.w_ref)
                if energy.ref is None:
                    _elastic(energy, x, res["idx"][res["poly"]], cutoff_a, RIGID_ENM)
                else:
                    _set_reference(energy, x)
                    energy.w_ref = RIGID_ENM
                x_in = x
                rlevel = level if abs(rigid_blur - 2.0) < 1e-6 else mr.MapLevel(v, apix, origin, rigid_blur * res_a, x, dev)
                stretch_all = 0.0
                bd = energy.tt.bonds
                # kept only when the bodies stayed joined and the fit at the frame's own resolution rose: at 8 A the
                # bodies fitted to the 16 A map drifted apart (rmsd 4.2 A against 1.3 without the stage). per_level
                # (every level in every frame): each level on its own, the next starting from the last kept one - one
                # level that lowers the fit must not take the good moves of the others with it (6CVM hinge through
                # StatePathway: 8 bodies -370 to -440 after +80 to +250 for 2, the whole stage undone); else the stage as
                # a whole (ModelMorph's frames: per level the same at 6 A, at 8 A 3 of 4 arms 0.1-0.7 deg worse)
                per_level = (not coarse_steps) if rigid_per_level is None else bool(rigid_per_level)
                fine = mr.MapLevel(v, apix, origin, res_a, x_in, dev)
                fit_in = float((energy.zs * fine.rho(x_in)).sum())
                fit_prev, levels_done = fit_in, []
                for d in (doms if src < 0 or not coarse_steps else doms[:1]):
                    stage(f, f"{int(d.max()) + 1} rigid bodies at {rigid_blur * res_a:.1f} A")
                    lab = torch.as_tensor(d[res["atom_res"]], device=dev)
                    x_lv = x
                    x = rigid_pieces(energy, x, rlevel, wk, d[res["atom_res"]], rigid_iters, link_sigma, clashes=False)
                    cross = lab[bd[:, 0]] != lab[bd[:, 1]]
                    stretch = float(((x[bd[cross, 0]] - x[bd[cross, 1]]).norm(dim=1) - energy.tt.bond_d[cross]).abs().max()) \
                        if bool(cross.any()) else 0.0
                    stretch_all = max(stretch_all, stretch)
                    fit_now = float((energy.zs * fine.rho(x)).sum())
                    kept = not (per_level and rigid_check) or (fit_now >= fit_prev and stretch <= link_max_a)
                    levels_done.append(dict(bodies=int(d.max()) + 1, gain=round(fit_now - fit_prev, 2), kept=kept,
                                            moved_a=round(float((x - x_lv).norm(dim=1).pow(2).mean().sqrt()), 3)))
                    if kept:
                        fit_prev = fit_now
                    else:
                        x = x_lv
                gain = fit_prev - fit_in
                del fine
                h.update(rigid_gain=round(gain, 2), rigid_link_max_a=round(stretch_all, 2), rigid_levels=levels_done)
                if not per_level and rigid_check and (gain < 0 or stretch_all > link_max_a):
                    x = x_in
                    for p in levels_done:
                        p["kept"] = False
                if not any(p["kept"] for p in levels_done):
                    h["rigid_kept"] = False
                stage(f, "rigid levels " + ", ".join(f"{p['bodies']} {'kept' if p['kept'] else 'undone'} "
                                                     f"({p['gain']:+.3g}, {p['moved_a']:.2f} A)" for p in levels_done))
                energy.ref, energy.w_ref = saved
                if elastic_to == "fit" and pairs:
                    _set_reference(energy, x)
                    if any(p["kept"] for p in levels_done):
                        ref_kind = "fit"
            if k == 0 and skip0:
                del level
                continue
            stage(f, f"flexible fit at {lres:.1f} A, weight {wk:.3g}")
            x, n_it = _flexible(mr, energy, x, level, wk, iters, ca_idx, STOP_A if stop_a is None else stop_a)
            h.setdefault("iterations", []).append(n_it)
            del level
        g = mr.validate_fast(energy.tt, x)
        h.update(elastic_reference=ref_kind if pairs else None)
        hk = hbonds_kept(T, hb0, x.detach().cpu().numpy())
        h.update(hbonds_kept=None if hk is None else round(hk, 4))
        h.update(weight=w, bond_rmsd=round(g["bond_rmsd"], 4), angle_rmsd=round(g["angle_rmsd"], 2),
                 rama_outliers_pct=round(g["rama_outliers_pct"], 2), clash_score_riding=round(g["contact_score_riding"], 1),
                 moved_from_start_a=round(float((x - x_start).norm(dim=1).pow(2).mean().sqrt()), 3),
                 seconds=round(time.perf_counter() - t0, 1))
        xyz[f] = x.detach().cpu().numpy().astype(np.float64)
        if src < 0 and min_cc is not None:
            # fail fast: a model that does not fit the first frame, or slid away as one body, will not fit the others
            mf = mv.subset(T.model, np.arange(T.n))
            mf.xyz = xyz[f]
            q = placement(mf, v, apix, origin, res_a)
            rm = rigid_move(T.x0[res["idx"]], xyz[f][res["idx"]])
            h.update(cc_mask=round(q["cc_mask"], 4), rigid_move_a=round(rm["rms_a"], 2))
            log(f"[morph] frame {f + 1} fitted: CC_mask {q['cc_mask']:.3f}; as one body the model moved {rm['rms_a']:.1f} A "
                f"rms ({rm['angle_deg']:.1f} deg, centre {rm['shift_a']:.1f} A)")
            if not q["cc_mask"] >= min_cc:
                raise RuntimeError(f"stopped after the first frame: the model fits frame {f + 1} with CC_mask "
                                   f"{q['cc_mask']:.2f} (under {min_cc}) - it is not in these frames (placement, hand, "
                                   f"chains?); the other frames were not fitted")
            if rm["rms_a"] > MAX_ANCHOR_MOVE * res_a:
                raise RuntimeError(f"stopped after the first frame: the fit moved the model as one body by {rm['rms_a']:.0f} A "
                                   f"rms ({rm['angle_deg']:.0f} deg, centre {rm['shift_a']:.0f} A), more than "
                                   f"{MAX_ANCHOR_MOVE:g} x the {res_a:.1f} A resolution - it was not where the density is "
                                   f"(dock it into the consensus map first); the other frames were not fitted")
        hist.append(h)
        steps(i_f + 1)
        log(f"[morph] frame {f + 1}/{len(frames)} (from {'the input' if src < 0 else f'frame {src + 1}'}): weight {w:.3g}, "
            f"moved {h['moved_from_start_a']:.2f} A rms from the start, bonds {h['bond_rmsd']:.4f}, angles "
            f"{h['angle_rmsd']:.2f} ({h['seconds']} s){steps.tail()}")
    if gpu.is_gpu(dev):
        gpu.empty_cache()
    m0 = mv.subset(T.model, np.arange(T.n))
    return dict(xyz=xyz, model=m0, weight=w, pairs=pairs, history=hist, residues=res, domains=doms,
                start=T.x0.astype(np.float64), seconds=round(time.perf_counter() - t0, 1))
```

</details>

[celeris/modelmorph.py lines 714-913 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelmorph.py#L714-L913)

The rigid-body stage: rotation vectors scaled by each piece's radius, `matrix_exp` of the skew matrix, soft springs
across piece boundaries:

<details><summary><code>celeris.modelmorph.rigid_pieces</code> · celeris/modelmorph.py:583 · 51 lines</summary>

```python
def rigid_pieces(energy, x: torch.Tensor, level, w_map: float, piece: np.ndarray, iters: int = 100,
                 link_sigma: float = LINK_SIGMA_A, clashes: bool = True) -> torch.Tensor:
    """Each piece moved as a rigid body (rotation about its centre + shift) against the map, the elastic network and
    clashes, the covalent bonds between pieces as soft springs (sd link_sigma A) instead of their stiff restraints -
    the flexible fit then mends them. Rigid pieces are needed because the flexible fit alone moves a domain as a whole
    only slowly, and stiff bonds between pieces leave them a narrow valley: beta-gal's domain 5 turned 7.5 degrees at
    6 A came back as 1.6 degrees from the flexible fit, 1.3 from the true two bodies with their stiff linker bond."""
    from .modelrefine import REFRESH
    dev = x.device
    p = torch.as_tensor(piece, device=dev, dtype=torch.long)
    P = int(piece.max()) + 1
    cnt = torch.zeros(P, device=dev).index_add_(0, p, torch.ones(len(p), device=dev)).clamp_min(1)
    c = torch.zeros(P, 3, device=dev).index_add_(0, p, x) / cnt[:, None]
    r0 = x - c[p]
    rad = (torch.zeros(P, device=dev).index_add_(0, p, (r0 ** 2).sum(1)) / cnt).sqrt().clamp_min(3.0)
    u = torch.zeros(P, 3, device=dev, requires_grad=True)       # rotation vector x piece radius (A at the rim)
    t = torch.zeros(P, 3, device=dev, requires_grad=True)
    zero = torch.zeros(P, device=dev)
    bd = energy.tt.bonds
    cross = p[bd[:, 0]] != p[bd[:, 1]]
    la, lb, l0 = bd[cross, 0], bd[cross, 1], energy.tt.bond_d[cross]

    def coords():
        w = u / rad[:, None]
        K = torch.stack([zero, -w[:, 2], w[:, 1], w[:, 2], zero, -w[:, 0], -w[:, 1], w[:, 0], zero], 1).view(P, 3, 3)
        R = torch.linalg.matrix_exp(K)
        return torch.einsum("nij,nj->ni", R[p], r0) + c[p] + t[p]
    opt = torch.optim.LBFGS([u, t], lr=1.0, max_iter=REFRESH, history_size=30, line_search_fn="strong_wolfe",
                            tolerance_grad=1e-4, tolerance_change=1e-7)
    zs = energy.zs

    names = ("nonbonded", "reference") if clashes else ("reference",)

    def soft(y):
        e = ((((y[la] - y[lb]).norm(dim=1) - l0) / link_sigma) ** 2).sum()
        tm = energy.some_terms(y, names)        # within a piece nothing changes: only clashes and springs count
        return e + sum(tm.values())

    def closure():
        opt.zero_grad()
        y = coords()
        e = soft(y) - w_map * (zs * level.rho(y)).sum()
        e.backward()
        return e
    done = 0
    while done < iters:
        if clashes:
            energy.refresh(coords().detach())
        opt.step(closure)
        done += REFRESH
    return coords().detach()
```

</details>

[celeris/modelmorph.py lines 583-633 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelmorph.py#L583-L633)

The model's own domains from its contact graph:

<details><summary><code>celeris.modelmorph.structural_domains</code> · celeris/modelmorph.py:534 · 47 lines</summary>

```python
def structural_domains(ca: np.ndarray, chain: np.ndarray, ks=(2, 4, 8), min_res: int = 30, seed: int = 0) -> list:
    """The model's own compact domains at several granularities (spectral clustering of the C-alpha contact graph:
    Gaussian weights within 10 A, chain neighbours tied strongly; Ng-Jordan-Weiss on the first k eigenvectors of the
    normalised adjacency), each a residue label array; clusters under min_res residues go to their most connected
    neighbour. The motion's bodies are looked for among them - a hinge between structural domains is the common case;
    a body inside a domain is left to the flexible fit."""
    from scipy.sparse import coo_matrix, diags
    from scipy.sparse.linalg import eigsh
    from scipy.spatial import cKDTree
    n = len(ca)
    if n < 2 * min_res:
        return []
    pairs = cKDTree(ca).query_pairs(10.0, output_type="ndarray")
    w = np.exp(-((np.linalg.norm(ca[pairs[:, 0]] - ca[pairs[:, 1]], axis=1) / 6.0) ** 2))
    seq = np.flatnonzero((chain[1:] == chain[:-1]) & (np.linalg.norm(ca[1:] - ca[:-1], axis=1) < 4.5))
    a = np.concatenate([pairs[:, 0], seq])
    b = np.concatenate([pairs[:, 1], seq + 1])
    ww = np.concatenate([w, np.full(len(seq), 2.0)])
    A = coo_matrix((np.concatenate([ww, ww]), (np.concatenate([a, b]), np.concatenate([b, a]))), shape=(n, n)).tocsr()
    deg = np.asarray(A.sum(1)).ravel() + 1e-9
    Dm = diags(1 / np.sqrt(deg))
    kmax = min(max(ks), n // min_res)
    if kmax < 2:
        return []
    _, vec = eigsh(Dm @ A @ Dm, k=kmax, which="LA", tol=1e-6, maxiter=5000, v0=np.ones(n) / np.sqrt(n))
    vec = vec[:, ::-1]
    out = []
    for k in ks:
        if k > kmax:
            break
        Y = vec[:, :k] / (np.linalg.norm(vec[:, :k], axis=1, keepdims=True) + 1e-12)
        lab, _ = _kmeans(Y, k, seed)
        for _ in range(k):                                   # small clusters into their best-connected neighbour
            cnt = np.bincount(lab, minlength=k)
            small = [c for c in range(k) if 0 < cnt[c] < min_res]
            if not small:
                break
            c = small[0]
            m = lab == c
            link = np.asarray(A[m].sum(0)).ravel()
            tot = np.bincount(lab, weights=link, minlength=k)
            tot[c] = -1
            lab[m] = int(np.argmax(tot))
        _, lab = np.unique(lab, return_inverse=True)
        if lab.max() >= 1 and not any(np.array_equal(lab, o) for o in out):
            out.append(lab)
    return out
```

</details>

[celeris/modelmorph.py lines 534-580 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelmorph.py#L534-L580)

Domains of the motion from clustered local rotations, with DynDom's size and angle criteria:

<details><summary><code>celeris.modelmorph.find_domains</code> · celeris/modelmorph.py:260 · 32 lines</summary>

```python
def find_domains(P: np.ndarray, Q: np.ndarray, max_domains: int = 4, min_res: int | None = None,
                 min_deg: float = MIN_DOMAIN_DEG, radius: float = STRAIN_RADIUS_A, seed: int = 0) -> dict:
    """Rigid bodies of a motion P -> Q (residue points): each residue's local rotation (its neighbourhood superposed),
    clustered (k-means, k = 1 .. max_domains: the largest k whose bodies all hold min_res residues and rotate at least
    min_deg relative to each other, as DynDom's criteria), labels smoothed over space. Returns labels (0 = the largest
    body) and the local rotations."""
    n = len(P)
    min_res = max(MIN_DOMAIN, int(MIN_DOMAIN_FRAC * n)) if min_res is None else min_res
    nbr = neighbours(P, radius)
    rv = local_rotations(P, Q, nbr)
    best = np.zeros(n, int)
    for k in range(2, max_domains + 1):
        if n < k * min_res:
            break
        lab, _ = _kmeans(rv, k, seed)
        lab = _smooth_labels(_rigid_assign(P, Q, lab, k), nbr)
        cnt = np.bincount(lab, minlength=k)
        if (cnt < min_res).any():
            continue
        ok = True
        bodies = [np.flatnonzero(lab == j) for j in range(k)]
        for a in range(k):
            for b in range(a + 1, k):
                m = relative_motion(P[bodies[a]], Q[bodies[a]], P[bodies[b]], Q[bodies[b]])
                if m["angle_deg"] < min_deg:
                    ok = False
        if ok:
            best = lab
    order = np.argsort(-np.bincount(best))                  # 0 = the largest
    remap = np.empty_like(order)
    remap[order] = np.arange(len(order))
    return dict(labels=remap[best], rotations=rv)
```

</details>

[celeris/modelmorph.py lines 260-291 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelmorph.py#L260-L291)

A rigid motion as a screw (angle, axis, translation along it, a point on the axis):

<details><summary><code>celeris.modelmorph.screw</code> · celeris/modelmorph.py:127 · 13 lines</summary>

```python
def screw(R: np.ndarray, t: np.ndarray) -> dict:
    """The motion x -> R x + t as a screw: angle (deg), unit axis, translation along it (A), the point of the axis
    nearest the origin (A)."""
    rv = rotvec(R)
    ang = float(np.linalg.norm(rv))
    if ang < 1e-6:
        n = float(np.linalg.norm(t))
        return dict(angle_deg=0.0, axis=(t / n).tolist() if n > 0 else [0.0, 0.0, 1.0], translation_a=n, point=None)
    u = rv / ang
    along = float(t @ u)
    p = np.linalg.lstsq(np.eye(3) - R, t - along * u, rcond=None)[0]
    p = p - (p @ u) * u
    return dict(angle_deg=ang, axis=u.tolist(), translation_a=along, point=p.tolist())
```

</details>

[celeris/modelmorph.py lines 127-139 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelmorph.py#L127-L139)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `model` | (none) | The model: a PDB ID or file; empty: the model input's (a Fit model or Refine model job). |
| `chains` | (all) | The chains used; a large model fits faster with only the chains around the motion. |
| `drop_chains` | (none) | Chains left out (partners the frames do not hold); auto: the chains found absent from the frame nearest the mean after placement. A morph pulls a chain without density into its neighbours'. |
| `dock` | auto | auto: dock the model into the frame nearest the mean when it is not placed there (CC_mask under 0.3), both hands; always; off (use as given; refused when it does not fit). |
| `frame_kind`, `n_bins` | series, 4 | Frames from the input as given (series: a fast preview, not cross-validated) or, on a Modes3D input, bins: a ModeMaps job of `n_bins` bins along `mode` is queued and its reconstructed bin maps are fitted (half maps: the noise floor of *What changes*). |
| `mode`, `n_frames`, `series_range` | 0, 10, 2 | A Modes3D (or series) input: which mode (0: the mode of a one-mode series, else mode 1; a series of several modes without mode 1 is refused until one of its modes is given), and the series made along it (frames over $\pm$ range standard deviations). |
| `resolution_a` | 0 | The frames' resolution, the blur of the map target (Å; 0: from the modes' half-set agreement, or the bins' FSC). |
| `elastic_weight` | 1.0 | The brake: 0 lets the model follow every bump of a noisy frame; larger keeps bodies stiff. On a simulated rigid hinge, 0 to 10 gave the same angles. |
| `elastic_to` | fit | The network's distances: fit (this frame's rigid-body result: bodies keep their shape, interfaces may change), start, or previous. Without a rigid stage, fit is the frame's start, and the history says so (`elastic_reference`). |
| `elastic_cutoff_a` | 10 | Residue pairs closer than this are tied (Å). |
| `map_weight` | 0 | 0: chosen by trials on the first frame, then fixed. |
| `iters` | 200 | L-BFGS iterations per blur and frame (100 lagged behind a 10° turn). |
| `rigid_bodies` | 2,4 | The rigid stage's granularities, coarse to fine; empty: off. On the simulated 7.5° turn at 6 Å: 2 then 4 bodies gave 6.75°, 2 alone 5.28°, 4 alone 6.36°. |
| `domains` | auto | The analysis' bodies: auto (from the motion), chains, or residue ranges "A:1-200, A:300-350; A:201-299; B". |
| `max_domains` | 4 | The most bodies the automatic analysis finds. |
| `validate` | on | CC_mask and Q-scores per frame ([ModelValidate: how well an atomic model explains a map](modelvalidate)). |
| `fit_half` | auto | auto: when every frame has half maps (ModeMaps bins), the model is fitted to half map 1 of every frame and half map 2 is free (`cc_mask_free`, `q_mean_free` per frame; summary `cross_validation`); 1 or 2: that half; full: the full frames. Series and paths are made from the full set: not cross-validated. When the docking search or `drop_chains` auto used the anchor frame's full map, the other half is not free: its scores are `cc_mask_other`, `q_mean_other`, `cross_validation.tested` is false and the frames are labelled "not cross-validated" (as with `validate` off). |
| `truncate` | off | The frames' models written with side chains removed: cb (kept to Cβ) or ca (a Cα trace; frames of 8 to 20 Å carry no side chains). |
| `gpus` | auto | The GPU used. |

## Reading the results

- **The angles are a lower bound.** On a simulated hinge (beta-galactosidase, PDB 6CVM, domain 5 turned by 15°) the
  job recovers the turn within 0.1° from frames made as maps at 4 Å and 0.5°
  at 8 Å, and finds the hinge residues; on noisy 8 Å frames it can lose a frame. Through simulated particles
  and Modes3D it found the right domain and hinge but under-read the motion: bins along the mode gave 8° of 12°, a
  series along the mode 5.5 of 12 (a series' frames are blends of two states). Read the domains and hinges
  as the result and the angles as at least that large.
- **A jump warning** (one step between frames more than 4x the median step) means the frames fade density from one
  place to another rather than move it - what a linear mode does with a motion larger than the resolution. More
  frames, bins, or a path through the particles' own coordinates show it better.
- **A noise warning** names modes the frames move along that do not reproduce between half sets: a model fitted to
  a noise mode moves too, and means nothing. Check [[Modes3D and ModeMaps: modes of variation at fixed poses|modes3d]]'s half-set |cc| first.
- **Fit per frame.** A frame whose CC_mask is more than 0.1 under the median is named: the density there does not
  support the model. The per-residue CC (on the page and in displacement.csv) shows which region.
- **Files**: morph.cif / morph.pdb (one model per frame, displacement from frame 1 in the B-factor column),
  frames/frame_NN.pdb and .mrc, morph.cxc (plays models and maps together; open it from the job folder),
  displacement.csv (per residue from frame 1 and from the previous frame), morph.json (bodies per frame).

## What changes between frames

The job compares its frames when it finishes, with the package's own interface and bond rules: the PISA rules of
[[Interfaces: buried surface, energies and bonds between the chains of a model|interfaces]] (Krissinel & Henrick 2007, through the fastPISA port) and the Studio's contact rule (ChimeraX's,
Pettersen et al. 2021). The results are data/jNNN_contacts.json (overview: interfaces per frame and the ends compared)
and data/jNNN_contacts_fAA_fBB.json / .csv for the first frame against the last, the first against the anchor frame (the
frame nearest the mean, fitted first) and the anchor against the last. The page's *What changes* card compares any two
frames on request (computed on the CPU from frames/frame_NN.pdb and kept in data/NNN/contacts/), and *Frame by frame…*
lists every neighbouring pair. Jobs that finished before this comparison existed get it on request, without a noise
floor. A comparison that no file holds yet is computed by a separate process (`python -m celeris.morphcontacts ROOT JOB`,
one per job at a time; for a model of 16,000 atoms and 10 frames about 100 s on one CPU thread); the card shows the
estimated time left and fills when the result is there, while the 3D view and the player work as usual.

- **Interfaces per frame**: [[Interfaces: buried surface, energies and bonds between the chains of a model|interfaces]]' analysis of every frame twice, between the rigid bodies of the motion
  (each atom labelled by its body; antecedent atoms of the angle test still follow the chains) and between the chains:
  buried area, $\Delta G$, hydrogen bonds and salt bridges per body pair and per chain pair, drawn against the frame.
  Bodies come first on the card.
- **Hydrogen bonds and salt bridges**: PISA's rules over the whole model: donor and acceptor at most 3.89 Å apart, every
  antecedent at 90° or more, donor and acceptor capacities; salt bridges between opposite charges within 4.0 Å.
- **Contacts**: ChimeraX's: two atoms of different residues whose van der Waals overlap is at least $-0.4$ Å (0.4 Å
  more for a donor-acceptor pair), atoms four or fewer bonds apart left out.
- **Top movers**: residues ranked by the displacement of their C$\alpha$ atom (P or C4' of nucleotides) between the two
  frames, in the frames' common map frame as in displacement.csv; the largest per chain and per rigid body.

With $d_1$ and $d_2$ the measure in the two frames, $c$ the cutoff and $m$ = 1 Å the margin, a pair is gained when it is
a bond (or contact) in the second frame and $d_1 \geq c + m$ in the first, lost the other way round, and kept when it is
one in both. A pair that crosses $c$ by less than the margin is counted as near the cutoff and not listed. The margin is
not calibrated; where a noise floor exists it decides instead.

**The noise floor.** When the frames are reconstructed with half maps (ModeMaps bins, `fit_half` auto: each frame fitted
to one half map), the job fits the model once more to the other half map of the anchor frame, from the same start with
the same weight, and compares the two fits of one frame as it compares two frames. Their spread is the floor: the 95th
percentile of the distance change of backbone and of side-chain pairs, of the C$\alpha$ pair distances, of each residue's
C$\alpha$ position and of each interface's buried area. Every change carries its size against the floor (`vs_floor`); a
change below it is "within noise" and not a finding. Frames of a series or of a path have no independent halves: the
result says "not cross-validated, no noise floor", and only changes carried by the backbone (both atoms backbone, or a
C$\alpha$ pair moving by more than the C$\alpha$ pair floor, else 1 Å) are findings.

**Side chains.** The fit makes no rotamer search, and a map coarser than 4 Å does not place side chains: at such
resolutions side-chain hydrogen bonds and salt bridges are marked "model only" and hidden on the page unless asked for.
The comparison repeats the job's own warnings: when the motion does not reproduce between half sets, every change in
the list may be noise.

**Frames from.** `frame_kind` series (the default) fits the frames the input gives; on a Modes3D input `frame_kind` bins
queues a ModeMaps job of `n_bins` bins along the chosen mode (reconstructed from the particles in each bin, half maps
kept) and fits its bin maps with `fit_half` auto. A series job's page offers *Remake with reconstructed frames*, which
makes such a job with the same settings. Results are labelled "series (not cross-validated)" or "bins (reconstructed,
cross-validated)".

**States of a pathway.** A [[StatePathway: free-energy landscape and pathway|statepathway]] job as the input gives its states as the frames: each state's core particles
reconstructed from their own half sets (its classNN maps), in the order of its route (the minimum free-energy path,
turned by the user's anchor when one is set), each labelled with its population. The anchor frame is the pathway's
reference state. As with bins, the fit is cross-validated and the changes get a noise floor; each comparison between
two frames is given as "state i (p %) → state j (p %), ΔG ± error", with the barrier when j is the next state on the
route, and the page draws the landscape with the frames on it. A pathway made without reconstructions gives the latent
model's maps at the states' centres: no half maps, no floor. A pathway given a model queues this job itself when it
runs (the one place where the states get models); the pathway page's *Models of the states* makes it for a pathway run
without one. A pathway that found one state has no states to order, but the motion within its basin is still there:
its frames are then those of its latent model along the pathway's mode - the ModeMaps job it was run on, or bins along
that mode of its Modes3D job (an existing bins job along the mode is reused) - and the page says so. The frames are
then bins, not states with populations and free energies. A one-state landscape over several modes does not say which
mode to follow; there the Modes3D job is chosen as the frames with the mode.

On one of our jobs of 10 frames of a series at 6.0 Å (18 chains, 2,058 residues, 15,930 atoms; largest displacement
3.5 Å, along a mode that did not reproduce between half sets; no floor), frame 1 to frame 10 kept 2,071 hydrogen bonds,
gained 28 (10 carried by the backbone, 18 side chain only) and lost 16 (5 backbone), with 532 near the cutoff; salt
bridges 55 kept, 1 gained (backbone); contacts 4,240 kept, 49 gained (23 backbone) and 28 lost (13 backbone). The one
interface between the two bodies buried 3,700 Å² in frame 1 and 3,793 Å² in frame 10 ($\Delta G$ $-38.1$ and $-40.5$
kcal/mol, 50 and 47 hydrogen bonds). Bonds and contacts took 0.4 s per frame and the two interface analyses 3.4 s per
frame on 4 CPU threads.

<details><summary><code>celeris.morphcontacts.floor_of</code> · celeris/morphcontacts.py:498 · 27 lines</summary>

```python
def floor_of(F1: Frame, F2: Frame, meta: dict | None, frame: int, half: int, interfaces=None, res_a=None) -> dict:
    """The noise floor: the comparison of two fits of one frame, to its half map `half` (the job's) and to the other -
    the same start, settings and map weight, only the map's noise differs. interfaces: interfaces_of for both fits."""
    c = compare(F1, F2, meta, res_a, frames=(frame, frame))
    sp = c["_spread"]
    delta = {k: (round(float(np.percentile(v, FLOOR_PCT)), 3) if len(v) else None) for k, v in sp["delta"].items()}
    ca = sp["ca"]
    out = dict(frame=int(frame), half_fitted=int(half), other_half=3 - int(half), pct=FLOOR_PCT,
               delta_a=delta, n_pairs={k: int(len(v)) for k, v in sp["delta"].items()},
               ca_pair_a=round(float(np.percentile(sp["ca_pair"], FLOOR_PCT)), 3) if len(sp["ca_pair"]) else None,
               ca_a=round(float(np.percentile(ca, FLOOR_PCT)), 3) if len(ca) else None,
               ca_median_a=round(float(np.median(ca)), 3) if len(ca) else None,
               ca_max_a=round(float(ca.max()), 3) if len(ca) else None,
               ca_per_residue=np.round(ca, 3).tolist(),
               differing={k: int(c["counts"][k]["first"] + c["counts"][k]["second"] - 2 * c["counts"][k]["kept"])
                          for k in KINDS},
               listed={k: int(max(c["counts"][k]["first"], c["counts"][k]["second"])) for k in KINDS})
    if interfaces is not None:
        ifs = {}
        for g in ("bodies", "chains"):
            a = {x["pair"]: x for x in interfaces[0].get(g) or []}
            b = {x["pair"]: x for x in interfaces[1].get(g) or []}
            ifs[g] = [dict(pair=p, d_area=round(float((b.get(p) or {}).get("area", 0.0) - (a.get(p) or {}).get("area", 0.0)), 1),
                           d_hbonds=int((b.get(p) or {}).get("hbonds", 0) - (a.get(p) or {}).get("hbonds", 0)))
                      for p in dict.fromkeys(list(a) + list(b))]
        out["interfaces"] = ifs
    return out
```

</details>

[celeris/morphcontacts.py lines 498-524 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/morphcontacts.py#L498-L524)

## Pitfalls

- **Fitting noise**: a mode that does not reproduce between half sets moves the model as well as a real one does;
  check [[Modes3D and ModeMaps: modes of variation at fixed poses|modes3d]]'s half-set $|cc|$ first, and heed the noise warning.
- **A model not placed in the frames**: keep `dock` auto; a deposited model is in its own frame.
- **Reading a series as a movie**: a series' frames are blends of two states; the angles are lower bounds, and bins
  or a path show large motions better.
- **Side chains**: frames at 6 to 12 Å do not define them; read backbone and domain motions only. Side-chain
  hydrogen bonds and salt bridges under *What changes* are marked "model only": where the model's side chains end up,
  not what the map shows.
- **Many changes from a noise mode**: contact changes are counted from whatever motion the frames hold; a motion that
  does not reproduce between half sets gives changes too. Without a noise floor (series, path) nothing says which
  changes exceed the fit's own scatter: remake with reconstructed frames.

## References

1. Tirion MM (1996) Large Amplitude Elastic Motions in Proteins from a Single-Parameter, Atomic Analysis. *Physical Review Letters* 77:1905-1908. [doi:10.1103/PhysRevLett.77.1905](https://doi.org/10.1103/PhysRevLett.77.1905)
2. Atilgan AR, Durell SR, Jernigan RL, Demirel MC, Keskin O, Bahar I (2001) Anisotropy of Fluctuation Dynamics of Proteins with an Elastic Network Model. *Biophysical Journal* 80:505-515. [doi:10.1016/S0006-3495(01)76033-X](https://doi.org/10.1016/S0006-3495(01)76033-X)
3. Hayward S, Berendsen HJC (1998) Systematic analysis of domain motions in proteins from conformational change: new results on citrate synthase and T4 lysozyme. *Proteins* 30:144-154. [doi:10.1002/(SICI)1097-0134(19980201)30:2<144::AID-PROT4>3.0.CO;2-N](https://doi.org/10.1002/(SICI)1097-0134(19980201)30:2<144::AID-PROT4>3.0.CO;2-N)
4. Afonine PV, Poon BK, Read RJ, Sobolev OV, Terwilliger TC, Urzhumtsev A, Adams PD (2018) Real-space refinement in PHENIX for cryo-EM and crystallography. *Acta Crystallographica Section D* 74:531-544. [doi:10.1107/S2059798318006551](https://doi.org/10.1107/S2059798318006551)
5. Pintilie G, Zhang K, Su Z, Li S, Schmid MF, Chiu W (2020) Measurement of atom resolvability in cryo-EM maps with Q-scores. *Nature Methods* 17:328-334. [doi:10.1038/s41592-020-0731-1](https://doi.org/10.1038/s41592-020-0731-1)
6. Krissinel E, Henrick K (2007) Inference of macromolecular assemblies from crystalline state. *Journal of Molecular Biology* 372:774-797. [doi:10.1016/j.jmb.2007.05.022](https://doi.org/10.1016/j.jmb.2007.05.022)
7. Zyla DS (2026) fastPISA: local PISA interface analysis. *Software*. <https://github.com/dzyla/fastPISA>
8. Pettersen EF, Goddard TD, Huang CC, Meng EC, Couch GS, Croll TI, Morris JH, Ferrin TE (2021) UCSF ChimeraX: structure visualization for researchers, educators, and developers. *Protein Science* 30:70-82. [doi:10.1002/pro.3943](https://doi.org/10.1002/pro.3943)
9. Shrake A, Rupley JA (1973) Environment and exposure to solvent of protein atoms. Lysozyme and insulin. *Journal of Molecular Biology* 79:351-371. [doi:10.1016/0022-2836(73)90011-9](https://doi.org/10.1016/0022-2836(73)90011-9)
