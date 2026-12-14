# SubParticles: localized reconstruction of a part of a symmetric particle

## In plain words

A virus shell is built from many copies of the same part, like the patches of a football. If you are interested in one
kind of patch, or if one patch differs from the others, an average over the whole ball hides it.

This step cuts every patch out of every picture and makes a small picture of each. The program can do this because it
knows how each ball was turned. The small pictures can then be sorted and averaged like particles of their own. Each
also gets its own focus, because patches at the front of a large ball are at a different height from those at the
back.

## The problem

*Localized reconstruction* (Ilca et al. 2015) treats one part of a large symmetric particle (a vertex or a capsomer
of an icosahedral virus, a subunit of a Dn complex, a protein bound to some of the copies) as a particle of its own.
Each symmetry copy of the part is cut out of every particle image as a **sub-particle**, with the pose, the position
in the image and the defocus that copy has, and the sub-particles are reconstructed in a small box. The method is
that of Ilca et al. (2015); marker files of their localrec scripts are read as sub-particle centres.

A refinement with point-group symmetry ([[Symmetry and the asymmetric unit|symmetry]]) averages all copies of each part. A feature that breaks the
symmetry (a portal at one of the twelve vertices, a fibre, a ligand bound to some subunits) is smeared over every
copy. A large particle also has a second problem: its parts sit at different heights in the ice, so they are imaged at
different defoci ([[The contrast transfer function|ctf]]), while the whole particle is given one defocus. Both are solved by making each copy of the
part an image of its own: it can be classified in C1 and given its own defocus.

Symmetry expansion ([[SymExpand: one pose per symmetry copy|symexpand]]) gives the poses of the copies, but every copy is the whole particle image in the
particle's box. Here each copy gets its own small box, centred on the part, with the rest of the particle subtracted
([[Subtract: particle images of one region|subtract]]).

## The idea in simple terms

Picture a photograph of a football, in which every pentagon is a copy of the same part. If the ball's orientation in
the photograph is known, the position of each pentagon in the picture follows, and so does how it is turned. Each
pentagon can then be cut out into a small picture of its own and treated as a separate object. The pentagons nearer
the camera were also a little more in focus than those at the back; knowing their height, each small picture gets its
own focus. Cutting out the neighbours is not enough on its own, because in a projection they overlap the part along
the beam, so their known appearance is subtracted first.

The picture leaves out the noise: each sub-particle is as noisy as the particle image it comes from, and a part that
breaks the symmetry is found by 3D classification of many sub-particles, not by looking at one.

## The model

Let $v$ be the vector from the map's centre to the part (Å, map frame), $S_k$ the operators of the point group the
particle was refined in, and $A$, $t$ a particle's orientation and shift (image $= A$ map, [[Projections and the central slice|projection]]). Copy $k$
of the part lies at

$$p_k = A\, S_k\, v$$

in the particle's frame. Its centre in the image and its height along the beam are

$$c_k = (p_k)_{xy} + t \qquad h_k = (p_k)_z$$

and its orientation, with $R_v$ the rotation that turns $v$ onto the $z$ axis (so that a local n-fold axis along $v$
is the sub-particle's own $z$ axis; `align_z`), is

$$A_k = A\, S_k\, R_v^T$$

so that $A_k$ applied to $(0, 0, |v|)$ gives $p_k$. With `align_z` off, $A_k = A\, S_k$: the sub-particle keeps the
map's frame. Each sub-particle's defocus is the particle's plus its height:

$$\Delta f_k = \Delta f + s\, h_k$$

with the sign $s = +1$ (`height_sign`): a part with positive height $h_k = (A S_k v)_z$ (image = $A$ @ map, the
RELION convention) gets more underfocus, that is, it lies further from the electron source. The sign was measured,
not assumed (worked example below). A map of the wrong hand reverses every height, so comparing $s = +1$ with
$s = -1$ also tests the hand.

Copies that put $v$ at the same place (a part on an n-fold symmetry axis, $S_k v = S_j v$ within 1 Å) are one
sub-particle per position (`unique`): an icosahedral vertex gives 12 sub-particles per particle, not 60. They differ by
a turn about $v$, and each sub-particle takes a random one of those n copies (`random_copy`). Poses that a refinement
kept in one asymmetric unit, as RELION writes them, then still cover every viewing direction of the part; always
taking the first copy covered 27 % of the directions of the vertices of EMPIAR-10455.

The rest of the particle is subtracted as in [[Subtract: particle images of one region|subtract]]: the map's projection at the particle's pose, with the CTF,
scaled to the data shell by shell and particle by particle (a per-particle scale shrunk toward the mean by its noise),
minus the part inside a sphere of the sub-particle's diameter about $v$ (or inside the part's mask). What is left in
each window is the part alone, plus noise.

## A worked example

EMPIAR-10455 (human adenovirus type 26; 1,200-pixel box at 1.31 Å per pixel, RELION poses imported in I1, EMD-8471 as
the map), one hexon as the part, 3,000 particles: 180,000 sub-particles in a 192-pixel box, subtracted. The corrected
masked FSC of the localized reconstruction crosses 0.143 at 3.87 Å with the height correction at $s = +1$, at 4.12 Å
without it and at 4.49 Å with $s = -1$. The hexons lie up to about 450 Å above and below the particle's centre, so
their defocus differs from the particle's by up to about 0.045 µm, enough to matter at 4 Å. Without the subtraction
($s = +1$) the reconstruction read the same 3.87 Å: in this box the neighbouring hexons are consistent density too, so
the subtraction matters mainly for classification and for parts whose surroundings differ between copies.

With all 8,636 particles of the entry that downloaded (518,160 sub-particles, 60 per particle), the localized
reconstruction reached 3.87 Å and a C1 refinement of the sub-particles 3.40 Å. Against the deposited hexon trimer
(PDB 5TX1, chains A-C, the trimer the marker points at), placed by the sub-particle geometry alone, the map-model FSC
crosses 0.5 at 3.86 Å for the localized reconstruction (mean 0.83 at 6-4.5 Å, 0.60 at 4.5-3.6 Å) and at 3.57 Å for
the refinement (0.84 and 0.70).

## The algorithm

1. Read the refinement's poses, matched to the particle images by uid (duplicates left out), and optionally take a
   random subset of particles (`max_particles`). Their half sets are kept: every sub-particle of a particle is in that
   particle's half, or the FSC would be inflated ([[Resolution: the Fourier shell correlation|fsc]]).
2. Read the centres (`vectors`): picked on the map, typed in Å, the centre of the mask input, or a Chimera marker file.
   A centre within `snap_deg` of a symmetry axis is moved onto it.
3. For every particle, centre and operator: pose $A_k$, centre $c_k$, height $h_k$, angle between $p_k$ and the beam.
   Drop sub-particles by that angle, by overlap with another sub-particle of the same particle in projection, and
   when their box leaves the micrograph (or the particle box).
4. Fit the subtraction's scales on a subset of micrographs: the per-shell scale of the map to the data, the noise per
   shell, the spread of the per-particle scales.
5. Micrograph by micrograph: the particle images (normalised on their own background), the model of the whole
   particle and of the part, each sub-particle's window cut at an integer pixel position (the remaining sub-pixel
   shift goes into its pose), the rest subtracted; written with the pose, the half set and the defocus $\Delta f_k$.
6. Reconstruct the sub-particles at their poses as Reconstruct does ([[Reconstruct: a 3D map from images at known poses|reconstruct]]): each image inserted once into
   its half, the halves solved, the automatic solvent mask, the FSC set, sharpening; the half-set record follows the
   refinement's split at fixed poses.

## In the code

The geometry: every sub-particle's pose, centre, height and angle to the beam.

<details><summary><code>celeris.subparticles.geometry</code> · celeris/subparticles.py:184 · 41 lines</summary>

```python
def geometry(A0: torch.Tensor, t: np.ndarray, vectors: list, sym: str, align_z: bool = True, unique: bool = True,
             rng: np.random.Generator | None = None):
    """Every sub-particle of every particle: dict of arrays, one row per (particle i, vector j, operator k) kept -
    parent i, vector j, sym_copy k, pose A (A0 S_k R_j^T), offset (A0 S_k v_j)_xy + t (A, from the particle box
    centre), height (A0 S_k v_j)_z (A), beam angle (deg, 0..90, between A0 S_k v_j and z). unique: of copies whose
    S_k v_j coincide (within 1 A) one sub-particle: the first operator, or with rng a random one per particle (they
    differ by a turn about v: poses refined in one asymmetric unit, as RELION's, then still cover every view)."""
    from .abinitio import symmetry_ops
    ops = symmetry_ops(sym).double()
    S = len(ops)
    n = len(A0)
    A0d = A0.double()
    rows = []
    for j, v in enumerate(vectors):
        vt = torch.as_tensor(np.asarray(v, np.float64))
        pos = ops @ vt                                                  # (S, 3) the vector's copies in the map frame
        groups = []                                                     # operators putting v at the same place
        for k in range(S):
            g = next((g for g in groups if unique and float((pos[k] - pos[g[0]]).norm()) <= 1.0), None)
            if g is None:
                groups.append([k])
            else:
                g.append(k)
        R = torch.as_tensor(rotation_to_z(v) if align_z else np.eye(3))
        for g in groups:
            kk = np.full(n, g[0]) if rng is None or len(g) == 1 else np.asarray(g)[rng.integers(0, len(g), n)]
            Ak = A0d @ ops[torch.as_tensor(kk)]                         # (n, 3, 3)
            p = Ak @ vt                                                 # (n, 3)
            rows.append(dict(i=np.arange(n), j=np.full(n, j), k=kk, A=(Ak @ R.T).float(), p=p.numpy()))
    if not rows:
        raise ValueError("no sub-particle vectors")
    cat = {k: np.concatenate([r[k] for r in rows]) for k in ("i", "j", "k")}
    p = np.concatenate([r["p"] for r in rows])
    A = torch.cat([r["A"] for r in rows])
    o = np.lexsort((cat["k"], cat["j"], cat["i"]))                    # a particle's sub-particles together
    p = p[o]
    off = p[:, :2] + np.asarray(t, np.float64)[cat["i"][o]]
    nrm = np.linalg.norm(p, axis=1).clip(1e-9)
    ang = np.degrees(np.arccos(np.clip(np.abs(p[:, 2]) / nrm, 0, 1)))
    return dict(i=cat["i"][o], j=cat["j"][o], k=cat["k"][o], A=A[torch.as_tensor(o)], offset=off, height=p[:, 2],
                angle=ang, copy=(cat["j"][o] * S + cat["k"][o]), n_ops=S)
```

</details>

[celeris/subparticles.py lines 184-224 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/subparticles.py#L184-L224)

The part's direction: a symmetry axis close to a picked point.

<details><summary><code>celeris.subparticles.snap_vector</code> · celeris/subparticles.py:166 · 16 lines</summary>

```python
def snap_vector(v, sym: str, max_deg: float) -> tuple[np.ndarray, int]:
    """v moved onto the nearest symmetry axis within max_deg (its length kept), and that axis' order (1: none)."""
    v = np.asarray(v, np.float64)
    r = np.linalg.norm(v)
    best = (None, 1, 180.0)
    for a, n in symmetry_axes(sym):
        for s_ in (1, -1):
            d = math.degrees(math.acos(max(-1.0, min(1.0, float(s_ * a @ v) / max(r, 1e-12)))))
            if d < best[2]:
                best = (s_ * a, n, d)
    a, n, d = best
    if a is None or r < 1e-6:
        return v, 1
    if d <= max_deg:
        return a * r, n
    return v, n if d < 0.5 else 1
```

</details>

[celeris/subparticles.py lines 166-181 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/subparticles.py#L166-L181)

The localized reconstruction and its half-set record.

<details><summary><code>celeris.subparticles.reconstruct_sub</code> · celeris/subparticles.py:951 · 88 lines</summary>

```python
def reconstruct_sub(project: Project, job: Job, s, qj: Job, pj: Job, parent_history: dict, log=print) -> dict:
    """The localized reconstruction of a SubParticles job's own sub-particles at their poses, as Reconstruct makes one
    (reconstruct.backproject / solve_halves, each sub-particle in its particle's half; the automatic solvent mask; map
    files, FSC set, views, sharpening) and its half-set record (the parent refinement's split, fixed poses). Returns its
    summary entries (resolution_a, resolution_solvent_mask_a, fsc_solvent, validation, ...)."""
    from . import abinitio as ab
    from . import validation as vl
    from .engine import release_cache
    from .jobs import (_posed_particles, _sharpen_job_maps, refinement_report, report_mask, session_3d, sphere_fsc,
                       write_model_maps)
    from .maputil import resolution_from_fsc
    from .reconstruct import backproject, solve_halves
    job = project.job(job)
    t0 = time.perf_counter()
    src, poses, t_start, half, _, _, img = _posed_particles(project, job, job, job, (), log, with_img=True)
    max_res = s.max_res_a or 2.0 * src.apix
    ses, clf, _ = session_3d(project, job, src, s.diameter_a or float(job.params.get("particle_a") or 0), max_res,
                             s.gpus, log)
    dev, b, box_a = clf.dev, clf.bmax, clf.box_a
    apix = box_a / b
    diam = clf.p.diameter_a
    n = len(img)
    idx = torch.as_tensor(img)
    A = ab.euler_to_matrix(torch.as_tensor(poses["rot"]), torch.as_tensor(poses["tilt"]),
                           torch.as_tensor(poses["psi"])).float()
    t = torch.as_tensor(t_start).float()
    half = np.asarray(half, np.int64)
    sym = str(s.local_sym or "C1").upper()
    pad = ab.auto_pad(b, 1.0, dev)
    gc = pad == 1
    log(f"[subparticles] localized reconstruction: {n:,} sub-particles, {sym}, box {b} at {apix:.4f} A/px, pad {pad}")
    vols = backproject(clf, idx, A, t, torch.as_tensor(half), sym, b, pad=pad, grid_correct=gc)
    solve_halves(vols)
    ses.clf = clf = None
    release_cache()
    for v in vols:
        v.free_acc()
    h1, h2 = vols[0].real(), vols[1].real()
    if not (bool(torch.isfinite(h1).all()) and bool(torch.isfinite(h2).all())):
        raise RuntimeError("a half map has NaN / inf values: a sub-particle image or its CTF / pose is not finite")
    sph = ab.sphere_mask(b, diam / 2 / apix, 3.0, dev)
    res_sph = resolution_from_fsc(ab.fsc_maps(h1 * sph, h2 * sph), box_a)
    mask_rec = {}
    try:
        smask = report_mask((h1 + h2) * 0.5 * sph, apix, res_sph, h1, h2, diam, record=mask_rec, log=log).float()
    except Exception as e:                           # noqa: BLE001 - too noisy for a mask: the sphere
        log(f"[subparticles] no solvent mask ({e}): the particle sphere")
        smask = sph
        mask_rec = dict(kind="sphere", reason=f"no automatic mask ({e})")
    fsc_sol = ab.corrected_masked_fsc(h1, h2, smask)
    res_sol = resolution_from_fsc(fsc_sol, box_a)
    f_unm = ab.fsc(vols[0], vols[1])
    res0 = resolution_from_fsc(f_unm, box_a)
    out = ab.Volume(b, dev, pad=pad, ft=0.5 * (vols[0].ft + vols[1].ft), pre=vols[0].pre, grid_correct=gc)
    out.filter_shells(torch.sqrt((2 * fsc_sol / (1 + fsc_sol)).clamp(0, 1).nan_to_num(0)))
    mp = (out.real() * sph).nan_to_num(0)
    del out
    vols = None
    write_model_maps(job, mp, smask, h1, h2, apix)
    fsc_msk = ab.fsc_maps(h1 * smask, h2 * smask)
    fit = np.asarray(poses.get("fit", np.ones(n)), np.float32)
    tag = f"{job.name} · {n:,} sub-particles · {sym}"
    f_sph = sphere_fsc(h1, h2, diam, apix)
    from .jobs import sphere_resolution
    res_sph = sphere_resolution(f_sph, box_a)        # (not the uncorrected control the mask above was made at)
    report = refinement_report(job, tag, sym, box_a, apix, None, A, t, fit, np.ones(n, bool), [],
                               fit_carried=True, fsc=dict(corrected=fsc_sol, unmasked=f_unm, masked=fsc_msk, sphere_masked=f_sph),
                               resolution_a=res_sol, maps=[mp.cpu().numpy() * smask.cpu().numpy()],
                               masks=[smask.cpu().numpy()], nomask=[mp], halves=[(h1, h2)], corrected=fsc_sol, diameter_a=diam,
                               device=dev, log=log)
    log(f"[subparticles] localized reconstruction ({sym}): {res_sol:.2f} A (corrected, solvent mask), unmasked "
        f"{res0:.2f} A, soft sphere {res_sph:.2f} A, {time.perf_counter() - t0:.0f} s")
    h1 = h2 = mp = None
    release_cache()
    sharp = _sharpen_job_maps(project, job, s, log=log)
    out = dict(resolution_a=round(res_sol, 2), resolution_solvent_mask_a=round(res_sol, 2),
               resolution_unmasked_a=round(res0, 2), resolution_sphere_a=round(res_sph, 2), local_sym=sym,
               recon_box=int(b), recon_apix=round(apix, 4), pad=pad,
               fsc_solvent=[round(float(x), 4) for x in fsc_sol.cpu()], fsc_box_a=round(box_a, 2),
               map=project.rel(job.find("map.mrc")), **report, **({"sharpened": sharp} if sharp else {}))
    from .jobs import solvent_mask_summary
    solvent_mask_summary(out, mask_rec)
    # the half sets are the parent refinement's (each sub-particle in its particle's half), the poses fixed: the
    # record of those poses and their split, the leak checks on the sub-particles (one uid in one half) and on the
    # parents' picks (near duplicates in both halves)
    vl.attach(project, job, out, log=log, resolution_a=float(res_sol), box_a=box_a, qj=qj, pj=pj, src=src, img=img,
              half=half, history=parent_history, fixed=True, start=vl.start_info(project, kind="no reference"))
    return out
```

</details>

[celeris/subparticles.py lines 951-1038 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/subparticles.py#L951-L1038)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `vectors` | empty | The centres of the part, separated by ";": "x, y, z" in Å (picked on the map in the form), "mask" (the centre of the mask input), or a Chimera marker file .cmm (last marker minus the first, from the map centre, as localrec writes them). |
| `origin` | corner | Typed "x, y, z" are measured from the map's corner (as the picker and ChimeraX at origin 0) or from the box centre. |
| `group` | empty | The point group the poses were refined in, whose copies are cut out; empty: the poses job's own symmetry. |
| `snap_deg` | 5 | A centre within this angle of a symmetry axis is moved onto it (a vertex picked by hand); 0: as given. |
| `unique` | on | Copies that put the centre at the same place (on a symmetry axis) are one sub-particle. |
| `random_copy` | on | Each such sub-particle takes a random one of its equivalent copies, so the views cover every direction. |
| `align_z` | on | The part's direction is the sub-particle's z axis: a local n-fold axis can then be imposed as Cn. |
| `diameter_a` | 0 | The part's diameter (Å): its mask, the region kept by the subtraction and the automatic box; 0: the mask input's size, else a quarter of the particle. |
| `box` | 0 | The sub-particle box (px at the particles' pixel size, even); 0: 1.5 × `diameter_a`. |
| `source` | auto | micrographs (cut again from them, no wrap-around near the particle's edge), particles (from the particle images, for imported stacks), auto (the micrographs when their files are in the project). |
| `subtract` | on | Remove the rest of the particle (the map's projection outside the part). |
| `subtract_res_a` | 0 | The map is low-passed to this resolution (Å) for the subtraction; 0: the map job's resolution, at least 2.5 pixels and 4 Å. |
| `height_defocus` | on | Correct each sub-particle's defocus by its height along the beam. |
| `height_sign` | 1 | The sign $s$ of that correction (measured: worked example). |
| `min_angle_deg` | 0 | Keep sub-particles whose direction makes at least this angle with the beam (0: seen along $v$, at the top or bottom of the particle; 90: at its side). |
| `max_angle_deg` | 90 | ... and at most this angle. |
| `overlap_a` | 0 | Drop sub-particles whose projected centre is closer than this (Å) to another of the same particle; 0: keep all. |
| `inside` | on | Drop sub-particles whose box leaves the micrograph (with `source` particles: the particle box). |
| `max_particles` | 0 | Use only this many particles, a random subset; 0: all. |
| `reconstruct` | on | Reconstruct the sub-particles at their poses: map, half maps, mask and FSC. |
| `local_sym` | C1 | The point group imposed on that reconstruction (about the sub-particle's z axis with `align_z`). |
| `max_res_a` | 0 | The finest resolution loaded for the reconstruction (Å); 0: Nyquist. |
| `sharpen` | on | Sharpen the reconstruction as a refinement does ([Sharpen: B-factor, FSC weighting and local resolution](sharpen)). |
| `local_res` | off | Also compute its local resolution. |
| `mtf` | empty | The detector MTF for the sharpening (RELION .star, auto, ideal). |
| `mtf_apix` | 0 | The pixel size the MTF refers to (Å); 0: the map's. |
| `seed` | 0 | Seed of the particle subset and of the half split of poses without halves. |
| `dtype` | float16 | Precision of new MRC stacks. |
| `particle_format` | project | How the sub-particle stacks are written: as the project, MRC, compact int8, or compact int8 + zstd. |
| `batch` | 128 | Sub-particles per GPU batch. |
| `gpus` | auto | The GPU: auto (the one with most free memory) or a number. |
| `scratch` | auto | Copy the particle stacks to the scratch disk: auto, on, off. |

## Reading the results

- `rows` against `particles`: sub-particles per particle (12 for a vertex, 60 for a general point in I, fewer after
  the filters; `dropped` says why).
- `subparticles.png`: example sub-particles before and after the subtraction, and every sub-particle's angle to the
  beam against its height. The heights span about the particle's diameter: that is the defocus spread the correction
  removes.
- `scale_median` and `fit_cc_median`: how well the map's projections fit the particles. A scale near 0 means a wrong
  map or frame.
- The localized reconstruction's resolution is a corrected masked FSC in the sub-particle box. Compare runs on the
  same particles: with and without the height correction, and with the other sign.
- Next: 3D classification in C1 to find copies that differ ([[Class3D and HeteroRefine: sorting particles into 3D classes|class3d]]), a 3D refinement of the sub-particles from
  their poses (each half set from its own half map), or a local refinement with a mask on the part ([[LocalRefine: a focused refinement of one region|localrefine]]).

## Pitfalls

- **Which tool**: [[Breaking symmetry: relaxation, expansion and localized reconstruction|symmetry-relaxation]] compares localized reconstruction with symmetry relaxation and with
  expansion and local refinement.
- **A centre off the symmetry axis.** A vertex picked by hand a few degrees off its five-fold axis gives 60
  sub-particles per particle instead of 12, five of them nearly on top of each other; `snap_deg` moves such a centre
  onto the axis. Check `rows` against the number expected.
- **The wrong hand or sign.** A map of the wrong hand reverses every height; if $s = -1$ gives a finer resolution
  than $s = +1$, check the hand of the map.
- **Too many sub-particles.** A general position in I gives 60 per particle; use `max_particles` for a first look.
- **A box that cuts the part.** Each window must hold the part and its CTF delocalisation; the automatic box is
  1.5 times the diameter.

## References

1. Ilca SL, Kotecha A, Sun X, Poranen MM, Stuart DI, Huiskonen JT (2015) Localized reconstruction of subunits from electron cryomicroscopy images of macromolecular complexes. *Nature Communications* 6:8843. [doi:10.1038/ncomms9843](https://doi.org/10.1038/ncomms9843)
2. Scheres SHW (2012) RELION: Implementation of a Bayesian approach to cryo-EM structure determination. *Journal of Structural Biology* 180:519-530. [doi:10.1016/j.jsb.2012.09.006](https://doi.org/10.1016/j.jsb.2012.09.006)
3. Scheres SHW, Chen S (2012) Prevention of overfitting in cryo-EM structure determination. *Nature Methods* 9:853-854. [doi:10.1038/nmeth.2115](https://doi.org/10.1038/nmeth.2115)
4. Chen S, McMullan G, Faruqi AR, Murshudov GN, Short JM, Scheres SHW, Henderson R (2013) High-resolution noise substitution to measure overfitting and validate resolution in 3D structure determination by single particle electron cryomicroscopy. *Ultramicroscopy* 135:24-35. [doi:10.1016/j.ultramic.2013.06.004](https://doi.org/10.1016/j.ultramic.2013.06.004)
