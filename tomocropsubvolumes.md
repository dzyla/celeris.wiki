# Crop subtomograms: 3D cubes with their missing wedges

## In plain words

After the proteins have been found in a three-dimensional picture of a cell, each one is cut out as a small cube. The
cubes are then lined up and averaged.

Cutting sounds simple, but small errors cost detail. A protein rarely lies exactly in the middle of a grid point, and
shifting the picture to centre it would blur it. So the program cuts at the nearest grid point and writes down the
small remaining offset. It also notes which directions the microscope could not see, so that later steps do not
mistake missing information for empty space.

## The problem

*Crop subtomograms* (TomoCropSubvolumes) cuts a cube out of the tomogram around every pick and stores it with the
particle's pose, the fraction of a voxel by which its centre lies off the cube's centre, and its missing wedge. It is
the input of [[Subtomogram averaging in 3D|subtomorefine]], which aligns and averages 3D cubes following the method of Dynamo (Castaño-Díez et al.
2012), rather than the 2D tilt images of [[Extract tilt stacks: particles as stacks of 2D images|tomoextract]]. Its picks come from [[Import from Dynamo: a Dynamo particle table as picks in 3D|tomoimportdynamo]], [[Pick in tomograms: template matching, spheres, filaments and a learned picker|tomopick]] or
[[Subtomogram reconstruction and refinement on tilt stacks|tomorefine]]. The job is marked experimental in the dashboard.

A subtomogram average is only as sharp as the agreement between where each cube was cut and where the particle is. An
offset of half a voxel, or a cube one voxel off for even boxes only, does not produce an error message: it lowers the
resolution. Interpolating the tomogram at a fractional centre would blur every cube by the interpolation kernel before
any alignment. Particles near a tomogram's edge would need padding, which adds a flat region with no wedge and no
noise. Each particle's missing wedge depends on its tomogram's tilt range and, in the particle's own frame, on its
pose; without it, alignment and averaging treat absent Fourier components as zeros measured.

## The idea in simple terms

Cutting a cube around each particle is like cutting a square out of a photograph with a grid of pixels: the scissors can
only follow pixel lines. Rather than resampling the photograph to put the particle exactly in the middle, which would
blur it, the job cuts at the nearest pixel line and writes down how far off centre the particle lies; the alignment
starts from that small offset. Each cube also keeps a note of which directions its tomogram never measured, so that
later steps do not mistake missing data for empty space.

## The model

**Position.** A pick at $X$ (Å; x, y, z) lies at the tomogram voxel coordinate (0-based, x y z)

$$v_i = \frac{X_i - \delta_{iz} z_0}{a} + \lfloor n_i / 2 \rfloor$$

for a tomogram of $n_x \times n_y \times n_z$ voxels of size $a$ with z offset $z_0$ (the frame of every tomogram in
Celeris). A Dynamo tomogram that the import linked to a tilt series (voxel $a_s$, shape $n_s$) is reached corner to
corner, $v = (u + 0.5)\,a_s / a - 0.5$, where $u$ is the coordinate in the series' tomogram. The cube of $B = b \cdot k$
tomogram voxels ($b$ the box, $k$ the binning) starts at

$$s = \lfloor v + 0.5 \rfloor - \lfloor B / 2 \rfloor$$

so its voxel $\lfloor B / 2 \rfloor$ is the tomogram voxel nearest to the centre; after the Fourier crop to $b$ this is
voxel $\lfloor b / 2 \rfloor$ (exact for even and odd boxes). This is Dynamo's dtcrop rule: a half rounds up.
Integer Dynamo coordinates lie exactly half way ($v = x - 0.5$), so $v$ is first rounded to 1/1024 of a voxel; without
that, the single-precision positions in Å put about half of such rows a hair below the half and their cubes one voxel
off. The residual

$$t_0 = \left(v - \lfloor v + 0.5 \rfloor\right) a \qquad |t_{0,i}| \leq a / 2$$

is the particle's starting shift in Å: its centre lies at voxel $\lfloor b / 2 \rfloor + t_0 / (k a)$ of the cube. A
cube with $s_i < 0$ or $s_i + B > n_i$ on any axis is not cut.

**Values.** With $\mathcal{S}$ the box-edge shell (voxels within $w = \max(2, \lfloor b / 16 \rfloor)$ of a face), the
cube $c$ is stored as

$$c' = \frac{c - \mu_{\mathcal{S}}}{\sigma_{\mathcal{S}}}$$

With `normalise` off only the mean $\bar c$ is removed. The sign is turned with `invert`, and the cube is stored at half
precision.

**Wedge.** A Dynamo row keeps its ftype and tilt ranges; a pick on a Celeris tilt series gets the beam directions
$n_t$ of the series' tilts. In the particle's reference frame, the measured components are those $k$ for which $M k$ is
measured in the tomogram, $M = M_s M_p$ being the pose ([[Subtomogram averaging in 3D|subtomorefine]] uses the same rule).

## A worked example

A pick at $X$ = (1003.2, -250.0, 41.0) Å in a tomogram of 10 Å voxels, 500 × 518 × 300 voxels, without $z$ offset, lies
at the voxel coordinate $v$ = (100.32 + 250, -25.0 + 259, 4.1 + 150) = (350.32, 234.0, 154.1). With `box_px` 64 and
`bin` 1, $B$ = 64 and the cube starts at $\lfloor v + 0.5 \rfloor - 32$ = (318, 202, 122). The residual
$t_0$ = (0.32, 0.0, 0.1) voxels, 3.2, 0 and 1 Å, is the particle's starting shift: its centre lies at voxel
(32.32, 32.0, 32.1) of the cube. The box-edge shell for normalisation is $\max(2, 64 / 16)$ = 4 voxels wide.

## The algorithm

1. Read the picks. Dynamo picks: each Dynamo tomogram and its frame from the import's tomograms.json. Celeris picks: the
   tomogram of the picks' tilt series from the job's lineage, else the newest finished Reconstruct tomograms job with
   that series' name; the series' beam directions as the wedge.
2. Collect the distinct wedges and check each one (unsupported Dynamo wedge types are refused) before any voxel is
   read. All tomograms must have one voxel size.
3. For each tomogram in turn: open it as a memory map (MRC axis order honoured; Dynamo .em), compute $v$ and the cubes
   that fit, copy the cubes' regions in batches sized from the device's free memory, remove the mean, Fourier-crop by
   $k$, normalise and store them as one float16 array per tomogram. Picks whose cube leaves the tomogram are counted.
4. Write the subvolumes table (uid, tomogram, slice, position, pose, wedge index, $t_0$, score, half set, Dynamo tag
   and class), a picks table of the cropped particles, the wedges and the tomograms.

## In the code

The crops:

<details><summary><code>celeris.subvolumes.crop_many</code> · celeris/subvolumes.py:235 · 67 lines</summary>

```python
def crop_many(tomo: np.ndarray, centres_vox_xyz: np.ndarray, box: int, bin: int = 1,
              dev="cpu", normalise: bool = False, invert: bool = False,
              batch: int = 1, out: np.ndarray | None = None,
              release: bool = False) -> tuple[np.ndarray, np.ndarray]:
    """Cubes (n_kept, box, box, box) float16 of tomo (z, y, x; a numpy array or memory map) about centres (N, 3:
    0-based x, y, z voxels of tomo): cut box * bin wide (integer crop, dynamo_io.crop_cube), Fourier-cropped by bin;
    and the indices of the centres kept (cubes leaving the tomogram are skipped). Each cube has its float32 mean
    removed; normalise: then zero mean and unit sd in the box-edge shell (edge_shell; a flat shell: mean only),
    invert: the sign turned - both in float32, before the float16 store. ValueError (naming the centre's index) when
    a cube holds a non-finite value or |v| > F16_MAX after that. `batch` cubes at a time on dev (Fourier crop and
    normalisation batched; the integer crops are copies of the memory map's region, one cube at a time). out: where
    the cubes go (a float16 array or memory map of (len(crop_kept(...)), box, box, box)); default a new array.
    release: give back tomo's memory-map pages every RELEASE_BYTES of pages touched and out's after each batch, and
    both files' page cache at the end (release_pages; no-ops for plain arrays)."""
    box, bin, batch = int(box), int(bin), max(1, int(batch))
    if box < 1 or bin < 1:
        raise ValueError("crop_many: box %d and bin %d must be >= 1" % (box, bin))
    c = np.asarray(centres_vox_xyz, np.float64).reshape(-1, 3)
    big = box * bin
    kept = crop_kept(tomo.shape, c, big)
    if out is None:
        out = np.empty((len(kept), box, box, box), np.float16)
    elif tuple(out.shape) != (len(kept), box, box, box):
        raise ValueError("crop_many: out has shape %s, the kept cubes need %s" % (tuple(out.shape),
                                                                                   (len(kept), box, box, box)))
    shell = edge_shell(box, dev) if normalise else None
    item = np.dtype(tomo.dtype).itemsize
    per = max(1, int(RELEASE_BYTES // (big * big * (big * item + 4096))))   # cubes between releases (pages touched)
    since = 0
    for j0 in range(0, len(kept), batch):
        ids = kept[j0:j0 + batch]
        cubes = np.empty((len(ids), big, big, big), np.float32)
        for b, i in enumerate(ids):
            cube = crop_cube(tomo, c[i], big)                      # a view of tomo: copied here
            if cube is None:
                raise ValueError("crop_many: the cube of centre %d leaves the tomogram" % i)
            cubes[b] = cube
            if not np.isfinite(cubes[b]).all():
                raise ValueError("crop_many: the cube of centre %d holds non-finite values" % i)
            cubes[b] -= np.float32(cubes[b].mean(dtype=np.float64))
            since += 1
            if release and since >= per:
                release_pages(tomo)
                since = 0
        v = torch.as_tensor(cubes, device=dev)
        if bin > 1:
            v = fourier_crop_batch(v, box)
        if normalise:
            wd = gpu.wide(v)                      # float64, float32 on MPS (no float64 there)
            s = v[:, shell]
            mu = s.mean(1, dtype=wd)
            sd = s.to(wd).std(1)
            sd = torch.where(sd > 0, sd, torch.ones_like(sd))
            v = ((v.to(wd) - mu[:, None, None, None]) / sd[:, None, None, None]).float()
        if invert:
            v = -v
        big_v = v.abs().amax((1, 2, 3)).cpu().numpy()
        for b in np.flatnonzero(~np.isfinite(big_v) | (big_v > F16_MAX)):
            raise ValueError("crop_many: the cube of centre %d holds |v| up to %.3g after its mean was removed "
                             "(float16 keeps |v| <= %g): rescale the tomogram" % (ids[b], big_v[b], F16_MAX))
        out[j0:j0 + len(ids)] = v.cpu().numpy()
        if release:
            release_pages(out)
    if release:
        release_pages(tomo, cache=True)
        release_pages(out, cache=True)
    return out, kept
```

</details>

[celeris/subvolumes.py lines 235-301 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/subvolumes.py#L235-L301)

The job, tomogram by tomogram:

<details><summary><code>celeris.subvol_job.run_crop</code> · celeris/subvol_job.py:250 · 149 lines</summary>

```python
@logged
@on_job_gpu
def run_crop(project, job, log=print) -> dict:
    import shutil

    from . import gpu, progress
    from .engine import cap_memory, gpu_free
    from .dynamo_io import nearest_voxel
    from .subvolumes import crop_kept, crop_many, wedge_normals
    from .tomo_pick import PICK_COLUMNS
    t0 = time.time()
    job = project.job(job)
    s = settings_of(job, SubvolSettings)
    tag = f"[{job.name}]"
    pj = project.job(int(job.params["picks"]))
    box, bn = int(s.box_px), int(s.bin)
    warns: list[str] = []

    def warn(m):
        warns.append(m)
        log(f"{tag} warning: {m}")

    groups, missing, ts = _groups(project, pj, warn)
    if not groups:
        raise ValueError(f"{pj.name}: no picks in a tomogram that was found")
    rec = {str(g["job"]) for g in groups if g.get("job")}           # where each tomogram came from: a job of the
    for n in project.lineage(pj):                                  # picks' lineage (the nearest TomoReconstruct
        if project.job(n).type == "TomoReconstruct":               # made it) or one outside it
            rec.add(str(project.job(n).name))
            break
    for jn in sorted(rec):                           # (the subvolumes keep the tomograms' back-projection filter:
        try:                                         # TomoReconstruct weighting, sirt_like by default)
            rj = project.job(jn)
        except (KeyError, ValueError):
            continue
        w = rj.params.get("weighting", "ramp") if rj.type == "TomoReconstruct" else "ramp"
        if w != "ramp":
            log(f"{tag} the tomograms of {rj.name} were reconstructed with weighting {w}"
                + (f" ({rj.params.get('sirt_iterations')} iterations)" if w == "sirt_like" else "")
                + ": the subvolumes keep that filter (weighting ramp gives weighted back-projections)")
    # every distinct wedge once, checked before any voxel is read
    wid, wedges = {}, []
    for g in groups:
        for kk, d in g["wedge_defs"].items():
            if kk not in wid:
                try:
                    wedge_normals(_wedge(d))
                except ValueError as e:
                    raise ValueError(f"tomogram {g['name']}: {e}") from None
                wid[kk] = len(wedges)
                wedges.append(d)
    a0 = np.array([g["apix"][2] for g in groups])
    if np.any(np.abs(a0 / a0[0] - 1) > 1e-3):
        raise ValueError("the tomograms have different voxel sizes (" + ", ".join(sorted({f'{a:g}' for a in a0}))
                         + " Å): subvolumes of one set share one pixel size")
    apix = float(a0[0]) * bn
    dev = torch.device(gpu.one_device(s.gpus))
    cap_memory(dev)
    big = box * bn
    batch = int(max(1, min(MAX_BATCH, gpu_free(dev) // (CUBE_BYTES * big ** 3),
                            HOST_BATCH_BYTES // (4 * big ** 3))))       # the device's room and the host's float32 cubes
    n_picks = int(sum(len(g["cols"]["x_a"]) for g in groups)) + missing
    log(f"{tag} {n_picks:,} picks of {pj.name} in {len(groups)} tomograms: box {box} x bin {bn} ({big} tomogram "
        f"voxels, {apix:g} Å/px), {len(wedges)} distinct wedge{'s' * (len(wedges) != 1)}; {batch} cubes at a time "
        f"on {dev}")
    folder = os.path.join(job.data_path, SUBDIR)
    if os.path.isdir(folder):
        shutil.rmtree(folder)
    os.makedirs(folder, exist_ok=True)
    tab, picks, mv, info, per = [], [], [], {}, []
    skipped = 0
    steps = progress.Steps(len(groups), "tomograms cropped", log=log, tag=tag, last=True, what="tomogram")
    for gi, g in enumerate(groups):
        t1 = time.time()
        c, cent = g["cols"], np.asarray(g["centres"], np.float64)
        fname = f"{g['name']}.npy"
        dest = os.path.join(folder, fname)
        tmp = dest + f".tmp{os.getpid()}.npy"
        vol, fh = open_tomogram(g["path"])
        try:
            n_keep = len(crop_kept(vol.shape, cent, big))
            out = np.lib.format.open_memmap(tmp, mode="w+", dtype=np.float16, shape=(n_keep, box, box, box))
            out, kept = crop_many(vol, cent, box, bn, dev, normalise=bool(s.normalise), invert=bool(s.invert),
                                  batch=batch, out=out, release=True)
            out.flush()
            del out
            pathmap.replace(tmp, dest)                                # the stack written straight to disk
        finally:
            del vol
            if fh is not None:
                fh.close()
            if os.path.exists(tmp):
                os.remove(tmp)
        n_edge = len(cent) - len(kept)
        skipped += n_edge
        if n_edge:
            warn(f"tomogram {g['name']}: {n_edge:,} of {len(cent):,} picks within half a box ({big // 2} voxels) of "
                 "an edge: skipped")
        res = cent[kept] - nearest_voxel(cent[kept])                 # tomogram voxels, x y z
        sh = (res * np.array(g["apix"][::-1])).astype(np.float32)   # Å
        kc = {k: np.asarray(v)[kept] for k, v in c.items()}
        n = len(kept)
        nan = np.full(n, -1)
        tab.append(dict(uid=kc["uid"].astype(np.int64), tomo=np.full(n, g["key"], np.int32),
                        slice=np.arange(n, dtype=np.int32),
                        **{k: kc[k].astype(np.float32) for k in ("x_a", "y_a", "z_a", "sub_rot", "sub_tilt",
                                                                 "sub_psi", "rot", "tilt", "psi", "score")},
                        wedge=np.array([wid[g["wedges"][i]] for i in kept], np.int32),
                        dx_a=sh[:, 0], dy_a=sh[:, 1], dz_a=sh[:, 2], subset=kc["subset"].astype(np.int8),
                        tag=kc.get("tag", nan).astype(np.int64), dyn_class=kc.get("dyn_class", nan).astype(np.int32)))
        picks.append({k: kc[k] for k in PICK_COLUMNS})
        mv.append(np.full(n, g["key"], np.int32))
        info[str(g["key"])] = dict(path=g["path"], shape_zyx=list(g["shape"]), apix=g["apix"][2], name=g["name"],
                                   z_offset_a=g["z0"], series=g["series"],
                                   file=project.rel(os.path.join(folder, fname)), n=n)
        dt = time.time() - t1
        per.append(dict(tomo=g["key"], name=g["name"], picks=len(cent), cropped=n, skipped_edge=n_edge,
                        seconds=round(dt, 2)))
        log(f"{tag} {g['name']}: {n:,} subvolumes ({n_edge:,} at an edge) in {dt:.1f} s")
        steps(gi + 1)
    for name in ("subvolumes", "picks"):
        p = os.path.join(job.path, name)
        if os.path.isdir(p):
            shutil.rmtree(p)
    keys = np.concatenate(mv)
    project.table(job, "subvolumes").write({k: np.concatenate([t[k] for t in tab]) for k in tab[0]}, keys)
    project.table(job, "picks").write({k: np.concatenate([p[k] for p in picks]) for k in PICK_COLUMNS}, keys)
    _json(job.out("wedges.json"), dict(version=1, wedges=wedges))
    _json(job.out("tomograms.json"), info)
    angles = None
    if ts is not None:
        from .tomo_io import image_frame_angles      # (strip angles of a TomoMotionCtf before CTF_ANGLE_MODEL 2: its
        angles = image_frame_angles(project, ts, reader=job, log=lambda m: log(f"{tag} {m}"))   # SubtomoRefine's CTF)
        ts.save(job)
    n = int(len(keys))
    if not n:
        warn("no subvolume was cut: every pick is within half a box of an edge")
    summ = dict(project.summary_of(job))
    summ.update(particles=n, picks=n_picks, skipped_edge=skipped, missing_tomogram=missing, tomograms=len(groups),
                box=box, bin=bn, apix=round(apix, 4), wedges=len(wedges), source=pj.type, per_tomogram=per,
                gb=round(n * box ** 3 * 2 / 1e9, 3), seconds=round(time.time() - t0, 1))
    if warns:
        summ["warnings"] = list(dict.fromkeys(list(summ.get("warnings") or []) + warns))
    from .tomo_io import note_angles
    note_angles(summ, angles)
    log(f"{tag} {n:,} subvolumes of {n_picks:,} picks ({skipped:,} at an edge, {missing:,} without a tomogram) "
        f"in {time.time() - t0:.1f} s")
    project.set_status(job, "finished", summ)
    return summ
```

</details>

[celeris/subvol_job.py lines 250-398 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/subvol_job.py#L250-L398)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `box_px` | 64 | The subtomogram's side in voxels after binning. |
| `bin` | 1 | Cubes are cut `box_px` × `bin` tomogram voxels wide and Fourier-cropped to `box_px`. |
| `invert` | off | Turn the sign of the values. |
| `normalise` | on | Zero mean and unit standard deviation in the box-edge shell; off removes the mean only. |
| `gpus` | auto | The device for the Fourier crops and the normalisation. |

## Reading the results

- The key numbers: subtomograms cut, picks, picks skipped at an edge, picks whose tomogram was not found, the box,
  binning and voxel size, and the number of distinct wedges. A count of skipped picks close to the number of picks
  means the box is too large for the tomogram's thickness.
- `per_tomogram` in the summary gives the time and counts of each tomogram.

## Pitfalls

- **A box thicker than the tomogram.** Cubes that leave the tomogram are not cut; a box larger than the slab's thickness
  loses every particle.
- **Mixed voxel sizes.** All tomograms of one job must have one voxel size; crop them in separate jobs.
- **Integer Dynamo coordinates** lie exactly half way between voxels; the rounding rule above reproduces Dynamo's cut,
  and the starting shift carries the rest.

## References

1. Castaño-Díez D, Kudryashev M, Arheit M, Stahlberg H (2012) Dynamo: a flexible, user-friendly development tool for subtomogram averaging of cryo-EM data in high-performance computing environments. *Journal of Structural Biology* 178:139-151. [doi:10.1016/j.jsb.2011.12.017](https://doi.org/10.1016/j.jsb.2011.12.017)
