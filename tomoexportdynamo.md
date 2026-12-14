# Export to Dynamo: picks and poses as a Dynamo table

## In plain words

Dynamo is another program for averaging proteins found in cells. This step writes the positions and directions of your
particles in the form that Dynamo reads, so that you can continue there or compare the two programs.

The programs count positions differently: one from the corner of the picture, the other from its centre, and not in
the same units. Wrong positions would cause no error message, only a bad average. This step therefore writes
everything that belongs together at once, and a list that came from Dynamo and was not changed goes back as it was.

## The problem

*Export to Dynamo* (TomoExportDynamo) writes the picks and poses of a tomography job (*Pick in tomograms*, *Pick by hand
in tomograms*, *Subtomogram refinement*, *Import from Dynamo* or *Subtomogram averaging (3D)*) as the files Dynamo
(Castaño-Díez et al. 2012) reads: a particle table, a tomogram list, and optionally a data folder of subtomograms and the
average. It is the counterpart of [[Import from Dynamo: a Dynamo particle table as picks in 3D|tomoimportdynamo]]; the two together carry a project between the programs. The job
is marked experimental in the dashboard.

A Dynamo table is read together with files that it does not contain: its positions are in pixels of one tomogram
binning, its index points into a tomogram list, and the cubes of a data folder are cut about the voxel nearest to each
position, with the rest of the position kept as a shift. Writing the numbers alone gives a table that Dynamo reads
without complaint and averages at the wrong place. The export therefore writes the table, the list and the cubes by one
rule, and carries an imported table's other columns, so that a table that went through Celeris unchanged comes back
unchanged.

## The idea in simple terms

The export translates addresses back: from Å about the tomogram's centre to Dynamo's pixel counts from the corner of the
tomogram at the table's binning. A position is split into a whole-voxel part, where Dynamo cuts the cube, and a
remainder, which goes into the shift columns, so that the import reads the same position back. Columns that Celeris did
not change are copied from the imported table as they were.

## The model

A particle's centre is $v$ in 0-based voxels of its tomogram file (the frame of [[Import from Dynamo: a Dynamo particle table as picks in 3D|tomoimportdynamo]]). For a table at
pixel size $a_o = r\,a$, with $r$ a whole number, the cube is cut about the voxel $c$ nearest to $v$ (a half rounds
up, as in Dynamo's cropping) and the row holds

$$x = \frac{c + 0.5}{r} \qquad d = \frac{v - c}{r}$$

so that $x + d = (v + 0.5)/r$ and the import reads back $v = r\,(x + d) - 0.5$. For any other $r$ the centre is
$p = (v + 0.5)/r$ with $x = \lfloor p \rfloor + 0.5$ and $d = p - x$, and no data folder is written. The angles are
Dynamo's $(t_{drot}, \mathrm{tilt}, n_{arot})$ of the pose $M = M_s M_p$, the inverse of the import's conversion
(rot $= n_{arot} - 90°$, psi $= t_{drot} + 90°$).

**Carrying an import's columns.** The picks' own table (the import's copy, or the last refined table of a subtomogram
averaging job) is joined on tomogram and tag. Where a row's position agrees with the table's to $10^{-3}$ voxel, and its
rotation matrix with the table's to $10^{-5}$, the original values are written as they were; otherwise the recomputed
ones. Every other column, user columns included, is the original.

## A worked example

A particle at $v$ = (402.5, 298.5, 123.5) voxels of a 6.74 Å tomogram, exported at $a_o$ = 13.48 Å ($r$ = 2): the
nearest voxel is $c$ = (403, 299, 124) (halves round up), so $x$ = (201.75, 149.75, 62.25) and
$d$ = (-0.25, -0.25, -0.25) pixels, and $x + d$ = (201.5, 149.5, 62.0) = $(v + 0.5)/2$, the import's starting point.

On EMPIAR-10702's deposited table (19,254 rows in 5 tomograms, 35 columns, 2,198 rows with complex entries), an import
followed by an export gave every row back identical as text in its 35 columns; columns 36 to 41 are added as zeros.

## The algorithm

1. Read the picks per tomogram (those of a subtomogram averaging job with their averaged flag), the tomogram files'
   headers and, when there is one, the picks' own table.
2. Compute $x$, $d$ and the angles for every pick and compare them with the table's row.
3. With `particles`, cut the cubes tomogram by tomogram (mean removed, Fourier-binned by $r$) and drop the picks whose
   cube leaves the tomogram from the tables.
4. Write particles.tbl (and crop.tbl), tomograms.doc, and average.em and mask.em when the input holds a map.

## In the code

<details><summary><code>celeris.dynamo_export.run_export</code> · celeris/dynamo_export.py:112 · 250 lines</summary>

```python
@logged
def run_export(project, job, log=print) -> dict:
    from . import dynamo_io as dio
    from . import progress
    from .maputil import read_mrc
    from .subvol_job import _groups, _poses, open_tomogram, picks_root
    t0 = time.time()
    job = project.job(job)
    s = settings_of(job, DynamoExportSettings)
    tag = f"[{job.name}]"
    pj = project.job(int(job.params["picks"]))
    root = picks_root(project, pj)
    warns: list[str] = []

    def warn(m):
        warns.append(m)
        log(f"{tag} warning: {m}")

    groups, missing, _ = _groups(project, pj, warn, keep_only=pj.type != "SubtomoRefine")
    if not groups:
        raise ValueError(f"{pj.name} has no picks in a tomogram that was found")
    from .dynamo_import import TOMOGRAM_PICK_JOBS
    imported = root.type in TOMOGRAM_PICK_JOBS
    per_base = {int(x["tomo"]): float(x.get("table_apix") or 0)
                for x in (project.summary_of(root).get("per_tomogram") or [])} if imported else {}
    bpath = _base_table(project, pj, root)
    base, bimag, bkey = None, None, {}
    # column 20 of the picks' own table: Dynamo's index for an import; for other picks the series' index + 1 when a
    # SubtomoRefine wrote its tomogram list with the table, the bare index in tables written before that
    from .sta3d_job import DynamoTables
    k_base = 0 if imported or not bpath else DynamoTables.index_base(os.path.dirname(bpath))
    if bpath:
        base = dio.read_tbl(bpath)
        bimag = dio.read_tbl_imag(bpath)
        bkey = {(int(a), int(b)): i for i, (a, b) in enumerate(zip(base["tomo"].to_numpy(), base["tag"].to_numpy()))}
        log(f"{tag} the picks' own table {os.path.basename(bpath)} ({len(base):,} rows"
            f"{', complex entries' if bimag is not None else ''}) carries the other columns")
    out_dir = os.path.join(job.path, "dynamo")
    os.makedirs(out_dir, exist_ok=True)

    # ---- every pick: tomogram, tag, wedge, pose, centre (voxels of its file)
    rec = []
    for g in groups:
        c = g["cols"]
        n = len(c["x_a"])
        a_f = float(g["apix"][2])
        a_out = float(s.apix) if s.apix > 0 else a_f
        M = _poses(c)
        t_in = np.asarray(c["tag"], np.int64) if "tag" in c else np.zeros(n, np.int64)
        keep = np.asarray(c["keep"], bool) if "keep" in c else np.ones(n, bool)
        sub = np.asarray(c["subset"], np.int64) if "subset" in c else np.zeros(n, np.int64)
        wd = [g["wedge_defs"][k] for k in g["wedges"]]
        rec.append(dict(g=g, n=n, ref=(np.asarray(c["cls"], np.int64) + 1) if "cls" in c else None, a_f=a_f, a_out=a_out, M=M, tag=t_in, keep=keep, subset=sub,
                        cc=np.asarray(c["cc"] if "cc" in c else c["score"], np.float64),
                        cls=np.asarray(c["dyn_class"], np.int64) if "dyn_class" in c else np.full(n, -1),
                        wedge=np.array([(w["ftype"] if w.get("normals") is None else 1, w["ymin"], w["ymax"],
                                         w["xmin"], w["xmax"]) for w in wd], np.float64).reshape(-1, 5),
                        v=np.asarray(g["centres"], np.float64)))
    # Dynamo's ref column (34) from the picks' classes only after a multireference run (nref > 1): otherwise the
    # column as imported (a single-reference refinement assigns no class)
    multiref = pj.type == "SubtomoRefine" and int(pj.params.get("nref") or 1) > 1
    if not multiref:
        for r in rec:
            r["ref"] = None
    tags = np.concatenate([r["tag"] for r in rec])
    renumber = bool((tags <= 0).any() or len(np.unique(tags)) != len(tags))
    if renumber:
        k0 = 0
        for r in rec:
            r["tag_out"] = np.arange(k0 + 1, k0 + r["n"] + 1)
            k0 += r["n"]
        if bpath:
            warn("the picks' tags are missing or not unique: the table's tags are renumbered 1, 2, ... and the "
                 "other columns of the picks' own table are not carried (the classes of a multireference run, "
                 "column 34, are written from the picks)")
        bkey = {}
    else:
        for r in rec:
            r["tag_out"] = r["tag"]

    # ---- the data folder's box
    amap = None
    mp = pj.find("map.mrc")
    if mp:
        amap = read_mrc(mp)
    box_out = int(s.box_px)
    if s.particles:
        r0 = rec[0]
        outs = sorted({round(r["a_out"], 4) for r in rec})
        if len(outs) > 1:               # apix 0 keeps each tomogram's: one box would mean cubes of different sizes
            raise ValueError(f"particles: the tomograms' pixel sizes differ ({', '.join(f'{a:g}' for a in outs)} Å) and "
                             f"apix 0 keeps each one's, but a data folder holds cubes of one box at one pixel size: set "
                             f"apix to one table pixel size (a whole multiple of every tomogram's)")
        if any(abs(r["a_out"] / r["a_f"] - round(r["a_out"] / r["a_f"])) > 1e-4 or round(r["a_out"] / r["a_f"]) < 1
               for r in rec):
            raise ValueError(f"particles: the table's pixel size {r0['a_out']:g} Å is not a whole multiple of the "
                             f"tomograms' ({r0['a_f']:g} Å); set apix 0 (or a multiple) for the data folder")
        if not box_out:
            if amap is None:
                raise ValueError("box_px: the input holds no map to take the box from; give box_px")
            box_out = _even(amap[0].shape[0] * float(amap[1]) / r0["a_out"])
            log(f"{tag} data folder box {box_out} voxels at {r0['a_out']:g} Å (the map's {amap[0].shape[0]} at "
                f"{float(amap[1]):g} Å)")

    # ---- rows
    ncol = max(41, base.shape[1] if base is not None else 0)
    names = dio._names(ncol)
    ix = {n_: i for i, n_ in enumerate(names)}
    rows, imag, order_key = [], [], []
    carried = same_pos = same_pose = 0
    cut_info = []                                   # per row: (group index, local index, c voxel or None, ratio)
    for gi, r in enumerate(rec):
        n, a_f, a_out = r["n"], r["a_f"], r["a_out"]
        v = r["v"]
        x, dx, cvox, rr = _positions(v, a_f, a_out)
        td, tl, na = dio.dynamo_angles(r["M"])
        k_in = int(r["g"]["key"])
        k_out = k_in if imported else k_in + 1
        for i in range(n):
            b = bkey.get((k_in + k_base, int(r["tag"][i]))) if not renumber else None
            row = np.zeros(ncol)
            im = np.zeros(ncol)
            if b is not None:
                row[:base.shape[1]] = base.iloc[b].to_numpy(np.float64)
                if bimag is not None:
                    im[:bimag.shape[1]] = bimag[b]
                carried += 1
            else:
                row[0:3] = (0, 1, 1)
                row[12] = r["wedge"][i, 0]
                row[13:17] = r["wedge"][i, 1:5]
                row[21] = r["cls"][i] if r["cls"][i] >= 0 else 1
                row[22] = r["subset"][i] if r["subset"][i] > 0 else 0
            row[0] = r["tag_out"][i]
            if r["ref"] is not None:                 # a multireference run's class: Dynamo's ref column, whatever the join
                row[ix["ref"]] = r["ref"][i]
            row[ix["tomo"]] = k_out
            if not r["keep"][i]:
                row[ix["averaged"]] = 0
            elif b is None:
                row[ix["averaged"]] = 1
            if b is not None:                       # a position / pose that is the import's stays as it was
                a_b = per_base.get(k_in) or (float(base["apix"].iloc[b]) if "apix" in base and base["apix"].iloc[b] > 0
                                             else 0.0) or a_f
                if abs(a_b - a_f) <= 1e-4 * a_f:    # the tomogram's own pixel (the import's "not rescaled"): an
                    a_b = a_f                       # an import by an older version kept it at 4 decimals, off by up to 4e-5
                vb = (row[ix["x"]:ix["x"] + 3] + row[ix["dx"]:ix["dx"] + 3]) * (a_b / a_f) - 0.5
                pos_same = bool(np.abs(vb - v[i]).max() < POS_TOL_VOX)
                Mb = dio.dynamo_matrix(row[ix["tdrot"]], row[ix["tilt"]], row[ix["narot"]])[0]
                pose_same = bool(np.abs(Mb - r["M"][i]).max() < POSE_TOL)
                same_pos += pos_same
                same_pose += pose_same
                keep_apix = abs(a_b - a_out) < 1e-4 * a_out
                if not (pos_same and keep_apix) or s.particles:      # (a data folder's cubes are centred on c)
                    row[ix["x"]:ix["x"] + 3], row[ix["dx"]:ix["dx"] + 3] = x[i], dx[i]
                    for col in ("x", "y", "z", "dx", "dy", "dz"):
                        im[ix[col]] = 0
                    row[ix["apix"]] = a_out
                if not pose_same:
                    row[ix["tdrot"]], row[ix["tilt"]], row[ix["narot"]] = td[i], tl[i], na[i]
                    for col in ("tdrot", "tilt", "narot"):
                        im[ix[col]] = 0
                if abs(row[ix["cc"]] - r["cc"][i]) > 1e-5 * max(1.0, abs(r["cc"][i])):
                    row[ix["cc"]] = r["cc"][i]
                    im[ix["cc"]] = 0
            else:
                row[ix["x"]:ix["x"] + 3], row[ix["dx"]:ix["dx"] + 3] = x[i], dx[i]
                row[ix["tdrot"]], row[ix["tilt"]], row[ix["narot"]] = td[i], tl[i], na[i]
                row[ix["cc"]] = r["cc"][i]
                row[ix["apix"]] = a_out
            rows.append(row)
            imag.append(im)
            order_key.append(row[0])
            cut_info.append((gi, i, None if cvox is None else cvox[i], rr))
    rows, imag = np.array(rows), np.array(imag)
    n_all = len(rows)

    # ---- the data folder
    skipped_edge = 0
    if s.particles:
        from .subvolumes import crop_kept, crop_many
        data_dir = os.path.join(out_dir, "data")
        os.makedirs(data_dir, exist_ok=True)
        done = np.zeros(n_all, bool)
        by_group: dict[int, list[int]] = {}
        for j, (gi, i, c, rr) in enumerate(cut_info):
            by_group.setdefault(gi, []).append(j)
        steps = progress.Steps(len(by_group), "tomograms", log=log, tag=tag, last=True, what="tomogram")
        for gn, (gi, js) in enumerate(by_group.items(), 1):
            g = rec[gi]["g"]
            vol, h = open_tomogram(g["path"])
            try:
                cen = np.array([cut_info[j][2] for j in js], np.float64)
                b = int(cut_info[js[0]][3])
                for q0 in range(0, len(js), 128):
                    sel = np.arange(q0, min(len(js), q0 + 128))
                    cubes, kept = crop_many(vol, cen[sel], box_out, bin=b)
                    for cube, kk in zip(cubes, kept):
                        j = js[int(sel[kk])]
                        dio.write_em(os.path.join(data_dir, f"particle_{int(rows[j, 0]):06d}.em"),
                                     cube.astype(np.float32))
                        done[j] = True
            finally:
                if h is not None:
                    h.close()
            steps(gn)
        skipped_edge = int((~done).sum())
        if skipped_edge:
            warn(f"{skipped_edge:,} particles whose {box_out}-voxel cube leaves their tomogram are left out of the "
                 "tables and the data folder")
        rows, imag = rows[done], imag[done]
    o = np.argsort(rows[:, 0], kind="stable")
    rows, imag = rows[o], imag[o]
    import pandas as pd
    df = pd.DataFrame(rows, columns=names)
    im = imag if np.any(imag != 0) else None
    dio.write_tbl(df, os.path.join(out_dir, "particles.tbl"), imag=im)
    if s.particles:
        dio.write_tbl(df, os.path.join(out_dir, "crop.tbl"), imag=im)

    # ---- the tomogram list, the average and its mask
    doc = {}
    for r in rec:
        k_in = int(r["g"]["key"])
        doc[k_in if imported else k_in + 1] = os.path.abspath(r["g"]["path"])
    dio.write_doc(os.path.join(out_dir, "tomograms.doc"), doc)
    files = ["particles.tbl", "tomograms.doc"] + (["crop.tbl"] if s.particles else [])
    if amap is not None:
        dio.write_em(os.path.join(out_dir, "average.em"), amap[0])
        files.append("average.em")
        mk = pj.find("mask.mrc")
        if mk:
            dio.write_em(os.path.join(out_dir, "mask.em"), read_mrc(mk)[0])
            files.append("mask.em")
    if im is not None:
        log(f"{tag} complex entries of the imported table written back")
    n = int(len(rows))
    summ = dict(project.summary_of(job))
    summ.update(picks=n, tomograms=len(doc), carried=int(carried), position_unchanged=int(same_pos),
                pose_unchanged=int(same_pose), skipped_edge=skipped_edge, missing_tomogram=int(missing),
                apix=sorted({round(r["a_out"], 4) for r in rec}), files=files, folder=project.rel(out_dir),
                box=box_out if s.particles else 0, seconds=round(time.time() - t0, 1))
    if renumber:
        summ["renumbered"] = True
    if warns:
        summ["warnings"] = list(dict.fromkeys(list(summ.get("warnings") or []) + warns))
    log(f"{tag} {n:,} particles in {len(doc)} tomograms -> {out_dir} ({carried:,} rows carried from the table, "
        f"{same_pos:,} positions and {same_pose:,} poses as imported)")
    project.set_status(job, "finished", summ)
    return summ
```

</details>

[celeris/dynamo_export.py lines 112-361 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/dynamo_export.py#L112-L361)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `particles` | off | Also write the data folder (one .em file per particle, and crop.tbl). |
| `apix` | 0 | The table's pixel size (Å); 0: each tomogram's. Positions are rescaled. |
| `box_px` | 0 | The data folder's box (voxels at that pixel size); 0: the input's map size in Å at that pixel size (needs a map). |

## Reading the results

- The key numbers: particles, tomograms, the table's pixel size, the rows that carried an import's columns and the
  particles left out at an edge.
- The summary counts the positions and poses that were written as imported.

## Pitfalls

- **A pixel size that is not a whole multiple** of the tomogram's: the table is written, but no data folder, since
  Dynamo's cubes are cut on whole voxels.
- **Columns Dynamo fills when it picks** are written as defaults for picks that did not come from an import, and rows the
  import left out are not carried.

## References

1. Castaño-Díez D, Kudryashev M, Arheit M, Stahlberg H (2012) Dynamo: a flexible, user-friendly development tool for subtomogram averaging of cryo-EM data in high-performance computing environments. *Journal of Structural Biology* 178:139-151. [doi:10.1016/j.jsb.2011.12.017](https://doi.org/10.1016/j.jsb.2011.12.017)
