# Import from Dynamo: a Dynamo particle table as picks in 3D

## In plain words

Dynamo is another program for averaging proteins found in cells. If you have worked with it, this step brings the
positions and directions of your particles into your project.

A position means something only together with the picture it was measured in. If that picture had another size, or if
two of its directions were exchanged, the numbers still look reasonable but point to the wrong places. This step
checks what can be checked, refuses a list that fits only when two directions are exchanged, and leaves out particles
that lie outside the picture. It tells you how many those were.

## The problem

*Import from Dynamo* (TomoImportDynamo) reads a particle table of Dynamo (Castaño-Díez et al. 2012) and the list of
tomograms its rows refer to, and writes the particles as tomography picks: a position in Å in a tomogram's frame and an
orientation in Celeris's convention for each row, with Dynamo's own columns (tag, class, score, missing-wedge type and
tilt ranges) kept beside them. The tomograms' headers give each one's size and pixel size; voxels are read only for
the content check of a tomogram from outside the project linked to a tilt series (`link_check` content, the default),
which reads both volumes once, binned. Like [[Pick in tomograms: template matching, spheres, filaments and a learned picker|tomopick]], the job holds picks; it is the entry point for a project that was processed in Dynamo. The job
is marked experimental in the dashboard.

A Dynamo table describes a particle by numbers whose meaning depends on files outside the table. Its position is in
pixels of whichever tomogram the table was made on, which may have been binned differently from the tomogram at
hand; its tomogram index refers to a separate list (.doc or .vll) whose paths may be relative or may point at files
that were not downloaded; and a tomogram written by IMOD with or without -flipyz / -rotx has its y and z axes exchanged.
Each of these errors gives positions that are numbers inside a plausible range. A crop at such positions averages
empty or wrong regions, and nothing in the averages says why. The import therefore checks every assumption it can test
from the headers, refuses a table that fits its tomogram only with y and z exchanged, and leaves out, with a count,
every row it cannot place.

## The idea in simple terms

A Dynamo table is a list of addresses written in the units of one particular map: pixel counts from the corner of one
particular tomogram. To use them, the import has to know which map they refer to and at what scale, and translate each
address into Celeris's coordinates in Å from the tomogram's centre. When the table's tomogram is not the one in the
project but a copy (binned, reconstructed elsewhere), the import compares the two volumes' contents before it trusts
that they show the same place. Every address that falls outside its tomogram is left out and counted, never moved.

## The model

**Positions.** A row's particle centre is $c = x + d$ (columns 24-26 plus the refined shift in columns 4-6) in pixels of
the table's pixel size $a_t$, measured from the outer corner of the first voxel: Dynamo's voxel $[1, 1, 1]$ is centred
at 0.5, as Dynamo's own cropping places it. In a tomogram of $n_x \times n_y \times n_z$ voxels of size $a$,
with $f = a_t / a$, the 0-based voxel coordinate of the centre and the position in Å are

$$v = f\,(x + d) - 0.5 \qquad X_i = \left(v_i - \lfloor n_i / 2 \rfloor\right) a + \delta_{iz} z_0$$

so the tomogram's central voxel $\lfloor n / 2 \rfloor$ is the origin, as for every tomogram in Celeris, with $z_0 = 0$.
Scaling $x + d$ from the corner is how Dynamo rescales a table between binnings (positions and shifts multiplied by the
same factor). The table's pixel size $a_t$ is the setting `apix`, else column 36 of the row, else the .vll file's apix
of its tomogram, else the tomogram's. The tomogram's $a$ is the setting `tomogram_apix` when it
is set (a header that differs is named in a warning), else its header's voxel size (0 and 1.0 count as not set, and an
.em file has none), else it is assumed equal to $a_t$, which the job states.

**A linked tilt series.** When the tomogram is one that a Reconstruct tomograms job of this project wrote (the same
file, with the shape that job recorded) and that job reconstructed the same alignment as the series' set, its own frame
is the series' alignment frame: $X$ is computed from $v$ as above with that job's z offset $z_0$, whatever its voxel
size. A centre-aligned tomogram at another voxel size does not share the outer corner of its first voxel with the
series' tomogram (they differ by $(a - a_s)/2$ per axis), nor does one at another z offset share its z extent, so
neither may be mapped corner to corner.

Any other file (IMOD, AreTomo, a copy) is taken as the series' tomogram (voxel size $a_s$, shape $n_s$, $z$ offset
$z_0$) or a copy of it binned from the corner: the particle keeps its distance from the outer corner of the first voxel.
In the series tomogram's voxels and frame,

$$u = \frac{(v + 0.5)\,a}{a_s} - 0.5 \qquad X_i = \left(u_i - \lfloor n_{s,i} / 2 \rfloor\right) a_s + \delta_{iz} z_0$$

Mapping centre to centre instead would move a particle by half a series voxel whenever $n_s$ is odd. The sizes must
agree within one series voxel on every axis.

**The content check.** Equal sizes do not show that a file holds the same volume in the same orientation, so its
content is compared with the series' tomogram. Both are binned to a common coarse grid, high-passed and normalised, and
their correlation over circular shifts is computed for the file read as linked, mirrored in $z$, and with $y$ and $z$
exchanged. The link is refused when a mirrored or exchanged reading scores more than 0.05 above the linked one, when
the linked correlation is below 0.35, or when the offset $d$ of the best shift exceeds $\max(3 a_f, c / 2)$ ($a_f$ the
finer voxel, $c$ the coarse one); above $\max(2 a_f, c / 4)$ the job warns. The offset is reported, never applied. With
`link_check` header only the sizes are checked and a failed comparison is a warning, for a tomogram known to be the
series' that compares badly (denoised, wedge-filled, very low contrast).

**Orientations.** Dynamo's angles $(\phi, \theta, \psi)$ = (tdrot, tilt, narot) rotate the template onto the particle.
The rotation that takes a reference point $r$ to the particle, $X + M r$, is the RELION matrix of

$$\mathrm{rot} = \psi - 90^\circ \qquad \mathrm{tilt} = \theta \qquad \mathrm{psi} = \phi + 90^\circ$$

(checked against Dynamo's own rotation of a volume for 20 random triples). It is stored as the particle
rotation with the subtomogram rotation set to the identity.

**Checks.** With $I(v; n)$ true when every coordinate of $v$ lies in $[-0.5, n_i - 0.5)$, a tomogram is refused when
$I$ fails for more than half of its rows with $(n_x, n_y, n_z)$ and holds for all of them with $(n_x, n_z, n_y)$ (y and
z exchanged), and when it fails for all of them (with the table pixel size $a_t / 2^k$, $|k| \leq 3$, that would place
them all, when the tomogram's pixel size is known and there is one). Otherwise the rows for which $I$ fails are left
out and counted. A class or wedge type that is not a number is stored as -1 (no class) or 1 (single-axis wedge).

## A worked example

A row with $x$ = (200, 150, 60) and refined shift $d$ = (1.5, -0.5, 2.0) pixels in a table of 13.48 Å pixels, placed on
a tomogram of 6.74 Å voxels, 928 × 960 × 500, without $z$ offset: $f$ = 2, and
$v = 2 \cdot (201.5, 149.5, 62.0) - 0.5$ = (402.5, 298.5, 123.5) voxels. The position is
$X = (v - (464, 480, 250)) \cdot 6.74$ Å = (-414.5, -1223.3, -852.6) Å from the tomogram's centre.

The content check's thresholds come from a simulated series (a tomogram of 112 × 112 × 40 voxels at 12 Å, $c$ = 24 Å):
a copy, a copy binned 2× from the corner, and reconstructions with other weightings scored 0.91 to 1.00 at offsets of
0.1 Å or less; the $z$-mirrored copy 0.63 against 1.00 mirrored; another series 0.09. Its bounds were 24 and 36 Å, so a
copy shifted 30 Å was warned about and a reconstruction 60 Å higher in $z$ was refused.

## The algorithm

1. Read the table (every column kept by name) and the tomogram list. A folder is searched for a .doc or .vll file;
   .vll entries are numbered by their line order unless they carry an index option.
2. With `only_aligned`, leave out rows whose column 2 is 0. Rows whose tomogram index is not in the list are left out
   and counted.
3. For each listed tomogram: find its file (the path as written, else relative to the list's folder, then the
   table's, then its file name in those folders; rows of tomograms not found are counted), read its header, determine
   $a_t$ and $a$, compute $v$, apply the checks, and compute $X$. With `series`, a tomogram named after a series of that
   Reconstruct tomograms job is either a Reconstruct tomograms job's own tomogram of the same alignment ($X$ in its own
   frame) or another file, which must have the series' tomogram's field of view (each axis within one voxel) and its
   content (the coarse correlation above); its $X$ is then computed in the series tomogram's frame from the corner.
4. Write the picks table (one shard per Dynamo tomogram index), the list of tomograms with their path, shape, voxel
   size, series and z offset, and copies of the table and list as given.

## In the code

The checks and the conversion, per tomogram:

<details><summary><code>celeris.dynamo_import.run_import</code> · celeris/dynamo_import.py:483 · 218 lines</summary>

```python
@logged
def run_import(project, job, log=print) -> dict:
    from . import dynamo_io as dio
    from . import progress
    from .tomo_pick import Tomogram, picks_table
    import torch
    t0 = time.time()
    job = project.job(job)
    s = settings_of(job, DynamoImportSettings)
    tag = f"[{job.name}]"
    tbl_path, lst = _abs(s.table), job.params.get("tomogram_list") or tomogram_list(s.tomograms)
    tbl = dio.read_tbl(tbl_path)
    if tbl.shape[1] < 26:
        raise ValueError(f"{tbl_path}: {tbl.shape[1]} columns; a Dynamo table has at least 26 (positions in 24-26)")
    entries = read_list(lst)
    bases = list(dict.fromkeys([os.path.dirname(lst), os.path.dirname(tbl_path)]))
    log(f"{tag} {len(tbl):,} rows of {tbl_path}; {len(entries)} tomograms listed in {lst}")
    warns: list[str] = []

    def warn(m):
        warns.append(m)
        log(f"{tag} warning: {m}")

    n_rows = len(tbl)
    keep = np.ones(n_rows, bool)
    not_aligned = 0
    if s.only_aligned:
        keep &= np.asarray(tbl["aligned"]) != 0
        not_aligned = int(n_rows - keep.sum())
        if not_aligned:
            log(f"{tag} {not_aligned:,} rows not aligned (column 2 = 0) left out (only_aligned)")
    tomo = np.asarray(tbl["tomo"], np.float64)
    xyz = tbl[["x", "y", "z"]].to_numpy(np.float64)
    dxyz = tbl[["dx", "dy", "dz"]].to_numpy(np.float64)
    col_apix = tbl["apix"].to_numpy(np.float64) if "apix" in tbl else np.zeros(n_rows)
    linked = _series_tomograms(project, int(s.series)) if s.series else {}

    missing_idx = sorted(int(k) for k in np.unique(tomo[keep]) if np.isfinite(k) and int(k) not in entries)
    bad_idx = keep & ~np.isfinite(tomo)
    missing_tomogram = int(np.isin(tomo[keep], missing_idx).sum() + bad_idx.sum())
    if missing_tomogram:
        warn(f"{missing_tomogram:,} rows of tomograms not in the list (index "
             f"{', '.join(map(str, missing_idx[:12]))}{' ...' if len(missing_idx) > 12 else ''}): left out")
    used = [k for k in sorted(int(k) for k in np.unique(tomo[keep & np.isfinite(tomo)])) if k in entries]
    stems = [_stem(entries[k]["path"]) for k in used]
    names = {k: (st if stems.count(st) == 1 else f"{st}_{k}") for k, st in zip(used, stems)}
    tables, info, per = {}, {}, []
    missing_file = outside = 0
    missing_files = []
    steps = progress.Steps(len(used), "tomograms", log=log, tag=tag, last=True, what="tomogram")
    for i, k in enumerate(used):
        rows = np.flatnonzero(keep & (tomo == k))
        e = entries[k]
        p = resolve(e["path"], bases)
        if p is None:
            missing_file += len(rows)
            missing_files.append(e["path"])
            steps(i + 1)
            continue
        shape, hdr = tomogram_header(p)
        nz, ny, nx = shape
        hdr = 0.0 if any(abs(hdr - u) < 1e-6 for u in _UNSET_APIX) else hdr
        a_t = np.full(len(rows), float(s.apix)) if s.apix > 0 else \
            np.where(col_apix[rows] > 0, col_apix[rows], e["apix"])          # the table's (0: not known)
        a_known = float(s.tomogram_apix) or hdr                              # the tomogram's (0: not known)
        if s.tomogram_apix > 0 and hdr and abs(hdr - float(s.tomogram_apix)) > 1e-4 * hdr:
            warn(f"tomogram {k} ({os.path.basename(p)}): its header gives {_fmt(hdr)} Å/px; tomogram_apix "
                 f"{_fmt(float(s.tomogram_apix))} Å/px used")
        a = a_known or (float(np.median(a_t[a_t > 0])) if np.any(a_t > 0) else 0.0)
        if a <= 0:
            raise ValueError(f"tomogram {k} ({p}): no pixel size in its header, the table or the list: set apix "
                             "(the table's pixel size in Å) and, if it differs, tomogram_apix (the tomogram's)")
        a_t = np.where(a_t > 0, a_t, a)
        assumed = ""
        if not a_known:
            assumed = (f"tomogram {k} ({os.path.basename(p)}): its header gives no pixel size and tomogram_apix is 0: "
                       f"assumed equal to the table's, {_fmt(a)} Å")
            warn(assumed + " (set tomogram_apix if the tomogram is binned relative to the table)")
        f = a_t / a
        if np.any(np.abs(f - 1) > 1e-4):
            ats = sorted({round(float(x), 4) for x in a_t})
            warn(f"tomogram {k} ({os.path.basename(p)}): the table's positions at "
                 + ", ".join(f"{_fmt(x)} Å/px" for x in ats) + f" rescaled to the tomogram's {_fmt(a)} Å/px "
                 f"(positions x {', '.join(_fmt(x / a) for x in ats)})")
        v = dio.centre_voxel(xyz[rows] * f[:, None], dxyz[rows] * f[:, None])      # 0-based x y z voxels
        ins = _inside(v, (nx, ny, nz))
        if ny != nz and (~ins).sum() > len(ins) / 2 and _inside(v, (nx, nz, ny)).all():   # (one edge row: skipped)
            raise ValueError(
                f"tomogram {k} ({p}, {nx} x {ny} x {nz} voxels x y z): the table's positions fit it only with y and z "
                f"swapped ({nx} x {nz} x {ny}). The table belongs to this tomogram turned the other way: one written "
                "with IMOD's -flipyz or -rotx (trimvol, clip rotx) where the table's had not been, or the other way "
                "round. List the tomogram the table was made on, or turn this one (trimvol -yz / -rx, or clip "
                "flipyz / rotx).")
        if not ins.any():
            if a_known:     # the tomogram's pixel size is known: a table pixel size that would place every row
                hint = next((f" (they would all fit with the table at {_fmt(np.median(a_t) / 2 ** e2)} Å/px: set "
                             "apix to the table's pixel size)" for e2 in (-3, -2, -1, 1, 2, 3)
                             if _inside(dio.centre_voxel(xyz[rows] * f[:, None] / 2 ** e2,
                                                         dxyz[rows] * f[:, None] / 2 ** e2), (nx, ny, nz)).all()), "")
            else:           # both pixel sizes would move together: no table pixel size can be suggested
                hint = (f". {assumed}: set tomogram_apix to the tomogram's pixel size (and apix to the table's, when "
                        "neither the table nor the list gives it)")
            raise ValueError(f"tomogram {k} ({p}): all {len(rows):,} of its rows fall outside it ({nx} x {ny} x {nz} "
                             f"voxels at {_fmt(a)} Å, table at {_fmt(np.median(a_t))} Å/px){hint}")
        n_out = int((~ins).sum())
        if n_out:
            outside += n_out
            warn(f"tomogram {k} ({os.path.basename(p)}): {n_out:,} of {len(rows):,} rows outside it ({nx} x {ny} x "
                 f"{nz} voxels): left out")
        rows, v = rows[ins], v[ins]
        z0, ser_i, name = 0.0, None, names[k]
        frame = Tomogram(torch.empty(shape, device="meta"), (a, a, a), 0.0)
        extra = {}
        if _stem(p) in linked:
            name = _stem(p)
            ser_i, ti = linked[name]
            sjob = project.job(int(s.series))
            sa, sshape = float(ti["apix"]), tuple(int(x) for x in ti["shape"])
            own = project_tomogram(project, p)
            if own is not None:
                # a tomogram a TomoReconstruct job of this project wrote (the series' own, or one at another binning
                # or z offset): in that job's own frame - voxel n // 2 at 0, its z offset -, which is the series'
                # alignment frame when both jobs reconstructed the same alignment
                oj, oi, ot = own
                if not same_alignment(project, oj, oi, sjob, ser_i):
                    raise ValueError(f"tomogram {k} ({p}) is {oj.name}'s tomogram of series {name}, reconstructed from "
                                     f"another alignment than {sjob.name}'s: link the table to {oj.name} (setting "
                                     "series) or list a tomogram of the series' alignment")
                if abs(float(ot["apix"]) - a) > 1e-4 * a or tuple(int(x) for x in ot["shape"]) != tuple(shape):
                    raise ValueError(f"tomogram {k} ({p}): {tuple(shape)} voxels at {_fmt(a)} Å as read, "
                                     f"{tuple(ot['shape'])} at {_fmt(ot['apix'])} Å in {oj.name}: set tomogram_apix "
                                     f"to {_fmt(ot['apix'])}")
                z0 = float(ot.get("z_offset_a") or 0.0)
                frame = Tomogram(torch.empty(shape, device="meta"), (a, a, a), z0)
                extra = dict(frame="own", frame_job=int(oj.id))
                if oj.id != sjob.id:
                    log(f"{tag} tomogram {k} ({os.path.basename(p)}) is {oj.name}'s ({_fmt(a)} Å, z offset "
                        f"{_fmt(z0)} Å; the same alignment as {sjob.name}): positions in its own frame")
            else:
                _check_link(p, k, shape, a, sshape, sa, name, sjob.name)
                ser_file = project.abs(ti["path"]) if ti.get("path") else None
                if ser_file and os.path.isfile(ser_file):
                    t_c = time.perf_counter()
                    chk = content_check(p, shape, a, ser_file, sshape, sa)
                    why, caution = link_verdict(chk)
                    lin = chk["readings"]["linked"]
                    extra = dict(frame="corner", content_check=chk)
                    log(f"{tag} tomogram {k} ({os.path.basename(p)}) vs series {name}'s tomogram: correlation "
                        f"{lin['peak']:.2f} at {_fmt(chk['bin_a'])} Å, offset {_fmt(lin['offset_a'])} Å "
                        f"({time.perf_counter() - t_c:.1f} s)")
                    if why and s.link_check == "header":
                        warn(f"tomogram {k} ({os.path.basename(p)}) linked to series {name} by its header (link_check "
                             f"header) although {why}")
                    elif why:
                        raise ValueError(f"tomogram {k} ({p}) linked to series {name} of {sjob.name}: {why}. List the "
                                         "series' own tomogram, or one made from it by binning only; for a tomogram "
                                         "known to be the series' (denoised, missing-wedge corrected, very low "
                                         "contrast) set link_check to header")
                    if caution:
                        warn(f"tomogram {k} ({os.path.basename(p)}) linked to series {name}: {caution}")
                else:
                    extra = dict(frame="corner", content_check=None)
                    warn(f"tomogram {k} ({os.path.basename(p)}) is linked to series {name} by its header only: the "
                         f"series' tomogram ({ti.get('path')}) was not found to compare contents with")
                z0 = float(ti.get("z_offset_a") or 0.0)
                # corner to corner (Dynamo's rescaling and IMOD's binvol keep voxel [0, 0, 0]'s outer corner): the
                # centre's distance from the corner, (v + 0.5) a Å, is the same in the series' tomogram, whose own
                # convention (voxel n // 2 at 0, z at z0) then gives X
                v = (v + 0.5) * (a / sa) - 0.5
                frame = Tomogram(torch.empty(sshape, device="meta"), (sa, sa, sa), z0)
        X = frame.to_angstrom(v[:, ::-1])
        rot, tilt_, psi = dio.to_relion(tbl["tdrot"].to_numpy()[rows], tbl["tilt"].to_numpy()[rows],
                                        tbl["narot"].to_numpy()[rows])
        cc = tbl["cc"].to_numpy(np.float64)[rows].astype(np.float32)
        c = picks_table(name, X, np.nan_to_num(cc, nan=0.0), part=np.stack([rot, tilt_, psi], 1))
        def col(n, dt, nan=0):       # (NaN cast to an integer is garbage: class NaN -> -1 = none, ftype NaN -> 1 =
            x = tbl[n].to_numpy(np.float64)[rows]           # Dynamo's single-axis wedge, the default)
            return (np.where(np.isfinite(x), x, nan) if np.dtype(dt).kind in "iu" else x).astype(dt)
        c.update(tomo=np.full(len(rows), k, np.int32), tag=col("tag", np.int64), dyn_class=col("class", np.int32, -1),
                 cc=cc, ftype=col("ftype", np.int32, 1), ymin=col("ymintilt", np.float32),
                 ymax=col("ymaxtilt", np.float32), xmin=col("xmintilt", np.float32), xmax=col("xmaxtilt", np.float32))
        tables[k] = c
        info[k] = dict(path=p, shape_zyx=list(shape), apix=a, series=ser_i, name=name, z_offset_a=z0, **extra)
        lc = (extra.get("content_check") or {}).get("readings", {}).get("linked")
        per.append(dict(tomo=k, name=name, picks=len(rows), outside=n_out, apix=a,
                        table_apix=float(np.median(a_t)), series=ser_i,   # (unrounded: the export's "position
                        #   unchanged" test scales by it - at 4 decimals 1.33125 A moved every x)
                        **(dict(link_frame=extra["frame"]) if extra else {}),
                        **(dict(link_cc=lc["peak"], link_offset_a=lc["shift_a"]) if lc else {})))
        steps(i + 1)
    if missing_file:
        warn(f"{missing_file:,} rows of {len(missing_files)} listed tomograms whose file was not found "
             f"({', '.join(missing_files[:6])}{' ...' if len(missing_files) > 6 else ''}): left out")
    if not tables:
        raise ValueError("no row of the table has a tomogram that was found: check the tomogram list and its paths")
    if s.series:
        unlinked = [info[k]["name"] for k in info if info[k]["series"] is None]
        if unlinked:
            warn(f"{len(unlinked)} tomograms are named after no series of {project.job(int(s.series)).name} "
                 f"({', '.join(unlinked[:6])}{' ...' if len(unlinked) > 6 else ''}): their positions stay in their own "
                 "frame")
    _write(project, job, tables, info, tbl_path, lst)
    n = int(sum(len(c["x_a"]) for c in tables.values()))
    aps = sorted({round(v["apix"], 4) for v in info.values()})
    summ = dict(project.summary_of(job))
    summ.update(picks=n, rows=n_rows, tomograms=len(tables), missing_tomogram=missing_tomogram,
                missing_file=missing_file, outside=outside, not_aligned=not_aligned,
                apix=aps[0] if len(aps) == 1 else aps,
                table_apix=sorted({round(p["table_apix"], 4) for p in per}),
                linked=sum(v["series"] is not None for v in info.values()),
                link_check=s.link_check if s.series else None,
                per_tomogram=per, seconds=round(time.time() - t0, 1))
    if warns:
        summ["warnings"] = list(dict.fromkeys(list(summ.get("warnings") or []) + warns))
    log(f"{tag} {n:,} picks in {len(tables)} tomograms (of {n_rows:,} rows: {missing_tomogram:,} without a listed "
        f"tomogram, {missing_file:,} without its file, {outside:,} outside, {not_aligned:,} not aligned)")
    project.set_status(job, "finished", summ)
    return summ
```

</details>

[celeris/dynamo_import.py lines 483-700 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/dynamo_import.py#L483-L700)

The centre in voxels and the angles:

<details><summary><code>celeris.dynamo_io.centre_voxel</code> · celeris/dynamo_io.py:263 · 3 lines</summary>

```python
def centre_voxel(xyz, dxyz) -> np.ndarray:
    """0-based (x, y, z) voxel coordinates (N, 3) of particle centres: x + dx - 0.5 (module docstring)."""
    return np.asarray(xyz, np.float64) + np.asarray(dxyz, np.float64) - 0.5
```

</details>

[celeris/dynamo_io.py lines 263-265 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/dynamo_io.py#L263-L265)

<details><summary><code>celeris.dynamo_io.to_relion</code> · celeris/dynamo_io.py:225 · 5 lines</summary>

```python
def to_relion(tdrot, tilt, narot):
    """Dynamo (tdrot, tilt, narot) -> RELION (rot, tilt, psi), degrees: rot = narot - 90, psi = tdrot + 90 (both
    wrapped into (-180, 180]); the RELION matrix of the result is Celeris's M (reference -> particle)."""
    return _wrap(np.asarray(narot, np.float64) - 90.0), np.asarray(tilt, np.float64) + 0.0, \
        _wrap(np.asarray(tdrot, np.float64) + 90.0)
```

</details>

[celeris/dynamo_io.py lines 225-229 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/dynamo_io.py#L225-L229)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `table` | (none) | The Dynamo table (.tbl). |
| `tomograms` | (none) | The tomogram list: a .doc file, a .vll file or a catalogue folder holding one. |
| `apix` | 0 | The table's pixel size (Å); 0: column 36, else the .vll's apix, else the tomogram's. |
| `tomogram_apix` | 0 | The tomograms' pixel size (Å); set, it wins over the headers (0: the header's). |
| `series` | 0 | A Reconstruct tomograms job: tomograms named after its tilt series get that series' frame (0: none). |
| `only_aligned` | off | Leave out rows whose aligned flag (column 2) is 0. |
| `link_check` | content | content: a linked file from outside the project must match the series' tomogram; header: only its sizes, a failed comparison is a warning. |

## Reading the results

- The key numbers: picks, tomograms, the tomograms' voxel size and the table's when it was rescaled, and the rows left
  out because their tomogram is not listed, its file was not found, their centre lies outside it, or they were not
  aligned. Rows left out are never moved into the tomogram.
- The warnings name each rescaling with both pixel sizes, and each tomogram with rows outside it.
- The job's list of tomograms gives each Dynamo tomogram index with its file, shape, voxel size, the linked series (or
  none), the $z$ offset of its frame and how it was linked; the summary's per-tomogram table carries the content
  check's offset (`link_offset_a`).

## Pitfalls

- **A tomogram with $y$ and $z$ exchanged** (IMOD output with or without -flipyz or -rotx) fits the table's positions
  only with the axes swapped; the job refuses it rather than guessing. Use the orientation the table was made on.
- **A table made at another binning.** Without the pixel size in the table or the list, set `apix`; the job names every
  rescaling it does.
- **Missing tomogram files.** Rows of tomograms not found are left out and counted; download or point the list at them.
- **A copy that is not the series' tomogram** (another reconstruction, a different crop) fails the content check; a
  denoised or wedge-filled copy of the right one needs `link_check` header.

## References

1. Castaño-Díez D, Kudryashev M, Arheit M, Stahlberg H (2012) Dynamo: a flexible, user-friendly development tool for subtomogram averaging of cryo-EM data in high-performance computing environments. *Journal of Structural Biology* 178:139-151. [doi:10.1016/j.jsb.2011.12.017](https://doi.org/10.1016/j.jsb.2011.12.017)
2. Castaño-Díez D (2017) The Dynamo package for tomography and subtomogram averaging: components for MATLAB, GPU computing and EC2 Amazon Web Services. *Acta Crystallographica Section D: Structural Biology* 73:478-487. [doi:10.1107/S2059798317003369](https://doi.org/10.1107/S2059798317003369)
