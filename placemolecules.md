# Place molecules: molecules at their poses in their tomograms

## In plain words

After averaging, you have a clear map of one kind of molecule, and a list that says where each copy of it was and how
it was turned. This step puts the copies back in their places, so that you can see how they were arranged in the cell
or on the membrane.

The result is a three-dimensional scene to look at and to show to others. A scene can look convincing even if every
molecule is turned the wrong way. The step therefore also checks whether the copies fit the original data better than
copies turned at random.

## The problem

*Place molecules* (PlaceMolecules) draws the maps of one or more particle sets at the positions and orientations a
subtomogram refinement or classification found for them, inside the tomograms the particles came from. Every particle
becomes a copy of its map's surface. The scene shows where the molecules are, how they are arranged on a membrane or a
lattice and which class sits where; the job also tests whether the poses agree with the tomogram, and writes the scene
for ChimeraX (Goddard et al. 2018), ArtiaX (Ermel et al. 2022), Blender and segmentation tools. The same placement
works for single particles on their micrographs. Nothing downstream takes the job as an input. It is marked
experimental in the dashboard.

A refinement holds, per particle, a position and a rotation in the frame of its tomogram, and one map. Drawing the map
once per particle at its pose turns the list back into a picture of the specimen. Two things make this harder than
opening the map many times. The numbers are large: a tomogram holds thousands of particles, and a map's surface at full
detail has $10^5$ triangles or more, so a naive scene has $10^8$ to $10^9$ triangles. And the poses must be applied in
the convention they were refined in: a transposed rotation or a sign error in the origin still gives a plausible-looking
picture, with every molecule in the wrong orientation. The job therefore also measures whether the placed copies agree
with the tomogram.

## The idea in simple terms

Think of a city map with a pin for every building: the pins say where, the legend says what. Here each particle is a
pin with a position and an orientation, and the refined map is the legend; drawing the map at every pin rebuilds the
specimen as the refinement sees it. Whether the pins are right is checked by laying each copy over the tomogram and
asking whether it fits better than the same copy turned at random. The picture leaves out the cost of drawing thousands
of detailed copies, which the levels of detail below handle.

## The model

**Pose.** For particle $i$ with position $X_i$ (Å, in the tomogram's frame) and rotation $M_i$, a point $r$ of the map
(Å from its centre voxel $n/2$) sits at

$$x = X_i + M_i \, r \qquad M_i = M_{s,i} \, M_{p,i}$$

where $M_s$ is the subtomogram's frame (from picking) and $M_p$ the refined particle rotation, both RELION ZYZ Euler
matrices. This is the convention [[Subtomogram reconstruction and refinement on tilt stacks|tomorefine]] refines in: a tilt image is $A_t M_s M_p$ applied to the map. $X_i$ is
the refined centre, the picked position minus $M_s o$ with $o$ the refined origin.

**Surface.** A type's surface is the map's isosurface at a level $c$: by default the level of the 3D viewer for that map
(the level at which the map is in one piece; `surface_rule` decides how the box corners count as noise). It is
triangulated by surface nets (one vertex per grid cell the surface crosses; Gibson 1998). Four levels of detail come from
the map on grids of at most 128, 64, 32 and 16 voxels. On a coarser grid the level $c_k$ is chosen so that the surface
encloses the same volume, $\#\{v_k > c_k\} \cdot f_k^3 = \#\{v_0 > c\}$ with $f_k$ the coarsening factor, so that a
copy keeps its size when the page swaps its detail.

**Level of detail.** A copy of radius $R$ (Å) covers about $\pi (R s)^2$ pixels at $s$ pixels per Å. The page uses the
finest level with about one triangle per 1.2 pixels of that area, and coarser ones while the total number of triangles
is above the frame's budget ($6 \cdot 10^7$ on a GPU, $4 \cdot 10^6$ on a software renderer).

**Placement check.** For each type, up to 300 poses are sampled. Around each pose the tomogram's voxels within the map's
radius are compared with the map, low-passed by a Gaussian of $\sigma = 0.6\,a_t / a_m$ map voxels ($a_t$, $a_m$ the
tomogram's and the map's voxel sizes) and sampled at $M_i^{T}(x - X_i)$:

$$\rho_i = \mathrm{corr}\left(-T(x),\ V(M_i^{T}(x - X_i))\right)$$

with the tomogram $T$ inverted (dense matter is dark in it) and $V$ the map. The controls use the same positions with
uniformly random rotations, and the same rotations at random positions at the particles' depths. The job reports the
median $\rho$ at the poses and in each control, and $z = (\bar\rho - \bar\rho_{rot}) / \sigma_{rot}$, the difference of
the mean correlations at the poses and at random rotations in units of the spread $\sigma_{rot}$ of single
random-rotation values. $z$ is an effect size per pose, not a significance level. A type with $z < 2$ is flagged as not
better than random rotations.

**Segmentations.** A segmentation ([[Segment membranes: Hessian sheets and plate voting|membranesegment]] label maps, or any label, mask or probability map on the
tomogram's grid) is binned 2 and 4 times (a coarse voxel is labelled when any of its voxels is, so that thin sheets stay
closed), smoothed and triangulated; each copy's distance to it is the Euclidean distance transform of the unlabelled
voxels on the 2× binned grid, read at the copy's centre.

**Single particles.** A particle's box was cut at its pick $p_i$ (Å); its pose (RELION matrix $A_i$ and shift $t_i$)
places a map point at

$$x = (p_i + t_i,\ z_i) + A_i\, r \qquad z_i = -(\Delta f_i - \mathrm{median}_{mic}\, \Delta f)$$

with $\Delta f_i$ the particle's own defocus (from a CTF refinement or a 2D template match) and $z_i$ = 0 without one;
$z$ points toward the electron source, as in [[TemplateMatch: high-resolution 2D template matching|templatematch]]. The check correlates the projection with the particle's
CTF against the micrograph between 6 and 40 Å, with controls at the mirrored shift, the mirrored projection, the
transposed rotation, the map's other hand and random rotations. The residual micrograph
$R = I - \sum_i a_i m_i$ (each model $m_i$ scaled by its non-negative least-squares amplitude $a_i$) shows whether the
placed particles explain the micrograph's density.

## A worked example

On the RELION 5 tutorial data (EMPIAR-10164, tomogram TS_01 at 10 Å per voxel), the refined poses of 5,051 particles
had a median $\rho$ of 0.29 against 0.02 at random rotations ($z$ = 2.5). A two-class [[Subtomogram 3D classification|tomoclass3d]] of the same
particles gave one class at 0.38 ($z$ = 3.3, 3,749 particles) and one at 0.03 ($z$ = 0.4, 1,302 particles): the check
separates particles that sit on the lattice from the rest.

On beta-galactosidase (EMPIAR-10204, 24 micrographs, 2,857 particles a [[Sieve: particles ranked by their agreement with the map|sieve]] kept), the projections at the poses had
a median correlation of 0.147 against at most 0.034 in the controls ($z$ = 9.1). In the residuals the placed particles'
power fell from 1.10 to 0.84 times that at random positions, while the 822 particles the sieve removed kept theirs (1.08
to 1.06).

The level-of-detail rule for 5,000 copies of a 120 Å particle seen at 2 pixels per Å: each covers
$\pi (60 \cdot 2)^2 \approx$ 45,000 pixels and would get about 38,000 triangles at full detail, $1.9 \cdot 10^8$ in all,
three times the GPU budget; the page draws a coarser level.

## The algorithm

1. Resolve the types: one per particle set, or one per class of a classification (`split_classes`), each with its map.
2. Read each type's particles (position, $M_s$, $M_p$, identifier, score, class, half set) per tilt series or
   micrograph, choose the series (`series`, `curate`, `max_per_unit`) and find each one's tomogram or micrograph.
3. Triangulate each map at its level at the four levels of detail.
4. The placement check (`check`); for micrographs the residuals (`residual`).
5. Write the copies per tomogram (positions, quaternions of $M$), the scene and the exports: a RELION star (coordinates
   in the tomogram's voxels, the angles of $M$) for ArtiaX, a ChimeraX command file with the same matrices, OBJ and glTF
   meshes, and with `paste_volume` the maps summed at their poses on each tomogram's grid.

The page draws each type's mesh once per frame for all its copies, with screen-space ambient occlusion (Mittring 2007)
and weighted blended order-independent transparency for see-through types (McGuire and Bavoil 2013). A finished job also
opens in the Studio, with smoothed membranes (Taubin 1995) and slabs; the user guide describes the controls. Drawing
changes the picture only, not the placements or the check.

## In the code

The levels of detail, and the correlations of the placement check:

<details><summary><code>celeris.placemol.lod_meshes</code> · celeris/placemol.py:513 · 61 lines</summary>

```python
def lod_meshes(path: str, level: float = 0.0, grids=LOD_GRIDS, localres: str | None = None,
               rule: int | None = None, lowpass_a: float = 0.0) -> dict:
    """The map's surface at `level` (0: the viewer's default) at each level of detail: dict(level, look, radius_a,
    lods: [dict(grid, level, V (n, 3) float32 Å about the map's centre voxel n // 2 (x, y, z), N (n, 3) unit normals
    outward, T (m, 3) uint32, lr (n,) local resolution Å or None)]). rule: default_level's (a job's surface_rule).
    lowpass_a > 0: the surface of the map low-passed to that resolution at the level enclosing the same volume
    (`smoothed`; level stays the one asked for)."""
    from scipy import ndimage
    from .membranes import surface_nets
    look = default_level(path, rule)
    v0, apix = _read(path)
    lvl = float(level) if level else look["level"]
    lvl_asked = lvl
    if lowpass_a and float(lowpass_a) > 0:
        v0, lvl = smoothed(v0, apix, lvl, float(lowpass_a))
    centre = np.array([n // 2 for n in v0.shape], np.float64)          # z, y, x
    lr_vol = None
    if localres and os.path.exists(localres):
        lr_vol, _ = _read(localres)
        if lr_vol.shape != v0.shape:
            lr_vol = None
    lods, target = [], None
    for size in grids:
        g, f, cs = _grid(v0, look, int(size))
        if target is None:
            target = int((g >= lvl).sum() * np.prod(f))                  # file voxels enclosed at LOD 0
            L = lvl
        else:                                                           # the same enclosed volume on this grid
            k = max(1, int(round(target / np.prod(f))))
            flat = np.sort(g.ravel())[::-1]
            L = float(flat[min(k, flat.size) - 1]) if flat.size else lvl
        if not (g.min() < L < g.max()):
            continue
        p = np.pad(g, 1, mode="constant", constant_values=float(min(g.min(), L - 1)))
        Vx, F = surface_nets(p, L)
        if not len(F):
            continue
        V = Vx[:, ::-1] - 1.0                                           # z y x on g (less the pad)
        gz, gy, gx = np.gradient(p)
        q = (V + 1.0).T
        Nn = np.stack([ndimage.map_coordinates(a, q, order=1, mode="nearest") for a in (gx, gy, gz)], 1)
        fv = cs[None, :] + (V + 0.5) * f[None, :] - 0.5                 # file voxels (z, y, x)
        xyz = ((fv - centre[None, :]) * apix)[:, ::-1]                  # Å about the centre, x y z
        nrm = -Nn / f[::-1][None, :]                                    # outward: down the gradient (per file voxel)
        nrm /= np.maximum(np.linalg.norm(nrm, axis=1, keepdims=True), 1e-9)
        lr = None
        if lr_vol is not None:
            lr = ndimage.map_coordinates(lr_vol, fv.T, order=1, mode="nearest").astype(np.float32)
        lods.append(dict(grid=int(max(g.shape)), level=L, V=xyz.astype(np.float32), N=nrm.astype(np.float32),
                         T=F.astype(np.uint32), lr=lr))
    if not lods:
        raise ValueError(f"{os.path.basename(path)}: nothing above level {lvl:.4g}")
    # one local-resolution range for every level of detail (each is coded 0..255 of it): the colours, and the colour
    # scale a saved picture gets, mean the same values whichever level is drawn or traced
    vals = [m["lr"] for m in lods if m["lr"] is not None and len(m["lr"]) and np.isfinite(m["lr"]).any()]
    if vals:
        rng = [float(min(np.nanmin(v) for v in vals)), float(max(np.nanmax(v) for v in vals))]
        for m in lods:
            m["lr_range"] = rng
    radius = float(np.sqrt((lods[0]["V"].astype(np.float64) ** 2).sum(1)).max())
    return dict(level=lvl_asked, look=look, radius_a=radius, apix=apix, box=int(max(v0.shape)), lods=lods)
```

</details>

[celeris/placemol.py lines 513-573 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/placemol.py#L513-L573)

<details><summary><code>celeris.placemol.correlations</code> · celeris/placemol.py:634 · 33 lines</summary>

```python
def correlations(tomo, origin_a, apix_t: float, vmap: np.ndarray, apix_m: float, radius_a: float, xyz: np.ndarray,
                 M: np.ndarray, invert: bool = True) -> np.ndarray:
    """Pearson's r of the map placed at each pose (xyz (n, 3) Å, M (n, 3, 3)) with the tomogram (z, y, x array or
    memory map) at its voxels within radius_a of the centre; NaN where the sphere leaves the tomogram."""
    from scipy import ndimage
    h = int(math.ceil(radius_a / apix_t)) + 1
    ax = np.arange(-h, h + 1, dtype=np.float64)
    gz, gy, gx = np.meshgrid(ax, ax, ax, indexing="ij")
    d = np.stack([gx.ravel(), gy.ravel(), gz.ravel()], 1)            # voxel offsets x y z
    inside = (d ** 2).sum(1) * apix_t ** 2 <= radius_a ** 2
    d = d[inside]
    c_m = np.array([n // 2 for n in vmap.shape], np.float64)           # z, y, x
    nz, ny, nx = tomo.shape
    out = np.full(len(xyz), np.nan)
    o = np.asarray(origin_a, np.float64)
    for i in range(len(xyz)):
        cv = (xyz[i] - o) / apix_t                                     # tomogram voxel (x y z), fractional
        ci = np.round(cv).astype(int)
        lo, hi = ci - h, ci + h + 1
        if (lo < 0).any() or hi[0] > nx or hi[1] > ny or hi[2] > nz:
            continue
        blk = np.asarray(tomo[lo[2]:hi[2], lo[1]:hi[1], lo[0]:hi[0]], np.float32)
        tv = blk.reshape(-1)[inside]
        r_t = (d + (ci - cv)) * apix_t                                 # Å from the pose's centre, tomogram frame
        r_m = r_t @ M[i]                                               # M^T r (rows)
        q = r_m[:, ::-1] / apix_m + c_m                                # map voxels z y x
        mv = ndimage.map_coordinates(vmap, q.T, order=1, mode="constant", cval=0.0)
        if invert:
            tv = -tv
        sa, sb = tv.std(), mv.std()
        if sa > 0 and sb > 0:
            out[i] = float(((tv - tv.mean()) * (mv - mv.mean())).mean() / (sa * sb))
    return out
```

</details>

[celeris/placemol.py lines 634-666 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/placemol.py#L634-L666)

The segmentation surfaces:

<details><summary><code>celeris.placeseg.surfaces</code> · celeris/placeseg.py:124 · 24 lines</summary>

```python
def surfaces(lab: np.ndarray, apix: float, origin, bins=SEG_BINS) -> list:
    """The levels of detail: [{V (Å, tomogram frame), T, N, lab (uint8 colour index per vertex), grid, labels}]."""
    from scipy import ndimage
    from .membranes import surface_nets
    out = []
    for b in bins:
        lb = binned(lab, b)
        if not (lb > 0).any():
            continue
        f = ndimage.gaussian_filter(np.pad((lb > 0).astype(np.float32), 2), SMOOTH)
        V, T = surface_nets(f, CUT)
        if not len(T):
            continue
        idx = ndimage.distance_transform_edt(np.pad(lb, 2) == 0, return_distances=False, return_indices=True)
        vi = np.clip(np.round(V[:, ::-1]).astype(np.int64), 0, np.array(f.shape) - 1)       # (z, y, x) voxels
        nearest = np.pad(lb, 2)[idx[0][tuple(vi.T)], idx[1][tuple(vi.T)], idx[2][tuple(vi.T)]]
        g = np.stack(np.gradient(f), axis=0)                                 # (z, y, x) gradient: normals point out
        n = np.stack([g[2][tuple(vi.T)], g[1][tuple(vi.T)], g[0][tuple(vi.T)]], axis=1)
        n = -n / np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-9)
        Va = ((V - 2) * b + (b - 1) / 2) * apix + np.asarray(origin, np.float64)     # a binned voxel's centre
        out.append(dict(V=Va.astype(np.float32), T=T.astype(np.uint32), N=n.astype(np.float32),
                        lab=np.where(nearest > 0, nearest % 255 + 1, 0).astype(np.uint8), grid=int(max(lb.shape)), level=CUT,
                        labels=int(len(np.unique(lb)) - 1)))
    return out
```

</details>

[celeris/placeseg.py lines 124-147 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/placeseg.py#L124-L147)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `particles` | (none) | The particle sets to place (refinements, classifications, picks). |
| `maps` | (none) | One map per type; empty: each set's own map. |
| `levels` | (empty) | Surface level per type; empty: the 3D viewer's default level. |
| `colors` | (empty) | Colour per type; empty: the palette. |
| `split_classes` | on | One type per class of a classification. |
| `kept_only` | on | Only the particles the job kept. |
| `series` | 20 | Which tomograms or micrographs: a number $N$ (the $N$ with the most copies), names, or empty for all. |
| `curate` | 0 | Single particles: a Curate, Starred or Best micrographs job; only its accepted micrographs, before `series`. |
| `max_per_unit` | 0 | At most this many copies per type in each tomogram or micrograph (0: all; a random subset). |
| `check` | on | The placement check. |
| `segmentation` | (none) | Segmentations shown as surfaces (MembraneSegment jobs or .mrc files). |
| `seg_level` | 0.5 | The level of a probability map. |
| `paste_volume` | off | Also write the maps summed at their poses on each tomogram's grid, and a label map. |
| `residual` | on | Micrographs: write residual micrographs. |
| `residual_max` | 20 | ... on at most this many micrographs (those with the most particles). |
| `work_apix` | 0 | Micrographs: pixel size of the check and the residuals (Å); 0: 2 Å or the micrograph's, whichever is coarser. |
| `seed` | 0 | Random subsets and the check's controls. |
| `gpus` | cpu | cpu: starts at once beside GPU jobs; auto or a GPU number: single particles' image work there. |
| `surface_rule` | 2 | The default level's rule: 2 counts the box corners as noise only if the map's own values say so (a resampled masked map); 1 always counts them. |

## Reading the results

- **The key numbers** give the types, copies and tomograms.
- **placement_check.png** shows, per type, the correlations at the poses beside those at random rotations: a set placed
  in agreement with the tomogram has its poses well to the right. A low $z$ for a whole set points to poses, map and
  tomogram that do not belong together (another tomogram, the other hand, another convention).
- **residual_power.png** (micrographs): the power at placed particles, at picks that were not placed and at random
  positions, before and after the placed models are subtracted.
- **ChimeraX** (scene.cxc) places the copies with the same matrices; **ArtiaX** reads the RELION star.

## Pitfalls

- **A convincing picture with wrong poses.** A transposed rotation still draws plausible molecules; read the placement
  check, not the picture.
- **The wrong hand.** A map of the other hand placed at correct poses correlates poorly; the single-particle check has a
  control for it.
- **Too many copies for the renderer.** The page coarsens the detail; `max_per_unit` or `series` limits the copies.

## References

1. Gibson SFF (1998) Constrained elastic surface nets: generating smooth surfaces from binary segmented data. *Medical Image Computing and Computer-Assisted Intervention (MICCAI 1998), LNCS 1496*, 888-898. [doi:10.1007/BFb0056277](https://doi.org/10.1007/BFb0056277)
2. Mittring M (2007) Finding next gen: CryEngine 2. *ACM SIGGRAPH 2007 Courses*, 97-121. [doi:10.1145/1281500.1281671](https://doi.org/10.1145/1281500.1281671)
3. McGuire M, Bavoil L (2013) Weighted blended order-independent transparency. *Journal of Computer Graphics Techniques* 2:122-141. <https://jcgt.org/published/0002/02/09/>
4. Taubin G (1995) A signal processing approach to fair surface design. *Proceedings of the 22nd annual conference on Computer graphics and interactive techniques (SIGGRAPH '95)*, 351-358. [doi:10.1145/218380.218473](https://doi.org/10.1145/218380.218473)
5. Ermel U, Arghittu SM, Frangakis AS (2022) ArtiaX: an electron tomography toolbox for the interactive handling of sub-tomograms in UCSF ChimeraX. *Protein Science* 31:e4472. [doi:10.1002/pro.4472](https://doi.org/10.1002/pro.4472)
6. Goddard TD, Huang CC, Meng EC, Pettersen EF, Couch GS, Morris JH, Ferrin TE (2018) UCSF ChimeraX: Meeting modern challenges in visualization and analysis. *Protein Science* 27:14-25. [doi:10.1002/pro.3235](https://doi.org/10.1002/pro.3235)
