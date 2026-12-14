# Segment membranes: Hessian sheets and plate voting

## In plain words

Cells are full of membranes: thin skins that surround the cell and the compartments inside it. In a three-dimensional
picture of a cell, a **tomogram**, they show up as faint dark sheets in strong noise.

This step finds them by their shape. A membrane is thin in one direction and extends far in the two others; a ribosome
or a speck of dirt does not. Small pieces that look like a sheet also appear in noise, but they point in all
directions, while the pieces of a real membrane line up. You get every membrane as a surface with its area. Membranes
that lie flat, at the top and bottom of a round compartment, are often missing, because the microscope cannot see them
well.

## The problem

*Segment membranes* (MembraneSegment) finds the membranes of tomograms without a trained network. It follows the idea
of TomoSegMemTV (Martinez-Sanchez et al. 2014): a local measure of how much the density looks like a sheet of the
membrane's thickness, computed from second derivatives at the right scale (Lindeberg 1998), with eigenvalue ratios that
tell sheets from tubes and blobs (Frangi et al. 1998); the measure is reinforced along each sheet's own plane so that
coherent membranes stand out of the noise and short gaps close, then thresholded at two levels, and connected surfaces
are kept by their area. The result is a label map on the tomogram's grid, a surface mesh per membrane and a table of
their areas. The job is marked experimental in the dashboard.

A lipid bilayer in a tomogram binned to about 10 Å voxels is a dark sheet 40-50 Å thick, a few voxels across. Its
contrast is low (a membrane is a few tenths of the noise's standard deviation darker than the solvent in a raw
tomogram), and a dense object of the same darkness - a ribosome, a gold bead, the edge of a carbon film - is not a
membrane. What separates a membrane from them is its shape: thin in one direction, extended in the other two. A
threshold on the density alone cannot see shape; a measure built from the local curvature of the density can. The
missing wedge removes the Fourier components of sheets whose normals point near the beam, so the tops and bottoms
of vesicles are weak or missing in the tomogram itself.

## The idea in simple terms

Run a finger across a membrane in the tomogram and the density dips and rises again over a few voxels; run it along the
membrane and the density stays the same. A ribosome dips in every direction, a filament in two. Measuring how the density
curves in each direction at every voxel therefore tells a sheet from a blob or a filament. Noise also makes short
sheet-like pieces, but they point every which way; a membrane's pieces line up. Letting each piece vote along its own
plane, and keeping what many aligned votes support, separates membranes from noise and bridges small gaps. The picture
leaves out the missing wedge, which removes membranes that face the beam, and which no amount of voting restores.

## The model

**The sheet measure.** At a scale $\sigma$ the tomogram $f$ (made bright where it is dense: `polarity` dark inverts
it) is smoothed with a Gaussian $G_\sigma$, and the Hessian $H = \nabla \nabla^T (G_\sigma * f)$ is computed at every
voxel, with eigenvalues $\lambda_1 \geq \lambda_2 \geq \lambda_3$ and the eigenvector $n$ of $\lambda_3$. In the middle of a
bright sheet $\lambda_3$ is large and negative (the density falls off on both sides along $n$, the normal), and
$\lambda_1, \lambda_2$ are near zero (the density is flat along the sheet). A blob has three negative eigenvalues, a
filament two. The measure

$$S_\sigma = \sigma^2 \max(0,\ -\lambda_3 - \max(|\lambda_1|, |\lambda_2|))\ w$$

is zero for blobs and filaments and positive only for sheets. The factor $\sigma^2$ normalises the second
derivatives across scales (Lindeberg 1998). For a sheet of uniform density and full thickness $t$ the normalised
response peaks at $\sigma \approx 0.52\, t$; for a Gaussian profile it peaks at $\sigma = \sqrt{2}\, s$ for a
standard deviation $s$, which is $0.60\, t$ when $t$ is the profile's full width at half maximum. The scales are
`scales` times half of `thickness_a` (by default 0.7, 1 and 1.4, so $\sigma$ from 0.35 to 0.7 times `thickness_a`),
which covers both cases when `thickness_a` is the full thickness of the bilayer; the best scale is kept at each
voxel. A step edge (the side of a large dense object) also has a large $\lambda_3$ beside it, but there the gradient
along $n$ is large while in the middle of a sheet it is zero; the edge weight

$$w = 1 / (1 + (|\nabla f \cdot n| / (\sigma |\lambda_3|\ e))^2)$$

with $e$ = `edge` removes that response.

**Plate voting.** Each voxel's measure is spread over the plane perpendicular to its own normal: an anisotropic
Gaussian with standard deviation `bridge_a` within the plane and a quarter of the thickness across it.
The normals are binned softly into 24 directions $d_j$ (points spread evenly over the half sphere) with weights
$u_j = \exp(\kappa((n \cdot d_j)^2 - 1))$, normalised to sum 1, $\kappa = 6$, and each direction's share of $S$ is
convolved with its own kernel in Fourier space. The votes $V_j = K_j * (u_j S)$ that reach a voxel form a tensor

$$T = \sum_j V_j\ d_j d_j^T$$

with eigenvalues $t_1 \geq t_2 \geq t_3$. The response is its plate saliency $R = t_1 - t_2$: large where the votes
agree on one normal (a membrane, including gaps up to about `bridge_a` between two of its pieces), small where votes
of many orientations meet (noise, the inside of dense matter). Its first eigenvector is the voted normal. This is
what tensor voting (as TomoSegMemTV uses it) does for membranes, with one Fourier product per direction instead of a
voting field per voxel.

**Thinning.** With `thin` on, $R$ is kept only where it is not lower one voxel either way along the voted normal
(non-maximum suppression, as in edge detection). A membrane becomes a surface one or two voxels thick, and the noise
between membranes, whose ridges are short and differently oriented, falls apart into small pieces instead of joining
the membranes into one web. Labels are widened again by about 0.3 times the thickness. Without the vote tensor and
the thinning, 17 % of the volume of a *S. pombe* lamella tomogram (EMPIAR-10988 TS_026) joined into one component at the
automatic threshold.

**The threshold.** The tomogram is scaled to noise units (median and 1.4826 x the median absolute deviation) and
clipped to ±3 of them, so that gold beads and contamination do not dominate. Voxels within one thickness of a
region brighter than 5 noise units after a low-pass (a bead) get no response. On a denoised tomogram (a Denoise
job's) the median absolute deviation measures the structure, not the noise, so this test uses the raw tomogram's
noise level, which the Denoise job's units give (one raw half's noise; the full tomogram's is $1/\sqrt{2}$ of it).
The automatic threshold starts from the response of a phase-randomised copy of the tomogram's central 192³ voxels (the
same power spectrum and missing wedge, but no structure): the value that 0.02 % of its voxels exceed, times 1.5. The
factor is there because structure that is not membrane (crowded cytoplasm, protein layers) also gives sheet-like pieces
that a noise-only copy lacks. The 0.02 % level of the phase-randomised copy is a noise-only reference,
not a false-discovery rate. Regions above `low_frac` times the threshold that reach the threshold somewhere are kept
(hysteresis), and of those the connected pieces (voxels sharing a corner for a thinned response) whose area is at
least `min_area_nm2`. The area of a membrane is half the area of a mesh around its voxels (a mesh around a thin
sheet has two sides).

**The missing wedge.** With tilts to $\pm \theta_{max}$ about y, a sheet whose normal makes an angle larger than
$\theta_{max}$ with x in the xz plane has no data in the tilt series. Nothing here fills it in: closing a vesicle
over its caps would need a shape model. Each membrane's `normal_z_share` (the share of its mesh area whose normal is
within 30° of z) and the page's share of the area facing the wedge indicate how much of it lies there; the share within
30° of z is a proxy, since the wedge is decided by the normal's direction in the xz plane alone.

## A worked example

For a bilayer with `thickness_a` 45 Å the scales are $\sigma$ = 0.7, 1.0 and 1.4 times 22.5 Å, that is 16, 22.5 and
32 Å. A sheet of uniform density 45 Å thick responds most at $\sigma \approx 0.52 \cdot 45$ = 23 Å, the middle scale;
the same sheet with a Gaussian profile of full width 45 Å responds most at $0.60 \cdot 45$ = 27 Å, between the middle and
the largest. With tilts to ±60° about $y$, a sheet has no data when its normal, projected onto the $xz$ plane, lies
within 30° of $z$, whatever the normal's $y$ component. On a spherical vesicle the normals are spread evenly, and their
direction in the $xz$ plane is uniform over 180°, so 60° / 180° = one third of its area faces the wedge, which the
labels cannot cover (more than the two 30° caps about the beam, which hold only 13 %).

The thickness has to match what the tomogram shows. On the RELION 5 tutorial data (EMPIAR-10164, HIV-1 virus-like
particles, whose membrane carries the Gag lattice), `thickness_a` 45 Å found 1 of 47 annotated shells and 90 Å found 19.

## The algorithm

1. Read the tomogram, scale it to noise units, invert it when membranes are dark, clip it; mark beads.
2. In slabs along z (with overlaps of four times the largest scale and three times `bridge_a`), sized from the free
   GPU memory: one Fourier transform of the slab, then for each scale the six second derivatives and three first
   derivatives as products in Fourier space, the closed-form eigenvalues of the symmetric 3 × 3 matrices
   and the eigenvector of the smallest one; keep the best scale's $S$ and $n$.
3. Plate voting: 24 direction channels, one forward and one inverse Fourier transform each, summed into the vote
   tensor; its eigenvalues give the saliency and the voted normal; thinning along that normal.
4. The same steps on a phase-randomised copy of the central crop give the automatic threshold.
5. Hysteresis, connected components, widening of the thinned labels, meshes by surface nets (Gibson 1998) on each
   component's smoothed indicator, areas, the table, the OBJ files.
6. The response is stored: a new threshold repeats step 5 only.

## In the code

<details><summary><code>celeris.membranes.hessian_sheet</code> · celeris/membranes.py:150 · 43 lines</summary>

```python
def hessian_sheet(x: torch.Tensor, sigmas_vox, edge: float = 0.5):
    """Sheet measure S (Z, Y, X) and its normal (nx, ny, nz) of a bright-sheet volume x (Z, Y, X) on its device, the
    maximum over the scales sigmas_vox (voxels) of sigma^2 max(0, -l3 - max(|l1|, |l2|)) w_edge. Gaussian
    derivatives as products in Fourier space (one transform of x, edges replicated beyond 4 sigma: no wrap-around)."""
    r = max(1, int(math.ceil(4 * max(sigmas_vox))))
    Z, Y, X = x.shape
    xp = torch.nn.functional.pad(x[None, None], (r, r, r, r, r, r), mode="replicate")[0, 0]
    shp = xp.shape
    Fx = torch.fft.rfftn(xp)
    del xp
    dev = x.device
    wz = 2 * math.pi * torch.fft.fftfreq(shp[0], device=dev)[:, None, None]
    wy = 2 * math.pi * torch.fft.fftfreq(shp[1], device=dev)[None, :, None]
    wx = 2 * math.pi * torch.fft.rfftfreq(shp[2], device=dev)[None, None, :]
    w2 = wz * wz + wy * wy + wx * wx
    S = torch.zeros_like(x)
    N = torch.zeros((3,) + tuple(x.shape), device=dev, dtype=torch.float16)
    crop = (slice(r, r + Z), slice(r, r + Y), slice(r, r + X))

    def back(F, fac):
        return torch.fft.irfftn(F * fac, shp)[crop].contiguous()
    for sg in sigmas_vox:
        FG = Fx * torch.exp(-0.5 * sg * sg * w2)
        xx, yy, zz = back(FG, -wx * wx), back(FG, -wy * wy), back(FG, -wz * wz)
        xy, xz, yz = back(FG, -wx * wy), back(FG, -wx * wz), back(FG, -wy * wz)
        if edge > 0:
            gx, gy, gz = back(FG, 1j * wx), back(FG, 1j * wy), back(FG, 1j * wz)
        del FG
        l1, l2, l3, (nx, ny, nz) = eig_sym3(xx, yy, zz, xy, xz, yz)
        del xx, yy, zz, xy, xz, yz
        s = (-l3 - torch.maximum(l1.abs(), l2.abs())).clamp_min(0) * (sg * sg)
        if edge > 0:
            gn = (gx * nx + gy * ny + gz * nz).abs()
            ratio = gn / (sg * l3.abs()).clamp_min(1e-12) / edge
            s = s / (1 + ratio * ratio)
            del gx, gy, gz, gn, ratio
        del l1, l2, l3
        m = s > S
        S = torch.where(m, s, S)
        for i, comp in enumerate((nx, ny, nz)):
            N[i] = torch.where(m, comp.half(), N[i])
        del s, m, nx, ny, nz
    return S, N
```

</details>

[celeris/membranes.py lines 150-192 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/membranes.py#L150-L192)

<details><summary><code>celeris.membranes.plate_vote</code> · celeris/membranes.py:204 · 46 lines</summary>

```python
def plate_vote(S: torch.Tensor, N: torch.Tensor, sigma_in: float, sigma_n: float, n_dirs: int = N_DIRS,
               kappa: float = DIR_KAPPA) -> tuple[torch.Tensor, torch.Tensor]:
    """Voting along the sheets: for each direction d (n_dirs over the half sphere), the share w_d of S whose normal
    is near d (soft bins, sum 1) convolved with a Gaussian of sigma_in in the plane perpendicular to d and sigma_n
    along d (voxels; zero-padded, no wrap-around): V_d(x) = the support at x from sheets of normal d through x. The
    votes form a tensor T = sum_d V_d d d^T; its plate saliency l1 - l2 (largest minus middle eigenvalue) is high
    where one normal dominates (a membrane) and low where votes of many orientations meet (noise, dense blobs), and
    its first eigenvector is the voted normal. Returns (saliency, normal (3, Z, Y, X) float16)."""
    dev = S.device
    p = int(math.ceil(3 * sigma_in))
    Z, Y, X = S.shape
    shp = (Z + 2 * p, Y + 2 * p, X + 2 * p)
    kz = torch.fft.fftfreq(shp[0], device=dev)[:, None, None]
    ky = torch.fft.fftfreq(shp[1], device=dev)[None, :, None]
    kx = torch.fft.rfftfreq(shp[2], device=dev)[None, None, :]
    k2 = kx * kx + ky * ky + kz * kz
    D = torch.as_tensor(fib_dirs(n_dirs), device=dev, dtype=torch.float32)
    nx, ny, nz = N[0].float(), N[1].float(), N[2].float()

    def w(d):
        return torch.exp(kappa * ((nx * d[0] + ny * d[1] + nz * d[2]) ** 2 - 1))
    tot = torch.zeros_like(S)
    for d in D:
        tot += w(d)
    Sn = S / tot.clamp_min(1e-12)
    del tot
    T = torch.zeros((6, Z, Y, X), device=dev)          # xx yy zz xy xz yz
    buf = torch.zeros(shp, device=dev)
    for d in D:
        buf[p:p + Z, p:p + Y, p:p + X] = Sn * w(d)
        F = torch.fft.rfftn(buf)
        kd = kx * d[0] + ky * d[1] + kz * d[2]
        F *= torch.exp(-2 * math.pi ** 2 * (sigma_n ** 2 * kd * kd + sigma_in ** 2 * (k2 - kd * kd)))
        V = torch.fft.irfftn(F, shp)[p:p + Z, p:p + Y, p:p + X].clamp_min(0)
        del F, kd
        dx, dy, dz = float(d[0]), float(d[1]), float(d[2])
        for c, f in enumerate((dx * dx, dy * dy, dz * dz, dx * dy, dx * dz, dy * dz)):
            T[c].add_(V, alpha=f)
        del V
    del buf, Sn, nx, ny, nz
    # eigen-analysis of -T: its smallest eigenvalue is -l1, with T's first eigenvector
    m1, m2, m3, (vx, vy, vz) = eig_sym3(-T[0], -T[1], -T[2], -T[3], -T[4], -T[5])
    del T
    sal = (m2 - m3).clamp_min(0)                       # l1 - l2
    Nv = torch.stack([vx.half(), vy.half(), vz.half()])
    return sal, Nv
```

</details>

[celeris/membranes.py lines 204-249 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/membranes.py#L204-L249)

<details><summary><code>celeris.membranes.ridge_thin</code> · celeris/membranes.py:252 · 27 lines</summary>

```python
def ridge_thin(S: torch.Tensor, N: torch.Tensor, chunk: int = 32) -> torch.Tensor:
    """Non-maximum suppression across the sheet: S kept where it is not lower than S one voxel either way along the
    voxel's normal N (nx, ny, nz; trilinear), else 0 - a membrane becomes a surface one or two voxels thick, and the
    noise between membranes falls apart into small pieces instead of a web that the hysteresis connects."""
    Z, Y, X = S.shape
    dev = S.device
    src = S[None, None]
    out = torch.zeros_like(S)
    sc = torch.tensor([2.0 / max(X - 1, 1), 2.0 / max(Y - 1, 1), 2.0 / max(Z - 1, 1)], device=dev)
    gy, gx = torch.meshgrid(torch.arange(Y, device=dev, dtype=torch.float32),
                            torch.arange(X, device=dev, dtype=torch.float32), indexing="ij")
    for z0 in range(0, Z, chunk):
        z1 = min(Z, z0 + chunk)
        gz = torch.arange(z0, z1, device=dev, dtype=torch.float32)[:, None, None].expand(z1 - z0, Y, X)
        base = torch.stack([gx.expand(z1 - z0, Y, X), gy.expand(z1 - z0, Y, X), gz], -1)       # (x, y, z) voxels
        n = torch.stack([N[0, z0:z1].float(), N[1, z0:z1].float(), N[2, z0:z1].float()], -1)
        s = S[z0:z1]
        keep = torch.ones_like(s, dtype=torch.bool)
        for sgn in (1.0, -1.0):
            g = ((base + sgn * n) * sc - 1)[None]
            nb = torch.nn.functional.grid_sample(src, g, mode="bilinear", padding_mode="border",
                                                 align_corners=True)[0, 0]
            keep &= s >= nb
            del g, nb
        out[z0:z1] = torch.where(keep, s, torch.zeros_like(s))
        del base, n, keep
    return out
```

</details>

[celeris/membranes.py lines 252-278 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/membranes.py#L252-L278)

<details><summary><code>celeris.membranes.segment</code> · celeris/membranes.py:551 · 72 lines</summary>

```python
def segment(R: np.ndarray, apix: float, threshold: float, low: float, min_area_nm2: float, margin=(0, 0, 0),
            origin=(0.0, 0.0, 0.0), thickness_a: float = 45.0, with_meshes: bool = True, thin: bool = True):
    """Hysteresis + connected surfaces of a response: regions above `low` that reach `threshold` (6-connected, or
    26-connected for a thinned response: `thin`, whose labels are then widened by about a third of the thickness),
    kept when their mesh area / 2 is at least min_area_nm2, numbered by area (largest first). Returns the label
    volume (int16), the table rows and the meshes {k: (V, T)} (A)."""
    from scipy import ndimage
    work = R.copy() if any(margin) else R
    if any(margin):
        mz, my, mx = margin
        work[:mz], work[R.shape[0] - mz:] = 0, 0
        work[:, :my], work[:, R.shape[1] - my:] = 0, 0
        work[:, :, :mx], work[:, :, R.shape[2] - mx:] = 0, 0
    keep = work >= low
    if low <= 0:                                     # (the zeroed border and zero response are never a membrane)
        keep &= work > 0
    lab, n = ndimage.label(keep, np.ones((3, 3, 3), bool) if thin else None)
    if not n:
        return np.zeros(R.shape, np.int16), [], {}
    seeds = np.zeros(n + 1, bool)
    seeds[lab[work >= threshold]] = True             # regions that reach the threshold
    seeds[0] = False
    cnt = np.bincount(lab.ravel(), minlength=n + 1)
    # area estimate before meshing: voxels / thickness of the kept band (generous: no mesh for the many small ones)
    est = cnt * apix ** 3 / (apix if thin else max(thickness_a, apix)) / 100.0
    cand = np.flatnonzero(seeds & (est >= 0.3 * min_area_nm2))
    objs = ndimage.find_objects(lab)
    if thin and len(cand):                             # a surface a voxel or two thick: widen it towards the
        ok = np.zeros(n + 1, bool)                     # membrane's thickness (the larger keep shared voxels)
        ok[cand] = True
        lab[~ok[lab]] = 0
        rad = max(1, int(round(0.3 * thickness_a / apix)))
        g = np.mgrid[-rad:rad + 1, -rad:rad + 1, -rad:rad + 1]
        ball = (g ** 2).sum(0) <= rad * rad + 1e-6
        for k in cand[np.argsort(-cnt[cand])]:
            sl = tuple(slice(max(0, q.start - rad), min(dim, q.stop + rad)) for q, dim in zip(objs[k - 1], lab.shape))
            sub = lab[sl]
            sub[ndimage.binary_dilation(sub == k, ball) & (sub == 0)] = k
            objs[k - 1] = sl
    rows, meshes, keep = [], {}, []
    for k in cand:
        sl = objs[k - 1]
        V, T = _component_mesh(lab, k, sl, apix, origin)
        area = mesh_area(V, T) / 2 / 100.0             # nm^2, one side
        if area < min_area_nm2:
            continue
        ta, nzv = mesh_normals_z(V, T)
        m = lab[sl] == k
        vals = R[sl][m]
        keep.append(k)
        rows.append(dict(old=int(k), area_nm2=round(area, 1), voxels=int(m.sum()),
                         response_mean=round(float(vals.mean()), 3), response_max=round(float(vals.max()), 3),
                         normal_z_share=round(float(ta[nzv > WEDGE_COS].sum() / max(ta.sum(), 1e-9)), 3),
                         bbox_a=[round(float(origin[0] + sl[2].start * apix), 1),
                                 round(float(origin[1] + sl[1].start * apix), 1),
                                 round(float(origin[2] + sl[0].start * apix), 1),
                                 round(float(origin[0] + (sl[2].stop - 1) * apix), 1),
                                 round(float(origin[1] + (sl[1].stop - 1) * apix), 1),
                                 round(float(origin[2] + (sl[0].stop - 1) * apix), 1)]))
        if with_meshes:
            meshes[int(k)] = (V, T)
    order = np.argsort([-r["area_nm2"] for r in rows])
    rows = [rows[i] for i in order]
    lut = np.zeros(n + 1, np.int16)
    out_meshes = {}
    for new, r in enumerate(rows, 1):
        lut[r["old"]] = new
        if r["old"] in meshes:
            out_meshes[new] = meshes[r["old"]]
        r["membrane"] = new
        del r["old"]
    return lut[lab], rows, out_meshes
```

</details>

[celeris/membranes.py lines 551-622 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/membranes.py#L551-L622)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `thickness_a` | 45 | Thickness of the membranes looked for (Å): a bilayer at the resolution of a binned tomogram. The scales follow it. A membrane with a protein layer on it is thicker: HIV-1 Gag virus-like particles need about 90 Å. |
| `scales` | (0.7, 1.0, 1.4) | Factors of half the thickness at which the Hessian is computed; the best is kept per voxel. |
| `polarity` | dark | Membranes darker than the solvent (tomograms of untreated micrographs) or bright. |
| `lowpass_a` | 0 | Low-pass the tomogram first (Å; 0: none). |
| `bridge_a` | 40 | Spread of the voting along each sheet (Å): gaps up to about this long close; 0 turns voting off. Larger values join neighbouring membranes. |
| `edge` | 0.5 | Strictness against responses beside the edge of a large dense object (lower: stricter; 0: off). |
| `thin` | on | Thin the response to the middle of each sheet before the threshold. Off: thicker labels, and the noise between membranes may join them into a web. |
| `threshold` | 0 | Response a membrane must reach (0: automatic, from the phase-randomised copy). Changed on the job's page without computing again. |
| `low_frac` | 0.5 | Hysteresis: the fraction of the threshold down to which a membrane extends. |
| `min_area_nm2` | 2000 | Smallest membrane kept (nm², one side; a vesicle 50 nm across has about 7,900 nm²). |
| `series` | (all) | Names of the tomograms to segment. |
| `meshes` | on | Write an OBJ mesh per membrane. |
| `gpus` | auto | The GPU the queue runs it on. |

## Reading the results

The tomogram page shows the membranes as a coloured overlay on the slices and as points in the 3D view, with a
panel to change the threshold for one tomogram or all of them (seconds: the stored response is labelled again) and
the list of membranes with their areas. The job's figure per tomogram shows its central xy and xz sections with and
without the labels. Membranes whose normals face the beam are missing from the labels as they are from the tomogram:
in the xz section, a vesicle appears as two arcs, open at the top and bottom. A large, flat, low-response "membrane"
along a lamella's surface or the edge of a carbon hole is real density of that shape; raise the threshold or
`min_area_nm2`, or leave such pieces out by their table rows.

## Pitfalls

- **The wrong thickness.** A thickness far from what the tomogram shows finds little (1 of 47 shells at 45 Å on
  EMPIAR-10164, 19 at 90 Å). Measure the membrane in a slice first.
- **Expecting closed vesicles.** Caps that face the beam are missing from the data; the job does not close them.
- **Trusting the automatic threshold as a false-discovery rate.** The phase-randomised copy is a noise-only reference.
  On EMPIAR-10988 TS_026 (CryoET Data Portal dataset 10000, membrane annotation 114), the threshold factors 1, 1.5 and 2
  gave a voxel precision of 0.03, 0.30 and 0.73 at a recall of 0.51, 0.23 and 0.12; the factor 1.5 was chosen on that
  tomogram and on EMPIAR-10164, so these numbers are not a held-out evaluation.
- **Low-contrast membranes.** At the defaults, 29 % of the labels on TS_026 lay within 20 Å of an annotated membrane and
  24 % of the annotation within 20 Å of a label; most missed membranes have low contrast in the tomogram itself. A
  classical detector does not find them.
- **Denoised input** gave about as many shells on EMPIAR-10164 with half the false membranes (gold-bead streaks were no
  longer labelled), and no gain on TS_026; the defaults are the same for both inputs.

## References

1. Martinez-Sanchez A, Garcia I, Asano S, Lucic V, Fernandez JJ (2014) Robust membrane detection based on tensor voting for electron tomography. *Journal of Structural Biology* 186:49-61. [doi:10.1016/j.jsb.2014.02.015](https://doi.org/10.1016/j.jsb.2014.02.015)
2. Lindeberg T (1998) Edge detection and ridge detection with automatic scale selection. *International Journal of Computer Vision* 30:117-156. [doi:10.1023/A:1008097225773](https://doi.org/10.1023/A:1008097225773)
3. Frangi AF, Niessen WJ, Vincken KL, Viergever MA (1998) Multiscale vessel enhancement filtering. *Medical Image Computing and Computer-Assisted Intervention (MICCAI 1998), LNCS 1496*, 130-137. [doi:10.1007/BFb0056195](https://doi.org/10.1007/BFb0056195)
4. Gibson SFF (1998) Constrained elastic surface nets: generating smooth surfaces from binary segmented data. *Medical Image Computing and Computer-Assisted Intervention (MICCAI 1998), LNCS 1496*, 888-898. [doi:10.1007/BFb0056277](https://doi.org/10.1007/BFb0056277)
