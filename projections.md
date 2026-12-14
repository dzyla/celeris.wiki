# Projections: 2D projections of a map

## In plain words

A map is a three-dimensional object, but the microscope takes flat pictures. To compare the two, you can let the
computer take pictures of the map, like shadows of an object that is turned in front of a lamp.

This step makes such shadows from all sides, or from the directions you choose. You can lay them beside the averages
of your data to see whether they match, or use them to show the program what your particles look like from every side.
If the protein is symmetric, many directions give the same shadow, and these are made only once.

## The problem

*Generate projections* computes 2D projections of a map at orientations chosen by the user: an even grid of viewing
directions over the asymmetric unit of a point group, the six axis views, or a list of Euler angles. Only the part of
the map inside (or outside) a mask can be projected. The projections are written as an image stack with a RELION
.star file of their angles, shown as a gallery on the job page, and can be used as templates by a picking job.

A 3D map is easier to compare with 2D data in 2D: class averages are compared with projections of a map at matching
views, template picking needs projections of the expected particle, and other programs may need reference images with
known angles. A useful set of projections covers every distinct view once. Views related by the map's symmetry are
the same image, so they should be computed once; a grid over the whole sphere would otherwise spend most of its
images on duplicates (eleven in every twelve for a tetrahedral particle).

## The idea in simple terms

Think of the map as an object on a turntable lit from behind, and of a projection as its shadow. Turning the object
changes the shadow; turning it by one of its own symmetry operations does not. To see every shadow once, the camera
positions are spread evenly over a sphere around the object, and only the patch of the sphere that no symmetry
operation maps onto another part of the patch is kept: the asymmetric unit. Turning the image in its own plane
(the third angle, psi) only rotates the shadow, which picking does by itself.

The picture leaves out the electron optics: a projection here is a plain line integral of the map, and a CTF is
applied only when asked for ([[The contrast transfer function|ctf]]).

## The model

The image of a map $V$ at rotation $A$ is its line integral along the beam, in Celeris' convention (RELION's) image
$= A \cdot$ volume:

$$p_A(x, y) = \int V\left(A^T (x, y, z)^T\right) dz$$

By the central slice theorem ([[Projections and the central slice|projection]]) its 2D Fourier transform is the central plane of the map's 3D
transform perpendicular to the viewing direction, the third row of $A$:

$$\mathbf{d}(\phi, \theta) = (\sin\theta \cos\phi,\ \sin\theta \sin\phi,\ \cos\theta)$$

with $\phi$ = rot and $\theta$ = tilt (degrees); psi turns the image in its plane. For a point group $G$
([[Symmetry and the asymmetric unit|symmetry]]) the projections at $A$ and at $A S^T$ ($S \in G$) are the same image of a symmetric map, and the
direction of $A S^T$ is $S \mathbf{d}$. The asymmetric unit used here is the Dirichlet cell of a reference direction
$\mathbf{p}_0$ that no operator but the identity keeps fixed:

$$\mathcal{U} = \{ \mathbf{d} : \mathbf{d} \cdot \mathbf{p}_0 \geq \max_{S \in G} (S \mathbf{d}) \cdot \mathbf{p}_0 \}$$

which is exactly $1/|G|$ of the sphere for every Cn, Dn, T, O and I group. With mirror views left out
(`hemisphere`), $-S$ is added to the operators: a view from $-\mathbf{d}$ is the mirror image of the view from
$\mathbf{d}$, so the set is half as large.

With a mask $M$, inside projects $V M$ and outside $V (1 - M)$. Projection is linear, so the two add up to the
projection of the whole map (with `normalize` off).

## A worked example

The even grid at `step_deg` 15° holds 183 directions over the whole sphere (C1). The asymmetric unit of C4 keeps 43
of them, that of D2 47, of O 7 and of I 2; about $183 / |G|$ each, since the orders are 4, 4, 24 and 60. At 5° the
counts are 1,650 (C1), 409 (C4), 413 (D2), 67 (O) and 28 (I). Leaving out mirror views halves each count: 90 for C1
at 15°, 825 at 5°. The job page's sampling plot shows the kept directions with their symmetry copies, which together
cover the sphere evenly.

## The algorithm

1. Read the map (one class of a multi-class job when asked), resample it exactly to the output pixel size and box
   (Fourier cropping or padding), and multiply it by the mask or its complement.
2. Orientations: for the even grid, a Fibonacci sphere of directions `step_deg` apart, the directions in
   $\mathcal{U}$ kept, and copies across the unit's edges thinned (no kept direction within 0.4 steps of a symmetry
   copy of another, the directions nearest $\mathbf{p}_0$ kept first); each at psi 0 or at `psi_step_deg` steps.
   The six axis views, or the list of angles, otherwise. A job holds at most 100,000 projections.
3. Fourier transform of the map on a 2x padded grid. Central slices are sampled trilinearly in batches sized from the
   free GPU memory. For oblique views the map is first divided by the trilinear kernel's transform (the gridding
   correction); for views whose slice lies on the grid's nodes (signed permutations of the axes: the axis views, psi
   in steps of 90°) sampling is exact and the correction is left out.
4. Per image: an optional raised-cosine low-pass (from $0.85/d$ to $1.15/d$ Å⁻¹), an optional CTF, normalisation
   inside the inscribed circle, and inversion to dark protein.
5. Write projections.mrcs, projections.star (rlnAngleRot / Tilt / Psi, zero origins, CTF columns when a CTF was
   applied), the gallery and the plot of the directions with their symmetry copies.

## In the code

The orientations: the asymmetric-unit test and the even grid in it.

<details><summary><code>celeris.volproj.in_asymmetric_unit</code> · celeris/volproj.py:128 · 9 lines</summary>

```python
def in_asymmetric_unit(d: np.ndarray, sym: str, hemisphere: bool = False) -> np.ndarray:
    """Which directions d (n, 3) lie in the asymmetric unit: d is the member of its orbit {S d} nearest p0."""
    ops = direction_ops(sym, hemisphere)
    if len(ops) == 1:
        return np.ones(len(d), bool)
    p0 = _reference_direction(sym or "C1", ops)
    own = d @ p0
    best = np.einsum("sij,nj,i->ns", ops, d, p0).max(1)
    return own >= best - 1e-9
```

</details>

[celeris/volproj.py lines 128-136 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/volproj.py#L128-L136)

<details><summary><code>celeris.volproj.asu_directions</code> · celeris/volproj.py:139 · 12 lines</summary>

```python
def asu_directions(step_deg: float, sym: str = "C1", hemisphere: bool = False) -> tuple[np.ndarray, np.ndarray]:
    """(rot, tilt) in degrees of the even grid's directions in the asymmetric unit, sorted by tilt then rot."""
    from .abinitio import sphere_directions
    if not step_deg > 0:
        raise ValueError("step_deg must be > 0")
    rot, tilt = (x.double().numpy() for x in sphere_directions(float(step_deg)))
    keep = in_asymmetric_unit(direction(rot, tilt), sym, hemisphere)
    rot, tilt = rot[keep] % 360.0, tilt[keep]
    keep = _thin_boundary(direction(rot, tilt), sym, hemisphere, 0.4 * float(step_deg))   # 0.5: gaps of 1.1 steps (I)
    rot, tilt = rot[keep], tilt[keep]
    o = np.lexsort((rot, np.round(tilt, 6)))
    return rot[o], tilt[o]
```

</details>

[celeris/volproj.py lines 139-150 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/volproj.py#L139-L150)

The projector, which the Python API also offers as `cel.projections`; `on_grid` marks the views that skip the
gridding correction, and the batch size follows the free memory.

<details><summary><code>celeris.volproj.project_map</code> · celeris/volproj.py:271 · 72 lines</summary>

```python
def project_map(vol, angles, apix: float, lowpass_a: float = 0.0, ctf: dict | None = None, normalize: bool = False,
                invert: bool = False, shifts_a=None, out=None, dev=None, log=None) -> np.ndarray:
    """Projections (k, b, b) of a map (b^3, centre at voxel b // 2) at RELION Euler angles (k, 3) deg or rotation
    matrices (k, 3, 3): central slices of abinitio.Volume (pad 2 when it fits, else 1), gridding-corrected except at
    orientations on the grid (on_grid), batched from engine.gpu_free. The one projector of the Projections job and of
    cel.projections (api.projections). shifts_a (k, 2): x, y shift of each image (A; the particle centre at +shift).
    ctf: api.ctf() arguments (defocus_u, ...). out: an array (k, b, b) to fill (e.g. an mrcfile memory map); returned."""
    from . import gpu
    from .abinitio import Volume, euler_to_matrix
    from .engine import freqs, gpu_free
    if dev is None:
        dev = gpu.default() if gpu.available() else "cpu"
    v = torch.as_tensor(np.asarray(vol, np.float32)) if not torch.is_tensor(vol) else vol.detach().float()
    b = int(v.shape[0])
    a = np.asarray(angles, np.float64)
    if a.ndim == 3:
        A_all = torch.as_tensor(a, dtype=torch.float32)
    else:
        a = a.reshape(-1, 3)
        A_all = euler_to_matrix(*(torch.as_tensor(a[:, i]) for i in range(3))).float()
    k = len(A_all)
    sh = None if shifts_a is None else torch.as_tensor(np.asarray(shifts_a, np.float32).reshape(-1, 2) / float(apix))
    if sh is not None and len(sh) == 1 and k > 1:
        sh = sh.expand(k, 2)
    if out is None:
        out = np.empty((k, b, b), np.float32)
    pad = _pad_for(b, dev)
    filt = _filters(b, apix, lowpass_a, ctf, dev)
    yy, xx = torch.meshgrid(torch.arange(b, device=dev) - b // 2, torch.arange(b, device=dev) - b // 2, indexing="ij")
    circ = ((yy ** 2 + xx ** 2) <= (b / 2) ** 2).float()
    nc = float(circ.sum())
    per = 48 * b * (b // 2 + 1) + 24 * b * b          # bytes per image in flight (spectrum, image, temporaries)
    fy, fx = freqs(b, dev) if sh is not None else (None, None)
    grid = on_grid(A_all.numpy())
    done = 0
    for gc in (False, True):                          # the on-grid views first, then the rest (one spectrum at a time)
        idx = np.flatnonzero(grid != gc)
        if not len(idx):
            continue
        V = Volume(b, dev, pad=pad, grid_correct=gc)
        V.set_real(v.to(dev))
        if gpu.is_gpu(dev):
            batch = int(np.clip(0.5 * gpu_free(dev) // per, 1, 4096))
        else:
            batch = int(np.clip(2e9 // per, 1, 1024))
        for i in range(0, len(idx), batch):
            sel = idx[i:i + batch]
            P = V.project(A_all[sel].to(dev))
            if filt is not None:
                P = P * filt[None]
            if sh is not None:                              # (api.projections' convention: +x moves the content right)
                t = sh[sel].to(dev)
                P = P * torch.exp(-2j * math.pi / b * (fx[None, None, :] * t[:, 0, None, None]
                                                       + fy[None, :, None] * t[:, 1, None, None]))
            img = torch.fft.irfft2(P, s=(b, b), norm="forward")
            del P
            if normalize:
                mu = (img * circ).sum((1, 2), keepdim=True) / nc
                sd = torch.sqrt((((img - mu) * circ) ** 2).sum((1, 2), keepdim=True) / nc).clamp_min(1e-12)
                img = (img - mu) / sd
            if invert:
                img = -img
            img = img.cpu().numpy()
            if sel[-1] - sel[0] == len(sel) - 1:            # (a contiguous run: one slice of a memory map)
                out[sel[0]:sel[-1] + 1] = img
            else:
                out[sel] = img
            done += len(sel)
            if log and k > batch and (i // batch) % 10 == 0:
                log(f"[proj] {done:,} / {k:,}")
        del V
    return out
```

</details>

[celeris/volproj.py lines 271-342 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/volproj.py#L271-L342)

What a Pick job reads when this job is chosen as its templates: white protein, CTF-modulated projections refused.

<details><summary><code>celeris.volproj.template_images</code> · celeris/volproj.py:619 · 17 lines</summary>

```python
def template_images(job: Job, numbers=()) -> tuple[np.ndarray, float]:
    """A Generate projections job as Pick templates: (n, b, b) white protein (an inverted job's turned back) and the
    pixel size; numbers: only these 1-based projections. CTF-modulated projections are refused (Pick correlates
    templates with phase-flipped micrographs)."""
    import mrcfile
    p = job.find("projections.mrcs")
    if p is None:
        raise ValueError(f"{job.name} has no projections")
    prm = job.params or {}
    if prm.get("ctf"):
        raise ValueError(f"{job.name}: its projections carry a CTF; Pick templates need them without (ctf off)")
    with mrcfile.mmap(p, permissive=True, mode="r") as m:
        d = m.data[None] if m.data.ndim == 2 else m.data
        idx = np.asarray(numbers, int) - 1 if len(numbers or ()) else np.arange(len(d))
        imgs = np.array(d[idx], np.float32)
        apix = float(m.voxel_size.x)
    return (-imgs if prm.get("invert") else imgs), apix
```

</details>

[celeris/volproj.py lines 619-635 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/volproj.py#L619-L635)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `mode` | even | even (a grid over the asymmetric unit), views (the six axis views: ±z, ±x, ±y) or list (`angles`). |
| `step_deg` | 15 | even: the angle between neighbouring directions; 5° gives 1,650 directions over the whole sphere, 15° 183, each divided by the group's order. |
| `psi_step_deg` | 0 | even: in-plane angles 0, step, 2 step ... below 360° at each direction; 0 gives psi 0 only. Picking turns templates in the plane itself, so templates need none. |
| `sym` | empty | The point group whose asymmetric unit is sampled; empty takes the map job's own symmetry (C1 when it has none). |
| `hemisphere` | off | Leaves out mirror views (half the directions). Picking templates should keep them: a mirror image is not produced by in-plane rotation. |
| `angles` | empty | list: rot tilt psi triples in degrees separated by ";" or new lines, or a .star (rlnAngleRot / Tilt / Psi) or .csv (rot, tilt, psi) file. |
| `cls` | 0 | For a map input with classes: the class (1-based); 0 takes the class with most particles. |
| `mask_mode` | none | none, inside (map × mask) or outside (map × (1 − mask)); the soft mask is used as it is. |
| `lowpass_a` | 0 | Low-pass the projections to this resolution (Å, raised-cosine edge); 0: none. |
| `box_px` | 0 | Output box (px); 0: the map's box, or its field of view at a new pixel size. |
| `apix` | 0 | Output pixel size (Å); 0: the map's. The map is resampled exactly (Fourier crop or pad). |
| `normalize` | off | Zero mean and unit standard deviation inside the inscribed circle; off keeps plain line integrals, so inside and outside projections add up. |
| `invert` | off | Dark protein, as particles appear in a micrograph; off gives white protein, as in templates and class averages. |
| `ctf` | off | Multiply each projection by one CTF (the next four settings). Not for Pick templates, which are matched against phase-flipped micrographs. |
| `defocus_um` | 1.5 | CTF defocus (µm, positive = underfocus). |
| `kv` | 300 | CTF voltage (kV). |
| `cs` | 2.7 | CTF spherical aberration (mm). |
| `amp_contrast` | 0.1 | CTF amplitude contrast. |

## Reading the results

- **projections.png**: up to 40 projections, evenly through the set, with their angles. **sampling.png**: the
  projected directions on a rot / tilt plot, with their symmetry copies in grey; the copies cover the sphere.
- The number of projections is about the C1 grid's divided by the group's order (and by 2 with `hemisphere`), times
  the number of psi steps.
- Accuracy: on Gaussian blobs with known analytic projections (box 64 and 128), the gridding-corrected projections of
  oblique views differ by 1.8 to 2.6 % rms (3 to 5 % without the correction); on-grid views are exact.

## Pitfalls

- **Templates with a CTF or with mirrors left out.** A Pick job refuses CTF-modulated projections, and a template set
  without mirror views misses half the views of a particle without symmetry. Make templates with `ctf` and
  `hemisphere` off and psi 0; an inverted job is turned back to white protein when it is used as templates. The Pick
  setting `template_classes` selects projections by their 1-based number.
- **A step too fine.** Each halving of `step_deg` gives four times the directions; with psi steps a job reaches the
  100,000-projection limit quickly, and the job refuses to start.
- **The wrong symmetry.** A group the map does not have leaves views out; the map job's symmetry is used when `sym` is
  empty.
