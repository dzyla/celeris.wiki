# ModelMap: a map computed from an atomic model

## In plain words

Sometimes you need a map before your data have given you one, for example to show the program what to look for. If the
structure of the same or a related protein is known, a map can be computed from it.

Each atom is drawn as a small soft ball, and all balls together are blurred until only the coarse shape is left. The
blurring is on purpose. If the starting map is too detailed, its details can show up in your result although your data
never contained them.

## The problem

Many steps of cryo-EM processing need a map before the data have produced one: a starting reference for a refinement
or a 3D classification, a template for picking or template matching, the basis of a mask, a map to compare a
reconstruction with. When a structure of the same or a related molecule is known, such a map can be computed from its
atomic model. It has to be on the right grid (box and pixel size of the particles, or the frame of another map), at a
resolution low enough not to impose the model's details on new data, and physically right in shape: what the electron
beam sees is the Coulomb potential of the atoms, whose profile per element is its electron scattering factor.
*Map from model* (job type ModelMap) computes that map for a model (a PDB entry, a file, or the model of a Fit model,
Model from sequence or Refine model job) at a chosen resolution, pixel size and box. The result is a map job like any
other, so every map input takes it.

## The idea in simple terms

Each atom is drawn as a small, soft blob whose size and weight depend on its element: a sulphur is heavier than a
carbon, and every atom is smeared by its own thermal and positional uncertainty, its B-factor. Adding the blobs of all
atoms gives a map at the finest detail the model holds. That map is then blurred to the chosen resolution, the way a
photograph is printed at a lower resolution: features smaller than the resolution disappear, the overall shape
remains.

The picture leaves out the microscope: the map has no CTF, no noise and no solvent contrast, and its scale is
arbitrary. Jobs that take a reference scale and filter it themselves.

## The model

Each atom contributes the five-Gaussian approximation of its electron scattering factor for a neutral atom (Peng et
al. 1996), $f(s) = \sum_i a_i \exp(-b_i s^2)$ with $s = \sin\theta / \lambda$ in Å⁻¹. It is blurred by the atom's
B-factor $B$ (Å²; or by one B for all atoms, `b_factor`) and by a uniform sampling blur $b_{add} = 10\,\mathrm{apix}^2$
that keeps the narrowest Gaussians sampled on a grid of pixel size apix (Å). At distance $r$ (Å) from an atom of
occupancy $q$:

$$\rho(r) = q \sum_{i=1}^{5} a_i \left(\frac{4\pi}{b_i + B + b_{add}}\right)^{3/2} \exp\left(-\frac{4\pi^2 r^2}{b_i + B + b_{add}}\right)$$

The map is the sum over the atoms; hydrogens are included only with `hydrogens`. Every alternate conformer is drawn,
each atom weighted by its occupancy, so two half-occupied conformers each contribute half a side chain. Charges are
ignored: the potential of a charged group differs from that of neutral atoms mostly at low scattering angles, so in an
experimental map negatively charged side chains (Asp, Glu) are often weaker than in the model map, and cations
stronger.

The map is then low-passed to the resolution $d$ (Å), with $k$ the spatial frequency in Å⁻¹:

- **cosine** (default): 1 below $0.85/d$, 0 above $1.15/d$, and between them a raised-cosine edge,

$$w(k) = \frac{1}{2} + \frac{1}{2}\cos\left(\pi\, \frac{k - 0.85/d}{0.3/d}\right)$$

- **gaussian**: $w(k) = \exp(-k^2 d^2)$, an amplitude of $1/e$ at $k = 1/d$, which is a B-factor of $4 d^2$ in the
  convention $\exp(-B k^2 / 4)$: a smooth fall-off without the ringing a sharp edge causes;
- **none**: only the atoms' own B-factors and the sampling blur.

The sampling blur is part of the map: at a pixel of 2.67 Å it is 71 Å², which lowers the amplitude at 8 Å to
$\exp(-71/(4 \cdot 8^2)) = 0.76$ of the unblurred model's. The map is not normalised to the particles' scale or
contrast.

**The grid.** Box, pixel size and origin come from the first of these that applies:

1. A **grid** input (another map job): its box, pixel size and header origin. The model stays in that map's frame, so
   the new map overlays it voxel for voxel. If `apix` or `box` differ from the grid map's, the new grid keeps that
   map's frame: its centre voxel lies at the same point in space as the grid map's centre voxel.
2. A **particles** input: the particles' box and pixel size, with the model centred, as a refinement reference needs.
3. Neither: pixel size `apix`, or $d/3$ but at least 0.5 Å; box `box`, or twice the largest distance of an atom from
   the model's centroid plus $2d$ plus 10 Å, rounded up to an even number of voxels.

With `centre` (cases 2 and 3), the model's centroid is put on voxel `box // 2` and the shift is kept in the MRC
header's origin, so the model still lies on the map in Å: Fit model and Map vs model read the origin.

## A worked example

Bovine pancreatic trypsin inhibitor (58 residues, 454 atoms, mean B 15.6 Å²) has its farthest atom 19.3 Å from the
centroid. At the default resolution of 8 Å and without grid input, the pixel size is $8/3 = 2.67$ Å, and the box is
$2 \cdot 19.3 + 2 \cdot 8 + 10 = 64.7$ Å, 25 voxels, rounded up to 26 (69.3 Å). The cosine edge runs from
$0.85/8 = 0.106$ Å⁻¹ (9.4 Å) to $1.15/8 = 0.144$ Å⁻¹ (7.0 Å), below the Nyquist frequency of that grid,
$1/(2 \cdot 2.67) = 0.19$ Å⁻¹ (5.3 Å). At 20 Å, a resolution suited to a starting reference, the same model gives a
pixel of 6.67 Å and a box of 14 voxels (93 Å).

## The algorithm

1. Read the model's first model (every alternate conformer, weighted by occupancy) and keep `chains`.
2. Choose the grid as above.
3. Add every atom's Gaussians into the voxels around it, out to where its widest term falls to 1/1000 of its peak.
4. Low-pass with `filter`.
5. Write map.mrc with the origin in the header, the same map as map_nomask.mrc (the name under which refinement jobs
   store their unmasked map, so that every job that reads a map input finds it), and map_views.png.
6. Warn when atoms fall outside the box or when the resolution is finer than the Nyquist limit, $2\,\mathrm{apix}$.

## In the code

The job's arithmetic: grid, B-factors, model map and filter.

<details><summary><code>celeris.molmap.model_to_map</code> · celeris/molmap.py:85 · 25 lines</summary>

```python
def model_to_map(model, resolution_a: float, apix: float = 0.0, box: int = 0, origin_a=None, b_factor: float = -1.0,
                 filter: str = "cosine", hydrogens: bool = False, dev=None) -> tuple[np.ndarray, float, np.ndarray]:
    """The model's map: (map (box^3, z y x), pixel size, origin (x, y, z A)). origin_a None: the model centred (its
    centroid on voxel box // 2)."""
    from dataclasses import replace
    from .modelfit import lowpass
    from .modelval import model_map
    apix = float(apix) if apix and apix > 0 else max(0.5, resolution_a / 3.0)
    xyz = np.asarray(model.xyz, np.float64)
    c = xyz.mean(0)
    if not box:
        ext = float(np.linalg.norm(xyz - c, axis=1).max()) if len(xyz) else 10.0
        box = int(math.ceil((2 * ext + 2 * resolution_a + 10) / apix))
        box += box % 2
    origin = (c - (box // 2) * apix) if origin_a is None else np.asarray(origin_a, np.float64)
    m = model if b_factor is None or b_factor < 0 else replace(model, b=np.full(len(model), float(b_factor), np.float32))
    v = model_map(m, int(box), apix, origin, hydrogens=hydrogens, dev=dev)
    if filter == "cosine":
        v = lowpass(v, apix, resolution_a)
    elif filter == "gaussian":
        n = v.shape[0]
        from .maputil import kgrid3
        k2 = (kgrid3(n, v.device) / (n * apix)) ** 2
        v = torch.fft.irfftn(torch.fft.rfftn(v) * torch.exp(-k2 * resolution_a ** 2), s=v.shape)
    return v.cpu().numpy().astype(np.float32), apix, origin
```

</details>

[celeris/molmap.py lines 85-109 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/molmap.py#L85-L109)

The five-Gaussian model map, shared with [[ModelValidate: how well an atomic model explains a map|modelvalidate]] and [[FitModel: placing an atomic model in a map|fitmodel]]. `B` holds the atom's B plus each term's
$b_i$ plus $b_{add}$, and `A` the real-space amplitude $(4\pi/B)^{3/2}$.

<details><summary><code>celeris.modelval.model_map</code> · celeris/modelval.py:1669 · 39 lines</summary>

```python
def model_map(m: Model, n: int, apix: float, origin_a=(0.0, 0.0, 0.0), b_add: float | None = None,
              hydrogens: bool = True, dev=None) -> torch.Tensor:
    """The model's electron scattering density on an n^3 grid at apix (arrays z, y, x; voxel = (x - origin) / apix).
    b_add: uniform blur (A^2; None: 10 apix^2 so the narrowest Gaussians are sampled)."""
    dev = dev or _dev()
    keep = np.ones(len(m), bool) if hydrogens else ~np.isin(m.element, ("H", "D"))
    xyz = torch.as_tensor((m.xyz[keep] - np.asarray(origin_a)[None]) / apix, dtype=torch.float32, device=dev)
    a, bb = _coeffs(m.element[keep])
    b_add = 10.0 * apix * apix if b_add is None else b_add
    B = torch.as_tensor(np.clip(m.b[keep], 0, None)[:, None] + bb + b_add, dtype=torch.float32, device=dev)  # (n, 5)
    A = torch.as_tensor(a * m.occ[keep][:, None], dtype=torch.float32, device=dev) * (4 * math.pi / B) ** 1.5
    K = 4 * math.pi ** 2 / B                                                # exp(-K r^2), r in A
    vol = torch.zeros(n ** 3, device=dev)
    if not len(K):
        return vol.reshape(n, n, n)
    # each atom's neighbourhood: where its widest term falls to 1e-3 of its peak; atoms grouped by that radius in
    # voxels, so one atom at B 500 does not widen every other atom's cube (20k atoms at B 30 + one at 500 on the CPU:
    # 4.2 s with one radius for all, 0.4 s grouped)
    hs = torch.ceil(torch.sqrt(math.log(1e3) / K.min(1).values) / apix).long().clamp_(min=1)
    for h in torch.unique(hs).tolist():
        sel = torch.nonzero(hs == h).flatten()
        o = torch.arange(-h, h + 1, device=dev)
        L = len(o)
        sph = ((o[:, None, None] ** 2 + o[None, :, None] ** 2 + o[None, None, :] ** 2) <= (h + 1) ** 2)    # (z, y, x)
        per = max(1, int(5e6 // int(sph.sum())))                       # (~100 MB of temporaries per chunk)
        for i in range(0, len(sel), per):
            j = sel[i:i + per]
            p = xyz[j]
            base = torch.round(p).long()
            ia = base[:, None, :] + o[None, :, None]                    # (m, L, 3) voxel per axis
            d2 = ((o.float()[None, :, None] + (base.float() - p)[:, None, :]) * apix) ** 2   # (m, L, 3) A^2 per axis
            # exp(-K r^2) = the product of its three axes' factors: per atom and term 3 L exponentials, not L^3
            e = torch.exp(-K[j][:, :, None, None] * d2[:, None])         # (m, 5, L, 3)
            val = torch.einsum("mtz,mty,mtx->mzyx", e[..., 2] * A[j][:, :, None], e[..., 1], e[..., 0])
            ib = (ia >= 0) & (ia < n)
            ok = sph[None] & ib[:, :, None, None, 2] & ib[:, None, :, None, 1] & ib[:, None, None, :, 0]
            lin = (ia[:, :, None, None, 2] * n + ia[:, None, :, None, 1]) * n + ia[:, None, None, :, 0]
            vol.index_add_(0, lin[ok], val[ok])
    return vol.reshape(n, n, n)
```

</details>

[celeris/modelval.py lines 1669-1707 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelval.py#L1669-L1707)

The cosine low-pass:

<details><summary><code>celeris.modelfit.lowpass</code> · celeris/modelfit.py:148 · 8 lines</summary>

```python
def lowpass(v: torch.Tensor, apix: float, res_a: float) -> torch.Tensor:
    """A raised-cosine low-pass of a cubic map: 1 below 0.85 / res, 0 above 1.15 / res."""
    n = v.shape[0]
    from .maputil import kgrid3
    k = kgrid3(n, v.device) / (n * apix)                   # 1/A
    f0, f1 = 0.85 / res_a, 1.15 / res_a
    w = 0.5 + 0.5 * torch.cos(math.pi * ((k - f0) / (f1 - f0)).clamp(0, 1))
    return torch.fft.irfftn(torch.fft.rfftn(v) * w, s=v.shape)
```

</details>

[celeris/modelfit.py lines 148-155 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelfit.py#L148-L155)

## Settings

Inputs (all optional): **model job**, a Fit model, Model from sequence or Refine model job that holds the model, or
the `model` setting instead; **grid**, a map job whose box, pixel size and origin the map takes; **particles**, a
particle set whose box and pixel size the map takes, with the model centred.

| Setting | Default | What it changes |
|---|---|---|
| `model` | empty | The model: a PDB ID (downloaded) or a .pdb / .cif file. Empty: the model of the model job input. |
| `assembly` | empty | For a PDB ID: a biological assembly (1, 2, ...) instead of the deposited coordinates. |
| `chains` | empty | Only these chains (for example "A, B"); empty: all. |
| `resolution_a` | 8 Å | The low-pass. For a starting reference use 20 to 30 Å, so that the data, not the model, decide the details; for a template about the data's expected resolution. |
| `apix` | 0 | Pixel size in Å. 0: the grid input's, else $d/3$ (at least 0.5 Å). |
| `box` | 0 | Box in voxels. 0: the grid input's, else the model's extent plus $2d$ plus 10 Å. |
| `b_factor` | -1 | One B-factor (Å²) for every atom; -1 keeps each atom's own. A model with very high or uneven B-factors comes out blurred there. |
| `filter` | cosine | cosine (edge from $0.85/d$ to $1.15/d$), gaussian ($B = 4 d^2$, no ringing) or none. |
| `centre` | on | Without a grid input: the model's centroid on the box centre, with the shift in the header origin; off: the model where its coordinates put it (origin 0). |
| `sym` | C1 | The point group recorded for jobs that start from this map; nothing is symmetrised. |
| `hydrogens` | off | Include hydrogen atoms when the model has them; they add little density. |

## Reading the results

- **map_views.png** shows central sections and projections of the map. The model should be whole and centred, or,
  with a grid input, where it lies in that map's frame.
- **atoms_in_box** below 1 means part of the model was cut off by the box: use a larger box, or no grid input.
- The summary records box, pixel size, origin and where the grid came from.

## Pitfalls

- **Model bias.** A starting reference from a model carries the model's features. Low-pass it well below the
  resolution you hope to reach, and judge the refinement by the gold-standard FSC of the data ([[Resolution: the Fourier shell correlation|fsc]]), not by its
  agreement with the model.
- **Hand.** The hand of a model map is the model's. A refinement started from it, low-passed to 20 to 30 Å, keeps the
  hand of a correctly built model, even when an ab initio map of the same data had the other one.
- **Resolution finer than the grid.** A resolution finer than twice the pixel size cannot be represented; the job
  warns, and the map holds only what the grid can.
- **Different molecules.** A model of a homologue or of another conformational state gives a reference that differs
  from the sample at intermediate resolution; low-pass it further.

## References

1. Peng LM, Ren G, Dudarev SL, Whelan MJ (1996) Robust Parameterization of Elastic and Absorptive Electron Atomic Scattering Factors. *Acta Crystallographica Section A* 52:257-276. [doi:10.1107/S0108767395014371](https://doi.org/10.1107/S0108767395014371)
