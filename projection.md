# Projections and the central slice

## In plain words

An electron microscope does not photograph the surface of a protein. The electrons pass through it, and everything along
their way is added up in one flat picture, as in a medical X-ray image. Such a picture is called a **projection**. Front
and back lie on top of each other, so one picture cannot say how deep anything is.

Pictures from other sides supply what is missing. There is an exact rule for what each one contributes. Think of all the
information about the protein as filling a ball. One picture fills one flat slice through the centre of the ball, and
the direction of the slice is the direction the picture was taken from. With enough slices in enough directions the
ball is full, and the protein can be computed from it.

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/projection.html#demo-projection) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). Beta-galactosidase (PDB 5A1A), four identical chains in four colours. Left: its backbone, near parts bright; drag it or use the sliders. Middle: the picture the microscope would take from there, without noise or defocus. Right: the slice of the ball (the protein's 3D Fourier transform) that this picture measures, seen from a fixed place.


Three things to try:

1. **Turn the protein slowly.** The picture changes completely within a quarter turn, although it is the same protein.
   In a real data set all these pictures are mixed, and the program has to find out which one was taken from where.
2. **Choose "One chain" and turn it by 180°.** The picture from behind is the mirror image of the picture from the
   front. This is why pictures alone cannot tell a protein from its mirror image.
3. **Keep a few slices.** They all cross in the centre, where coarse shape is stored, and spread apart towards the
   edge, where fine detail is stored. Fine detail therefore needs many more pictures.

## The problem

The electron beam passes through the whole thickness of a particle, so each image is, to a good approximation, a
**projection**: the 3D Coulomb potential summed along the beam. Reconstructing a map means undoing many projections
taken from unknown directions. This page sets out the geometry Celeris uses (RELION's Euler angles and the convention
image = A @ volume), the central slice theorem that turns a projection into a plane through the map's Fourier
transform, how projections are computed and how images are put back (back-projection), and the interpolation error both
steps make and how it is corrected.

## The idea in simple terms

Hold a glass sculpture up to a lamp and look at its shadow: every point of the sculpture along a line of light adds to
one point of the shadow. Turn the sculpture and the shadow changes. A set of shadows from many directions determines
the sculpture, and the central slice theorem says how: in Fourier space, each shadow is one flat slice through the
centre of the sculpture's 3D transform. Collect slices at enough angles and they fill the transform; transform back and
the sculpture appears.

The picture assumes that the whole thickness of the particle is in focus at once. For thick particles at high
resolution it is not, and the slices become curved (the Ewald sphere, under Pitfalls).

## Orientations: image = A @ volume

A particle's orientation is a rotation matrix $A$ that takes **map coordinates to image coordinates**: a point $r$ of
the map lands at $A r$, whose first two components are its position in the image and whose third is along the beam.
The projection image is

$$p_A(x, y) = \int V\left(A^T (x, y, z)^T\right)\, dz$$

and, with a shift $t$ of the particle from the box centre, the recorded image is $p_A$ moved by $t$. The viewing
direction (the beam, seen from the map) is the third row of $A$.

$A$ is stored as RELION's three Euler angles (rot, tilt, psi), $Z$-$Y$-$Z$ in RELION's rotating-axes convention
(Scheres 2012):

$$A = R_z(\psi)\, R_y(\theta)\, R_z(\phi)$$

with $R_z(a) = ((\cos a, \sin a, 0), (-\sin a, \cos a, 0), (0, 0, 1))$ and
$R_y(a) = ((\cos a, 0, -\sin a), (0, 1, 0), (\sin a, 0, \cos a))$ (rows). These are the passive forms (the coordinate
axes turned by $a$); the active rotation of a vector by $a$ is their transpose, $R_z(-a)$. rot ($\phi$) and tilt
($\theta$) set the viewing direction $(\sin\theta \cos\phi, \sin\theta \sin\phi, \cos\theta)$ on the sphere; psi turns
the image in its plane. This is the convention of RELION's star files, and Celeris's projections were checked against
the results of RELION refinements with it; cryoSPARC exports are converted on the way out.

At tilt 0° or 180° only rot ± psi is defined; the conversion from a matrix then puts everything into psi. In-plane
turns are left-multiplications: the active rotation by $a$ in the image, applied as $R_z(-a)\, A$, is the projection at
$A$ turned counter-clockwise by $a$. The 2D classifier's model of a particle is the same thing in 2D: the class
rotated by psi and shifted by $t$.

## The central slice theorem

Transform the projection: the integral over $z$ becomes the $k_z = 0$ plane of the 3D transform (Crowther et al.
1970). With $\hat{V}$ the 3D Fourier transform of the map,

$$P_A(k_x, k_y) = \hat{V}\left(A^T (k_x, k_y, 0)^T\right)$$

The 2D transform of a projection is the plane through the origin of $\hat{V}$ perpendicular to the viewing direction.
Every image therefore measures one central plane of the map's spectrum; enough images at enough directions fill the
whole 3D spectrum, and a direction never seen leaves a cone or wedge of Fourier space empty (preferred orientation; the
directional FSC of [[Resolution: the Fourier shell correlation|fsc]]).

Adding the shift and the CTF ([[The contrast transfer function|ctf]]) gives the model of an observed image that every refinement and reconstruction
uses, with $L$ the box size in Å:

$$X_i(k) = c_i(k)\, e^{-2\pi i\, k \cdot t_i / L}\, \hat{V}(A_i^T k) + N_i(k)$$

## A worked example

Figure 1 checks the theorem on a density map of bovine pancreatic trypsin inhibitor (the public model of 58 residues
in the repository; box 64 at 1 Å per voxel) at rot 40°, tilt 70°, psi 0°. The projection is computed twice. Once in
real space, straight from the definition: the map is sampled along the beam through every image pixel and summed. Once
in Fourier space, by Celeris's projector: the central slice is read from the map's 3D transform (on a 2× padded grid,
with the gridding correction below) and transformed back. The two log-amplitude spectra look the same, and the two
images correlate 0.9986; the small difference is interpolation error in both computations.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/projection-slice.svg"><img src="figures/projection-slice.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* The central slice theorem on a simulated map. From left: the projection computed in real space by summing the map along the beam; its 2D Fourier transform; the central slice of the map's 3D transform at the same orientation, read by `celeris.abinitio.Volume.project`; that slice transformed back to an image. Log amplitudes are on one colour scale over 3.2 decades.


## The algorithm

**Projection.** For each 2D frequency $(k_x, k_y)$ of the image's half spectrum:

1. compute the 3D point $q = A^T (k_x, k_y, 0)$, scaled by the padding, since the spectrum lives on the 2× padded grid
   of [[Fourier transforms, sampling and filters|fourier]];
2. read the spectrum there by **trilinear interpolation** from its 8 neighbouring grid nodes;
3. multiply by the checkerboard $(-1)^{k_x + k_y}$, the phase of a half-box shift: the 3D spectrum has its origin at the
   map centre, while an image's FFT has its origin at pixel 0, and the particle sits at pixel $b/2$.

With an anisotropic magnification fitted by CtfRefine, $(k_x, k_y)$ is first turned into $M (k_x, k_y)$. Refinements
project only the band of frequencies they score.

The 2D classifier needs no 3D projections: it rotates 2D classes, by upsampling each class 2× in Fourier space and
turning it by bilinear interpolation on that finer grid, then taking the transform of every rotated copy.

**Back-projection.** Reconstruction is the adjoint: each image's Fourier values are put back at the 3D points $A_i^T k$
their frequencies came from. Since those points lie between grid nodes, each value is **splatted** onto the 8
surrounding nodes with trilinear weights $w$, the same weights interpolation would have read with. Two grids
accumulate, for every voxel $q$:

$$\mathrm{num}(q) = \sum_i \sum_k w_{ikq}\, c_i(k)\, X_i^{\prime}(k)$$

$$\mathrm{den}(q) = \sum_i \sum_k w_{ikq}\, c_i(k)^2$$

($X_i^{\prime}$ is the image with its shift removed) and the map is solved voxel by voxel,

$$\hat{V}(q) = \frac{\mathrm{num}(q)}{\mathrm{den}(q) + \lambda(|q|)}$$

the weighted least-squares answer of the Wiener correction of [[The contrast transfer function|ctf]], one small problem per voxel. The regulariser
$\lambda$ and the two ways of choosing it are on the [[Reconstruct: a 3D map from images at known poses|reconstruct]] page. Further details of the insertion:

- Only the $q_x \geq 0$ half of the grid is accumulated (RELION's layout): a point with $q_x < 0$ goes in as its Friedel
  mate $(-q, \overline{X})$. The $q_x = 0$ plane then holds points and mates that are completed once, and the solve
  writes the other half as the conjugate mirror. Half the memory, half the splatting.
- The image's $k_x = 0$ column is inserted at half weight, since it already stands for its mates.
- Symmetry is applied once to the finished accumulators, not per image ([[Symmetry and the asymmetric unit|symmetry]]).

**Gridding correction.** Trilinear interpolation in Fourier space is a convolution of the spectrum with a small kernel,
so in real space it multiplies the map by that kernel's transform, $\mathrm{sinc}^2(\pi x / G)$ per axis, with $x$ the
distance from the centre in voxels and $G$ the padded grid size. A projection read from the spectrum is thus the
projection of a map darkened towards its edges, and a reconstruction is darkened the same way by splatting. At pad 2
the factor is 0.81 at the box edge; at pad 1 it is 0.41. The correction divides it out: before a map is transformed
for projection, and after a reconstruction is transformed back.

On simulated 96³ maps of blobs, the projection error against pad 4 drops from 10 % to 3.5 % with the correction at pad
2 (20 % at pad 1 without it), the reconstruction error from 7.7 % to 3.1 % at pad 2 and from 25 % to 11 % at pad 1. Pad
2 alone does most of the work, so the refinements leave the correction off at pad 2 (Refine3D's `grid_correct`, off
by default) and always turn it on at pad 1, which they fall back to when the pad-2 volumes do not fit in GPU memory
(box 512 in 16 GB). Ab initio leaves it off. Trilinear interpolation on a 2× padded grid is the scheme of RELION
(Scheres 2012); gridding with a Kaiser-Bessel kernel and density compensation is the more accurate alternative
(Penczek et al. 2004).

## In the code

The Euler conversions:

<details><summary><code>celeris.abinitio.euler_to_matrix</code> · celeris/abinitio.py:280 · 11 lines</summary>

```python
def euler_to_matrix(rot, tilt, psi) -> torch.Tensor:
    """RELION Euler angles (deg, tensors of shape (n,)) -> (n, 3, 3)."""
    r, t, p = (torch.deg2rad(torch.as_tensor(v, dtype=torch.float32)) for v in (rot, tilt, psi))
    cos_r, sin_r, cos_t, sin_t, cos_p, sin_p = r.cos(), r.sin(), t.cos(), t.sin(), p.cos(), p.sin()
    # A = Rz(psi) Ry(tilt) Rz(rot) (coordinate rotations, Heymann et al. 2005); its third row is the viewing direction
    view = torch.stack([sin_t * cos_r, sin_t * sin_r, cos_t], -1)
    row0 = torch.stack([cos_p * cos_t * cos_r - sin_p * sin_r, cos_p * cos_t * sin_r + sin_p * cos_r,
                        -cos_p * sin_t], -1)
    row1 = torch.stack([-sin_p * cos_t * cos_r - cos_p * sin_r, -sin_p * cos_t * sin_r + cos_p * cos_r,
                        sin_p * sin_t], -1)
    return torch.stack([row0, row1, view], -2)
```

</details>

[celeris/abinitio.py lines 280-290 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L280-L290)

<details><summary><code>celeris.abinitio.matrix_to_euler</code> · celeris/abinitio.py:293 · 14 lines</summary>

```python
def matrix_to_euler(A: torch.Tensor):
    """(n, 3, 3) -> RELION (rot, tilt, psi) in degrees."""
    dev = A.device
    A = gpu.exact(A)              # (float64; on the CPU for MPS)
    tilt = torch.atan2(torch.hypot(A[:, 2, 0], A[:, 2, 1]), A[:, 2, 2])   # (acos loses tilts below ~0.03 deg)
    rot = torch.atan2(A[:, 2, 1], A[:, 2, 0])
    psi = torch.atan2(A[:, 1, 2], -A[:, 0, 2])
    degen = torch.abs(torch.sin(tilt)) < 1e-6   # tilt 0 or 180: only rot+-psi is defined
    if degen.any():
        rot = torch.where(degen, torch.zeros_like(rot), rot)
        flat = torch.where(A[:, 2, 2] > 0, torch.atan2(-A[:, 1, 0], A[:, 0, 0]),   # tilt 0: psi + rot; tilt 180:
                           torch.atan2(A[:, 1, 0], -A[:, 0, 0]))                    # psi - rot (RELION's split)
        psi = torch.where(degen, flat, psi)
    return tuple(torch.rad2deg(v).float().to(dev) for v in (rot, tilt, psi))
```

</details>

[celeris/abinitio.py lines 293-306 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L293-L306)

The 3D points of a slice: `_coords` lifts each 2D frequency into the padded grid.

<details><summary><code>celeris.abinitio.Volume._coords</code> · celeris/abinitio.py:636 · 25 lines</summary>

```python
    def _coords(self, A: torch.Tensor, keep: torch.Tensor | None = None, kz: torch.Tensor | None = None):
        """Grid coordinates (x, y, z) of the 2D half-plane frequencies at orientations A: (n, b, bh, 3), or
        (n, P, 3) for the frequencies selected by the boolean mask keep (b, bh). kz (with keep: (P,), the selected
        frequencies' own values): each frequency lifted off the central plane by kz (cycles / box) along the beam,
        A^T (kx, ky, kz) - the curved Ewald sphere (insert(kz=))."""
        fy, fx = self.fy, self.fx
        At = A.to(self.dev).transpose(1, 2)            # columns: volume axes in image coordinates
        if keep is None:
            kx, ky = fx[None, None, :, None], fy[None, :, None, None]
            if self.mag is not None:
                M = self.mag
                kx, ky = M[0, 0] * kx + M[0, 1] * ky, M[1, 0] * kx + M[1, 1] * ky
            q = kx * At[:, None, None, :, 0] + ky * At[:, None, None, :, 1]   # A^T (kx, ky, 0)
            if kz is not None:
                q = q + kz.to(self.dev)[None, :, :, None] * At[:, None, None, :, 2]
        else:
            _, kx, ky = self._masked(keep)[:3]
            kx, ky = kx[None, :, None], ky[None, :, None]
            if self.mag is not None:
                M = self.mag
                kx, ky = M[0, 0] * kx + M[0, 1] * ky, M[1, 0] * kx + M[1, 1] * ky
            q = kx * At[:, None, :, 0] + ky * At[:, None, :, 1]
            if kz is not None:
                q = q + kz[None, :, None] * At[:, None, :, 2]
        return q * self.pad
```

</details>

[celeris/abinitio.py lines 636-660 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L636-L660)

The projection. It has two paths, a fused GPU kernel and a torch fallback that does the same sums; `keep` restricts it
to a cached list of frequencies (the band a refinement scores), `checker` is the half-box phase, and `mag` the
anisotropic magnification.

<details><summary><code>celeris.abinitio.Volume.project</code> · celeris/abinitio.py:697 · 35 lines</summary>

```python
    def project(self, A: torch.Tensor, keep: torch.Tensor | None = None, kz: torch.Tensor | None = None) -> torch.Tensor:
        """Projection spectra at orientations A (n, 3, 3): (n, b, b//2+1), or (n, P) for the frequencies in keep.
        Chunked so that a few million points are sampled at a time (the fused kernel of splat.py: all at once). kz
        ((b, bh), or (P,) with keep; cycles / box): each frequency sampled off the central plane by kz along the beam -
        a cap of the Ewald sphere (_coords; the torch path)."""
        if kz is None and self.ft is not None and self.ft.dtype == torch.float32 \
                and not (self.ft.requires_grad or A.requires_grad) and splat.enabled(self.ft):
            try:
                kx, ky, chk = self._kxy(keep)
                out = splat.project(self.ft, A.to(self.dev), kx, ky, chk)
                if self.cres is not None:
                    out = out * (self.cres.reshape(-1) if keep is None else self._masked(keep)[6])
                return out if keep is not None else out.reshape(len(A), self.b, self.b // 2 + 1)
            except gpu.OutOfMemoryError:                 # not a kernel failure: the torch path needs a little more
                raise
            except Exception as e:                       # the torch path from now on
                splat.disable(e)
                print(f"[3d] fused projection kernel unavailable ({e}): torch path", flush=True)
        out = []
        G = self.G
        if keep is None:
            P, chk = self.b * (self.b // 2 + 1), self.centre_phase
        else:
            _, _, _, chk, _, P, cr = self._masked(keep)
            chk = chk if cr is None else chk * cr
        chunk = max(1, 4_000_000 // max(P, 1))
        for i in range(0, len(A), chunk):
            q = self._coords(A[i:i + chunk], keep, kz)
            g = ((q + G // 2 + 0.5) / G * 2 - 1).reshape(1, len(q), -1, 1, 3)
            s = grid_sample_1(self.ft, g)
            out.append(torch.complex(s[0], s[1]).reshape(q.shape[:-1]) * chk)
        if not out:
            shape = (0, self.b, self.b // 2 + 1) if keep is None else (0, P)
            return torch.zeros(shape, dtype=torch.complex64, device=self.dev)
        return torch.cat(out)
```

</details>

[celeris/abinitio.py lines 697-731 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L697-L731)

The 2D classifier's rotation of a class on its upsampled grid (content counter-clockwise about pixel $b/2$):

<details><summary><code>celeris.engine.rot_grid</code> · celeris/engine.py:283 · 15 lines</summary>

```python
def rot_grid(angles_deg: torch.Tensor, b_out: int, b_in: int) -> torch.Tensor:
    """grid_sample grid that rotates content counter-clockwise (x=col, y=row) by angle,
    about pixel b/2, reading from a (b_in/b_out)-times oversampled input."""
    dev = angles_deg.device
    c = b_out // 2
    r = torch.arange(b_out, device=dev, dtype=torch.float32) - c
    y, x = torch.meshgrid(r, r, indexing="ij")
    a = torch.deg2rad(angles_deg)[:, None, None]
    ca, sa = torch.cos(a), torch.sin(a)
    xs = ca * x + sa * y  # source = R(-a) @ (x, y)
    ys = -sa * x + ca * y
    s = b_in / b_out
    u = (xs * s + b_in // 2 + 0.5) / b_in * 2 - 1
    v = (ys * s + b_in // 2 + 0.5) / b_in * 2 - 1
    return torch.stack([u, v], dim=-1)
```

</details>

[celeris/engine.py lines 283-297 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/engine.py#L283-L297)

The insertion. The numerator's two parts and the weight are one array of three columns, so each trilinear corner is one
`index_add_`; corners outside the grid add weight 0 at index 0 instead of being compacted away.

<details><summary><code>celeris.abinitio.Volume._insert</code> · celeris/abinitio.py:885 · 34 lines</summary>

```python
    def _insert(self, x, w, A, keep, kz=None):
        G, H = self.G, self.G // 2
        flat, _, _, chk, hwk, _, cr = self._masked(keep)
        if cr is not None:
            chk = chk * cr.conj()
        q = self._coords(A, keep, kz).reshape(-1, 3)        # (n P, 3)
        v = (x.reshape(len(x), -1)[:, flat] * (chk * hwk)).reshape(-1)
        ww = (w.reshape(len(w), -1)[:, flat] * hwk).float().reshape(-1)
        neg = q[:, 0] < 0                                   # into the x >= 0 half as the Friedel mate
        q = torch.where(neg[:, None], -q, q)
        val = torch.cat([torch.view_as_real(torch.where(neg, v.conj(), v).resolve_conj()), ww[:, None]], 1)  # (nP, 3)
        del v, ww, neg
        p = q + torch.tensor([0.0, G // 2, G // 2], device=q.device)
        p0 = torch.floor(p)
        f = p - p0
        p0 = p0.long()
        # every point at all 8 corners: an out-of-grid corner adds weight 0 at index 0 (boolean compaction waited for
        # the GPU 16 times per chunk). The per-axis weights, in-grid tests and the base index are made once, not per
        # corner (the same sums; box 360: 0.078 -> 0.057 ms per image at pad 1, 0.112 -> 0.090 at pad 2 on an RTX 5090 -
        # the scattered additions themselves take ~0.06)
        ix0, iy0, iz0 = p0[:, 0], p0[:, 1], p0[:, 2]
        okx = (ix0 < H, ix0 + 1 < H)
        oky = ((iy0 >= 0) & (iy0 < G), (iy0 >= -1) & (iy0 + 1 < G))
        okz = ((iz0 >= 0) & (iz0 < G), (iz0 >= -1) & (iz0 + 1 < G))
        wx, wy, wz = (1 - f[:, 0], f[:, 0]), (1 - f[:, 1], f[:, 1]), (1 - f[:, 2], f[:, 2])
        base = (iz0 * G + iy0) * H + ix0
        del p, p0, f, q
        for dz in (0, 1):
            for dy in (0, 1):
                wzy, okzy = wz[dz] * wy[dy], okz[dz] & oky[dy]
                for dx in (0, 1):
                    ok = okzy & okx[dx]
                    idx = torch.where(ok, base + ((dz * G + dy) * H + dx), 0)
                    self.acc.index_add_(0, idx, val * torch.where(ok, wzy * wx[dx], 0.0)[:, None])
```

</details>

[celeris/abinitio.py lines 885-918 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L885-L918)

The gridding profile and its use when a map is read back:

<details><summary><code>celeris.abinitio.Volume._kernel</code> · celeris/abinitio.py:523 · 5 lines</summary>

```python
    def _kernel(self) -> torch.Tensor:
        """sinc^2(pi x / G) for the b voxels of one axis (x from the centre): the trilinear interpolation's
        real-space factor per axis."""
        x = (torch.arange(self.b, device=self.dev, dtype=torch.float32) - self.b // 2) / self.G
        return torch.special.sinc(x) ** 2
```

</details>

[celeris/abinitio.py lines 523-527 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L523-L527)

<details><summary><code>celeris.abinitio.Volume.real</code> · celeris/abinitio.py:569 · 36 lines</summary>

```python
    def real(self, slab=None) -> torch.Tensor:
        """The real-space map (b^3): the inverse transform done axis by axis, keeping only the central b of each
        axis after its transform, in slabs (the whole padded grid at once held ~4 complex G^3 arrays: 4 GB at box 256,
        out of memory beside a refinement). Axes 0 and 1 are transformed together in slabs of axis 2 (they do not mix
        its columns), so the only full-size intermediate is the (b, b, G) result of both (16 b^3 bytes at pad 2); axis 0
        done first into a (b, G, G) array, as before, held 32 b^3 more (1.5 GB at box 360, the peak of the
        refinement's mask / FSC step and of its final map) for the same transforms of the same numbers.
        slab: kk (spectrum column indices along axis 2) -> those columns as a complex (G, G, len(kk)) array, instead
        of the spectrum's own (merged_real: a map of two spectra without their sum's spectrum)."""
        b, G, dev = self.b, self.G, self.dev
        if slab is None:
            ft = self.ft

            def slab(kk):
                return torch.complex(ft[0][:, :, kk], ft[1][:, :, kk])
        idx = (torch.arange(G, device=dev) + G // 2) % G             # ifftshift as an index
        c = (torch.arange(b, device=dev) - b // 2) % G               # the centre of the (fftshifted) result
        s = max(1, int(16e6 // (G * G)))
        out2 = torch.empty((b, b, G), dtype=torch.complex64, device=dev)
        for k in range(0, G, s):                                     # axes 0 and 1, slabs of axis 2
            x = slab(idx[k:k + s]).to(dev)[idx][:, idx]
            x = torch.fft.ifft(x, dim=0, norm="forward")[c]
            out2[:, :, k:k + s] = torch.fft.ifft(x, dim=1, norm="forward")[:, c]
            del x
        v = torch.empty((b, b, b), device=dev)
        for i in range(0, b, s):                                     # axis 2
            v[i:i + s] = torch.fft.ifft(out2[i:i + s], dim=2, norm="forward")[:, :, c].real
        v /= (b * self.pad ** 3)
        if self.grid_correct:
            k = self._kernel()
            K = k[:, None, None] * k[None, :, None] * k[None, None, :]
            if self.pre:                                             # undo set_real's pre-correction
                v *= K
            else:                                                    # a reconstruction: the splatting's factor
                v /= K
        return v
```

</details>

[celeris/abinitio.py lines 569-604 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L569-L604)

## Pitfalls

| Pitfall | Why | What to do |
|---|---|---|
| The map has the wrong hand | A map and its mirror image give the same set of projections, at mirrored poses, so a reconstruction can come out with either hand. | Decide the hand from a model or a known feature ([Symmetry and the asymmetric unit](symmetry)); [VolumeTools: operations on a map](volumetools) flips it. |
| Thick particles at high resolution | The central slice theorem assumes the whole particle is in focus at once. In fact the image's transform samples the 3D transform on the Ewald sphere, which departs from the central plane by $\lambda s^2 / 2$ at frequency $s$; when that reaches the particle's own Fourier resolution $1/D$, the projection model fails. | Reconstruct's `ewald` option inserts each image as its two side bands on the sphere's caps ([Reconstruct: a 3D map from images at known poses](reconstruct) has the derivation). |
| Poses edited by hand | RELION's origin and psi, cryoSPARC's pose signs and Celeris's internal $t$ differ in sign. | Convert through the import and export jobs, which were checked by rebuilding RELION and cryoSPARC class averages; do not edit exported angles by hand. |

## References

1. Crowther RA, DeRosier DJ, Klug A (1970) The reconstruction of a three-dimensional structure from projections and its application to electron microscopy. *Proceedings of the Royal Society of London A* 317:319-340. [doi:10.1098/rspa.1970.0119](https://doi.org/10.1098/rspa.1970.0119)
2. Scheres SHW (2012) RELION: Implementation of a Bayesian approach to cryo-EM structure determination. *Journal of Structural Biology* 180:519-530. [doi:10.1016/j.jsb.2012.09.006](https://doi.org/10.1016/j.jsb.2012.09.006)
3. Penczek PA, Renka R, Schomberg H (2004) Gridding-based direct Fourier inversion of the three-dimensional ray transform. *Journal of the Optical Society of America A* 21:499-509. [doi:10.1364/JOSAA.21.000499](https://doi.org/10.1364/JOSAA.21.000499)
