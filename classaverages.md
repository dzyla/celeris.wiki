# ClassAverages: 2D class averages again, from stored alignments

## In plain words

Sorting particles into groups of similar views is slow, so it is done on small, coarse copies of the pictures. The
averages of the groups are therefore coarse as well.

But the sorting also leaves notes: which group each particle belongs to, how far it is turned and how far it is off
centre. This step uses the notes to average better copies of the same pictures, for example larger ones or ones
corrected since, without sorting again. It takes little time and gives sharper averages.

## The problem

*Class averages from 2D alignments* averages particle images into 2D classes without classifying them again. Every
particle keeps the class, in-plane angle and shift a 2D classification gave it; only the images change. Use it after
CTF refinement or polishing, on an unbinned re-extraction of the binned particles the classification ran on (sharper
classes at the finer pixel, e.g. as picking templates), for a subset (a Select of the Class2D's classes), or with
another mask or Wiener constant. Given particles with 3D poses instead, it makes 2D classes by viewing direction. These
are class averages recomputed from stored 2D alignments with the averaging step of [[Class2D: maximum-likelihood 2D classification|class2d]].

A 2D classification is run on small, binned images because the search over classes, angles and shifts is expensive.
Its averages are therefore limited by the binned pixel size, and by the images as they were then (before CTF
refinement, before polishing). Once the alignments are known, the search does not have to be repeated: averaging is
cheap and exact. What has to be right is the bookkeeping (which particle is which in the new images, where its box
centre is now) and the averaging itself, which must undo each particle's CTF without dividing noise by zero.

## The idea in simple terms

A 2D classification is like sorting a pile of blurred photographs of a few objects and noting, for each photograph,
which object it shows, how far it is turned and how far it is off centre. Once those notes exist, sharper copies of the
same photographs can be averaged by the notes alone, without sorting again. The only care needed is that the notes
still fit: if the new copies were cut out around a slightly different centre, the offsets must be adjusted by that
move. The same idea makes 2D classes from a 3D refinement: there the notes are the 3D orientations, and particles
seen from nearly the same direction are put in one class.

The picture leaves out the CTF, which makes each photograph blurred in its own way; the average below undoes it.

## The model

The engine's image model ([[Class2D: maximum-likelihood 2D classification|class2d]]) is particle $=$ shift$_{t}$(rot$_{\psi}$(class)): image $i$ is its class
average $a_k$ turned by $\psi_i$, moved by $t_i$, blurred by its CTF $c_i$ ([[The contrast transfer function|ctf]]) and noisy. Undoing the shift
(a phase ramp in Fourier space) and the rotation brings every image of class $k$ onto the class frame, where the
least-squares estimate of the class is the CTF-Wiener average:

$$\hat{A}_k = \frac{\mathcal{F}\left[\sum_{i \in k} R_{-\psi_i}\, \mathcal{F}^{-1}\left[c_i\, e^{2\pi i\, q \cdot t_i}\, X_i\right]\right]}{\sum_{i \in k} R_{-\psi_i}[c_i^2] + w\, \bar{D}_k}$$

The numerator turns each CTF-weighted, re-centred image back by $-\psi_i$ (in real space, on a 2x sinc-upsampled
image, so the bilinear interpolation of the rotation costs little); the denominator turns each image's $c_i^2$ by the
same angle (an astigmatic CTF turns with its image). $\bar{D}_k$ is the mean of the denominator over all frequencies
of class $k$ and $w$ the Wiener constant (`wiener`, 0.1): the regulariser is relative, so it means the same at any
particle count. The result is masked with a soft circle of the particle diameter. It is the averaging step of the 2D
engine that Class2D uses, so the two sets of averages are comparable.

**Moved box centres.** If the new extraction re-centred the particles, each box centre moved by $x_{new} - x_{old}$
on the micrograph, and the stored shift must lose that move:

$$t^{\prime}_i = t_i - (x_{new,i} - x_{old,i})$$

An extraction re-centred on these very alignments has $x_{new} = x_{old} + t$, so what is left is the rounding to
whole pixels. Particles are matched across the two extractions by their particle id (uid), never by row.

**Classes from 3D poses.** A 3D pose $A_i$ (image $= A_i$ applied to the map, RELION convention, [[Projections and the central slice|projection]]) has
viewing direction $d_i$ = the third row of $A_i$. The sphere is covered by Fibonacci bins about `view_deg` apart
(about $4\pi / \delta^2$ bins for a spacing $\delta$ in radians: 413 at 10°, 1,650 at 5°), each with a reference pose $A_b$ = (rot$_b$, tilt$_b$, 0). Of the
particle's symmetry copies $A_i S_g$ (the point group `sym`, your choice: it is never applied unless the user states it, [[Symmetry and the asymmetric unit|symmetry]]) the one
whose nearest bin has the lowest index is taken, so equivalent views share a bin. Then

$$M = A_i\, S_g\, A_b^T \approx \mathrm{rotz}(\phi_i) \qquad \phi_i = \mathrm{atan2}(M_{10}, M_{00})$$

with rotz the active in-plane rotation of [[Projections and the central slice|projection]] ($\mathrm{rotz}(\phi) = R_z(-\phi)$ in that page's passive
notation). $\phi_i$ is the in-plane angle that puts the particle onto its bin's reference view, and the 3D shift is used as the 2D one
(the same convention). A direction and its opposite are mirror images, not rotations of each other, so they stay
separate classes. The `max_classes` fullest bins become the classes, numbered by population.

## A worked example

A classification ran on particles binned to 4.24 Å per pixel (box 64). One particle's stored shift is
$t = (5.30, -2.10)$ Å. The particles are then extracted again at 1.06 Å per pixel (box 256), re-centred on these
alignments: the box centre moves by the shift rounded to whole pixels of the micrograph, $(5.30, -2.12)$ Å. With
`shifts` auto the shift used for the new image is $t' = t - (x_{new} - x_{old}) = (0.00, 0.02)$ Å: the particle is
already centred, up to the rounding. With `shifts` keep it would be moved by $(5.30, -2.10)$ Å a second time, and the
average of many such particles would blur. The new averages hold detail to the new Nyquist, 2.12 Å, where the binned
ones stopped at 8.48 Å.

## The algorithm

1. Read the alignments: class, $\psi$ and shift per uid from the Class2D job (only the Select's particles if a Select
   was given, only `classes` if set); or bin the 3D poses into views as above.
2. Match the uids to the particle images to average (default: the classification's own). Particles not in the new
   set are counted and left out.
3. Correct the shifts (`shifts` auto: less the box-centre move; keep; zero).
4. Load the images through the 2D engine at the new pixel size, up to `max_res_a` (default: the images' Nyquist),
   with the contrast the classification used.
5. Accumulate numerator and denominator per class in batches on the GPU, divide, transform back, mask.
6. If the engine's working box stopped short of the full box, pad the averages back in Fourier space to the particles'
   own grid (an exact Fourier pad of the same field of view).
7. Correlate each new average with the Class2D's own (resampled to the new grid) inside the mask, write classes.mrcs
   (every class number of the Class2D, empty classes zero) and the gallery.

## In the code

The averaging itself. Look for the phase ramp that undoes the shift, `upsample2` + `rot_grid(-ps, ...)` (the rotation
on the 2x grid), the CTF turned by `ang_offset_deg=ps` in the denominator, and the Wiener term `wiener * den.mean(...)`:

<details><summary><code>celeris.engine.Classifier2D.average</code> · celeris/engine.py:3759 · 28 lines</summary>

```python
    def average(self, idx, labels, n_groups, psi=None, offsets=None, wiener=0.1, batch=512) -> np.ndarray:
        """CTF-Wiener averages of particles `idx` grouped by `labels` (0..n_groups-1), using the given
        in-plane angles / shifts (default: the stored ones). Any subset, no re-classification."""
        dev, bm = self.dev, self.bmax
        idx = torch.as_tensor(np.asarray(idx), dtype=torch.long)
        lab = torch.as_tensor(np.asarray(labels), dtype=torch.long)
        psi = _take(self.psi, idx) if psi is None else torch.as_tensor(np.asarray(psi), dtype=torch.float32)
        off = _take(self.offsets, idx) if offsets is None else torch.as_tensor(np.asarray(offsets), dtype=torch.float32)
        self._wait_loaded(self.N)
        fy, fx = freqs(bm, dev)
        ph = TWO_PI / self.box_a
        num = torch.zeros((n_groups, bm, bm), device=dev)
        den = torch.zeros((n_groups, bm, bm // 2 + 1), device=dev)
        batch = average_batch(batch, bm, gpu_free(dev) if gpu.is_gpu(dev) else None)
        for i in range(0, len(idx), batch):
            j = idx[i:i + batch]
            ps, t, g = psi[i:i + batch].to(dev), off[i:i + batch].to(dev), lab[i:i + batch].to(dev)
            ctfp = _take(self.ctf_p, j).to(dev)
            c = self._ctf(ctfp, fy, fx, self.box_a)
            y = c * self._fetch(j, dev, bm) * torch.exp(1j * ph * (fx[None, None, :] * t[:, 0, None, None]
                                                                    + fy[None, :, None] * t[:, 1, None, None]))
            al = F.grid_sample(upsample2(y, bm)[:, None], rot_grid(-ps, bm, 2 * bm), align_corners=False)[:, 0]
            _iadd(num, 0, g, al)
            _iadd(den, 0, g, self._ctf(ctfp, fy, fx, self.box_a, ang_offset_deg=ps) ** 2)
        ft = torch.fft.rfft2(num, norm="forward") / (den + wiener * den.mean((1, 2), keepdim=True).clamp_min(1e-12))
        img = torch.fft.irfft2(ft, s=(bm, bm), norm="forward")
        img = img * soft_circle(bm, self.radius_a / self.apix_max, 3.0, dev)
        return img.cpu().numpy().astype(np.float32)
```

</details>

[celeris/engine.py lines 3759-3786 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/engine.py#L3759-L3786)

Classes from 3D poses: the symmetry copy in the lowest bin (`k < best`) and the in-plane angle from $A S A_b^T$:

<details><summary><code>celeris.classavg.view_classes</code> · celeris/classavg.py:102 · 29 lines</summary>

```python
def view_classes(rot, tilt, psi, view_deg: float = 10.0, sym: str = "C1"):
    """3D poses (RELION degrees) -> (view bin per particle, the engine's in-plane angle per particle relative to the
    bin's reference pose (rot_b, tilt_b, 0), bin rot (nb,), bin tilt (nb,)). Each particle's symmetry copy A S is the
    one in the lowest bin (equivalent views share a bin); opposite directions stay apart (mirror images)."""
    import torch
    from .abinitio import euler_to_matrix, sphere_directions, symmetry_ops
    from .rebalance import directions
    rb, tb = sphere_directions(view_deg)
    B = torch.as_tensor(directions(rb.numpy(), tb.numpy()), dtype=torch.float64)
    Ab = euler_to_matrix(rb, tb, torch.zeros_like(rb)).double()
    ops = symmetry_ops(sym).double()
    A = euler_to_matrix(torch.as_tensor(np.asarray(rot, np.float64)), torch.as_tensor(np.asarray(tilt, np.float64)),
                        torch.as_tensor(np.asarray(psi, np.float64))).double()
    n = len(A)
    best = torch.full((n,), len(B), dtype=torch.long)
    arg = torch.zeros(n, dtype=torch.long)
    # rows per block from the bins: (rows x bins) float64 products of at most VIEW_BLOCK_BYTES (65,536 rows x 10,313
    # bins at view_deg 2 was 5.4 GB)
    ch = max(256, int(VIEW_BLOCK_BYTES // (8 * max(len(B), 1))))
    for i in range(0, n, ch):
        d = A[i:i + ch, 2, :]
        for g, S in enumerate(ops):                     # the direction of A @ S is d @ S
            k = ((d @ S) @ B.T).argmax(1)
            better = k < best[i:i + ch]
            best[i:i + ch] = torch.where(better, k, best[i:i + ch])
            arg[i:i + ch] = torch.where(better, torch.full_like(k, g), arg[i:i + ch])
    M = A @ ops[arg] @ Ab[best].transpose(1, 2)        # ~ Rz(phi): A S = Rz(phi) A_bin
    phi = torch.rad2deg(torch.atan2(M[:, 1, 0], M[:, 0, 0]))
    return best.numpy(), phi.numpy(), rb.numpy().astype(np.float64), tb.numpy().astype(np.float64)
```

</details>

[celeris/classavg.py lines 102-130 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/classavg.py#L102-L130)

The shift correction for moved box centres:

<details><summary><code>celeris.classavg._shift_moves</code> · celeris/classavg.py:494 · 13 lines</summary>

```python
def _shift_moves(project: Project, a: Job, b: Job, uid: np.ndarray, t: np.ndarray, found: np.ndarray):
    """t less the move of each box centre from a's images to b's (shifts auto); (t, note)."""
    old, new = _positions(project, a), _positions(project, b)
    if old is None or new is None:
        return t, "shifts as aligned"
    io, inew = _lookup(old[0], uid), _lookup(new[0], uid)
    ok = (io >= 0) & (inew >= 0)
    move = np.zeros_like(t)
    move[ok] = new[1][inew[ok]] - old[1][io[ok]]
    mv = np.linalg.norm(move[found], axis=1)
    if not len(mv) or mv.max() <= 1e-3:
        return t, "shifts as aligned (the same box centres)"
    return t - move, f"shifts less the move of the box centres (median {np.median(mv):.2f} A, max {mv.max():.2f} A)"
```

</details>

[celeris/classavg.py lines 494-506 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/classavg.py#L494-L506)

The exact Fourier crop / pad that puts images of one pixel size onto another grid (used for the padding back and for
the comparison with the Class2D's averages):

<details><summary><code>celeris.classavg._resample</code> · celeris/classavg.py:199 · 19 lines</summary>

```python
def _resample(img: np.ndarray, apix0: float, apix1: float, b1: int) -> np.ndarray:
    """2D images at apix0 -> apix1 on a b1 box (exact Fourier crop / pad of the same field of view, centred)."""
    import torch
    x = torch.as_tensor(img, dtype=torch.float32)
    b0 = x.shape[-1]
    m = int(round(b0 * apix0 / apix1))                 # the old images' field at the new pixel size
    f = torch.fft.fftshift(torch.fft.fft2(x), dim=(-2, -1))
    out = torch.zeros(x.shape[:-2] + (m, m), dtype=f.dtype)
    c0, c1 = b0 // 2, m // 2                           # (DC after fftshift; n // 2 negative, (n - 1) // 2 positive
    q, p = min(b0 // 2, m // 2), min((b0 - 1) // 2, (m - 1) // 2)       # frequencies: an odd box's last one kept)
    out[..., c1 - q:c1 + p + 1, c1 - q:c1 + p + 1] = f[..., c0 - q:c0 + p + 1, c0 - q:c0 + p + 1]
    y = torch.fft.ifft2(torch.fft.ifftshift(out, dim=(-2, -1))).real * (m * m) / (b0 * b0)
    if m >= b1:
        s = (m - b1) // 2
        return y[..., s:s + b1, s:s + b1].numpy()
    p = (b1 - m) // 2
    z = torch.zeros(x.shape[:-2] + (b1, b1))
    z[..., p:p + m, p:p + m] = y
    return z.numpy()
```

</details>

[celeris/classavg.py lines 199-217 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/classavg.py#L199-L217)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `classes` | empty | Only these classes (1-based); empty: every class. With 3D poses, the classes of the 3D classification the poses come from. |
| `shifts` | auto | auto: shifts less each box centre's move between the two extractions (exact for re-centred ones); keep: as classified (wrong after re-centring: blurred averages); zero: particles already centred. |
| `wiener` | 0.1 | The Wiener constant relative to the mean CTF$^2$ weight. Lower: sharper but noisier for small classes; higher: smoother, CTF zeros less amplified. |
| `max_res_a` | 0 | The finest resolution in the averages (Å); 0 = the new particles' Nyquist. |
| `diameter_a` | 0 | Circular mask of the averages (Å); 0 = the Class2D's mask. |
| `invert` | class | class: the contrast the classification decided; auto / no / yes as in Class2D. |
| `view_deg` | 10 | 3D poses: bin spacing of the viewing directions (2° to 45°). Finer bins give sharper views with fewer particles each. |
| `sym` | C1 | 3D poses: the point group; symmetry-related views become one class. |
| `max_classes` | 50 | 3D poses: the number of fullest view bins kept as classes (0: every occupied bin); particles in other bins are left out, with a warning. |
| `gpus` | auto | The GPUs: auto (one free GPU), any:2, all, or a list such as 0,2. |

## Reading the results

- **Correlation with the classification's own averages** (per class in the table, median in the summary). Near 1 for
  the same images; somewhat lower but still high for a finer re-extraction (the new averages hold detail the binned
  ones could not). A median below 0.5 is warned: the new images are probably other picks (different uids that
  happen to overlap), the wrong contrast (`invert`), or shifts that do not apply (`shifts` keep after a re-centring).
- **Pixel size**: the averages are at the new particles' pixel size (`apix` in the summary), not the classification's
  binned one.
- **Missing particles**: classified particles not in the new set are averaged without (warned); a large number means
  the re-extraction dropped micrographs or particles near edges.
- **Views from 3D poses**: each class is one viewing direction; its bin's (rot, tilt) is in the table. Mirror-image
  pairs appear as two classes. Use it to see what each view of a refinement looks like, or to check views that the
  3D map suggests are poorly sampled ([[Resolution: the Fourier shell correlation|fsc]] directional FSC).
- The averages can be used as Pick templates ([[Pick and ManualPick: finding particles on micrographs|pick]]) directly: Pick reads this job like a Class2D's classes.
- **Particle size** (`particle_size_a` in the summary, `extent_a` per class): how far each average's density reaches
  from the centre (20 Å low-pass, 4 robust standard deviations above the background ring at the box edge), and the
  population-weighted 90th percentile over the classes, since the longest dimension shows only in side views. It is
  measured inside the averages' mask (`diameter_a`), so set `diameter_a` close to the box to measure a particle that
  may be larger than the size it was classified with. When the classes holding at least 10 % of the particles reach
  the mask or the box, the size is only a lower bound and a warning says so; a size above the Class2D's mask is
  warned too, with the particle size to classify and extract with. On beta-galactosidase (EMPIAR-10204) the measure
  reads 174 Å.
- **The same measure in Select**: a Select of 2D classes runs it by itself, on its classes averaged again from the
  Class2D's own particles without the 2D mask (a circle of 0.95 × the box, up to 2,000 particles per class), and adds
  `particle_size_a` and its warnings to the Select's summary.

## Pitfalls

- **Other picks.** Particles are matched by uid. A re-extraction of different picks (a new picking job) shares no
  uids with the classification; the job then finds no particles, or few by chance overlap, and the correlation with
  the classification's averages is low.
- **`shifts` keep after a re-centred extraction.** The particles were already moved by their shifts, so applying them
  again moves them twice and blurs the averages. Leave `shifts` at auto.
- **A mask smaller than the particle.** Averages, and the particle size measured on them, cannot show density beyond
  `diameter_a`. Measure the size with a mask close to the box.
- **Views from 3D poses with the wrong symmetry.** `sym` is never applied unless the user states it; a group the particle does not have merges
  views that differ.
