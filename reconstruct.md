# Reconstruct: a 3D map from images at known poses

## In plain words

Once it is known from which direction every picture was taken, the 3D map can be computed. Imagine shining each picture
back through an empty block, from the direction it was taken. Where the beams of many pictures agree, the protein
appears; everywhere else they cancel. This is the same principle as a CT scan in a hospital, except that the scanner
does not move around one patient: thousands of copies of the protein happen to lie in the ice in different ways.

Two things decide how good the map gets: how many pictures there are, and whether they come from enough different
directions. More pictures cannot replace a missing direction. If all proteins lie on the same side, the map is stretched
along the beam, however many of them there are.

## How the slices fit together

The program does this with waves ([[Fourier transforms, sampling and filters|fourier]]). Written as waves, each picture is a flat slice through the centre of a
ball, and the ball is the map written as waves ([[Projections and the central slice|projection]]). Any two slices cross in a line, the **common line**.
Both pictures have measured the same waves there, so along this line they must agree.

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/reconstruct.html#demo-slices) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). Two simulated pictures of one chain of beta-galactosidase (PDB 5A1A), written as waves, and their slices in the ball. Bright: strong waves; the broad ones are in the centre. The yellow line is where the two slices cross, and it is marked in both pictures. The plot shows the waves of both pictures along their marked lines, each size of wave relative to its usual strength, because fine waves are much weaker than broad ones. One chain is used because the whole protein is symmetric, which would add more lines that agree.


Four things to try:

1. **Turn picture 2.** The yellow line moves in both pictures, and the two curves stay on top of each other.
2. **Compare another line instead.** The curves no longer match. Only the crossing is shared.
3. **Insert more pictures.** Each new slice crosses all the others, always through the centre. The middle of the ball
   fills first and the outside last, which is why fine detail needs many pictures.
4. **Add noise.** In two noisy pictures the line can hardly be recognised. So the program does not search for single
   lines: it compares each picture with a map made of all of them ([[Refine3D: gold-standard 3D refinement|refine3d]], [[InitialModel: an ab initio 3D map|initialmodel]]).

## From slices to a map

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/reconstruct.html#demo-reconstruct) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). A reconstruction computed in your browser from simulated pictures of beta-galactosidase (PDB 5A1A, 64 pixels of 4 Å). Left: a dot for the direction of every picture, on a globe seen from a fixed place. Middle: the map from these pictures. Right: the protein at the same coarse detail. Both surfaces enclose the same volume. The directions are known exactly and no symmetry is used; real particles need far more pictures, because their noise is much stronger.


Four things to try:

1. **Start with one picture and turn the map.** It is a rod that runs in the direction the picture was taken from: one
   picture says nothing about depth.
2. **Add pictures from every direction.** The shape appears first, and detail follows as the noise averages out. Switch
   the noise off to see how much detail it still hides at 400 pictures.
3. **Choose "One side only" with 400 pictures, and turn the map.** From the front, where you start, the outline is
   right. From the side the map is stretched. This is the **preferred orientation** problem of many real samples.
4. **Choose "A ring around it".** No picture was taken from the top, and still the map is complete, because the
   slices of a full ring leave no gap ([[Projections and the central slice|projection]]).

## The problem

Each particle image $x_i$ is a noisy, CTF-blurred projection of an unknown map $V$ at a known orientation $A_i$ and
shift $t_i$, known from a refinement, a 3D classification, template matching or another program. **Reconstruction**
estimates the $V$ that explains all the images best. Nothing is searched: it is the reconstruction step of a
refinement on its own. It is the job for the map of a subset, of other images of the same particles (a re-extraction, a
polished set), or of the same particles with other reconstruction settings. Done naively in real space it is a linear
problem with millions of unknowns; in Fourier space it splits into one small problem per Fourier voxel.

## The idea in simple terms

By the central slice theorem ([[Projections and the central slice|projection]]), the 2D Fourier transform of each image is a plane through the centre of
the map's 3D Fourier transform, at the image's orientation. Reconstruction is therefore a filling-in: every image
paints its plane into a 3D grid, and where many planes cross a grid point, their values are averaged. Points near the
centre of Fourier space (coarse detail) are crossed by every plane; points far out (fine detail) by few, so the fine
detail is the noisiest and needs care where no plane passes.

The picture leaves out two things that the model adds: each image's plane is multiplied by its CTF ([[The contrast transfer function|ctf]]), which
has zeros, so the average must be weighted; and the planes are not exactly planes, because the electron's wavelength
curves them into the Ewald sphere, which matters for thick particles at high resolution.

## The model

With the CTF $c_i(k)$ of image $i$ and noise $N_i$ of variance $\sigma^2(k)$ at the 2D frequency $k$ (Å⁻¹):

$$X_i(k) = c_i(k)\, e^{-2\pi i\, k \cdot t_i}\, \hat{V}(A_i^T k) + N_i(k)$$

Every image frequency $k$ lands at the 3D point $A_i^T k$ of the map's spectrum $\hat{V}$. Gathering the equations of
all images that pass near a 3D voxel $q$ gives a weighted least-squares problem for that voxel alone:

$$\hat{V}(q) = \frac{\sum_i w_{iq}\, c_i\, X_i^{\prime}}{\sum_i w_{iq}\, c_i^2 + \lambda(|q|)}$$

where $X_i^{\prime}$ is the image with its shift removed and $w_{iq}$ the interpolation weight of image $i$'s slice at
voxel $q$. The numerator and the denominator are accumulated by **back-projection**: every image is inserted once into
a numerator grid (image times CTF) and a weight grid (CTF squared). With a per-particle contrast scale $a_i$ (from a
refinement with `particle_scale`), $c_i$ becomes $a_i c_i$ in both.

The term $\lambda$ is the **regulariser**. Where many images reach a voxel it hardly matters; where few do, it stops
the noise there from being divided by a small weight and amplified. Three choices exist:

- **fixed** (the default, as in Refine3D): 2 % of the shell's mean weight.
- **FSC Wiener term** (`wiener` > 0): $\lambda = \bar{d}\,(1 - \mathrm{FSC}) / (T\, \mathrm{FSC})$ per shell from the
  half maps' FSC, with $\bar{d}$ the shell's mean weight: the maximum a posteriori term of Scheres (2012a) with
  regularisation parameter $T$ = `wiener`. It assumes the views sample Fourier space evenly.
- **sampling** (the Wiener filter measured from the data): with $x_1, x_2$ the two half maps' estimates $num / den$ of
  a voxel and $d_1, d_2$ their weights,

$$\tau^2 = E\,[\mathrm{Re}(x_1 \bar{x}_2)], \qquad c = E\left[\frac{|x_1 - x_2|^2}{1/d_1 + 1/d_2}\right], \qquad \lambda = c / \tau^2$$

  per shell: the signal power from the cross term (noise does not correlate between independent halves) and the noise
  constant from the difference. It stays right however unevenly the views sample Fourier space, which matters under
  preferred orientation ([[Resolution: the Fourier shell correlation|fsc]], [[RebalanceViews: preferred orientation and thinning the crowded views|rebalanceviews]]). On simulated particles with 85 to 97 % of the views within 20°
  of one direction, at true poses, the real-space correlation with the truth rose from 0.66 to 0.77 (fixed) to 0.76 to
  0.81 (sampling); with uniform views the two were the same.

All three are direct solves of the gridded numerator and weight, voxel by voxel; Reconstruct and the single-particle
refinements (Refine3D, LocalRefine, HeteroRefine) use one of them. An iterative least-squares solver with a matched projector
(`celeris/reconstruction_cg.py`, an explicit real-space prior) exists for experiments only; no job uses it.

## Gold-standard halves

The particles are split into two half sets, each reconstructed alone; their agreement per shell, the Fourier shell
correlation, is the resolution measure ([[Resolution: the Fourier shell correlation|fsc]]; Scheres and Chen 2012). With `halves` auto a particle keeps the half it was refined in, so
the halves stay independent from the refinement on; random makes a new split (`seed`). Particles whose centres are
closer than the duplicate distance are removed before the split.

## Ewald sphere correction

The central slice theorem holds for a thin specimen. An electron of wavelength $\lambda$ records the frequencies on the
Ewald sphere, which leaves the central plane by

$$\zeta(k) = \frac{\lambda\, k^2}{2}$$

at the 2D frequency $k$ (DeRosier 2000; Russo and Henderson 2018). Under the weak-phase approximation each image
frequency then holds two **single side bands**, one from each cap of the sphere:

$$X_i(k) = a_i(k)\, \hat{V}(A_i^T (k, +\zeta)) + \bar{a}_i(k)\, \hat{V}(A_i^T (k, -\zeta)), \qquad a_i = \frac{c_i - i\, q_i}{2}$$

with $q_i$ the CTF with its phase turned by 90° ($c_i = \sin\chi$, $q_i = \cos\chi$ up to the envelope). For
$\zeta \to 0$ the two terms add up to the flat model $c_i \hat{V}(A_i^T k)$. The correction inserts every image twice,
$X_i \bar{a}_i$ at $(k, +\zeta)$ and $X_i a_i$ at $(k, -\zeta)$, each with the weight

$$w_i(k) = A\, \frac{c_i^2}{2} + (1 - A)\, \frac{c_i^2 + q_i^2}{4}$$

where $A$ is the share of the particle's two delocalised side-band images that overlap: discs of the particle's
diameter $D$ whose centres lie $s = 2\, |\lambda\, \Delta f\, k - C_s \lambda^3 k^3|$ apart (Russo and Henderson 2018,
eq. 6). Where they overlap, the two insertions add up to the flat one ($c^2$); where they are apart, each side band is
its own measurement of its cap and gets its matched weight $|a|^2$. Wolf et al. (2006) and Zivanov et al. (2018)
describe related corrections.

**The hand.** Which cap gets which side band depends on the direction of the curvature in the map's frame, and so on
the map's hand: the right sign for a map is the wrong one for its mirror image, and the wrong sign is worse than none.
`ewald` both reconstructs flat, +1 and −1 at the same poses, measures the three in one mask and keeps the best
corrected FSC in the band from 1.25 times the resolution to the resolution. A real curvature shows as an
antisymmetric signature: one sign gains and the other loses against flat. The band means carry an error of
$(1 - \mathrm{FSC}^2) / \sqrt{n}$ per shell, $n$ the independent Fourier voxels of the shell in the mask; a sign counts
as measured when the gap between the two signs is at least 3 errors (`hand_z`). On beta-galactosidase (EMPIAR-10204,
5,143 particles, D2, 2.87 Å) −1 gained 0.010 over flat while +1 lost 0.021, a gap of 3.1 errors, and the −1 map also
agreed better with the deposited model (PDB 6CVM). On simulated images without curvature both signs lost against flat
and alike (gaps of 0.001 to 0.010 at an error of 0.017).

**When it matters: a worked example.** The curvature matters once $\zeta$ approaches the particle's own Fourier
resolution $1/D$. At 300 kV, $\lambda$ = 0.0197 Å. DeRosier (2000) gives the thickness to which a projection still
matches the image to resolution $d$ as $D = 2p\, d^2 / \lambda$, with $p$ set by the phase error tolerated; the
commonly used $p \approx 0.7$ gives $d = \sqrt{\lambda D / 1.4}$, which is 1.6 Å for a 180 Å particle and 2.9 Å for a
600 Å one. The depth of field for a phase shift of at most 90° (Downing and Glaeser 2018), $D = d^2 / (2\lambda)$,
gives the coarsest of the limits, $d = \sqrt{2 \lambda D}$: 2.7 Å for a 180 Å particle and 3.8 Å for a 360 Å one. The
job states where its map stands against this last limit; "no gain expected" means the map is coarser than all of them.

## The algorithm

1. Read the poses (rotation, shift, half set, optional per-particle defocus and contrast scale) of the poses job,
   matched to the particle images by particle id; keep only `classes` or particles with a fit of at least `min_fit`
   when set; remove duplicates.
2. Load the images and Fourier-crop them to the working box (`max_res_a` or `box_px`).
3. Back-project: each image times its CTF, shifted, inserted at its orientation into its half's accumulators with
   trilinear weights on a padded grid (`pad`); symmetry (`sym`) is applied once to the accumulators at the end.
4. Solve every voxel (numerator over weight plus regulariser) for each half.
5. Mask, FSC corrected for the mask by phase randomisation ([[Resolution: the Fourier shell correlation|fsc]]), the map weighted by $\sqrt{2F/(1+F)}$ (Rosenthal and Henderson 2003; unless
   `wiener` already filtered it), and sharpened ([[Sharpen: B-factor, FSC weighting and local resolution|sharpen]]).

## In the code

The back-projection of the particles, shared among the GPUs:

<details><summary><code>celeris.reconstruct.backproject</code> · celeris/reconstruct.py:273 · 90 lines</summary>

```python
def backproject(clf, idx: torch.Tensor, A: torch.Tensor, t: torch.Tensor, half: torch.Tensor, sym: str = "C1",
                b: int | None = None, pad: int = 2, grid_correct: bool = False, weight: torch.Tensor | None = None,
                ctf_p: torch.Tensor | None = None, into: list | None = None, ewald: float = 0.0):
    """The two gold-standard half Volumes of images idx at poses A (n, 3, 3) and shifts t (n, 2) (A, model shift):
    every image x CTF inserted once (with CTF^2) into the Volume of its half (half (n,) 0 / 1), to Nyquist of box b -
    refine_particles' back-projection with one model and hard poses, shared among the GPUs of clf
    (abinitio.on_devices: per-GPU accumulators added on the master); symmetry by one resampling of the accumulators
    (pad 2, abinitio.SYM_RESAMPLE) or insertion at every operator (pad 1). weight: per-image weight (0: left out; -1
    takes out images inserted before, sieve.py); ctf_p: CTF parameters per row (n, 6) instead of clf.ctf_p[idx]. into:
    the Volumes to add these images to, one per value of half (two; sieve.py: four quarters) (running
    sums, particlecurve.py; never solved in place: solve() completes the x = 0 plane); give sym "C1" with it unless pad
    1 (resample the summed accumulators once, on a copy). ewald (+1 / -1, 0: off): Ewald sphere curvature correction
    by RELION's / Russo & Henderson's single side bands - each image inserted twice, x (ctf +- i ctf_q) / 2 on the two
    caps of the sphere +-ewald lambda k^2 / 2 off the plane (ctf_q: the CTF with its phase turned by 90 deg), each with
    weight ewald.sideband_weight (ctf^2 / 2 where the particle's two side-band images overlap, so the two add up to the
    flat insertion at low frequencies; |a|^2 where they are apart; the overlap from clf.p.diameter_a); the sign is the
    side band's hand (the wrong one doubles the error instead of removing it: compare both). Returns [h0, h1] with
    accumulators (solve them)."""
    from . import abinitio as ab
    from .engine import TWO_PI, ctf_2d, freqs, has_bfactor
    dev, box_a = clf.dev, clf.box_a
    b = b or clf.bmax
    n = len(idx)
    ops = ab.symmetry_ops(sym).to(dev)
    sym_after = len(ops) > 1 and pad >= 2 and ab.SYM_RESAMPLE
    kmax = b / 2 - 1
    bp_n = int(max(64, min(2048, 2e8 // (b * (b // 2 + 1) * 8))))
    half = torch.as_tensor(half).long().cpu()
    weight = torch.ones(n) if weight is None else torch.as_tensor(weight).float().cpu()
    cp = clf.ctf_p if ctf_p is None else torch.as_tensor(ctf_p).float()
    bfac = has_bfactor(cp)
    ph = TWO_PI / box_a
    from .ewald import sideband_weight
    diam_e = float(getattr(getattr(clf, "p", None), "diameter_a", 0.0) or 0.0)     # the side bands' overlap (ewald.py)
    vols = into
    if vols is None:
        vols = [ab.Volume(b, dev, pad=pad, grid_correct=grid_correct, spectrum=False) for _ in (0, 1)]
        for v in vols:
            v.clear()

    def bp(lo, hi, d):
        vd = vols if torch.device(d) == torch.device(dev) else \
            [ab.Volume(b, d, pad=pad, grid_correct=grid_correct, spectrum=False) for _ in vols]
        fy, fx = freqs(b, d)
        ops_d = None if sym_after else ops.to(d)
        zeta = None
        if ewald:                               # cycles / box: lambda |k|^2 / 2 with k = f / box_a, times box_a
            zeta = float(ewald) * clf.optics.wavelength * (fy[:, None] ** 2 + fx[None, :] ** 2) / (2.0 * box_a)
        # (fewer images a step when the GPU is nearly full - CtfRefine's Ewald check beside its half maps: ~12 image
        # spectra of temporaries per image, half the free memory, the cached blocks counted as free and not released:
        # Sieve's many calls keep their old path; the steps' sums are the same)
        n_d = int(max(16, min(bp_n, 0.5 * ab._free(d, release=False) // (12 * b * (b // 2 + 1) * 8))))
        for i in range(lo, hi, n_d):
            i2 = min(i + n_d, hi)
            x = clf._fetch(idx[i:i2], d, b)
            rows = cp[idx[i:i2]] if ctf_p is None else cp[i:i2]
            ctf = ctf_2d(rows.to(d), clf.optics, fy, fx, box_a, bfactor=bfac)
            tt = t[i:i2].to(d).float()
            xs = x * torch.exp(1j * ph * (fx[None, None, :] * tt[:, 0, None, None] + fy[None, :, None] * tt[:, 1, None, None]))
            hh, ww = half[i:i2], weight[i:i2]
            AA = A[i:i2].to(d).float()
            for h in range(len(vd)):
                sel = torch.nonzero((hh == h) & (ww != 0)).squeeze(1)     # (host tensors: no GPU sync; a negative
                                                                          # weight takes images out: sieve.py)
                if not len(sel):
                    continue
                sd = sel.to(d)
                w3 = ww[sel].to(d)[:, None, None]
                if zeta is None:
                    vd[h].insert((xs * ctf)[sd] * w3, (ctf * ctf)[sd] * w3, AA[sd], kmax=kmax, ops=ops_d)
                else:
                    rq = rows[sel.to(rows.device)].to(d).clone()
                    rq[:, 3] += 90.0
                    cq = ctf_2d(rq, clf.optics, fy, fx, box_a, bfactor=bfac)
                    c_ = ctf[sd]
                    w2 = sideband_weight(rq, clf.optics, fy, fx, box_a, diam_e, c_, cq) * w3
                    vd[h].insert(xs[sd] * (0.5 * (c_ + 1j * cq)) * w3, w2, AA[sd], kmax=kmax, ops=ops_d, kz=zeta)
                    vd[h].insert(xs[sd] * (0.5 * (c_ - 1j * cq)) * w3, w2, AA[sd], kmax=kmax, ops=ops_d, kz=-zeta)
                    del rq, cq, c_, w2
            del x, ctf, xs
        return vd

    for vd in ab.on_devices(clf, n, bp):
        if vd is not vols:
            for h in range(len(vols)):
                vols[h].add_acc(vd[h])
    if sym_after:
        for v in vols:
            v.symmetrize(ops)
    return vols
```

</details>

[celeris/reconstruct.py lines 273-362 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/reconstruct.py#L273-L362)

One batch of images into a volume: the trilinear insertion on the padded half grid.

<details><summary><code>celeris.abinitio.Volume.insert</code> · celeris/abinitio.py:752 · 23 lines</summary>

```python
    def insert(self, x: torch.Tensor, w: torch.Tensor, A: torch.Tensor, kmax: float, ops: torch.Tensor | None = None,
               kz: torch.Tensor | None = None):
        """Accumulate spectra x (n, b, bh) (already CTF-multiplied: x*ctf) with weights w (n, b, bh) (e.g. ctf^2)
        at orientations A, trilinear (with their Friedel mates, implicitly); frequencies beyond kmax (cycles/box) are
        skipped. ops: symmetry operators S (each image is also inserted at A @ S). Chunked to ~4M points per pass.
        kz (b, bh): every frequency inserted off the central plane by kz (cycles / box) along the beam (one Ewald
        sphere side band, reconstruct.backproject(ewald=)); None: the plane."""
        self._acc()
        keep = self._band(kmax)
        if self._masked(keep)[5] == 0:          # (a ring without frequencies)
            return
        kzf = None if kz is None else kz.to(self.dev).reshape(-1)[self._masked(keep)[0]].float()
        if self._insert_fused(x, w, A, keep, ops, kzf):
            return
        if ops is not None and len(ops) > 1:
            S = len(ops)
            A = (A[:, None] @ ops[None]).reshape(-1, 3, 3)
            x, w = x.repeat_interleave(S, 0), w.repeat_interleave(S, 0)
        P = self._masked(keep)[5]
        chunk = max(1, 4_000_000 // max(P, 1))
        for i in range(0, len(A), chunk):
            self._insert(x[i:i + chunk], w[i:i + chunk], A[i:i + chunk], keep, kzf)
        self._open = True
```

</details>

[celeris/abinitio.py lines 752-774 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L752-L774)

The fixed and FSC regularisers, and the one measured from the halves:

<details><summary><code>celeris.abinitio._regularise_solve</code> · celeris/abinitio.py:2496 · 32 lines</summary>

```python
def _regularise_solve(vol: Volume, frac: float = 0.05, fsc: torch.Tensor | None = None, tau2_fudge: float = 1.0):
    """num / (den + frac * mean den of the shell): damps sparsely sampled Fourier voxels. fsc (the half maps' FSC per
    shell, cycles / box b): the Wiener / MAP regulariser instead (RELION's tau2 term), mean den x (1 - FSC) / (T FSC) per
    shell - the half map's noise-to-signal ratio from SSNR = FSC / (1 - FSC) - so a voxel weighs its data by how well
    it is sampled against how much signal the shell holds; never less than frac x mean den."""
    vol._acc()                    # a volume nothing was inserted into (a class's empty half set): a zero map
    vol._finish()
    G, H = vol.G, vol.G // 2
    n = int(_shells_at(G, vol.pad, vol.dev, 0, 1, H - 1, H, half=True).max()) + 1     # the corner: the largest shell
    # the half grid: a voxel with x > 0 also stands for its mirror (counted twice, as on the full grid). Per-shell sums
    # in slabs of z (the whole grid's indices and weights at once: ~4 GB of transients at G 720)
    wx = torch.full((H,), 2.0, device=vol.dev)
    wx[0] = 1.0
    den = vol.den.view(G, G, H)
    s_num = torch.zeros(n, device=vol.dev, dtype=gpu.wide(vol.dev))
    s_cnt = torch.zeros(n, device=vol.dev, dtype=gpu.wide(vol.dev))
    sz = max(1, int(16e6 // (G * H)))
    for z0 in range(0, G, sz):
        z1 = min(G, z0 + sz)
        sh = _shells_at(G, vol.pad, vol.dev, z0, z1, half=True).reshape(-1).long()
        wv = wx.repeat((z1 - z0) * G)
        s_num += torch.bincount(sh, weights=den[z0:z1].reshape(-1) * wv, minlength=n).to(s_num.dtype)
        s_cnt += torch.bincount(sh, weights=wv, minlength=n).to(s_num.dtype)
    m = (s_num / s_cnt.clamp_min(1)).float()
    lam = frac * m
    if fsc is not None:
        f = torch.zeros(n, device=vol.dev)
        k = min(n, len(fsc))
        f[:k] = torch.as_tensor(fsc[:k], dtype=torch.float32, device=vol.dev).nan_to_num(0)
        f = f.clamp(1e-3, 0.999)
        lam = torch.maximum(lam, m * (1 - f) / (tau2_fudge * f))
    vol.solve(lam + 1e-6 * m.max() + 1e-30)     # + 1e-30: an empty volume solves to 0, not 0 / 0
```

</details>

[celeris/abinitio.py lines 2496-2527 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L2496-L2527)

<details><summary><code>celeris.abinitio.sampling_wiener</code> · celeris/abinitio.py:2573 · 75 lines</summary>

```python
def sampling_wiener(v1: Volume, v2: Volume, min_frac: float = 1e-3, floor_frac: float = 0.0, calibrate: bool = True):
    """The Wiener regulariser of two half-set accumulators from the data themselves, whatever the Fourier sampling
    (preferred orientation). Per voxel x_i = num_i / den_i estimates the signal S with noise of variance c / den_i, so
    per shell the signal power tau2 = E Re(x1 conj x2) (cross term: no noise bias) and the noise constant
    c = E |x1 - x2|^2 / (1 / den1 + 1 / den2), each voxel counted where both halves sampled it; every voxel is then
    solved as num / (den + c / tau2). With uniform sampling this is the FSC-based Wiener term (_regularise_solve(fsc=));
    with a few dense planes and sparse directions that inversion (mean den of the shell) under-estimated tau2 many-fold
    and the fixed fraction (0.02 x mean den) left the sparse voxels' noise amplified ~1 / den - the streaks of a
    preferred-orientation map. Returns (reg per shell, tau2, c, voxel share sampled) as tensors; both volumes are
    solved in place. floor_frac: the regulariser is at least that fraction of each shell's mean den."""
    for v in (v1, v2):
        v._acc()
        v._finish()
    G, H, dev = v1.G, v1.G // 2, v1.dev
    sh_all = v1.acc_shells()                    # (G, G, H)
    n = int(sh_all.max()) + 1
    wx = torch.full((H,), 2.0, device=dev)
    wx[0] = 1.0
    acc = [torch.zeros(n, device=dev, dtype=gpu.wide(dev)) for _ in range(7)]   # m1, m2, cnt, tw, tws, cw, cws
    d1v, d2v = v1.den.view(G, G, H), v2.den.view(G, G, H)
    n1v, n2v = v1.num.view(G, G, H, 2), v2.num.view(G, G, H, 2)
    cx = max(1, int(16e6 // (G * G)))
    for x0 in range(0, H, cx):                  # pass 1: mean den per shell
        x1_ = min(H, x0 + cx)
        s = sh_all[:, :, x0:x1_].reshape(-1)
        w = wx[x0:x1_].expand(G, G, -1).reshape(-1)
        acc[0].index_add_(0, s, (d1v[:, :, x0:x1_].reshape(-1) * w).to(acc[0].dtype))
        acc[1].index_add_(0, s, (d2v[:, :, x0:x1_].reshape(-1) * w).to(acc[0].dtype))
        acc[2].index_add_(0, s, w.to(acc[0].dtype))
    cnt = acc[2].clamp_min(1)
    m1, m2 = acc[0] / cnt, acc[1] / cnt
    m1f, m2f = m1.float(), m2.float()
    for x0 in range(0, H, cx):                  # pass 2: tau2 and c per shell
        x1_ = min(H, x0 + cx)
        s = sh_all[:, :, x0:x1_].reshape(-1)
        w = wx[x0:x1_].expand(G, G, -1).reshape(-1)
        d1 = d1v[:, :, x0:x1_].reshape(-1)
        d2 = d2v[:, :, x0:x1_].reshape(-1)
        ok = (d1 > min_frac * m1f[s]) & (d2 > min_frac * m2f[s]) & (d1 > 0) & (d2 > 0)
        d1c, d2c = d1.clamp_min(1e-30), d2.clamp_min(1e-30)
        a = n1v[:, :, x0:x1_].reshape(-1, 2) / d1c[:, None]
        bb = n2v[:, :, x0:x1_].reshape(-1, 2) / d2c[:, None]
        cross = (a * bb).sum(1)
        diff = ((a - bb) ** 2).sum(1) / (1 / d1c + 1 / d2c)
        wt = w * ok * (d1c * d2c / (d1c + d2c))
        wc = w * ok
        acc[3].index_add_(0, s, wt.to(acc[0].dtype))
        acc[4].index_add_(0, s, (wt * cross).to(acc[0].dtype))
        acc[5].index_add_(0, s, wc.to(acc[0].dtype))
        acc[6].index_add_(0, s, (wc * diff).to(acc[0].dtype))
        del a, bb, cross, diff
    tau2 = acc[4] / acc[3].clamp_min(1e-30)
    c = acc[6] / acc[5].clamp_min(1e-30)
    m = 0.5 * (m1 + m2)
    big = 1e6 * m.max()
    good = (acc[5] > 0) & (tau2 > 0) & (c > 0)
    reg = torch.where(good, c / tau2.clamp_min(1e-300), big)
    reg = torch.maximum(reg, floor_frac * m + 1e-6 * m.max()).float()
    share = (acc[5] / cnt).float()
    keep_on = v1.acc.device if v1.acc.numel() * 4 < 512e6 else "cpu"     # big boxes: the copies in host memory
    acc1, acc2 = (v1.acc.to(keep_on, copy=True), v2.acc.to(keep_on, copy=True)) if calibrate else (None, None)
    for v in (v1, v2):
        v.solve(reg + 1e-30)
    if calibrate:
        # the per-voxel statistics live on the padded grid; the map is cut back to b^3 in real space, which averages
        # neighbouring padded voxels' noise but not the signal: measure noise and signal again on the cut half maps
        # (b grid), each voxel's shrinkage den / (den + reg) known, and solve once more with that regulariser
        reg_b = _calibrated_reg(v1, v2, reg)
        if reg_b is not None:
            reg = torch.maximum(SAMPLING_WIENER_SCALE * reg_b, floor_frac * m.float() + 1e-6 * float(m.max()))
            for v, a_ in ((v1, acc1), (v2, acc2)):
                v.acc = a_.to(v.dev)
                v._open = False
                v.solve(reg + 1e-30)
    return reg, tau2.float(), c.float(), share
```

</details>

[celeris/abinitio.py lines 2573-2647 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L2573-L2647)

The side bands' weights and the choice between the signs:

<details><summary><code>celeris.ewald.sideband_weight</code> · celeris/ewald.py:57 · 21 lines</summary>

```python
def sideband_weight(rows, optics, fy, fx, box_a: float, diameter_a: float, c, cq):
    """The weight (n, b, bh) each of an image's two side bands is inserted with. Where the particle's two side-band
    images overlap (low frequency, little defocus) they add up to the flat insertion (ctf^2 / 2 each: x ctf with
    ctf^2); where they are apart each is its own measurement of its cap, a x P with |a|^2 = (ctf^2 + ctf_q^2) / 4 (the
    matched weight: with ctf^2 / 2 an image near a CTF zero put its ctf_q side band in with almost no weight and the
    noise grew). A = the area shared by two discs of the particle's diameter D whose centres are the side bands'
    delocalisations apart, s = 2 |lambda df k - Cs lambda^3 k^3| (Russo & Henderson 2018, eq. 6; RELION's
    applyWeightEwaldSphereCurvature). rows: (n, 6) CTF rows (du, dv, angle ...); c, cq: ctf_2d of the rows and of the
    rows with the phase turned by 90 deg."""
    import torch
    if WEIGHT == "ctf2" or not diameter_a or diameter_a <= 0:
        return 0.5 * c * c
    lam, cs = optics.wavelength, optics.cs_mm * 1e7
    sy, sx = (fy / box_a)[:, None], (fx / box_a)[None, :]
    k = torch.sqrt(sx * sx + sy * sy)
    ang = torch.atan2(sy.expand_as(k), sx.expand_as(k))
    du, dv, da = (rows[:, i, None, None] for i in range(3))
    df = 0.5 * (du + dv) + 0.5 * (du - dv) * torch.cos(2 * (ang - torch.deg2rad(da)))
    u = (2.0 * (lam * df * k - cs * lam ** 3 * k ** 3).abs() / float(diameter_a)).clamp(max=1.0)
    A = (2.0 / math.pi) * (torch.acos(u) - u * torch.sqrt((1.0 - u * u).clamp_min(0.0)))
    return A * (0.5 * c * c) + (1.0 - A) * (0.25 * (c * c + cq * cq))
```

</details>

[celeris/ewald.py lines 57-77 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/ewald.py#L57-L77)

<details><summary><code>celeris.ewald.compare</code> · celeris/ewald.py:144 · 43 lines</summary>

```python
def compare(curves: dict, box_a: float, res_a: float | None = None, mask_fraction: float = 1.0,
            sym_order: int = 1) -> dict:
    """The arms' corrected masked FSC curves {0.0: flat, 1.0: +1, -1.0: -1} (numpy / tensors, one value per shell of a
    box_a box) -> each arm's resolution (RELION rule and interpolated) and band mean, the best arm, its gain over flat,
    whether the other sign is worse than flat (consistent: the signature of a real curvature), the z of the gain, the
    gap between the two signs and its z (hand_z, against MIN_Z) and whether it is within the noise (not consistent, or
    hand_z < MIN_Z). res_a: the band's resolution (default: the flat curve's); mask_fraction (the
    mask's mean) and sym_order (the point group's operators) count the independent voxels of a shell."""
    from .maputil import fsc_crossing, resolution_from_fsc
    cv = {float(k): np.nan_to_num(np.asarray(v.cpu() if hasattr(v, "cpu") else v, np.float64)) for k, v in curves.items()}
    n = min(len(v) for v in cv.values())
    flat = cv.get(0.0)
    res_a = float(res_a or resolution_from_fsc(flat if flat is not None else next(iter(cv.values())), box_a))
    k0, k1 = band(box_a, res_a, n)
    arms = {}
    for s, f in cv.items():
        xi = fsc_crossing(f, 0.143)
        arms[label(s)] = dict(sign=int(s), resolution_a=round(float(resolution_from_fsc(f, box_a)), 3),
                              resolution_interp_a=round(float(box_a / max(xi, 1e-6)), 3),
                              band_mean=round(float(f[k0:k1 + 1].mean()), 5))
    best = max(cv, key=lambda s: (arms[label(s)]["band_mean"], -abs(s)))       # a tie keeps flat
    out = dict(arms=arms, band_a=[round(box_a / k0, 2), round(box_a / k1, 2)], band_shells=[k0, k1], sign=int(best),
               best=label(best))
    if 0.0 in cv and best != 0.0:
        d = cv[best][k0:k1 + 1] - cv[0.0][k0:k1 + 1]
        k = np.arange(k0, k1 + 1, dtype=np.float64)
        n_vox = np.maximum(2 * np.pi * k * k * max(float(mask_fraction), 1e-3) / max(int(sym_order), 1), 1.0)
        se_k = (1 - np.clip(cv[0.0][k0:k1 + 1], -1, 1) ** 2) / np.sqrt(n_vox)
        se = float(np.sqrt(2 * (se_k ** 2).sum()) / len(d))
        gain = float(d.mean())
        other = -best
        consistent = other in cv and arms[label(other)]["band_mean"] < arms["flat"]["band_mean"]
        z = gain / se if se > 0 else float("inf")
        sep = float((cv[best][k0:k1 + 1] - cv[other][k0:k1 + 1]).mean()) if other in cv else 0.0
        hand_z = sep / se if se > 0 else float("inf")
        out.update(gain=round(gain, 5), z=round(z, 2), gain_se=round(se, 5), consistent=bool(consistent),
                   hand_gap=round(sep, 5), hand_z=round(hand_z, 2),
                   resolution_gain_a=round(arms["flat"]["resolution_interp_a"] - arms[label(best)]["resolution_interp_a"], 3),
                   within_noise=bool(not consistent or hand_z < MIN_Z))
    else:
        out.update(gain=0.0, z=0.0, consistent=False, resolution_gain_a=0.0, within_noise=True)
    out["text"] = verdict(out)
    return out
```

</details>

[celeris/ewald.py lines 144-186 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/ewald.py#L144-L186)

## Settings

The inputs are the particles, the poses job and, optionally, `compare`: a job with a map on the same grid to compute
the FSC against.

| Setting | Default | What it changes |
|---|---|---|
| `sym` | C1 | The point group imposed on the map; the poses job's own symmetry is not taken over. |
| `classes` | () | With poses from a job with classes (HeteroRefine, Class3D, ModeMaps): only the particles of these 1-based classes. |
| `max_res_a`, `box_px` | 0, 0 | The working box, as a resolution limit or in pixels (0: the particles' Nyquist). Finer means larger, slower volumes. |
| `halves`, `seed` | auto, 0 | auto keeps each particle in its refinement half; random makes a new split with this seed. |
| `min_fit` | 0 | Only particles whose pose score (the poses job's fit; for TemplateMatch the z-score) is at least this. |
| `pose_defocus` | on | Use a per-particle defocus the poses job carries (TemplateMatch: each pick's best defocus plane). |
| `particle_scale` | on | Insert each image with the contrast scale the poses job holds, as the refinement did; without it a Reconstruct at a refinement's poses does not reproduce its map. |
| `particle_weights` | off | A relative B-factor per particle, fitted from the other quarter of its own half set ([Refine3D: gold-standard 3D refinement](refine3d)). At Refine3D poses, map-model FSC: beta-galactosidase 0.5378 to 0.5421 (weights given to random particles: 0.5352), apoferritin (EMPIAR-10216) 0.6933 to 0.6980. |
| `mask` | auto | The solvent mask of the FSC and map.mrc: auto (from the map), none (the soft particle sphere), or a MaskCreate job or .mrc. |
| `diameter_a` | 0 | The particle diameter for the sphere and the mask (0: from the extraction). |
| `regulariser`, `wiener` | fixed, 0 | fixed, sampling, or the FSC Wiener term with this parameter (see the model). |
| `pad` | 0 | Padding of the 3D spectra (0: 2 if it fits the GPU, else 1). |
| `soft_final`, `soft_step_deg` | 0, 0.5° | 1: after the reconstruction, one iteration in which each half is searched locally (at this step) against its own half map and each particle inserted at the local poses holding 99 % of its posterior; the written poses stay the input's. Not with the Ewald correction, per-particle defocus, `reweight` or `wiener`. |
| `ewald` | off | Ewald sphere correction: off, +1, −1, both (the best of flat, +1 and −1; ewald_fsc.png), auto (the sign a CtfRefine measured). |
| `refocus_a` | 0 | Experimental: the images multiplied by their CTF, cut to a compact box of this size (Å) and whitened. |
| `sharpen`, `local_res`, `mtf`, `mtf_apix` | on, off, empty, 0 | Sharpen with the job's mask; local resolution; the detector MTF and its pixel size ([Sharpen: B-factor, FSC weighting and local resolution](sharpen)). |
| `local_reg` | off | Also write each half regularised from its own map (half1_lr.mrc, half2_lr.mrc, [Local regularisation of refinement references](localreg)); a refinement continued from the job starts from them. The FSC and map.mrc stay those of the raw halves. |
| `local_reg_window`, `local_reg_power`, `local_reg_kappa`, `local_reg_noise` | 1, 1, 3, fsc | The local regularisation's options ([Local regularisation of refinement references](localreg)). |
| `reweight`, `reweight_gamma` | off, 0.5 | Experimental: weight each particle by (median view density / its view's density) to this power. Measured worse than off on simulated preferred orientation; [RebalanceViews: preferred orientation and thinning the crowded views](rebalanceviews) is the measured route. |
| `compare_class` | 0 | When the comparison job has classes: compare with this class's map (0: the largest). |
| `omit_composite` and `omit_*` | off | With TemplateMatch poses: the omit composite map (below). |
| `keep_duplicates`, `gpus`, `scratch` | off, auto, auto | Keep particles picked twice (they inflate the FSC); GPUs; the scratch copy of the stacks. |

## Omit composite maps (template-matching poses)

A map made at the poses of template matching ([[TemplateMatch: high-resolution 2D template matching|templatematch]]) carries the template's bias within the search band:
noise aligned to a template reproduces the template. With `omit_composite` the job asks, region by region, whether the
particles hold a region without the template's help (Lucas et al. 2023; Zhang et al. 2026).

The atomic model the template was made from (`omit_model`, in the template map's frame; `omit_chains`,
`omit_residues`) is cut into segments of `omit_segment` (10) consecutive residues, sharing `omit_overlap` (0), at most
`omit_max_segments` (40). For segment $k$ the omit template is the template with the density within `omit_radius_a`
(3 Å) of the segment's atoms removed, at every symmetry copy, before its low-pass. The picks' poses are refined against
it on the micrographs at their known positions, each start first turned by `omit_jitter_deg` (0: the search's angular
step) and moved up to a pixel, so that the pose is found again rather than kept. A control arm refines the same starts
against the full template. With $V_k$ the map of arm $k$, $V_F$ the full-template arm's map, each less its solvent
level, and $m_k$ the soft mask of the segment's region,

$$\Omega_k = \frac{\sum m_k V_F - \sum m_k V_k}{\sum m_k V_F}$$

is 0 when the omitted region's density comes back in full and 1 when none of it does. The composite is
$C = \sum_k w_k V_k$ with weights $w_k = m_k / \max(1, \sum_j m_j)$, for each half set. Its masks correlate the halves
by themselves, so the same composite is made from half maps whose phases are randomised past `omit_control_a` (0: where
the unmasked FSC of the template-match map falls below 0.8; Chen et al. 2013), and the mask-corrected FSC is reported.

The job first checks that the model sits in the template (correlation of the blurred model with the template at least
0.6). On beta-galactosidase (EMPIAR-10204 micrographs, 7,903 template-match picks, deposited map EMD-7770 as the
template, PDB 6CVM fitted into it) nine segments of 20 residues, omitted at all four D2 copies, read $1 - \Omega$ of
0.997 to 1.001; the omit arms' poses moved 0.01 to 0.04° from the full arm's. In a simulation, a protrusion present
only in the template read 0.12 among picks that were mostly fits to noise, and a protrusion present in the particles
read 0.99.

What it does not show: the picks are those the full template found (detection bias stays: Zhang et al. searched again
with each omit template); the low-passed omit template still carries part of the region's density from neighbouring
atoms (`template_leak`, 0.18 to 0.28 on beta-galactosidase); the composite's FSC is regional and can be finer than the
whole map's; and on large particles a small omission does not move real poses, so $\Omega$ near 0 is expected whether
or not the region was biased.

<details><summary><code>celeris.tmomit.region_numbers</code> · celeris/tmomit.py:260 · 12 lines</summary>

```python
def region_numbers(omit: torch.Tensor, full: torch.Tensor, tmmap: torch.Tensor, w: torch.Tensor, solvent: torch.Tensor,
                   shell: int, seed: int) -> dict:
    """omega, density_ratio, ratio_tm and the correlations of module docstring for one region w (soft mask)."""
    o, f, t = (x - _level(x, solvent) for x in (omit, full, tmmap))
    so, sf, st = float((w * o).sum()), float((w * f).sum()), float((w * t).sum())
    cc = _wcc(o, f, w)
    ccr = _wcc(phase_randomised(o, shell, seed), f, w)
    return dict(omega=round(1 - so / sf, 4) if abs(sf) > 1e-20 else None,
                density_ratio=round(so / sf, 4) if abs(sf) > 1e-20 else None,
                ratio_tm=round(so / st, 4) if abs(st) > 1e-20 else None,
                cc=round(cc, 4), cc_control=round(ccr, 4),
                cc_corrected=round((cc - ccr) / (1 - ccr), 4) if ccr < 0.999 else None)
```

</details>

[celeris/tmomit.py lines 260-271 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tmomit.py#L260-L271)

## Reading the results

- **Resolution** is the corrected masked FSC at 0.143. A map made at the poses of a refinement should match that
  refinement's number; a subset's better number means a better subset (or, if worse, a smaller, noisier one).
- **The directional FSC and the view plot** say whether all directions are measured. A narrow range of views gives a
  map smeared along the missing directions, whatever its global FSC says ([[Resolution: the Fourier shell correlation|fsc]]).
- **`compare`**: the FSC of this map against another one on the same grid (a deposited map, another job's map): an
  independent check.
- **Ewald**: with both, ewald_fsc.png shows flat, +1 and −1 and the summary which was kept and whether the hand test
  passed.
- **Template-matching poses**: a resolution within the search band is warned about (the half maps share the
  template's bias there). The omit table (omit_segments.csv) lists per segment `density_ratio` ($1 - \Omega$ against
  the full-template arm), `ratio_tm` (against the map at the template-match poses), `template_leak`, the correlation with
  the full-template map in the region and its phase-randomised control. A region the particles hold reads near 1; one
  only the template held reads near 0.

## Pitfalls

- **New random halves after a refinement.** `halves` random puts particles that were aligned against one half's map
  into the other half; the FSC is then no longer gold-standard. Keep auto.
- **The wrong Ewald sign** makes the map worse than no correction. Use both or auto, not a fixed sign, unless the hand is
  known.
- **Template-matching maps** report the template's resolution within the search band, not the particles'.

## References

1. Scheres SHW (2012) A Bayesian View on Cryo-EM Structure Determination. *Journal of Molecular Biology* 415:406-418. [doi:10.1016/j.jmb.2011.11.010](https://doi.org/10.1016/j.jmb.2011.11.010)
2. Scheres SHW, Chen S (2012) Prevention of overfitting in cryo-EM structure determination. *Nature Methods* 9:853-854. [doi:10.1038/nmeth.2115](https://doi.org/10.1038/nmeth.2115)
3. Rosenthal PB, Henderson R (2003) Optimal Determination of Particle Orientation, Absolute Hand, and Contrast Loss in Single-particle Electron Cryomicroscopy. *Journal of Molecular Biology* 333:721-745. [doi:10.1016/j.jmb.2003.07.013](https://doi.org/10.1016/j.jmb.2003.07.013)
4. Chen S, McMullan G, Faruqi AR, Murshudov GN, Short JM, Scheres SHW, Henderson R (2013) High-resolution noise substitution to measure overfitting and validate resolution in 3D structure determination by single particle electron cryomicroscopy. *Ultramicroscopy* 135:24-35. [doi:10.1016/j.ultramic.2013.06.004](https://doi.org/10.1016/j.ultramic.2013.06.004)
5. DeRosier DJ (2000) Correction of high-resolution data for curvature of the Ewald sphere. *Ultramicroscopy* 81:83-98. [doi:10.1016/S0304-3991(99)00120-5](https://doi.org/10.1016/S0304-3991(99)00120-5)
6. Russo CJ, Henderson R (2018) Ewald sphere correction using a single side-band image processing algorithm. *Ultramicroscopy* 187:26-33. [doi:10.1016/j.ultramic.2017.11.001](https://doi.org/10.1016/j.ultramic.2017.11.001)
7. Wolf M, DeRosier DJ, Grigorieff N (2006) Ewald sphere correction for single-particle electron microscopy. *Ultramicroscopy* 106:376-382. [doi:10.1016/j.ultramic.2005.11.001](https://doi.org/10.1016/j.ultramic.2005.11.001)
8. Downing KH, Glaeser RM (2018) Estimating the effect of finite depth of field in single-particle cryo-EM. *Ultramicroscopy* 184:94-99. [doi:10.1016/j.ultramic.2017.08.007](https://doi.org/10.1016/j.ultramic.2017.08.007)
9. Zivanov J, Nakane T, Forsberg BO, Kimanius D, Hagen WJ, Lindahl E, Scheres SH (2018) New tools for automated high-resolution cryo-EM structure determination in RELION-3. *eLife* 7:e42166. [doi:10.7554/eLife.42166](https://doi.org/10.7554/eLife.42166)
10. Lucas BA, Himes BA, Grigorieff N (2023) Baited reconstruction with 2D template matching for high-resolution structure determination in vitro and in vivo without template bias. *eLife* 12:RP90486. [doi:10.7554/eLife.90486](https://doi.org/10.7554/eLife.90486)
11. Zhang K, Grant T, Grigorieff N (2026) Improved cryo-EM reconstruction of sub-50 kDa complexes using 2D template matching. *eLife* 15:RP109790. [doi:10.7554/eLife.109790](https://doi.org/10.7554/eLife.109790)
