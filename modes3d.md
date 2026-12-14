# Modes3D and ModeMaps: modes of variation at fixed poses

## In plain words

A map is an average of many thousand particles. If the protein moves, the average is blurred where it moves, and the
movement itself is lost.

This step asks in which ways the particles differ from each other. Think of photographs of a crowd in which each
person is seen once, from one side. No single photograph shows a whole movement, but if many people raise an arm, the
photographs taken together reveal it. The result is a few main changes, and for each particle how far along each
change it is. A change appears as density that fades in one place and grows in another, so a large movement looks like
a cross-fade and not like a film.

## The problem

A consensus refinement averages every particle into one map. If the particles differ (a domain that swings, a
subunit that is present in some and absent in others), the map blurs where they differ, and the refinement says
nothing about how. 3D classification ([[Class3D and HeteroRefine: sorting particles into 3D classes|class3d]]) asks for a fixed number of discrete states; a continuous motion has
none. **Modes3D** asks a weaker question that has an exact answer: which few density changes explain most of the
differences between the particles, given that each particle is seen only once, in one direction, through its CTF and
in noise. The particles keep the orientations and shifts of a consensus refinement; what is fitted is a mean map, $K$
**modes** (difference maps) and $K$ coordinates per particle. It is probabilistic principal component analysis (PCA) of
the density, solved by expectation-maximisation in Fourier space, as described by Tagare et al. (2015) and Punjani and
Fleet (2021), with the probabilistic PCA of Tipping and Bishop (1999). **ModeMaps** (*Variability maps & clusters*)
turns a finished Modes3D job into maps: a volume series along a mode, reconstructions of the particles in bins along a
mode or in clusters of their coordinates, or a series along a path drawn in the volume explorer.

## The idea in simple terms

Each particle image is a single noisy projection, so the density of one particle cannot be reconstructed. The
statistics of many particles can: a change that many particles share shows as a direction in which their images vary
together, and PCA finds those directions. Think of a crowd photographed one person at a time, each from one side
only. No single photograph shows a person's whole posture, but if half the people raise an arm, the photographs taken
from the side vary together in the region of the arm, and the average of those variations is a picture of the arm
going up.

The picture leaves out one thing that matters for reading the result: a mode is a difference map, a straight line in
the space of maps. A motion larger than the resolution is described by a mode that removes density in one place and
adds it in another, not by density that moves (Figure 1).

## The model

Particle $i$ is imaged at its refined orientation $A_i$ and shift $t_i$, with CTF $c_i$ ([[The contrast transfer function|ctf]]) and noise of power
$\sigma^2(k)$ per Fourier shell $k$. Its density is the mean $\mu$ plus a combination of $K$ modes $W_j$ with
coordinates $z_{ij}$, $j = 1 \ldots K$:

$$X_i = a_i\, c_i\, e^{-2\pi i k \cdot t_i}\, P_{A_i}\left(\mu + \sum_j z_{ij} W_j\right) + N_i$$

with the coordinates $z_i \sim \mathcal{N}(0, I)$. $P_A$ is the central slice at orientation $A$ ([[Projections and the central slice|projection]]) and
$a_i$ a contrast scale per particle (ice thickness, normalisation), fitted against the mean's projection so that a
pure change of contrast is not taken for a mode:

$$a_i = \frac{\sum_k d_k\, \mathrm{Re}(\overline{c_i P_{A_i}\mu}\, X_i)}{\sum_k d_k\, |c_i P_{A_i}\mu|^2}$$

clamped to 0.2 to 5, with the weight $d_k = 2/\sigma^2(k)$ times the half-plane weight (the $k_x = 0$ column of a half
spectrum holds each frequency and its Friedel mate: half weight there). The prior on the coordinates is isotropic, so
the modes are defined only up to a rotation among themselves; Celeris rotates them to their principal axes after every
M-step (orthogonal, ordered by variance, which changes nothing in the model) and makes the largest-magnitude voxel of
each mode positive.

**E-step.** With $B_i = a_i c_i P_{A_i} [W_1 \ldots W_K]$ (the $K$ modes' slices, frequencies of the band only), $D$ the
diagonal matrix of the weights $d_k$, and the residual against the mean $r_i = X_i - a_i c_i P_{A_i}\mu$, the posterior
of $z_i$ is Gaussian:

$$\Sigma_i = \left(I + \mathrm{Re}(B_i^H D B_i)\right)^{-1}$$

$$E[z_i] = \Sigma_i\, \mathrm{Re}(B_i^H D r_i)$$

$$E[z_i z_i^T] = \Sigma_i + E[z_i] E[z_i]^T$$

These are $K \times K$ problems per particle, done as batched matrix products.

**M-step.** Mean and modes are solved together. With $\hat{z} = (1, z)$ and $V(q) = (\mu(q), W_1(q), \ldots, W_K(q))$
the values of the $K + 1$ maps at Fourier voxel $q$, every voxel has its own $(K + 1) \times (K + 1)$ linear system:

$$\left(\sum_i \omega_{iq}\, a_i^2 c_i^2 D\, E[\hat{z}_i \hat{z}_i^T] + \Lambda\right) V(q) = \sum_i \omega_{iq}\, a_i c_i D\, E[\hat{z}_i]\, X_i^{\prime}$$

$X_i^{\prime}$ is the image with its shift removed and $\omega_{iq}$ the trilinear weight of its slice at $q$: the same
back-projection as a reconstruction ([[Reconstruct: a 3D map from images at known poses|reconstruct]]), with $K + 1$ complex right-hand sides and $(K + 1)(K + 2)/2$
weights per voxel instead of one of each. $\Lambda$ is the regulariser: 0.02 times the shell's mean weight on the mean
(as in Refine3D), `reg_lambda` times that weight on the modes. Then, in real space, the modes are multiplied by the mask
and low-passed to `filter_res_a`, the mean is cut to the particle sphere, and the noise $\sigma^2(k)$ is re-estimated per
shell from the residuals $r_i - B_i E[z_i]$.

The model is band-limited: only frequencies from the high-pass (`highpass_a`, none by default) to 1.1 times the filter
frequency enter, and the particles are loaded Fourier-cropped to a box whose Nyquist frequency is just past that band
(8 Å on a 340 Å box: 98 pixels). This is why the method is fast, and why it says nothing about differences finer than
the filter.

## A worked example

Figure 1 runs PCA on 2,000 one-dimensional "particles": a fixed domain and a second domain that slides by a random
shift between $-6$ and $+6$ Å, in strong white noise. The first mode is negative where the domain sits when it is to
the left and positive where it sits when it is to the right: a difference map, the derivative of the domain's density
along the motion. Each particle's coordinate along it correlates 0.94 with the true shift, although the mode holds only
5 % of the variance of these noisy images, the rest being noise spread over all directions. The series along the mode
(the mean plus and minus two standard deviations of the mode's own spread) does not move the domain: it fades it out
on one side and in on the other, and goes negative between. For motions comparable to the domain's size, bins of the
particles along the mode, reconstructed from the images, show the motion better than the series.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/modes3d-pca-1d.svg"><img src="figures/modes3d-pca-1d.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* Principal component analysis of 2,000 simulated one-dimensional particles with a domain that slides by up to 6 Å, in white noise. a: the particle with the domain at its two extremes, and one noisy image. b: the mean and the first mode (scaled by 3). c: the mean plus and minus two standard deviations along mode 1, against a particle at $-6$ Å: a cross-fade, not a movement.


## Half-set reproducibility

The noise in the data has structure too: a PCA of pure noise still returns $K$ modes with non-zero variance. Celeris
therefore solves the model again on each gold-standard half set on its own (each from its own random start), matches
the halves' modes to the full solve's (Hungarian assignment on $|cc|$, Kuhn 1955, signs aligned) and reports, per mode,
the correlation $|cc|$ of the two half modes, overall and per Fourier shell ([[Resolution: the Fourier shell correlation|fsc]]). Noise does not reproduce
between independent halves; a real change does. A mode with $|cc| \geq 0.5$ is called reproducible. The limit is an
empirical rule: noise-only modes read $|cc|$ 0 to 0.4 in the tests that set it, and a hinge motion in 40,000 simulated
particles (SNR 0.11, 8 Å) read 0.98. It is not a calibrated significance test. A per-mode $|cc|$ can also be low for
real modes: two modes of similar variance can rotate into each other inside their shared subspace from one half to the
other. The run log reports the overlap of the two halves' subspaces, which stays high in that case.

## The algorithm

1. Read the consensus refinement's poses, shifts and half sets, matched to the particles by uid (duplicates within a
   distance dropped; optionally only some classes of a classification, or a random subset).
2. Load the particles once, Fourier-cropped to the band's box (the loader of the 3D jobs: images unmasked for the
   accumulation, the alignment window for the E-step).
3. The mean from the data alone: one back-projection pass with unit weights and the 2 % regulariser. The mask: the
   mask input, else the refinement's solvent mask, else an automatic one from this mean.
4. One pass against the mean for the per-particle scales and the noise per shell.
5. Start the $K$ modes as smooth random noise in the mask, orthogonalised, each at 0.1 times the mean's norm.
6. Iterate `n_iter` times: one pass over all particles doing the E-step and accumulating the M-step's voxel systems
   (each image inserted once; with symmetry the accumulators are resampled over the operators once per pass,
   [[Symmetry and the asymmetric unit|symmetry]]); solve them voxel by voxel; mask, low-pass and orthogonalise the modes; re-estimate the noise. The
   average scale of the pass is moved into the maps ($a(\mu + Wz)$ is unchanged by $a \to ca$, $\mu \to \mu / c$,
   $W \to W / c$), so the scales stay at mean 1. The log reports the subspace overlap with the previous iteration
   (1: converged).
7. A final E-step on the ordered basis: every particle's coordinates $E[z_i]$, in units of the prior's standard
   deviation.
8. `half_check`: steps 3 to 7 on each half set alone, compared with the full solve's modes.
9. Write mean.mrc, mask.mrc, mode_NN.mrc (unit norm), the series along each mode (the mean plus $\alpha\, s_j u_j$ for
   $\alpha$ from $-$`series_range` to $+$`series_range`, $s_j$ the mode's standard deviation and $u_j$ its unit map),
   the figures and the per-particle columns mode_1 to mode_K and scale; then the artefact check (each mode's
   coordinates against defocus, ice, micrograph, view and more).

ModeMaps, from a finished Modes3D job:

1. *series*: the same series, reading only the Modes3D job's maps; *path*: the mean plus $\sum_j z_j s_j u_j$ at
   `n_frames` points spaced evenly along a path through the coordinates (no particles read).
2. *bins*: the particles split into `n_bins` bins of equal size along one mode (quantiles); *clusters*: a Gaussian
   mixture with full covariances fitted by EM to the coordinates of the chosen modes (k-means++ starts, the best of 5
   by log-likelihood), each particle to its most probable component.
3. For bins and clusters, each group reconstructed at fixed poses with gold-standard halves (back-projection, 2 %
   regulariser, FSC-weighted map, solvent mask from the map, corrected masked FSC), written as classNN_ maps that
   Select and Refine3D take like 3D classes.

## The covariance method

With `method` covariance the same model is fitted another way: the covariance of the density is estimated first, as a
low-rank matrix $UU^T$ fitted to the off-diagonal second moments of the whitened residuals $\rho_i$ (the method of
moments of Katsevich et al. 2015; Andén and Singer 2018), with $Q_i$ the projection of particle $i$:

$$L(U) = \sum_i \sum_{p \neq q} \left(\rho_{ip}\rho_{iq} - (B_i B_i^T)_{pq}\right)^2$$

with $B_i = Q_i U$. It is then refitted with each image's residual matrix weighted by the first fit's covariance (a
generalised method of moments), both by preconditioned conjugate gradients with an exact quartic line search, stopped
where the marginal log-likelihood of 10 % held-out particles is highest and repeated on all particles with those
numbers of steps. The modes are the eigenvectors of $U^TU$; the coordinates are the posterior means and variances on
that fixed basis, in one pass. No per-particle coordinates are estimated while the modes are found and no per-voxel
systems are solved. The outputs are the same files, summary and per-particle columns.

<details><summary><code>celeris.covmodes.quartic_min</code> · celeris/covmodes.py:256 · 11 lines</summary>

```python
def quartic_min(c: np.ndarray, hi: float = math.inf) -> float:
    """argmin over [0, hi] of c[0] + c[1] a + c[2] a^2 + c[3] a^3 + c[4] a^4 (c[4] > 0: bounded below)."""
    c = np.asarray(c, np.float64)
    cand = [0.0] + ([hi] if math.isfinite(hi) else [])
    d = np.array([4 * c[4], 3 * c[3], 2 * c[2], c[1]])
    if np.any(np.abs(d) > 0):
        for r in np.roots(d if abs(d[0]) > 1e-300 else d[1:]):
            if abs(r.imag) < 1e-9 * max(1.0, abs(r.real)) and 0 < r.real < hi:
                cand.append(float(r.real))
    val = [np.polyval(c[::-1], a) for a in cand]
    return float(cand[int(np.argmin(val))])
```

</details>

[celeris/covmodes.py lines 256-266 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/covmodes.py#L256-L266)

## Subtomogram particles

With a subtomogram refinement (TomoRefine3D, TomoReconstructParticle, TomoClass3D, or a Select of one of them) as the
particles, the same model is fitted to the tilt stacks that TomoExtract cut ([[Extract tilt stacks: particles as stacks of 2D images|tomoextract]], [[Subtomogram reconstruction and refinement on tilt stacks|tomorefine]]). Particle
$p$ has one image per tilt $t$ of its tilt series, seen at the composite orientation $C_{pt} = A_t M_s M_p$ (the tilt's
projection geometry, the subtomogram frame and the particle's refined pose) with the model shift $e_{pt}$. The stacks
are premultiplied as RELION 5 writes them: each image holds its weight $w_{pt}$ (the CTF at the particle's depth times
the dose weight times a scale) once, so

$$x_{pt} = w_{pt}^2\, a_p\, e_{pt}\, P_{C_{pt}}\left(\mu + \sum_j z_{pj} W_j\right) + w_{pt} N_{pt}$$

with one coordinate vector $z_p \sim \mathcal{N}(0, I)$ shared by all tilt images of the particle. In the E-step the
terms of the particle's images are summed before the $K \times K$ problem is solved:

$$\Sigma_p = \left(I + \sum_t \mathrm{Re}(B_{pt}^H D\, \Omega_{pt} B_{pt})\right)^{-1}$$

$$E[z_p] = \Sigma_p \sum_t \mathrm{Re}(B_{pt}^H D\, r_{pt})$$

where $B_{pt} = a_p P_{C_{pt}}[W_1 \ldots W_K]$, $\Omega_{pt}$ is the diagonal matrix of $w_{pt}^2$, and
$r_{pt} = x_{pt} - w_{pt}^2 a_p P_{C_{pt}}\mu$. The contrast scale $a_p$ is fitted over all of the particle's images.
The M-step accumulates $D x_{pt}$ and $D w_{pt}^2$ at each image's own orientation with its particle's moments, and
the noise per shell is $\sigma^2 = \sum |x - w^2 \cdot \mathrm{model}|^2 / \sum w^2$, as in the subtomogram
refinement.

The images of a particle cover the tilt range (typically ±60°), so the change of a particle is seen from 20 to 40
directions instead of one: the posterior of $z_p$ is narrower and its mean less shrunk. The images at high tilt carry
small weights and count little. A single tilt image is a projection with no missing wedge, but it is one view; the
missing wedge of a whole tilt series is not a hole in the model, because every particle contributes the views it has
and the particles lie in different orientations. `tilt_images` $n$ uses only each particle's $n$ tilt images nearest
0° ($n = 1$: the particles as single 2D images).

The images are read once: every image's spectrum on the band is kept, moved to the volume frame, in half precision (on
the GPU when it takes less than 30 % of the free memory), and every EM pass, the half solves included, works from that
copy:

<details><summary><code>celeris.tomo_modes.TiltData.batches</code> · celeris/tomo_modes.py:148 · 20 lines</summary>

```python
    def batches(self, idx, nb: int, dev):
        """(i, m, lp, x, h, C) per batch of nb particles of idx (rows of this TiltData): i = position in idx, m
        particles, lp (mi,) each image's particle 0..m-1, x (mi, P) complex spectra (volume frame), h = w^2 (mi, P),
        C (mi, 3, 3) composite orientations."""
        idx = np.asarray(idx.cpu() if torch.is_tensor(idx) else idx, np.int64)
        for i in range(0, len(idx), nb):
            pj = idx[i:i + nb]
            m = len(pj)
            cnt = self.n_images[pj]
            if m and pj[-1] - pj[0] + 1 == m and (np.diff(pj) == 1).all():
                sl = slice(int(self.start[pj[0]]), int(self.start[pj[-1] + 1]))
            else:
                sl = torch.as_tensor(np.concatenate([np.arange(self.start[p], self.start[p + 1]) for p in pj]))
                if self.on_gpu:
                    sl = sl.to(self.xc.device)
            lp = torch.as_tensor(np.repeat(np.arange(m), cnt), device=dev)
            x = torch.view_as_complex(self.xc[sl].to(dev, non_blocking=True).float()) / self.scale
            h = self.wc[sl].to(dev, non_blocking=True).float() ** 2
            C = self.Cc[sl].to(dev, non_blocking=True)
            yield i, m, lp, x, h, C
```

</details>

[celeris/tomo_modes.py lines 148-167 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_modes.py#L148-L167)

The artefact check uses the tomography covariates: tilt series (one value per series, permuted among series),
collection order, defocus of the lowest tilt, depth in the tomogram, number of tilt images, the viewing direction at
the lowest tilt (the orientation of the missing wedge relative to the particle), the pose fit, scale and half set.
ModeMaps bins and clusters are reconstructed from the tilt stacks at the refinement's poses with gold-standard halves.

## In the code

The whole solve. The E-step is the block under `if Ks:` in `one_pass` (posterior precision `I + Mt`, `Ez`, `Ezz`);
the M-step's right- and left-hand sides are `cv` and `rv` before `_splat`; the voxel systems are `m_solve` (note the
0.02 on the mean and `lam` on the modes); `orthogonalise` is the rotation to principal axes:

<details><summary><code>celeris.modes.solve</code> · celeris/modes.py:219 · 389 lines</summary>

```python
def solve(clf, idx: torch.Tensor, A: torch.Tensor, t: torch.Tensor, n_comp: int = 3, filter_res_a: float = 8.0,
          n_iter: int = 20, lam: float = 0.01, sym: str = "C1", mask: torch.Tensor | None = None,
          highpass_a: float = 0.0, scale: bool = True, box: int | None = None, seed: int = 0, log=print,
          tag: str = "", grid_correct: bool | None = None, quiet_iters: bool = False, last: bool = False,
          method: str = "ppca", **cov_kw) -> dict:
    """Probabilistic PCA of particles idx (host indices of clf's loaded spectra) at orientations A (n, 3, 3) and model
    shifts t (n, 2) A. mask: real (b, b, b) at the working box (None: masking.auto_mask of the mean). Returns dict:
    mean (b^3), basis (K, b^3, unit norm), sd (K,) model sd along each unit component (map units), z (n, K) posterior
    means (prior sd units: frame alpha of the series is coordinate alpha), scale (n,), mask, b, apix, history.
    method "covariance": the same outputs from the low-rank moment fit of covmodes.solve (cov_kw: its own arguments;
    n_iter = its least-squares steps).
    Tilt stacks (subtomogram particles): clf a tomo_modes.TiltData, idx its particle rows, A and t None - every image
    of a particle at its own composite orientation and model shift (held by the TiltData), premultiplied (x = w^2 a
    P(mu + W z) + w n, tomo_refine's likelihood), one coordinate per particle from the sum of its images' terms
    (tilt_pass)."""
    tomo = bool(getattr(clf, "tilt_stacks", False))
    if method == "covariance" and tomo:
        raise ValueError("modes: method covariance is not implemented for tilt stacks (subtomogram particles): ppca")
    if method == "covariance":
        from .covmodes import solve as cov_solve
        return cov_solve(clf, idx, A, t, n_comp=n_comp, filter_res_a=filter_res_a, n_iter=n_iter, lam=lam, sym=sym,
                         mask=mask, highpass_a=highpass_a, scale=scale, box=box, seed=seed, log=log, tag=tag,
                         grid_correct=grid_correct, quiet_iters=quiet_iters, last=last, **cov_kw)
    if method != "ppca":
        raise ValueError(f"modes: method {method!r} is not one of ppca, covariance")
    from .abinitio import Volume, sphere_mask, symmetry_ops
    from .abinitio import envelope_diameter as ab_envelope
    from .masking import _lowpass, auto_mask
    dev, box_a = clf.dev, clf.box_a
    b = int(box or clf.bmax)
    apix = box_a / b
    K, n = int(n_comp), len(idx)
    k_hi = box_a / filter_res_a
    if k_hi > b / 2 - 2:
        log(f"[modes] filter resolution {filter_res_a:.1f} A is beyond the working box's Nyquist "
            f"({2 * apix:.1f} A): using {box_a / (b / 2 - 2):.1f} A")
        k_hi = b / 2 - 2
    k_lo = max(1.0, box_a / highpass_a) if highpass_a and highpass_a > 0 else 1.0
    fy, fx = freqs(b, dev)
    kr = torch.sqrt(fy[:, None] ** 2 + fx[None, :] ** 2)
    # the band: the model is band-limited (cosine edge of the real-space low-pass to 1.1 k_hi)
    band = (kr >= k_lo) & (kr <= min(b / 2 - 1, 1.1 * k_hi))
    P = int(band.sum())
    empty_band(P, box_a, b, filter_res_a, highpass_a)
    shb = torch.round(kr[band]).long()
    fxb = fx[None, :].expand(b, -1)[band]
    fyb = fy[:, None].expand(-1, len(fx))[band]
    hw = torch.where(fxb == 0, 0.5, 1.0)          # the kx = 0 column holds each coefficient and its Friedel mate
    ph = TWO_PI / box_a
    ops = symmetry_ops(sym).to(dev)
    C = K + 1
    T = C * (C + 1) // 2
    Ch = 2 * C + T
    if tomo:            # the images' spectra on the band in the volume frame, cached once (half solves reuse them)
        clf.prepare(b, band, Volume(b, dev, pad=1, spectrum=False).centre_phase[band].conj(), ph, fxb, fyb, log=log)
    # padding: accumulators (Ch), the stack of spectra and its transients per padded voxel
    free = _free(dev)
    pad = 2 if (8 * b ** 3) * (Ch + 4 * C + 8) * 4 < 0.35 * free else 1
    # gridding correction on: without it trilinear sampling and splatting each damp the map away from the centre
    # (sinc^2 per axis), the M-step's basis came back too weak for its own E-step and the coordinates grew to make up
    # for it (synthetic domain motion: sd of the posterior means 1.9, where an EM fixed point has <= 1; with it 0.83,
    # same |r| 0.98; per-particle scales 1.12 -> 1.03)
    gc = True if grid_correct is None else (bool(grid_correct) or pad == 1)
    V0 = Volume(b, dev, pad=pad, grid_correct=gc)
    G = V0.G
    chk = V0.centre_phase[band].conj()      # (image -> volume frame; real for an even box)
    sph = sphere_mask(b, max(clf.p.diameter_a, getattr(clf, "envelope_a", 0.0) or 0.0) / 2 / apix, 3.0, dev)
    sh3 = V0.shell_index().reshape(-1).long()
    nsh = int(sh3.max()) + 1
    cnt3 = torch.bincount(sh3, minlength=nsh).clamp_min(1).float()
    sh_h = sh3.view(G, G, G)[:, :, G // 2:].reshape(-1)                  # the accumulators' x >= 0 half
    w_h = torch.where(torch.arange(G // 2, device=dev) == 0, 1.0, 2.0).expand(G, G, -1).reshape(-1)
    del sh3
    # symmetry: each image splatted once and the accumulators resampled over the operators (pad 2, as
    # refine_particles); at pad 1 resampling is too coarse, every image is splatted at each operator
    resample = len(ops) > 1 and pad >= 2 and SYM_RESAMPLE
    ops_i = torch.eye(3, device=dev)[None] if resample else ops
    # particles per batch: projections, data, products (complex, C x P), the back-projected values (Ch x P, with
    # their trilinear transients) - a quarter of the free memory
    per = P * (C * 8 * 6 + Ch * 4 * 4 + 120)
    nb = int(max(32, min(8192, 0.25 * free / per)))
    if tomo:            # particles per batch: all the images of each
        nb = clf.particles_per_batch(per, free)
    else:
        A, t = A.float(), t.float()
    g = torch.Generator().manual_seed(seed)
    t0 = time.time()

    post = {}                                   # the final E-step's posterior variances (statepath: measurement noise)

    def real_of(ft):
        return Volume(b, dev, pad=pad, ft=ft, pre=False, grid_correct=gc).real()

    def ft_of(v):
        vol = Volume(b, dev, pad=pad, grid_correct=gc)
        vol.set_real(v)
        return vol.ft

    def one_pass(stack, sig2b, accumulate: bool, estep: bool):
        """stack: (2Cs, G^3) spectra (mean + Ks basis) or None (accumulate the mean from the data alone); sig2b: noise
        power of each band frequency (None: unit weights)."""
        Cs = 1 if stack is None else stack.shape[0] // 2
        Ks = Cs - 1
        Cc = Cs if accumulate else 0
        Tc = Cc * (Cc + 1) // 2
        acc = torch.zeros((G * G * (G // 2), 2 * Cc + Tc), device=dev) if accumulate else None       # x >= 0 half
        conj = torch.ones(2 * Cc + Tc, device=dev)
        conj[1:2 * Cc:2] = -1
        pairs = _triu(Cc)
        w = hw * (2.0 / sig2b) if sig2b is not None else hw      # log p(x|z) = -sum_half |r|^2 / sigma^2
        res_pow = torch.zeros(int(kr.max()) + 2, device=dev)
        res_cnt = torch.zeros_like(res_pow)
        Z = torch.zeros((n, Ks)) if estep and Ks else None
        Zv = torch.zeros((n, Ks)) if estep and Ks else None       # posterior variances (diagonal of Sigma_i)
        S_all = torch.ones(n)
        for i in range(0, n, nb):
            j = idx[i:i + nb]
            m = len(j)
            ctf = ctf_2d(clf.ctf_p[j].to(dev), clf.optics, fy, fx, box_a, bfactor=has_bfactor(clf.ctf_p))[:, band]
            tt = t[i:i + nb].to(dev)
            AA = A[i:i + nb].to(dev)
            sh_ = torch.exp(1j * ph * (fxb * tt[:, 0, None] + fyb * tt[:, 1, None])) * chk   # unshifted, volume frame
            # the E-step (scale, coordinates, noise) on the images as alignment sees them, the accumulation on the
            # images as loaded (the 3D jobs: unmasked)
            masked = bool(getattr(getattr(clf, "p", None), "image_mask_a", 0))
            xs = (clf._fetch_align if masked else clf._fetch)(j, dev, b)[:, band] * sh_
            xr = clf._fetch(j, dev, b)[:, band] * sh_ if accumulate and masked else xs
            del sh_
            a = torch.ones(m, device=dev)
            Ez = torch.zeros((m, 0), device=dev)
            Ezz = torch.zeros((m, 0, 0), device=dev)
            if stack is not None:
                Pm = _project(V0, stack.view(-1, G, G, G), AA, band)                      # (m, Cs, P)
                CP0 = ctf * Pm[:, 0]
                if scale:
                    a = ((w * (CP0.conj() * xs).real).sum(1) / (w * CP0.abs() ** 2).sum(1).clamp_min(1e-30)).clamp(0.2, 5.0)
                r = xs - a[:, None] * CP0
                if Ks:
                    Wb = (a[:, None, None] * ctf[:, None]) * Pm[:, 1:]                   # (m, K, P)
                    Wr, Wi = Wb.real * w, Wb.imag * w
                    Mt = Wr @ Wb.real.transpose(1, 2) + Wi @ Wb.imag.transpose(1, 2)    # (m, K, K)
                    bv = Wr @ r.real[:, :, None] + Wi @ r.imag[:, :, None]                # (m, K, 1)
                    Sig = torch.linalg.inv(torch.eye(Ks, device=dev) + Mt)
                    Ez = (Sig @ bv)[:, :, 0]
                    Ezz = Sig + Ez[:, :, None] * Ez[:, None, :]
                    r = r - (Ez[:, :, None] * Wb).sum(1)
                    del Wb, Wr, Wi, Pm
                res_pow.index_add_(0, shb, (r.abs() ** 2).sum(0))
                res_cnt.index_add_(0, shb, torch.full_like(shb, m, dtype=torch.float32))
                del r, CP0
            if Z is not None:
                Z[i:i + nb] = Ez.cpu()
                if Ks and stack is not None:
                    Zv[i:i + nb] = torch.diagonal(Sig, dim1=1, dim2=2).cpu()
            S_all[i:i + nb] = a.cpu()
            if accumulate:
                zh = torch.cat([torch.ones((m, 1), device=dev), Ez], 1)                  # (m, C)
                S = torch.zeros((m, Cc, Cc), device=dev)
                S[:, 0, 0] = 1
                if Ks:
                    S[:, 0, 1:] = Ez
                    S[:, 1:, 0] = Ez
                    S[:, 1:, 1:] = Ezz
                St = torch.stack([S[:, c, d] for c, d in pairs], 1)                      # (m, T)
                base_c = ctf * w * xr
                base_r = ctf * ctf * w
                cv = torch.view_as_real((a[:, None] * zh)[:, None, :] * base_c[:, :, None]).reshape(m, P, 2 * Cc)
                rv = (a[:, None] ** 2 * St)[:, None, :] * base_r[:, :, None]
                vals = torch.cat([cv, rv], 2)
                del cv, rv, base_c, base_r
                for S_ in ops_i:
                    _splat(acc, V0, AA @ S_, vals, band, conj)
                del vals
            del xs, xr, ctf
        if accumulate:
            _finish_half(acc, G, conj)
            if resample:
                _symmetrize_half(acc, G, ops, conj)
        sigma2 = torch.where(res_cnt > 0, res_pow / res_cnt.clamp_min(1), torch.zeros_like(res_pow))
        if Zv is not None:
            post["var"] = Zv
        return acc, Z, S_all, sigma2

    def tilt_pass(stack, sig2b, accumulate: bool, estep: bool):
        """one_pass for tilt stacks (clf: tomo_modes.TiltData). An image x of particle p in tilt t is premultiplied,
        x = w^2 a_p e_t P_t(mu + W z_p) + w n (w = CTF x dose weight x scale, tomo_refine), so with D = 2 / sigma2 per
        shell (half-plane counting) and x moved to the volume frame: a_p = sum D Re(P0* x) / sum D w^2 |P0|^2 over the
        particle's images; the posterior precision I + sum_t sum_k D w^2 a^2 Re(P_k* P_l), the mean's right-hand side
        sum D a Re(P_k* (x - w^2 a P0)) - each image's terms summed per particle (index_add), so all its tilts pin one
        coordinate; the M-step accumulates D x and D w^2 at each image's composite orientation with its particle's
        moments; the noise per shell sum |x - w^2 model|^2 / sum w^2 (tomo_refine's)."""
        Cs = 1 if stack is None else stack.shape[0] // 2
        Ks = Cs - 1
        Cc = Cs if accumulate else 0
        Tc = Cc * (Cc + 1) // 2
        acc = torch.zeros((G * G * (G // 2), 2 * Cc + Tc), device=dev) if accumulate else None       # x >= 0 half
        conj = torch.ones(2 * Cc + Tc, device=dev)
        conj[1:2 * Cc:2] = -1
        pairs = _triu(Cc)
        w = hw * (2.0 / sig2b) if sig2b is not None else hw
        res_pow = torch.zeros(int(kr.max()) + 2, device=dev)
        res_cnt = torch.zeros_like(res_pow)
        Z = torch.zeros((n, Ks)) if estep and Ks else None
        Zv = torch.zeros((n, Ks)) if estep and Ks else None
        S_all = torch.ones(n)
        eye = torch.eye(max(Ks, 1), device=dev)[:Ks, :Ks]
        for i, m, lp, x, h, CC in clf.batches(idx, nb, dev):
            mi = len(lp)
            a = torch.ones(m, device=dev)
            Ez = torch.zeros((m, 0), device=dev)
            Ezz = torch.zeros((m, 0, 0), device=dev)
            Sig = None
            if stack is not None:
                Pm = _project(V0, stack.view(-1, G, G, G), CC, band)                      # (mi, Cs, P)
                P0 = Pm[:, 0]
                if scale:
                    num = torch.zeros(m, device=dev).index_add_(0, lp, (w * (P0.conj() * x).real).sum(1))
                    den = torch.zeros(m, device=dev).index_add_(0, lp, (w * h * P0.abs() ** 2).sum(1))
                    a = (num / den.clamp_min(1e-30)).clamp(0.2, 5.0)
                ai = a[lp]
                r = x - (ai[:, None] * h) * P0
                if Ks:
                    Q = ai[:, None, None] * Pm[:, 1:]                                      # (mi, K, P): a P_k
                    Qr, Qi = Q.real, Q.imag
                    wh = w * h
                    Mt = torch.zeros((m, Ks, Ks), device=dev).index_add_(
                        0, lp, (Qr * wh[:, None]) @ Qr.transpose(1, 2) + (Qi * wh[:, None]) @ Qi.transpose(1, 2))
                    bv = torch.zeros((m, Ks, 1), device=dev).index_add_(
                        0, lp, (Qr * w) @ r.real[:, :, None] + (Qi * w) @ r.imag[:, :, None])
                    Sig = torch.linalg.inv(eye + Mt)
                    Ez = (Sig @ bv)[:, :, 0]
                    Ezz = Sig + Ez[:, :, None] * Ez[:, None, :]
                    r = r - h * (Ez[lp][:, :, None] * Q).sum(1)
                    del Q, Qr, Qi, wh, Mt, bv
                res_pow.index_add_(0, shb, (r.abs() ** 2).sum(0))
                res_cnt.index_add_(0, shb, h.sum(0))
                del r, P0, Pm
            if Z is not None:
                Z[i:i + m] = Ez.cpu()
                if Ks and Sig is not None:
                    Zv[i:i + m] = torch.diagonal(Sig, dim1=1, dim2=2).cpu()
            S_all[i:i + m] = a.cpu()
            if accumulate:
                zh = torch.cat([torch.ones((m, 1), device=dev), Ez], 1)                  # (m, C)
                Sm = torch.zeros((m, Cc, Cc), device=dev)
                Sm[:, 0, 0] = 1
                if Ks:
                    Sm[:, 0, 1:] = Ez
                    Sm[:, 1:, 0] = Ez
                    Sm[:, 1:, 1:] = Ezz
                St = torch.stack([Sm[:, c, d] for c, d in pairs], 1)                    # (m, T)
                base_c = w * x
                base_r = w * h
                cv = torch.view_as_real((a[:, None] * zh)[lp][:, None, :] * base_c[:, :, None]).reshape(mi, P, 2 * Cc)
                rv = (a[:, None] ** 2 * St)[lp][:, None, :] * base_r[:, :, None]
                vals = torch.cat([cv, rv], 2)
                del cv, rv, base_c, base_r
                for S_ in ops_i:
                    _splat(acc, V0, CC @ S_, vals, band, conj)
                del vals
            del x, h, CC
        if accumulate:
            _finish_half(acc, G, conj)
            if resample:
                _symmetrize_half(acc, G, ops, conj)
        sigma2 = torch.where(res_cnt > 0, res_pow / res_cnt.clamp_min(1e-30), torch.zeros_like(res_pow))
        if Zv is not None:
            post["var"] = Zv
        return acc, Z, S_all, sigma2

    if tomo:
        one_pass = tilt_pass        # noqa: F811 (the same EM below, on tilt stacks)

    def m_solve(acc, Cc):
        """Per-voxel (Cc x Cc) systems on the half grid; returns spectra (Cc, 2, G^3) on the full grid."""
        pairs = _triu(Cc)
        num = acc[:, :2 * Cc].view(-1, Cc, 2)
        H00 = acc[:, 2 * Cc]
        # the shell means of the full grid: each x > 0 voxel stands for its mate too
        m_sh = torch.zeros(nsh, device=dev).index_add_(0, sh_h, H00 * w_h) / cnt3
        reg = m_sh[sh_h]
        eps = 1e-6 * float(m_sh.max())
        nv = len(acc)
        out = torch.empty((Cc, 2, nv), device=dev)
        step = max(1, int(2e6))
        for s0 in range(0, nv, step):
            sl = slice(s0, s0 + step)
            mm = min(step, nv - s0)
            H = torch.empty((mm, Cc, Cc), device=dev)
            for k, (c, d) in enumerate(pairs):
                H[:, c, d] = acc[sl, 2 * Cc + k]
                H[:, d, c] = acc[sl, 2 * Cc + k]
            H[:, 0, 0] += 0.02 * reg[sl] + eps
            for c in range(1, Cc):
                H[:, c, c] += lam * reg[sl] + eps
            out[:, :, sl] = torch.linalg.solve(H, num[sl]).permute(1, 2, 0)
        del H
        return _full_from_half(out, G)

    def basis_real(sol):
        Wr = torch.stack([_lowpass(real_of(sol[c].view(2, G, G, G)) * mask, apix, box_a / k_hi) for c in range(1, C)])
        return Wr

    def orthogonalise(Wr):
        flat = Wr.reshape(K, -1)
        ev, U = stable_eigh(flat @ flat.T, "Gram matrix of the modes")
        o = torch.argsort(ev, descending=True)
        flat = U[:, o].T.to(flat.dtype) @ flat
        for k in range(K):                       # sign: the largest-magnitude voxel positive
            if flat[k, flat[k].abs().argmax()] < 0:
                flat[k] = -flat[k]
        return flat.reshape(Wr.shape)

    def stack_of(mean_r, Wr):
        return torch.cat([ft_of(mean_r)] + [ft_of(w_) for w_ in Wr]).reshape(2 * (1 + len(Wr)), -1)

    # ---- the mean from the data alone, then the noise against it
    acc, _, _, _ = one_pass(None, None, True, False)
    sol = m_solve(acc, 1)
    del acc
    mean_raw = real_of(sol[0].view(2, G, G, G))
    # the sphere holds the mean's density (abinitio.envelope_diameter), not only the 2D particle mask's diameter
    env_ = ab_envelope(mean_raw, apix, clf.p.diameter_a)
    if env_ > max(clf.p.diameter_a, getattr(clf, "envelope_a", 0.0) or 0.0) + 2 * apix:
        clf.envelope_a = env_
        sph = sphere_mask(b, env_ / 2 / apix, 3.0, dev)
        log(f"[modes] the mean's density reaches {env_:.0f} A across: the sphere is {env_:.0f} A, the particle mask "
            f"{clf.p.diameter_a:.0f} A")
    mean_r = mean_raw * sph
    del sol, mean_raw
    if mask is None:
        mask = auto_mask(mean_r, apix, lowpass_a=max(15.0, filter_res_a), extend_a=6.0, soft_a=8.0,
                         diameter_a=max(clf.p.diameter_a, getattr(clf, "envelope_a", 0.0) or 0.0))
        log(f"[modes] automatic mask: {float(mask.sum()) * apix ** 3 / 1e6:.2f} M A^3")
    mask = mask.to(dev).float()
    st = torch.cat([ft_of(mean_r)]).reshape(2, -1)
    _, _, a0, sigma2 = one_pass(st, None, False, False)
    mean_r = mean_r * float(a0.mean())
    sig2b = sigma2.clamp_min(1e-30)[shb]
    # ---- random start: smooth noise in the mask, small next to the mean
    mnorm = float((mean_r * mask).norm())
    Wr = torch.stack([_lowpass(torch.randn((b, b, b), generator=g).to(dev) * mask, apix, box_a / k_hi) for _ in range(K)])
    Wr = orthogonalise(Wr)
    Wr = Wr / Wr.reshape(K, -1).norm(dim=1)[:, None, None, None] * 0.1 * mnorm
    history = []
    U_prev = None
    log(f"[modes]{tag} {n:,} particles, {K} modes, band {box_a / k_lo:.0f}-{box_a / k_hi:.1f} A ({P} "
        f"frequencies), box {b} (pad {pad}), {sym}, batches of {nb}")
    # quiet_iters (a start inside another job: Manifold3D, flex): one short line per pass with the time left, not the
    # modes' sizes
    from .progress import Steps
    steps = Steps(n_iter + 1, f"PPCA{tag}", log=log if quiet_iters else None, tag=f"[modes]{tag}", every=0.0, what="pass",
                  last=last)                     # last: the solve is its job's whole stage (Modes3D's progress strip)
    for it in range(n_iter):
        st = stack_of(mean_r, Wr)
        acc, _, a_it, sigma2 = one_pass(st, sig2b, True, True)
        del st
        sol = m_solve(acc, C)
        del acc
        # a (mu + W z) is unchanged by a -> c a, mu -> mu / c: the pass's mean scale goes into the maps, so the scales
        # stay at mean 1 (left alone, the regularised mean shrank every iteration and the scales ran off to the clamp)
        abar = float(a_it.mean())
        mean_r = real_of(sol[0].view(2, G, G, G)) * sph * abar
        Wr = orthogonalise(basis_real(sol)) * abar
        del sol
        sig2b = sigma2.clamp_min(1e-30)[shb]
        sd = Wr.reshape(K, -1).norm(dim=1)
        U = Wr.reshape(K, -1) / sd[:, None].clamp_min(1e-30)
        ov = float(((U_prev @ U.T) ** 2).sum() / K) if U_prev is not None else float("nan")
        U_prev = U
        mnorm = float((mean_r * mask).norm())
        history.append(dict(it=it + 1, sd_rel=[round(float(s) / max(mnorm, 1e-30), 5) for s in sd],
                            overlap=round(ov, 5), seconds=round(since(t0), 1)))
        steps(it + 1)
        if not quiet_iters:
            log(f"[modes]{tag} it {it + 1}/{n_iter}: sd / |mean| " + " ".join(f"{float(s) / mnorm * 100:.2f}%" for s in sd)
                + (f", subspace overlap with the last {ov:.4f}" if ov == ov else "") + f" ({since(t0):.1f}s{steps.tail()})")
    # ---- final E-step: every particle's coordinates on the final (orthogonal, ordered) basis
    st = stack_of(mean_r, Wr)
    _, Z, a, _ = one_pass(st, sig2b, False, True)
    steps(n_iter + 1)
    del st
    sd = Wr.reshape(K, -1).norm(dim=1)
    basis = Wr / sd[:, None, None, None].clamp_min(1e-30)
    release_cache()
    return dict(mean=mean_r, basis=basis, sd=sd.cpu(), z=Z, z_var=post.get("var"), scale=a, mask=mask, b=b, apix=apix,
                box_a=box_a,
                mean_norm=float((mean_r * mask).norm()), history=history, sigma2=sigma2.cpu(),
                band_a=(box_a / k_lo, box_a / k_hi), seconds=round(time.time() - t0, 1))
```

</details>

[celeris/modes.py lines 219-607 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modes.py#L219-L607)

The back-projection of the M-step's channels: every band frequency of every image at its 3D position, trilinear
weights, points with negative $x$ stored as their Friedel mate so that only half the grid is kept:

<details><summary><code>celeris.modes._splat</code> · celeris/modes.py:99 · 22 lines</summary>

```python
def _splat(acc: torch.Tensor, V0, A: torch.Tensor, vals: torch.Tensor, keep: torch.Tensor, conj: torch.Tensor):
    """Trilinear back-projection of per-frequency values vals (n, P, Ch) at orientations A into the half-grid acc
    (G G H, Ch); a point with negative x as its Friedel mate (channels times conj: -1 on imaginary parts)."""
    G, H = V0.G, V0.G // 2
    q = V0._coords(A, keep).reshape(-1, 3)
    v = vals.reshape(-1, vals.shape[-1])
    neg = q[:, 0] < 0
    q = torch.where(neg[:, None], -q, q)
    v = torch.where(neg[:, None], v * conj, v)
    p = q + torch.tensor([0.0, G // 2, G // 2], device=q.device)
    p0 = torch.floor(p)
    f = p - p0
    p0 = p0.long()
    # every point at all 8 corners: an out-of-grid corner adds weight 0 at index 0 (no boolean compaction: host syncs)
    for dz in (0, 1):
        for dy in (0, 1):
            for dx in (0, 1):
                ix, iy, iz = p0[:, 0] + dx, p0[:, 1] + dy, p0[:, 2] + dz
                wt = ((f[:, 0] if dx else 1 - f[:, 0]) * (f[:, 1] if dy else 1 - f[:, 1])
                      * (f[:, 2] if dz else 1 - f[:, 2]))
                ok = (ix < H) & (iy >= 0) & (iy < G) & (iz >= 0) & (iz < G)
                acc.index_add_(0, torch.where(ok, (iz * G + iy) * H + ix, 0), v * torch.where(ok, wt, 0.0)[:, None])
```

</details>

[celeris/modes.py lines 99-120 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modes.py#L99-L120)

The half-set check: the halves' modes matched to the full solve's, their $|cc|$ and per-shell correlation:

<details><summary><code>celeris.modes.half_reproducibility</code> · celeris/modes.py:922 · 30 lines</summary>

```python
def half_reproducibility(B: torch.Tensor, H1: torch.Tensor, H2: torch.Tensor, box_a: float,
                         thr: float = REPRODUCIBLE) -> dict:
    """Per mode of the full solve B (K, b^3): its match in each half's modes (Hungarian on |cc|, sign aligned to B),
    the |cc| of the two matched half modes, their correlation per Fourier shell and the resolution where it first
    falls below thr (maputil.resolution_from_fsc, as every FSC resolution; None: below thr at the first shell); plus
    the overlap of the halves' subspaces."""
    from scipy.optimize import linear_sum_assignment
    from .abinitio import fsc_maps
    K = len(B)
    U = B.reshape(K, -1)
    U = U / U.norm(dim=1, keepdim=True).clamp_min(1e-30)

    def matched(H):
        V = H.reshape(K, -1).to(U.device)
        V = V / V.norm(dim=1, keepdim=True).clamp_min(1e-30)
        cc = (U @ V.T).cpu().numpy()
        r, c = linear_sum_assignment(-np.abs(cc))
        o = np.empty(K, int)
        o[r] = c
        return [H[o[k]].to(U.device) * float(np.sign(cc[k, o[k]]) or 1.0) for k in range(K)]

    m1, m2 = matched(H1), matched(H2)
    cc, curves, res = [], [], []
    for k in range(K):
        a, c = m1[k], m2[k]
        cc.append(round(abs(float((a * c).sum() / (a.norm() * c.norm()).clamp_min(1e-30))), 4))
        f = fsc_maps(a, c).cpu().numpy()
        curves.append([round(float(x), 4) for x in f])
        res.append(round(resolution_from_fsc(f, box_a, thr), 2) if len(f) > 1 and f[1] >= thr else None)
    return dict(cc=cc, shell_cc=curves, res_a=res, subspace_overlap=compare_bases(H1, H2)["subspace_overlap"])
```

</details>

[celeris/modes.py lines 922-951 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modes.py#L922-L951)

ModeMaps' clusters: the Gaussian mixture on the coordinates (its BIC is reported):

<details><summary><code>celeris.modes.gmm</code> · celeris/modes.py:721 · 48 lines</summary>

```python
def gmm(X: np.ndarray, n_clusters: int, seed: int = 0, n_init: int = 5, n_iter: int = 200) -> dict:
    """Gaussian mixture (full covariances) by EM from k-means++ starts; the best of n_init by log-likelihood. Clusters
    are numbered by their mean along the first coordinate. Returns labels (n,), probs (n, C), means, covs, weights,
    loglik, bic."""
    X = np.asarray(X, np.float64)
    n, d = X.shape
    Cn = int(n_clusters)
    rng = np.random.default_rng(seed)
    best = None
    reg = 1e-6 * np.var(X, 0).mean() + 1e-12
    for _ in range(n_init):
        cen = [X[rng.integers(n)]]
        for _ in range(1, Cn):
            d2 = np.min([((X - c) ** 2).sum(1) for c in cen], 0)
            cen.append(X[rng.choice(n, p=d2 / d2.sum())] if d2.sum() > 0 else X[rng.integers(n)])
        mu = np.array(cen)
        cov = np.array([np.cov(X.T).reshape(d, d) + reg * np.eye(d) for _ in range(Cn)])
        pi = np.full(Cn, 1.0 / Cn)
        ll_old = -np.inf
        for _ in range(n_iter):
            lp = np.empty((n, Cn))
            for c in range(Cn):
                L = np.linalg.cholesky(cov[c])
                y = np.linalg.solve(L, (X - mu[c]).T)
                lp[:, c] = np.log(pi[c] + 1e-300) - 0.5 * (y ** 2).sum(0) - np.log(np.diag(L)).sum() \
                    - 0.5 * d * math.log(2 * math.pi)
            mx = lp.max(1, keepdims=True)
            lse = mx[:, 0] + np.log(np.exp(lp - mx).sum(1))
            R = np.exp(lp - lse[:, None])
            ll = float(lse.sum())
            Nk = R.sum(0) + 1e-12
            pi = Nk / n
            mu = (R.T @ X) / Nk[:, None]
            for c in range(Cn):
                Y = X - mu[c]
                cov[c] = (R[:, c, None] * Y).T @ Y / Nk[c] + reg * np.eye(d)
            if ll - ll_old < 1e-7 * abs(ll):
                break
            ll_old = ll
        if best is None or ll > best["loglik"]:
            best = dict(probs=R, means=mu.copy(), covs=cov.copy(), weights=pi.copy(), loglik=ll)
    o = np.argsort(best["means"][:, 0])
    best = dict(probs=best["probs"][:, o], means=best["means"][o], covs=best["covs"][o], weights=best["weights"][o],
                loglik=best["loglik"])
    best["labels"] = best["probs"].argmax(1)
    n_par = Cn * (d + d * (d + 1) / 2) + Cn - 1
    best["bic"] = float(-2 * best["loglik"] + n_par * math.log(n))
    return best
```

</details>

[celeris/modes.py lines 721-768 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modes.py#L721-L768)

Each bin or cluster reconstructed with gold-standard halves at its particles' poses:

<details><summary><code>celeris.modes.reconstruct_groups</code> · celeris/modes.py:827 · 76 lines</summary>

```python
def reconstruct_groups(clf, idx: torch.Tensor, A: torch.Tensor, t: torch.Tensor, labels: np.ndarray, n_groups: int,
                       half: np.ndarray, sym: str = "C1", box: int | None = None, log=print,
                       res_cap_a: float = 0.0) -> list[dict]:
    """Gold-standard reconstruction of each group of particles (labels 0..n_groups-1, -1 none) at fixed poses, one
    group at a time (two half volumes in memory): per group the FSC-weighted map, half maps, solvent mask (from the
    map), corrected masked FSC and resolution. res_cap_a > 0: nothing finer than it is inserted, and the FSC curves end
    there (shells past it hold no data: a mask's leakage there is not a measurement) - the maps of a job whose particles
    were loaded finer for another step (StatePathway's posterior pass, Manifold3D's model band) stop where it was asked;
    a box alone could not (working_box rounds it up: a 20 A cap on a 240 A box reached 16 A)."""
    from . import abinitio as ab
    dev, box_a = clf.dev, clf.box_a
    b = int(box or clf.bmax)
    apix = box_a / b
    fy, fx = freqs(b, dev)
    ph = TWO_PI / box_a
    ops = ab.symmetry_ops(sym).to(dev)
    pad = ab.auto_pad(b, 1, dev)
    gc = True                                   # gridding-corrected (Volume: reconstruction error 7.7 -> 3.1 %)
    bp = int(max(64, min(2048, 2e8 // (b * (b // 2 + 1) * 8))))
    sph = ab.sphere_mask(b, ab.mask_diameter(clf) / 2 / apix, 3.0, dev)
    labels = np.asarray(labels)
    half = torch.as_tensor(np.asarray(half)).long()
    out = []
    t0 = time.time()
    hn = half.numpy()
    kcap = min(b / 2 - 1, box_a / res_cap_a) if res_cap_a and res_cap_a > 0 else b / 2 - 1
    for k in range(n_groups):
        sel = np.flatnonzero(labels == k)
        nh = [int((hn[sel] == h).sum()) for h in (0, 1)]
        why = group_skip(nh)    # (one half map would be zeros: no FSC, no FSC-weighted map - as tomo_modes' groups)
        if why is not None:
            if len(sel) >= MIN_GROUP:
                log(f"[modes] group {k + 1}/{n_groups}: {why}: not reconstructed")
            out.append(None)
            continue
        vols = [ab.Volume(b, dev, pad=pad, grid_correct=gc, spectrum=False) for _ in (0, 1)]
        ops_i = None if ops is not None and len(ops) > 1 and pad >= 2 and ab.SYM_RESAMPLE else ops
        for v in vols:
            v.clear()
        for i in range(0, len(sel), bp):
            s = torch.as_tensor(sel[i:i + bp])
            j = idx[s]
            x = clf._fetch(j, dev, b)
            ctf = ctf_2d(clf.ctf_p[j].to(dev), clf.optics, fy, fx, box_a, bfactor=has_bfactor(clf.ctf_p))
            tt = t[s].to(dev).float()
            xs = x * torch.exp(1j * ph * (fx[None, None, :] * tt[:, 0, None, None] + fy[None, :, None] * tt[:, 1, None, None]))
            hh = half[s].to(dev)
            AA = A[s].to(dev).float()
            for h in (0, 1):
                m = hh == h
                if m.any():
                    vols[h].insert((xs * ctf)[m], (ctf * ctf)[m], AA[m], kmax=kcap, ops=ops_i)
        for v in vols:
            if ops_i is None:
                v.symmetrize(ops)       # once, instead of inserting every image |S| times (refine_particles' way)
            ab._regularise_solve(v, 0.02)
            v.free_acc()
        h1, h2 = vols[0].real(), vols[1].real()
        env_ = ab.envelope_diameter((h1 + h2) * 0.5, apix, ab.mask_diameter(clf))
        if env_ > ab.mask_diameter(clf) + 2 * apix:  # a group reaching past the sphere: it grows (later groups too)
            clf.envelope_a = env_
            sph = ab.sphere_mask(b, env_ / 2 / apix, 3.0, dev)
            log(f"[modes] group {k + 1}: the density reaches {env_:.0f} A across: the sphere is {env_:.0f} A")
        f_sph = _capped(ab.fsc_maps(h1 * sph, h2 * sph), kcap, b)
        avg = ab.Volume(b, dev, pad=pad, ft=0.5 * (vols[0].ft + vols[1].ft), pre=False, grid_correct=gc)
        avg.filter_shells(torch.sqrt((2 * f_sph / (1 + f_sph)).clamp(0, 1).nan_to_num(0)))
        vmap = (avg.real() * sph).nan_to_num(0)
        del avg, vols
        smask = ab.solvent_mask(vmap, apix)
        f_c = _capped(ab.corrected_masked_fsc(h1, h2, smask), kcap, b)
        res = ab.resolution_from_fsc(f_c, box_a)
        out.append(dict(map=vmap, h1=h1, h2=h2, mask=smask, fsc=f_c, fsc_unmasked=_capped(ab.fsc_maps(h1, h2), kcap, b),
                        fsc_sphere=f_sph, resolution_a=res, particles=int(len(sel))))
        log(f"[modes] group {k + 1}/{n_groups}: {len(sel):,} particles, {res:.2f} A ({since(t0):.1f}s)")
        release_cache()
    return out
```

</details>

[celeris/modes.py lines 827-902 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modes.py#L827-L902)

## Settings

Modes3D:

| Setting | Default | What it changes |
|---|---|---|
| `n_modes` | 3 | $K$, the number of modes solved together. More modes catch more kinds of change, but each is weaker; 3 to 5 is usual. |
| `filter_res_a` | 8 | The finest resolution of the modes (Å). The particles are loaded only to it, so it also sets speed and memory. Changes finer than it are invisible. |
| `highpass_a` | 0 | Frequencies coarser than this are left out (Å; 0: none). 50 Å helps when ice or normalisation gradients take the first mode. |
| `method` | ppca | ppca: expectation-maximisation; covariance: the covariance fit described above. |
| `n_iter` | 20 | EM iterations; with method covariance the most conjugate-gradient steps per stage (0: 12). A warning says when the modes still changed at the last one. |
| `reg_lambda` | 0.01 | The modes' regulariser, times the shell's mean weight: larger makes the modes weaker where few views sample them. Values far larger (30) zero the modes. |
| `sym` | C1 | Symmetry imposed on the mean and the modes. C1 allows motions that break the consensus symmetry. |
| `per_particle_scale` | on | The contrast scale $a_i$; without it, ice-thickness and normalisation differences tend to become a mode. |
| `half_check` | on | Solve each half set alone and report each mode's reproducibility (twice the time). Leave it on. |
| `classes` | (all) | With poses from a classification: only these classes' particles (1-based). |
| `max_particles` | 0 | A random subset of this many particles (0: all). |
| `n_frames`, `series_range` | 20, 2 | The volume series written per mode: frames from $-$range to $+$range standard deviations. |
| `diameter_a` | 0 | Particle diameter for the mean's sphere mask (Å; 0: from the extraction). |
| `tilt_images` | 0 | Subtomogram particles only: 0 every tilt image of a particle, $n$ its $n$ tilt images nearest 0°. |
| `seed` | 0 | Random seed of the starting modes and the subset. |
| `gpus`, `scratch` | auto | The GPUs used (the solve runs on the first) and whether the particle stacks are copied to the scratch disk. |

The mask is an input, not a setting: a MaskCreate job on the consensus map, or else the refinement's solvent mask.

ModeMaps:

| Setting | Default | What it changes |
|---|---|---|
| `kind` | clusters | series, bins, clusters or path. |
| `modes` | (all) | The modes used: for clusters their coordinates, for bins the first one listed. |
| `n_clusters` | 3 | Number of mixture components. |
| `n_bins` | 5 | Number of equal-size bins. |
| `n_frames`, `series_range` | 20, 2 | Frames of a series or path, and the series' range in standard deviations. |
| `max_res_a` | 0 | Resolution of the group reconstructions (Å; 0: Nyquist for clusters, the filter resolution for bins). |
| `sym` | (empty) | Symmetry of the reconstructions; empty: the Modes3D job's. |
| `path` | (empty) | The path's points in mode coordinates, "z1 z2 z3; z1 z2 z3; ..." (usually drawn in the explorer). |
| `seed`, `gpus` | 0, auto | Seed of the mixture's starts; the GPUs used. |

## Reading the results

- **Half-set $|cc|$ first.** Every mode gets a standard deviation (`sd_rel_mean`: the model's spread along the mode as
  a share of the masked mean's norm), but on real data that number is not informative by itself: noise gives every
  mode a spread of its own (the dashed noise floor in variance.png). Read the half-set $|cc|$: a mode under 0.5 is
  labelled *noise*, its GIF and MP4 are named `mode<k>_noise.gif` / `.mp4`, and it is shown only at the filter resolution, while a
  reproducible mode is shown low-passed to where its halves agree.
- **What can be found.** On synthetic particles (3,000, box 64, SNR about 0.4) a domain moving with a uniform
  parameter came back with $|r|$ 0.98 between coordinate and truth, two discrete states were separated completely by
  a two-cluster mixture, and particles without motion gave modes with a half-set $|cc|$ of 0.04 or less. On simulated
  states of beta-galactosidase that differ only inside a mask (views and noise of EMPIAR-10204, 50,000 particles per
  case; [[Class3D and HeteroRefine: sorting particles into 3D classes|class3d]], "Which tool for which difference"), ModeMaps clusters of 3 modes at 8 Å in the focus mask agreed
  with the true states as well as masked Class3D: adjusted Rand index 0.434 for a domain of 5 % of the mass absent,
  0.651 for 10 %, 0.845 for 30 %, 0.492 for a domain turned by 15°. Small changes of small parts need many particles.
- **Clusters can split one population.** On a one-state control of the same simulation, ModeMaps clusters (K 2) split
  off 0.1 % and 5.7 % of the particles with two seeds; on EMPIAR-10180 (pre-catalytic spliceosome, 139,715 particles)
  the clusters of each half set alone agreed with those of the full set at an adjusted Rand index of only 0.30. A
  cluster is a result only if it comes back from independent particles.
- **Coordinates are shrunk.** `mode_k` per particle is the posterior mean, pulled towards 0 by the noise; its
  standard deviation (`z_sd`) is below 1. The latent.png scatter and the volume explorer show them in prior standard
  deviations.
- **A linear mode is a difference map.** A series along it fades density out in one place and in at another (Figure
  1); a motion larger than the resolution looks like a cross-fade, not a movement. Bins along the mode, or a path
  through the particles' own coordinates, show such motions better; [[Manifold3D: a non-linear latent space of the particles (experimental)|manifold3d]] (experimental) and [[MultiBody: rigid parts of a flexible particle, refined apart|multibody]]
  model them directly, and [[ModelMorph: an atomic model along a motion|modelmorph]] fits an atomic model along them.
- **Reproducible is not real.** An artefact present in every particle (a defocus-dependent CTF envelope, ice, a
  view-dependent anisotropy) reproduces between halves as well as a motion. The artefact check on the job page tests
  each mode's coordinates against defocus, ice, micrograph, collection order, viewing direction and more (permutation
  tests at the micrograph level where the value is one per micrograph, corrected for the number of tests): a mode that
  *tracks* a value needs a hard look before it is trusted.
- **Clusters and bins have selection-dependent FSCs.** Their groups come from coordinates fitted on both halves
  together, so their resolution is that of a subset chosen by a model of the same particles. Compare a cluster with a
  random subset of its size, or refine it, before reading its resolution as a gain. The mixture's BIC and the number
  of particles with a component probability above 0.9 (`confident`) say how separated the clusters are.

## Pitfalls

- **A mode of ice or contrast**: the first mode follows defocus, ice or the image scale. Keep `per_particle_scale` on,
  try `highpass_a` 50, and check the artefact table.
- **Too fine a filter**: the particles are loaded to `filter_res_a`, so a finer filter costs memory and time and adds
  noisier frequencies to every mode; the motions of domains show at the default 8 Å.
- **No mask**: solvent and detergent vary as much as protein; a mask on the particle, or on the moving region, keeps
  the modes on the protein.
- **Reading a series as a movie**: see the worked example; use bins, a path or MultiBody for large motions.

## References

1. Tagare HD, Kucukelbir A, Sigworth FJ, Wang H, Rao M (2015) Directly reconstructing principal components of heterogeneous particles from cryo-EM images. *Journal of Structural Biology* 191:245-262. [doi:10.1016/j.jsb.2015.05.007](https://doi.org/10.1016/j.jsb.2015.05.007)
2. Punjani A, Fleet DJ (2021) 3D variability analysis: Resolving continuous flexibility and discrete heterogeneity from single particle cryo-EM. *Journal of Structural Biology* 213:107702. [doi:10.1016/j.jsb.2021.107702](https://doi.org/10.1016/j.jsb.2021.107702)
3. Tipping ME, Bishop CM (1999) Probabilistic Principal Component Analysis. *Journal of the Royal Statistical Society Series B* 61:611-622. [doi:10.1111/1467-9868.00196](https://doi.org/10.1111/1467-9868.00196)
4. Kuhn HW (1955) The Hungarian method for the assignment problem. *Naval Research Logistics Quarterly* 2:83-97. [doi:10.1002/nav.3800020109](https://doi.org/10.1002/nav.3800020109)
5. Katsevich E, Katsevich A, Singer A (2015) Covariance Matrix Estimation for the Cryo-EM Heterogeneity Problem. *SIAM Journal on Imaging Sciences* 8:126-185. [doi:10.1137/130935434](https://doi.org/10.1137/130935434)
6. Andén J, Singer A (2018) Structural Variability from Noisy Tomographic Projections. *SIAM Journal on Imaging Sciences* 11:1441-1492. [doi:10.1137/17M1153509](https://doi.org/10.1137/17M1153509)
