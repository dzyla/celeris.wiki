# Polish: per-particle motion and frame weighting

## In plain words

At the very beginning, the movies were corrected for the movement of the sample as a whole. But each particle also
moves a little in its own way, by about the size of an atom. That is enough to blur the finest detail.

Now that there is a good map, the program can go back to the original movies and follow each particle from frame to
frame. It undoes each particle's own movement, and it finds out which frames still hold fine detail and which were
spoiled by movement or by damage from the beam. The result is a new, sharper picture of every particle. **Polishing**
comes late, after a refinement to about 4.5 Å or better, and it needs the original movies, so do not delete them too
early.

## The problem

Motion correction ([[MotionCtf: from movies to micrographs with a fitted CTF|motionctf]]) aligns whole frames and patches of them: it removes the drift of the stage and the
smooth part of the beam-induced motion, but a particle can still move by an ångström or so relative to that field
during the exposure. Summed without correction, that motion blurs the particle like a B-factor. Nor are all frames
worth the same: the first frames are blurred by the fastest motion, the last ones by radiation damage, which destroys
high-resolution detail first, yet a plain sum gives each frame the same weight at every frequency. **Particle
polishing** goes back to the movies after a 3D refinement. For every particle it fits a smooth track of its motion
against its own half map, moves the frames back along that track, and sums them with per-frame, per-frequency weights
that favour the frames and frequencies with the most signal. The sums are new particle images for another refinement.
By default each particle's track is fitted on its own, with per-frame B-factor weighting (Scheres 2014); `motion`
bayesian uses the motion model of Bayesian polishing instead, with tracks correlated between neighbouring particles
(Zivanov et al. 2019).

## The idea in simple terms

A refined map tells what each particle should look like, so each frame of a movie can be compared with that
expectation. Two things are measured. First, where the particle is in each frame: a handful of noisy frames cannot
locate a particle on their own, but a smooth path through all of them can be fitted, much as a ship's course is
plotted from many uncertain position fixes. Second, how much of the expected signal each frame still holds at each
resolution: averaged over thousands of particles this is precise, and it shows the early frames' motion blur and the
late frames' loss of fine detail to radiation damage. The polished image is the sum of the realigned frames, each
weighted by how much signal it holds at each resolution.

The picture treats every particle on its own. The optional Bayesian model below lets neighbouring particles share
information about their motion.

## The model

Frame $f$ of particle $i$, cut at the particle's position in that raw frame (its refined centre minus the frame's
motion-correction shift there), is the CTF-modulated projection of its half map, attenuated by the frame's signal curve
and moved by the particle's residual motion $d_i(\tau_f)$ (Å):

$$X_{if}(k) = a_f(k)\, R_i(k)\, e^{-2\pi i\, k \cdot d_i(\tau_f)} + N_{if}(k)$$

with $R_i = c_i\, P_{A_i} V_{h(i)}$ the reference (CTF $c_i$ times the projection of half map $V_{h(i)}$ at the
particle's pose, [[Projections and the central slice|projection]]), $N_{if}$ noise, and $\tau_f$ running from 0 to 1 over the frames. The track is a
quadratic in a basis with zero mean over the movie, so that the coefficients mean offset, drift and curvature:

$$d_i(\tau) = c_0 + c_1 (\tau - \frac{1}{2}) + c_2 \left( (\tau - \frac{1}{2})^2 - \frac{1}{12} \right)$$

each of $c_0, c_1, c_2$ a 2D vector with a Gaussian prior of width `sigma_c0_a` (1 Å), `sigma_c1_a` (2 Å) and
`sigma_c2_a` (4 Å). For Gaussian noise of power $\sigma_f^2(k)$ the log posterior of the track is, up to constants,

$$\log p(c \mid X) = \sum_f \sum_k \frac{a_f(k)}{\sigma_f^2(k)} \mathrm{Re}\left( X_{if}\, \bar{R}_i\, e^{2\pi i\, k \cdot d_i(\tau_f)} \right) - \sum_j \frac{|c_j|^2}{2 \sigma_j^2}$$

It is maximised per particle by Adam steps on the coefficients with the exact gradient: 50 steps at low resolution
(below max(10 Å, twice the resolution)), then 70 over the whole band, so that the low frequencies pull the track into
the right basin before the high ones refine it.

**The frame weights.** On `stats_movies` random movies a first pass measures, per frame and shell $s$, the signal
relative to the reference and the noise power:

$$\hat{a}_f(s) = \frac{\sum_i \sum_{|k| = s} \mathrm{Re}(X_{if} \bar{R}_i)}{\sum_i \sum_{|k| = s} |R_i|^2}$$

$$\sigma_f^2(s) = \frac{\sum_i \sum_{|k| = s} |X_{if}|^2}{n_p\, n_s}$$

with $n_p$ particles and $n_s$ Fourier coefficients in the shell (at the signal-to-noise ratio of one frame, the total
power is the noise power). The measured curves are fitted by a scale $s_f$ and a B-factor $B_f$ per frame and one
curve $c(s)$ common to all frames:

$$a_f(s) = c(s)\, s_f\, \exp(-B_f s^2 / 4)$$

$c(s)$ absorbs how the FSC-weighted reference differs from the data; without it, every frame's B-factor would bend to
follow that difference. The $B_f$ are relative (a B common to all frames moves into $c(s)$), so the best frame is put
at 0. The weight of frame $f$ is the matched filter $w_f(s) = a_f(s) / \sigma_f^2(s)$, rescaled at every frequency so
that the weighted sum has the noise power of a plain sum. The polished particle is

$$Y_i(k) = \sum_f w_f(|k|)\, X_{if}(k)\, e^{2\pi i\, k \cdot d_i(\tau_f)}$$

cut to the output box, corrected for CtfRefine optics if its particles carry them, and normalised by the background
outside the particle. Moving the frames back along the whole track, its mean included, puts the particle at the box
centre, so the recorded centre is the refined centre the frames were cut at, and the poses of the refinement apply to
the polished particles with zero shifts. The gain in signal-to-noise ratio over a plain sum, per shell, is

$$G(s) = \frac{\sum_f a_f^2 / \sigma_f^2}{(\sum_f a_f)^2 / \sum_f \sigma_f^2}$$

**Bayesian motion** (`motion` bayesian). The model of Zivanov et al. (2019): each particle $p$ of a micrograph gets a
displacement per frame,

$$d_p(f) = m_p + Q_p(f) - \frac{1}{n}\sum_{g} Q_p(g)$$

with $Q_p(f) = \sum_{g < f} v_p(g)$, a mean offset $m_p$ with the prior of `sigma_c0_a` and a velocity $v_p(g)$ per frame
interval. The velocities of the particles of one micrograph and one half set have a Gaussian-process prior,
$\mathrm{cov}(v_p(g), v_q(g)) = (\sigma_v D)^2\, e^{-r_{pq} / \sigma_d}$, with $r_{pq}$ the particles' distance (Å) and
$D$ the dose per frame (`bayes_sigma_vel`, `bayes_sigma_div`); a change of velocity between intervals has the prior
$|v(g+1) - v(g)|^2 / (2 (\sigma_a D)^2)$ (`bayes_sigma_acc`). Neighbouring particles therefore move alike, which helps
small particles whose own signal constrains their track weakly. The two half sets of a micrograph are separate
problems: a half's trajectories depend only on its own particles and its own half map. With `bayes_fit` the three
hyperparameters are cross-validated on the movies of `bayes_particles` particles (trajectories fitted on low shells
against the particle's own half map, scored on higher shells against the other half map), and the result is kept only
when it also predicts left-out frames (odd frames from a fit to the even ones) at least as well as the starting values.

## A worked example

On beta-galactosidase (EMPIAR-10204, box 340 Å), a Refine3D at 3.00 Å refined to 2.93 Å after CtfRefine and to
2.88 Å after Polish, each followed by a Refine3D (interpolated FSC 0.143, [[Resolution: the Fourier shell correlation|fsc]]). The per-frame B-factors have the usual shape: the first frame or two higher (fast initial motion), a
minimum early in the movie, then a steady rise from radiation damage, so that at high resolution the late frames get
almost no weight.

**Options measured and left off.** On the same tutorial subset (5,126 particles, Refine3D at 3.0 Å), each Polish
followed by a Refine3D from the same poses and scored against the deposited model PDB 6CVM: the default tracks gave a
mean map-model FSC of 0.7212 between 4 and 2.95 Å (2.979 Å), the Bayesian model 0.7231 (2.962 Å), at about twice the time; a
small gain on one data set, so tracks stay the default. A frame warp (a smooth displacement field per micrograph,
Tegunov et al. 2021) was neutral on beta-galactosidase and on T20S proteasome (EMPIAR-10025): 0.7388 against 0.7390
and 0.8546 against 0.8547. **Per-frame defocus** (`defocus_frames`) models the specimen moving along the beam during
the exposure (Brilot et al. 2012; Naydenova et al. 2020): a surface over the micrograph whose defocus changes smoothly
over the movie, fitted per half set and kept only when left-out particles gain from it, with each frame's CTF corrected
to the particle's defocus before the sum. On apoferritin (EMPIAR-10216, 15,514 particles at 1.95 Å) it found a median
change of 99 Å over the movie on 73 of 190 half sets of micrographs, the two half sets' changes correlated 0.90, yet the
map after Refine3D was unchanged (map-model FSC against PDB 7A4M 0.7468 with, 0.7475 without); beta-galactosidase
(79,066 particles) behaved the same way. It is off by default.

## The algorithm

1. Refuse subtracted particles (the movies hold the whole particle), particles without movies, single-frame
   micrographs and, when `min_resolution_a` is set, a refinement worse than it. A refinement coarser than 4.5 Å is
   accepted with a warning (log and job page) that polishing gains have not been established on maps this coarse.
2. Plan the GPU memory: the half maps' padding (2 when it fits, else 1.75, 1.5, 1.25 or 1, gridding-corrected) and the
   batch size; all GPUs take the smallest padding any of them needs. Refuse the job when even padding 1 with one
   particle per batch does not fit.
3. Build both half maps, masked and FSC-weighted, cut at the band's top.
4. Pass 1, on `stats_movies` movies: decode the frames, cut every particle from every frame (an integer cut plus a
   sub-pixel phase ramp) at the micrographs' pixel size, crop each cut's spectrum to the working grid, and add the sums
   $\mathrm{Re}(X \bar{R})$, $|X|^2$ and $|R|^2$ per frame and shell.
5. Fit $c(s)$, $s_f$ and $B_f$; make the weights.
6. Pass 2, every movie: fit the tracks (or the Bayesian trajectories, or the warp field and residual tracks), move,
   weight and sum the frames, and write the polished stack, Fourier-cropped to the output box, with the table
   (`track_rms_a`, `track_mean_a`, the coefficients, the half set). With `defocus_frames`, the per-frame CTF correction
   comes before the sum.
7. Write `frame_weights.npz`, `polish.png`, the track examples and the summary.

## In the code

Cutting a particle from every frame: the integer box and the sub-pixel rest as a phase ramp.

<details><summary><code>celeris.polish._cut</code> · celeris/polish.py:691 · 30 lines</summary>

```python
def _cut(R: torch.Tensor, pos_px: torch.Tensor, bi: int, sign: float = 1.0, crop: int | None = None) -> torch.Tensor:
    """Boxes (B, n, bi, bi) of frames R (n, ny, nx) centred at pos_px (B, n, 2) (x, y in pixels): integer cut
    (edges clamped) and the sub-pixel rest as a phase ramp, times sign. Returns their spectra (B, n, bi, bi//2+1), or
    with crop the spectra cropped to (B, n, crop, crop//2+1) (pp.crop_half: the same coefficients, the frequencies
    past the crop's Nyquist dropped). Cut and transformed a frame at a time: the batch's real boxes and their full
    spectra never exist together (they set Polish's peak: 24 bytes per frame and coefficient of a batch; now the
    spectra kept plus one frame's work). The ramp as its column and row factors (exp(2 pi i (kx dx + ky dy)) =
    exp(2 pi i kx dx) exp(2 pi i ky dy)): two in-place products instead of a complex exponential per frequency (the
    same values to float32 rounding)."""
    n, ny, nx = R.shape
    B = pos_px.shape[0]
    dev = R.device
    h = bi // 2
    bw = crop or bi
    i0 = torch.round(pos_px).long()
    r = torch.arange(bi, device=dev) - h
    X = torch.empty((B, n, bw, bw // 2 + 1), dtype=torch.complex64, device=dev)
    for i in range(n):
        ys = (i0[:, i, 1, None] + r[None]).clamp(0, ny - 1)                       # (B, bi)
        xs = (i0[:, i, 0, None] + r[None]).clamp(0, nx - 1)
        f = torch.fft.rfft2(R[i][ys[:, :, None], xs[:, None, :]], norm="forward")
        X[:, i] = f if bw == bi else pp.crop_half(f, bw, bw)
        del f
    ky, kx = pp._grid(bi, bi, 1.0, dev)
    if bw != bi:                                                 # (the cut's frequencies the crop keeps)
        ky, kx = torch.cat([ky[:(bw + 1) // 2], ky[bi - bw // 2:]]), kx[:, :bw // 2 + 1]
    d = pos_px - i0.float()                                                         # (B, n, 2)
    X *= (torch.exp((2j * math.pi) * (kx[0] * d[..., 0, None])) * sign)[..., None, :]      # (B, n, 1, bw//2+1)
    X *= torch.exp((2j * math.pi) * (ky[:, 0] * d[..., 1, None]))[..., None]                # (B, n, bw, 1)
    return X
```

</details>

[celeris/polish.py lines 691-720 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/polish.py#L691-L720)

The track basis: constant, linear and curvature terms with zero mean over the frames.

<details><summary><code>celeris.polish._basis</code> · celeris/polish.py:787 · 3 lines</summary>

```python
def _basis(n: int, dev) -> torch.Tensor:
    t = torch.linspace(0, 1, n, device=dev) - 0.5
    return torch.stack([torch.ones_like(t), t, t * t - 1.0 / 12], 1)               # (n, 3)
```

</details>

[celeris/polish.py lines 787-789 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/polish.py#L787-L789)

The gradient of the track's log posterior on the band's box. The phase ramp factors into a column ramp times a row
ramp, $e^{2\pi i (k_x d_x + k_y d_y)} = e^{2\pi i k_x d_x} e^{2\pi i k_y d_y}$, so each step needs a cosine and a sine per
row and per column instead of per frequency:

<details><summary><code>celeris.polish._ramp_grad</code> · celeris/polish.py:874 · 19 lines</summary>

```python
def _ramp_grad(M, cf, basis, ky, kx):
    """d(-log L)/d c (B, 3, 2) of the tracks cf on the box terms M (B*n, rows, 2*cols) = [Re G, Im G]: per frame
    Im(sum_k G(k) exp(2 pi i k.d) k) (= sum Re G sin(phase) + Im G cos(phase), _fit_tracks' gradient) with the ramp
    split into its column and row factors, the column sums one batched matrix product."""
    B = cf.shape[0]
    n = basis.shape[0]
    d = torch.einsum("nk,bkx->bnx", basis, cf).reshape(B * n, 2)
    ax = (2 * math.pi) * d[:, 0, None] * kx                                           # (Bn, cols)
    ay = (2 * math.pi) * d[:, 1, None] * ky                                           # (Bn, rows)
    c, s = torch.cos(ax), torch.sin(ax)
    cx, sx = c * kx, s * kx
    # columns [c; -s], [s; c], [kx c; -kx s], [kx s; kx c]: (Re, Im) of sum_x G e^{i ax} and of sum_x G e^{i ax} kx
    W = torch.stack([torch.cat([c, -s], 1), torch.cat([s, c], 1), torch.cat([cx, -sx], 1), torch.cat([sx, cx], 1)], 2)
    Y = torch.bmm(M, W)                                                               # (Bn, rows, 4)
    p, q = torch.cos(ay), torch.sin(ay)
    gx = (p * Y[..., 3] + q * Y[..., 2]).sum(1)
    gy = ((p * Y[..., 1] + q * Y[..., 0]) * ky).sum(1)
    gd = (2 * math.pi) * torch.stack([gx, gy], 1).reshape(B, n, 2)
    return torch.einsum("nk,bnx->bkx", basis, gd)
```

</details>

[celeris/polish.py lines 874-892 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/polish.py#L874-L892)

The per-frame scale and relative B-factor, with the common curve $c(s)$:

<details><summary><code>celeris.polish._frame_bfactors</code> · celeris/polish.py:753 · 32 lines</summary>

```python
def _frame_bfactors(y: torch.Tensor, wgt: torch.Tensor, k: torch.Tensor, iters: int = 20):
    """Per-frame signal y (n, K) on shells k (1/A) = c(k) s_i exp(-B_i k^2 / 4): alternating least squares, B on a
    5 A^2 grid, c(k) per shell. Returns s (best frame 1), B (lowest 0), c. The model is degenerate in a B common to
    all frames (it moves into c), hence relative B-factors. With one shell B and s are not separable: scales only
    (B 0, s_i = y_i / max y)."""
    if y.shape[1] < 2:
        s = y[:, 0].clamp_min(0)
        m = float(s.max()) if float(s.max()) > 0 else 1.0
        return s / m, torch.zeros(len(y), device=y.device), torch.full((y.shape[1],), m, device=y.device)
    Bs = torch.arange(-500.0, 3000.0, 5.0, device=y.device)
    E = torch.exp(-Bs[:, None] * (k ** 2)[None] / 4)                                 # (nB, K)
    E2 = E.square()
    c = y.mean(0)
    n = len(y)
    B = torch.zeros(n, device=y.device)
    for _ in range(iters):
        # Eliminate each candidate's scale analytically. The residual's y^T W y term is constant over B:
        # argmin RSS = argmax (y^T W cE)^2 / ((cE)^T W cE). GEMMs avoid n x nB x K temporaries.
        num = (y * (wgt * c)[None]) @ E.T
        den = (E2 @ (wgt * c.square())).clamp_min(1e-30)
        sc = num / den[None]
        err = -num.square() / den[None]
        b = err.argmin(1)
        s = sc[torch.arange(n, device=y.device), b]
        B_new = Bs[b] - Bs[b].min()
        e = s[:, None] * torch.exp(-B_new[:, None] * k[None] ** 2 / 4)
        c = (y * e).sum(0) / (e * e).sum(0).clamp_min(1e-30)
        if bool((B_new == B).all()):
            break
        B = B_new
    m = float(s.max()) if float(s.max()) > 0 else 1.0
    return s / m, B_new, c * m
```

</details>

[celeris/polish.py lines 753-784 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/polish.py#L753-L784)

The Bayesian model's maximum a posteriori trajectories (L-BFGS in the eigenbasis of the prior's kernel, low
frequencies first):

<details><summary><code>celeris.bayesmotion.solve</code> · celeris/bayesmotion.py:160 · 33 lines</summary>

```python
def solve(grp: Groups, h: Hyper, dose_per_frame: float, sigma_c0: float = 1.0, d0=None, iters: tuple = (25, 40),
          frames=None, tol: float = 1e-3, max_dims: int = 0) -> np.ndarray:
    """MAP trajectories d (Mtot, n, 2) Å (the motion beyond d0, (Mtot, n, 2) offsets such as a frame-warp field) of every
    group under hyperparameters h: L-BFGS, iters[0] steps on the low-resolution surfaces, then iters[1] on the full ones.
    frames: only these frames' data (the others predicted: a left-out-frame check)."""
    dev = grp.dev
    B, L = grp.basis(h.sigma_div, tol, max_dims)
    s_v = float(h.sigma_vel) * dose_per_frame
    s_a = float(h.sigma_acc) * dose_per_frame
    n = grp.n
    off = torch.zeros((grp.Mtot, n, 2), device=dev) if d0 is None else torch.as_tensor(d0, device=dev, dtype=torch.float32)
    m = torch.zeros((grp.Mtot, 2), device=dev, requires_grad=True)
    C = torch.zeros((grp.G, max(n - 1, 1), B.shape[2], 2), device=dev, requires_grad=True)
    acc_w = (s_v / s_a) ** 2 * L[:, None, :, None] if s_a > 0 and n > 2 else None
    fr = None if frames is None else torch.as_tensor(frames, device=dev)
    for low, k in ((True, iters[0]), (False, iters[1])):
        if not k or (low and grp.S_lo is grp.S):
            continue
        opt = torch.optim.LBFGS([m, C], lr=1.0, max_iter=k, history_size=20, tolerance_grad=1e-6, tolerance_change=1e-9,
                                line_search_fn="strong_wolfe")

        def closure():
            opt.zero_grad()
            d = off + displacements(grp, m, C, B, s_v)
            f = -grp.cross(d, low=low, frames=fr).sum()
            f = f + 0.5 * (m ** 2).sum() / sigma_c0 ** 2 + 0.5 * (C ** 2).sum()
            if acc_w is not None:
                f = f + 0.5 * (acc_w * (C[:, 1:] - C[:, :-1]) ** 2).sum()
            f.backward()
            return f
        opt.step(closure)
    with torch.no_grad():
        return displacements(grp, m, C, B, s_v).cpu().numpy()
```

</details>

[celeris/bayesmotion.py lines 160-192 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/bayesmotion.py#L160-L192)

The maximum a posteriori track on the band's box: Adam steps, 50 at low resolution and 70 over the whole band, with
the Gaussian prior's gradient added:

<details><summary><code>celeris.polish._fit_tracks_box</code> · celeris/polish.py:948 · 28 lines</summary>

```python
@torch.no_grad()
def _fit_tracks_box(G, tb: _TrackBand, basis, prior):
    """_fit_tracks on the band's box (G from _TrackBand.terms): the same Adam schedule and steps (50 at low resolution,
    70 in the full band), the same gradient summed in another order (row x column ramps: a fused kernel on CUDA with
    Triton, splat.ramp_grad, else float32 matrix products - torch's default, no TF32). A stage whose box is empty (a
    band under 1 px) still takes its Adam steps on the prior alone, as _fit_tracks did on its empty band (the step
    count goes into the later steps' bias corrections)."""
    B, n, Rr, C = G.shape
    cf = torch.zeros((B, 3, 2), device=G.device)
    from torch.utils._foreach_utils import _get_foreach_kernels_supported_devices
    opt = (_AdamStep(cf, lr=0.15) if G.device.type in _get_foreach_kernels_supported_devices()
           else torch.optim.Adam([cf], lr=0.15))
    Gl = G.index_select(2, tb.lo_rows)[..., :tb.lo_cols] * tb.lo_mask
    stages = ((Gl, tb.ky[tb.lo_rows], tb.kx[:tb.lo_cols], 50), (G, tb.ky, tb.kx, 70))
    for g, ky, kx, steps in stages:
        g = g.reshape(B * n, g.shape[2], g.shape[3]).contiguous()
        if g.numel() == 0:
            grad = lambda: torch.zeros_like(cf)                          # noqa: E731
        elif _fused_ok(g, cf, basis, ky, kx):
            grad = lambda: _ramp_grad_fused(g, cf, basis, ky, kx)        # noqa: E731
        else:
            M = torch.cat([g.real, g.imag], -1).contiguous()             # (B*n, rows, 2 cols)
            grad = lambda: _ramp_grad(M, cf, basis, ky, kx)               # noqa: E731
        for _ in range(steps):
            cf.grad = grad() + cf * prior[None, :, None]
            opt.step()
        grad = M = None
    return cf
```

</details>

[celeris/polish.py lines 948-975 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/polish.py#L948-L975)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `max_res_a` | 0 | The finest frequency used for tracks and weights (Å); 0 = the refinement's resolution. |
| `sigma_c0_a` | 1 | Prior on the track's mean offset from the refined centre (Å). |
| `sigma_c1_a` | 2 | Prior on the linear drift over the whole movie (Å). |
| `sigma_c2_a` | 4 | Prior on the curvature coefficient (Å; about 0.17 times this at the first and last frames). Larger priors let tracks follow the noise. |
| `stats_movies` | 100 | Movies used to fit the frame weights, drawn at random. |
| `box_a` | 0 | The polished particles' box (Å); 0 = the extraction's. Polishing cuts the particles again, so it can widen a box too small for the CTF-delocalised signal. |
| `box_px` | 0 | The polished box in pixels after Fourier cropping (pixel size = box in Å / `box_px`); 0 = the extraction's pixel size. The run warns when the Nyquist frequency is within 1.2 times the refinement's resolution. |
| `refocus_box_a` | 0 | Experimental CTF refocusing: the compact box stored after each polished particle is multiplied by its CTF (Å); 0 = off unless the input extraction was refocused, −1 = off even then. |
| `min_resolution_a` | 0 | Refuse unless the refinement reaches this resolution (Å); 0 = no check. |
| `cache_gb` | 0 | Host memory (GB) to keep pass 1's cuts for pass 2; −1 = a third of the free memory. Off by default: reading those movies again was faster. |
| `batch` | 24 | Particles per GPU batch. |
| `dtype` | float16 | Precision of the polished stacks. |
| `particle_format` | project | Stack format: the project's setting, mrcs, int8 or int8-zstd. |
| `seed` | 0 | Random seed for the movies used for the weights. |
| `cls` | 0 | For a refinement with classes: the class (1-based) whose particles and half maps are used. |
| `motion` | tracks | tracks: a smooth track per particle; bayesian: the coupled per-frame model above. |
| `bayes_sigma_vel` | 0.5 | Bayesian velocity prior (Å per e⁻/Å² of dose); the search's start. |
| `bayes_sigma_div` | 5000 | Distance (Å) over which neighbours' velocities decorrelate. |
| `bayes_sigma_acc` | 2 | Bayesian acceleration prior (Å per e⁻/Å²); 0 = none. |
| `bayes_fit` | on | Cross-validate the three hyperparameters; off = use the values as given. |
| `bayes_particles` | 4000 | Particles whose movies the hyperparameter search uses. |
| `bayes_fit_fraction` | 0.5 | The share of the shift information in the shells the search fits on. |
| `bayes_refit_weights` | off | Measure the frame weights again along the trajectories (neutral on beta-galactosidase). |
| `warp` | off | A smooth displacement field per micrograph fitted to its particles, the tracks becoming residuals about it (neutral on two data sets, above). |
| `warp_max_grid` | 3 | The largest spatial grid tried (n × n nodes); 0 = no field. |
| `warp_knots` | 3 | The largest number of time knots tried over the movie. |
| `warp_sigma_a` | 2 | Prior on the field's spread over the micrograph (Å per node). |
| `warp_per_half` | on | One field per half set, each from its own particles. |
| `warp_folds` | 3 | Folds of left-out particles that decide the grid. |
| `warp_min_gain` | 0 | A finer grid is kept when left-out particles gain more than this (nats). |
| `warp_track_scale` | 1 | The residual tracks' priors as a multiple of the `sigma_c*` priors; 0 = the field alone. |
| `warp_range_a` | 6 | The largest displacement the correlation surfaces hold (Å). |
| `joint_rounds` | 0 | Experimental: rounds of a joint fit of small pose changes, track, defocus and field per micrograph and half set; needs `warp`. |
| `joint_sigma_rot_deg` | 0.5 | The joint fit's prior on a pose change (degrees). |
| `joint_sigma_df_a` | 100 | The joint fit's prior on a defocus change (Å). |
| `defocus_frames` | off | Per-frame defocus: off; plane (a surface per micrograph and half set changing over the movie); particle (also each particle's own change). Needs `warp` or `motion` bayesian. |
| `defocus_frames_degree` | 2 | The largest surface tried: 0 = the micrograph moves as a whole, 1 = a plane, 2 = a curved dome. |
| `defocus_frames_knots` | 3 | The largest number of time knots (2 = a change linear in time). |
| `defocus_frames_sigma_a` | 200 | Prior on the surface's coefficients (Å of defocus per knot). |
| `defocus_frames_sigma_particle_a` | 30 | Prior on a particle's own change (Å). |
| `defocus_frames_range_a` | 400 | The largest per-frame change the likelihood curves hold (Å). |
| `defocus_frames_min_gain` | 2 | A finer surface is kept when left-out particles gain more than this many nats per parameter it adds. |
| `gpus` | auto | The GPUs; with several, the movies are shared among them. |

## Reading the results

- `polish.png`: the relative B-factor and scale per frame, the weights per frame against resolution, the measured and
  modelled signal curves, the gain of the weighted sum by resolution (`snr_gain_by_res_a`) and the track sizes.
- `track_rms_a_median`: the typical motion left after motion correction, about each particle's mean position;
  `centre_moved_a_median`: how far the mean position moved from the refined centre. Tracks pinned at the prior's size
  everywhere mean too little signal per particle (a small particle, or a map that is not good enough).
- The test is a Refine3D on the polished particles. Compare polishing runs by the interpolated FSC or a mean FSC over a
  band near the resolution, not by the 0.143 number read by the shell rule.
- `defocus_frames.png` and the summary's `defocus_frames` (with `defocus_frames`): the change at each micrograph's centre
  over the movie for every half set with a kept surface, and the left-out gain; per particle, the columns
  `defocus_change_a` (last frame minus first, Å, positive = more underfocus at the end) and `defocus_frames_rms_a`.

## Pitfalls

- **A map that is not good enough.** Tracks and frame weights are fitted against the half maps, so they need
  high-resolution signal. A refinement continued on polished particles was better than the same refinement without
  polishing at 3.97 - 4.47 Å (mean map-model FSC near the resolution +0.03 to +0.07 on EMPIAR-12929 and EMPIAR-12034),
  and not at 6.8 - 8.9 Å (EMPIAR-12034 subsets, EMPIAR-10507, EMPIAR-11673; one map at 8.6 Å became worse in a fixed
  mask). These gains were measured in the frequency band the tracks were fitted on. On frames of pure noise the track fit pulls each particle toward its half-set reference and reproduces that reference within the fitted band (EMPIAR-10204: map-model FSC 0.33 at 4 - 2.95 Å with no signal in the frames), so part of these gains may be reference bias. On EMPIAR-10204 at 3.0 Å, scored on shells the fit did not use, polishing gained 0.027 in map-model FSC. Polishing applies its result without a held-out test, and Polish sets no resolution limit by default
  (`min_resolution_a` 0). On a coarse map, improve the map first (classes, symmetry, CtfRefine), and after polishing
  compare the next refinement with the current one in the same mask; keep the polished particles only when it
  improves.
- **Imported particles or micrographs.** Polish needs the raw movies; particles imported from RELION or cryoSPARC, or
  micrographs imported as motion-corrected images, are refused (CtfRefine works on them).
- **Movies with different numbers of frames.** There is one weight per frame for all movies, so only the micrographs
  with the most common frame count are polished; the particles of the others are left out, and the log names them.
  Remaining mismatches stop the job.
- **Movies processed in a speed mode.** Motion & CTF's fast modes bin in real space (and the screening mode corrects
  whole-frame motion only), which keeps less high-resolution signal; Polish rebuilds the frames the same way, and the
  job warns. For the best map, run Motion & CTF again in the Default mode before Polish and the final refinement.
- **A box too small.** The CTF spreads high-resolution signal outside the particle by $\lambda \Delta f / d$ on each
  side; use `box_a` to cut a wider box from the movies.

## References

1. Zivanov J, Nakane T, Scheres SHW (2019) A Bayesian approach to beam-induced motion correction in cryo-EM single-particle analysis. *IUCrJ* 6:5-17. [doi:10.1107/S205225251801463X](https://doi.org/10.1107/S205225251801463X)
2. Scheres SH (2014) Beam-induced motion correction for sub-megadalton cryo-EM particles. *eLife* 3:e03665. [doi:10.7554/eLife.03665](https://doi.org/10.7554/eLife.03665)
3. Tegunov D, Xue L, Dienemann C, Cramer P, Mahamid J (2021) Multi-particle cryo-EM refinement with M visualizes ribosome-antibiotic complex at 3.5 Å in cells. *Nature Methods* 18:186-193. [doi:10.1038/s41592-020-01054-7](https://doi.org/10.1038/s41592-020-01054-7)
4. Brilot AF, Chen JZ, Cheng A, Pan J, Harrison SC, Potter CS, Carragher B, Henderson R, Grigorieff N (2012) Beam-induced motion of vitrified specimen on holey carbon film. *Journal of Structural Biology* 177:630-637. [doi:10.1016/j.jsb.2012.02.003](https://doi.org/10.1016/j.jsb.2012.02.003)
5. Naydenova K, Jia P, Russo CJ (2020) Cryo-EM with sub-1 Å specimen movement. *Science* 370:223-226. [doi:10.1126/science.abb7927](https://doi.org/10.1126/science.abb7927)
