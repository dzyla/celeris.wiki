# CtfRefine: per-particle defocus and the microscope's optics

## In plain words

Early in the processing, the focus is measured for a whole micrograph. But the particles float at different heights in
the ice, so each is out of focus by a slightly different amount. For coarse detail this does not matter, for fine
detail it does.

Now that a good map exists, the program knows what each particle should look like, and it can adjust the focus for
every particle until picture and map match best. In the same way it can detect small faults of the microscope, such as
a beam that was not perfectly straight. A fault is corrected only when particles left out of its fit confirm it, and
each particle's focus is pulled toward its micrograph's value as far as it is poorly measured, so the step can be tried
after a refinement at any resolution (on MAVS filaments, EMPIAR-10031, a refinement at 4.38 Å reached 4.14 Å after
it). It is followed by another refinement with the corrected values.

## The problem

The defocus of a micrograph is fitted to its power spectrum ([[MotionCtf: from movies to micrographs with a fitted CTF|motionctf]], [[The contrast transfer function|ctf]]): one value and an astigmatism for
the whole field, at best a plane. Particles sit at different heights in the ice, often hundreds of Å apart, and the
phase of the contrast transfer function (CTF) depends on the defocus. A comparison of each particle with a good map
also measures what a power spectrum cannot show: aberrations that change only the phase of the image (beam tilt makes
an odd, comatic phase error that the power spectrum, symmetric in $k$, does not see) and a magnification that differs
by direction. **CTF refinement** estimates, after a 3D refinement, the defocus of every particle and the optics of the
data set: beam tilt and trefoil per exposure group, the even aberrations and the anisotropic magnification. Each
particle is compared with the projection of its own half map at its refined pose, and only the CTF changes. The method
follows Zivanov et al. (2018, 2020), with a held-out test that decides whether a fitted aberration is applied.

## The idea in simple terms

With the map and the particle's orientation known, the projection the particle should look like is known too, apart
from the CTF. Trying a range of defocus values and keeping the one under which the projection matches the image best
is a measurement of that particle's height in the ice. One particle carries little signal, so its value is noisy; the
particles of one micrograph share its ice, which is close to a tilted plane, and a noisy value is pulled toward that
plane. Aberrations are measured in the same way, but summed over thousands of particles, because each particle sees
them only as a tiny phase shift.

The picture leaves out one danger: a model with more parameters always fits a little better. Every optical correction
is therefore fitted on one half of the particles and tested on the other.

## The model

The CTF of particle $i$ at spatial frequency $s$ (Å⁻¹, direction $\theta$), in RELION's convention:

$$\mathrm{CTF}_i(s) = E_i(s)\, \sin\chi_i(s)$$

$$\chi_i = \pi \lambda\, \Delta f_i(\theta)\, s^2 - \frac{\pi}{2} C_s \lambda^3 s^4 + \phi_0$$

with $\lambda$ the electron wavelength (Å), $\Delta f > 0$ for underfocus (Å), $C_s$ the spherical aberration (Å),
$E_i$ the envelope, and $\phi_0 = \arctan\left(Q / \sqrt{1 - Q^2}\right)$ plus any phase-plate shift, $Q$ the
amplitude-contrast fraction.

**Per-particle defocus.** A defocus offset $D$ adds $\pi \lambda D s^2$ to $\chi$. With $P_i$ the CTF-free projection
of the particle's half map at its pose ([[Projections and the central slice|projection]]), $x_i$ the particle's spectrum in the fit band and $w(k)$ the
inverse noise power of its shell, the score of $D$ is the noise-weighted normalised correlation

$$\rho_i(D) = \frac{\sum_k w\, \mathrm{Re}(\bar{x}_i P_i)\, c_D}{\sqrt{\sum_k w\, |P_i|^2 c_D^2 \; \sum_k w\, |x_i|^2}}$$

where $c_D = E_i \sin(\chi_i + \pi \lambda D s^2)$. The astigmatism (difference and angle) stays the micrograph's: only
the mean defocus moves.

**Pulling noisy offsets to the plane.** On each micrograph a robust plane is fitted to the offsets by iteratively
reweighted least squares with Huber weights (Huber 1964; residuals beyond 1.5 robust standard deviations are
down-weighted): the ice's tilt and thickness gradient. The residual
$r_i = D_i - \mathrm{plane}_i$ is real variation of variance $\tau^2$ plus measurement noise $n_i = c / \kappa_i$,
where $\kappa_i$ is the curvature of the particle's score peak. The constant $c$ is calibrated by fitting each particle
twice, on two halves of the band: alternating blocks of rings with a guard ring between them. Neighbouring Fourier
pixels share noise (the window the images are read in correlates them), so a random split of pixels would make two
fits agree on noise. Then

$$D_i^{\prime} = \mathrm{plane}_i + \frac{\tau^2}{\tau^2 + n_i}\, r_i$$

that is, the plane where the variation is noise and the particle's own value where it is measured sharply (an
empirical-Bayes shrinkage).

**The optics.** The full model of a particle's spectrum at detector frequency $k$ is

$$m_i(k) = E \sin(\chi_i + \phi_{even})\; e^{i \phi_{odd}}\; \hat{V}(A_i^T M k)\; e^{-2\pi i\, k \cdot t_i}$$

with $\hat{V}$ the map's spectrum, $A_i$ and $t_i$ the particle's rotation and shift, $M$ the 2×2 magnification matrix
(the projection is sampled at $Mk$), and the aberration phases polynomials in $u = s / s_{max}$ and $\theta$:

$$\phi_{odd} = u^3 (o_2 \cos\theta + o_3 \sin\theta) + u^3 (o_4 \cos 3\theta + o_5 \sin 3\theta)$$

$$\phi_{even} = e_3 u^4 + u^4 (e_4 \cos 2\theta + e_5 \sin 2\theta) + u^4 (e_6 \cos 4\theta + e_7 \sin 4\theta)$$

The $u^3 \cos\theta$, $u^3 \sin\theta$ pair is the coma of a beam tilt $\tau$, whose phase is
$2\pi C_s \lambda^2 s^2 (s \cdot \tau)$ with $\tau$ in radians, $C_s$ and $\lambda$ in Å; the tilt reported in mrad is
therefore $\tau_x = 1000\, o_2 / (2\pi C_s \lambda^2 s_{max}^3)$. At $C_s = 0$ there is no coma and no tilt to
report. The $\cos 3\theta$ pair is trefoil; $e_3$ is a $C_s$ error, the $\cos 2\theta$ pair
fourth-order astigmatism and the $\cos 4\theta$ pair tetrafoil. Terms in $u$ (a shift) and $u^2$ (defocus and
astigmatism) are fitted as nuisances and never applied. The odd terms are fitted per **exposure group**, because beam
tilt changes with the beam-image shift of multi-shot collection; the even terms and $M$ once for the data set.

**The held-out test.** The optics are fitted on the particles of half set 1 against half map 1 and scored on the
particles of half set 2 against half map 2, which neither the fit nor its map has seen, and the other way round. Per
held-out particle the score gain is $\delta_i$ = score(fit) − score(no optics), and

$$z = \frac{\bar{\delta}}{\mathrm{SE}(\bar{\delta})}$$

with the standard error clustered by micrograph (the particles of one micrograph share its ice and its defocus error).
By default $z$ is read as Student's $t$ on (micrographs − 1) degrees of freedom, and the optics are applied when its
one-sided p value is at most that of a normal $z$ of `optics_min_z` (3, p = 0.00135). A fit to noise scores worse on
held-out particles: on simulated particles without aberrations, $z$ ranged from −5.2 to +0.2 in 27 fits, while the
in-sample score rose by 0.002 to 0.03 %.

**The Ewald sphere.** A projection is the central plane of the map's spectrum only for a thin specimen; the curved
Ewald sphere and the sign of its curvature are explained on [[Reconstruct: a 3D map from images at known poses|reconstruct]]. With `ewald` +1 or −1 every fit here
scores against the curved model, and the Ewald check (algorithm step 7) measures which sign the maps support.

## A worked example

At 300 kV ($\lambda$ = 0.0197 Å) a defocus error of 100 Å turns the CTF phase by
$\pi \lambda D s^2 = \pi \times 0.0197 \times 100 / 3^2 = 0.69$ rad at 3 Å, and by 0.17 rad at 6 Å. The error grows
with $s^2$: harmless at low resolution, it flips the sign of part of every CTF ring near 3 Å, and those rings then
subtract from the reconstruction instead of adding to it (Figure 1).

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/ctfrefine-defocus-error.svg"><img src="figures/ctfrefine-defocus-error.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* A defocus error of 100 Å at 300 kV (Cs 2.7 mm, amplitude contrast 0.1). Top: the CTF at 1.00 µm and at 1.01 µm defocus, from `celeris.engine.ctf_2d`; the rings drift apart with resolution. Bottom: the phase error $\pi \lambda \Delta f s^2$, 0.17 rad at 6 Å and 0.69 rad at 3 Å.


Measured on public data (CtfRefine with optics after a Refine3D, then Refine3D again): beta-galactosidase (EMPIAR-10204)
passed the held-out test at $z$ 14 and refined from 2.97 to 2.90 Å; HCN1 (EMPIAR-10081) passed at $z$ 20 and CB1-Gi
(EMPIAR-10288) at $z$ 14. A second round on the same particles raised the in-sample fit by less than 0.1 % on all three.

**Is the per-particle defocus real?** If the particles' own defocus differs from the plane, both halves of the band see
it, so the split-band correlation over particles

$$r = \mathrm{corr}_i\left(a_i - \mathrm{plane}_i,\; b_i - \mathrm{plane}_i\right)$$

of the offsets $a_i$, $b_i$ fitted on the two ring sets is positive; if the scatter about the plane is noise, $r$ is
near 0. Simulated particles without any per-particle spread, at noise 10 times the signal, read $r$ = −0.01. Beside
$r$ the job reports the micrographs' change (rms of their median offsets) against its own standard error, and the mean
score gain of the applied offsets over none. On beta-galactosidase (EMPIAR-10204, 4,277 particles) a first CtfRefine
moved the micrographs by 30 Å rms (error 3 Å) with a score gain of $1.3 \times 10^{-3}$; after it and a Polish, a
second round moved them by 8 Å rms with $1.1 \times 10^{-4}$.

## The algorithm

1. Load the refinement's particles, poses and half sets; build both half maps, solvent-masked and FSC-weighted to the
   top of the fit band (the refinement's resolution by default).
2. Optics, when fitted: exposure groups from the particles' optics groups, the Import job's groups or the movies' beam
   shifts. On up to `optics_particles` random particles, the stages that are switched on run in the order odd, even,
   magnification, odd again. Each stage reads sufficient statistics in one pass over the particles while the others
   are held: the odd stage sums $z(k) = \sum_i w\, x_i \bar{m}_i$ per detector pixel and finds the odd phase by Newton
   steps; the even stage fits per pixel the 2×2 normal equations of $x \approx P(a \sin\chi + b \cos\chi)$ and runs
   L-BFGS with one amplitude per shell; the magnification stage takes Gauss-Newton steps on the four entries of $M$.
   Then the held-out test, and a report of every aberration, also of those measured but not applied.
3. Noise per shell from the residual at the starting defocus, on 2,000 particles.
4. Per particle, under the optics that will be applied: the score on a coarse grid of offsets (−`range_a` to
   `range_a`, step `step_a`), a fine grid of step/10 around the best, and a parabola through the best three; also the
   two split-band fits and the peak's curvature.
5. Per micrograph: the robust plane of the offsets, leaving out offsets at the search edge.
6. The final offset: shrunk to the plane (`shrink`, the default), the plane itself (`plane`), or the particle's own
   value; a particle at the search edge gets the plane.
7. With `ewald_check` (on by default): reconstruct the particles at their poses with the fitted defocus three times,
   flat and with Ewald sphere sign +1 and −1, and measure each by the corrected FSC in one mask. A sign is stored only
   when it gains over flat, the other sign loses against flat, and the two signs are at least 3 standard errors of the
   band-mean FSC apart (a sign chosen at random gains nothing on average, so the difference between the signs is the
   test). Refine3D and Reconstruct with `ewald` auto use the stored sign.
8. Local terms (`astigmatism`, `phase_shift`, `bfactor`; off by default): per micrograph, the CTF phase and envelope get
   $\pi \lambda s^2 (\Delta D + a_1 \cos 2\phi + a_2 \sin 2\phi) + p$ and $e^{-B s^2 / 4}$, fitted by
   Levenberg-Marquardt steps on the profiled likelihood of the micrograph's particles. Each family is fitted on one half
   set of every micrograph and scored on the other, both ways, and applied when the held-out gain per micrograph passes
   `optics_min_z`. Per particle (the *particle* option), a Gaussian prior about the micrograph's value whose width is
   the particles' spread less their measurement noise, applied when a fit on one ring set improves the other.
9. Write the particle table with the per-particle `defocus_u` / `defocus_v` (both moved by the offset), `ctf_delta_a`,
   `ctf_cc_gain`, the optics groups and, with the local terms, the changed astigmatism, `phase_shift`, `ctf_bfactor`
   and `ctf_scale`; point at the input's stacks, or write corrected ones.

**Applying the optics.** The odd phase and $M$ change the image: $Y(k) = X^{\prime}(M^{-1} k)$ with
$X^{\prime} = X e^{-i \phi_{odd}}$, resampled exactly by a Taylor series of the spectrum in the image's moments, and the
defocus moves to the corrected frame ($D \to M^{-T} D M^{-1}$ as a quadratic form). The even phase goes into the CTF.
By default (`optics_images` on_the_fly) nothing is written: every job that reads these particles corrects the images
as it loads them. A CtfRefine of particles that an earlier CtfRefine corrected fits what is left, and the two
corrections compose exactly: one correction with $M = M_2 M_1$ and odd phase $\phi(k) = \phi_1(k) + \phi_2(M_1 k)$,
since an odd polynomial of one order stays one under a linear map. A RELION beam tilt given with imported particles
(rlnBeamTiltX / Y or rlnOddZernike) is the start of the odd fit, or applied as given (`given_tilt`).

## In the code

The robust plane of a micrograph's offsets, by iteratively reweighted least squares with Huber weights:

<details><summary><code>celeris.ctfrefine._plane_fit</code> · celeris/ctfrefine.py:373 · 12 lines</summary>

```python
def _plane_fit(xy: np.ndarray, d: np.ndarray, n_iter: int = 5) -> tuple[np.ndarray, np.ndarray]:
    """Robust plane d ~ a + b x + c y (iteratively reweighted, Huber-like): (coefficients, prediction)."""
    X = np.c_[np.ones(len(d)), xy]
    w = np.ones(len(d))
    coef = np.zeros(3)
    for _ in range(n_iter):
        sw = np.sqrt(w)
        coef = np.linalg.lstsq(X * sw[:, None], d * sw, rcond=None)[0]
        r = d - X @ coef
        s = 1.4826 * np.median(np.abs(r - np.median(r))) + 1e-6
        w = np.minimum(1.0, 1.5 * s / np.maximum(np.abs(r), 1e-9))
    return coef, X @ coef
```

</details>

[celeris/ctfrefine.py lines 373-384 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/ctfrefine.py#L373-L384)

The empirical-Bayes pull toward each micrograph's plane, calibrated by the split band:

<details><summary><code>celeris.ctfrefine._shrink</code> · celeris/ctfrefine.py:1483 · 40 lines</summary>

```python
def _shrink(delta, plane, curv, at_edge, gap=None, n_bins: int = 10, arrays: dict | None = None):
    """Empirical Bayes: residual r = offset - plane = real variation (variance tau^2) + measurement noise. The noise
    variance of a particle is c / curvature (its score peak's sharpness), c calibrated by `gap`, the difference of
    the offsets from two halves of the band's pixels (ring blocks with a guard between them, _pixel_halves; the caller
    scales gap by the halves' share of the information so that var(gap) = 4 x the noise variance, as for two equal
    halves); tau^2 = what the residuals' robust variance holds beyond that noise, in bins of
    the curvature. Each offset is then plane + tau^2 / (tau^2 + noise) r: the plane when the variation is noise, the
    particle's own value when it is measured sharply. (The curvature alone, uncalibrated, put beta-gal's noise above
    its whole scatter - 42 vs 29 A - and every offset on the plane: 3.01 A vs 2.87 A with the particles' own.)"""
    ok = ~at_edge & (curv > 0)
    r = delta - plane
    x = 1.0 / np.maximum(curv, 1e-12)
    mad2 = lambda v: (1.4826 * np.median(np.abs(v - np.median(v)))) ** 2
    xs, vr, vn = [], [], []
    if ok.sum() >= 50 * n_bins:
        edges = np.quantile(x[ok], np.linspace(0, 1, n_bins + 1))
        for a, b in zip(edges[:-1], edges[1:]):
            sel = ok & (x >= a) & (x <= b)
            if sel.sum() >= 20:
                xs.append(float(np.median(x[sel])))
                vr.append(mad2(r[sel]))
                vn.append(mad2(gap[sel]) / 4 if gap is not None else np.nan)
    if len(xs) < 3:                                     # too few particles to tell: the plane
        noise, tau2 = np.full(len(r), np.inf), 0.0
    else:
        xs, vr, vn = np.array(xs), np.array(vr), np.array(vn)
        if gap is not None:                             # noise = c x, c from the split halves (least squares, origin)
            c = float(np.dot(xs, vn) / np.dot(xs, xs))
        else:                                           # uncalibrated: the residual variance's slope in x
            c = max(0.0, float(np.polyfit(xs, vr, 1)[0]))
        tau2 = float(max(0.0, np.median(vr - c * xs)))
        noise = c * x
    wgt = np.where(ok, tau2 / np.maximum(tau2 + noise, 1e-12), 0.0)
    out = plane + wgt * r
    if arrays is not None:                              # per particle: noise variance (A^2; inf: not measured) and weight
        arrays.update(noise=np.where(ok, noise, np.inf), weight=wgt)
    return out, dict(tau_a=round(float(np.sqrt(tau2)), 1),
                     noise_median_a=round(float(np.sqrt(np.median(noise[ok]))) if ok.any() and np.isfinite(noise).all() else 0.0, 1),
                     weight_median=round(float(np.median(wgt[ok])) if ok.any() else 0.0, 3),
                     calibrated=gap is not None)
```

</details>

[celeris/ctfrefine.py lines 1483-1522 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/ctfrefine.py#L1483-L1522)

The odd stage: one complex sum per detector pixel, then Newton steps on its phase.

<details><summary><code>celeris.optics.fit_odd</code> · celeris/optics.py:909 · 40 lines</summary>

```python
def fit_odd(d: Particles, fit: OpticsFit, iters: int = 20, start=None, free=None) -> OpticsFit:
    """Odd aberrations per exposure group, the rest of fit held: z(k) = sum_i w x conj(m) with the current odd phase
    taken out, then Newton steps on sum_k Re(z exp(-i phi)) from zero, or from start (per group the coefficients, e.g.
    a beam tilt RELION fitted: odd_from_relion). The order is fit.odd's (odd_order of its length). free: the
    families fitted (ODD_FAMILIES names; None: all) - the others held at fit's values (or start's); the shift terms
    are always free (a nuisance)."""
    F = len(d.u)
    n_c = max([len(o) for o in fit.odd] + [6])
    N = odd_order(n_c)
    sd = gpu.exact_device(d.dev)                     # (float64: on the CPU for MPS)
    z = torch.zeros((d.G, F), dtype=torch.complex128, device=sd)
    base = OpticsFit(**{**fit.to_json(), "odd": [[0.0] * n_c] * d.G})

    def work(i, j):
        x, m = d.model(i, j, base)
        return i, j, d.w * x * m.conj()
    d.each("odd", work, lambda r: _add_rows(z, d.group[r[0]:r[1]], r[2]))
    d.stat_odd = z                                                               # (aberration_report, phase_maps)
    B = gpu.exact(odd_terms(d.u, d.th, N))                            # (n_c, F)
    fr = family_mask(n_c, True, ("shift",) + tuple(ODD_FAMILIES if free is None else free))
    fi = torch.as_tensor(np.flatnonzero(fr), device=sd)
    out = []
    for g in range(d.G):
        held = pad_coef(fit.odd[g] if g < len(fit.odd) else [], n_c)
        c = torch.as_tensor(held, dtype=torch.float64, device=sd)
        c[fi] = 0.0
        if start is not None and g < len(start) and start[g] is not None:
            c = torch.as_tensor(pad_coef(_odd6(start[g]).tolist(), n_c), dtype=torch.float64, device=sd)
        for _ in range(iters if float(z[g].real.sum()) > 0 else 0):        # (a group without particles: zeros)
            r = z[g] * torch.exp(-1j * (c @ B))
            Bf = B[fi]
            grad = Bf @ r.imag
            H = (Bf * r.real.clamp_min(0)) @ Bf.T
            step = torch.linalg.solve(H + 1e-9 * torch.trace(H) * torch.eye(len(fi), device=sd, dtype=H.dtype), grad)
            c[fi] = c[fi] + step
            if float(step.abs().max()) < 1e-5:
                break
        out.append(c.float().cpu().tolist())
    fit.odd = out
    return fit
```

</details>

[celeris/optics.py lines 909-948 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/optics.py#L909-L948)

The held-out test that decides whether the fitted optics are applied:

<details><summary><code>celeris.optics.heldout_gain</code> · celeris/optics.py:1157 · 42 lines</summary>

```python
def heldout_gain(d: Particles, stages, applied=None, cluster=None, log=print, **fit_kw) -> dict | None:
    """Whether a fit of these stages is real: two-fold cross-fit by half set. The optics are fitted on the particles of
    one half set alone (against their half map: refine_optics with fit_kw) and scored on the other half set's
    particles, which the fit has not seen, each against its own half map (which contains it: if anything a bias
    against applying optics, never for); then the other way round. Per held-out
    particle the paired difference score(applied fit) - score(no optics) (Particles.scores); applied(fit) -> the fit
    as it would be applied (the terms a job corrects; default the fit itself). A fit to noise scores worse on held-out
    particles (it moves the model away from what it fits), a real aberration better. cluster (d.N,): micrograph per
    particle, for the standard error (clustered_z); z None (refused, "too few micrographs for a clustered test") with
    fewer than MIN_CLUSTERS micrographs. None when a half set has < 50 particles."""
    applied = applied or (lambda f: f)
    folds = [torch.nonzero(d.half.cpu() == h).squeeze(1) for h in (0, 1)]
    if min(len(f) for f in folds) < 50:
        return None
    t0 = time.time()
    subs = [d.subset(f) for f in folds]
    fits = [refine_optics(s_, stages, log=lambda *a: None, **fit_kw) for s_ in subs]
    diff = np.zeros(d.N)
    base = np.zeros(d.N)
    fold_gain = []
    for h in (0, 1):
        ev, f = subs[1 - h], applied(fits[h])
        s0, s1 = ev.scores(None).numpy(), ev.scores(f).numpy()
        rows = folds[1 - h].numpy()
        diff[rows], base[rows] = s1 - s0, s0
        fold_gain.append(round(float((s1 - s0).mean() / max(s0.mean(), 1e-30) * 100), 4))
    z = clustered_z(diff, cluster)
    tt = clustered_t(diff, cluster)
    n_mic = int(len(np.unique(cluster))) if cluster is not None else None
    out = dict(gain_pct=round(float(diff.mean() / max(base.mean(), 1e-30) * 100), 4), z=None if z is None else round(z, 2),
               t=None if tt is None else tt["t"], df=None if tt is None else tt["df"],
               p=None if tt is None else tt["p"], fold_gain_pct=fold_gain, improved_share=round(float((diff > 0).mean()), 4), particles=int(d.N),
               micrographs=n_mic, seconds=round(since(t0), 1))
    if z is None:
        out["refused"] = f"too few micrographs for a clustered test ({n_mic} < {MIN_CLUSTERS})"
    log(f"[optics] held out (fitted on one half set, scored on the other): fit {out['gain_pct']:+.4f}% "
        f"(halves {fold_gain[0]:+.4f}%, {fold_gain[1]:+.4f}%), "
        + (out["refused"] if z is None else
           f"z {z:+.2f} (t {tt['t']:+.2f} on {tt['df']} df, one-sided p {tt['p']:.2g}) over {n_mic or d.N} "
           f"{'micrographs' if cluster is not None else 'particles'}")
        + f" ({out['seconds']:.0f} s)")
    return out
```

</details>

[celeris/optics.py lines 1157-1198 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/optics.py#L1157-L1198)

The verdict on the per-particle defocus (split-band $r$, micrograph change, score gain):

<details><summary><code>celeris.ctflandscape.judge</code> · celeris/ctflandscape.py:66 · 37 lines</summary>

```python
def judge(d: dict) -> dict:
    """Numbers that say whether the per-particle and per-micrograph defocus changes are real (see the module doc)."""
    ok = ~d["at_edge"].astype(bool)
    out = dict(particles=int(len(ok)), grid_a=[float(d["offsets"][0]), float(d["offsets"][-1]),
                                                 float(d["offsets"][1] - d["offsets"][0])])
    if "da" in d and ok.sum() >= 20:
        a, b = (d["da"] - d["plane"])[ok], (d["db"] - d["plane"])[ok]
        lim = np.percentile(np.abs(np.r_[a, b]), 99) + 1
        a, b = np.clip(a, -lim, lim), np.clip(b, -lim, lim)
        a, b = a - a.mean(), b - b.mean()
        out["split_r"] = round(float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum() + 1e-20)), 3)
    nz = d.get("noise_a")
    tau = float(d.get("tau_a", np.nan))
    if nz is not None and np.isfinite(nz[ok]).any() and np.isfinite(tau):
        good = ok & np.isfinite(nz)
        out.update(noise_median_a=round(float(np.median(nz[good])), 1), tau_a=round(tau, 1),
                   sharp_share=round(float((nz[good] < tau).mean()), 3) if tau > 0 else 0.0)
    mov = d["movie"]
    med, err = [], []
    for m in np.unique(mov):
        k = (mov == m) & ok
        if k.sum() >= 8:
            med.append(float(np.median(d["delta"][k])))
            res = d["delta"][k] - d["plane"][k]                      # about the plane: the scatter, not the tilt
            sd = 1.4826 * np.median(np.abs(res - np.median(res)))
            err.append(1.2533 * sd / np.sqrt(k.sum()))               # standard error of a median
    if med:
        out.update(micrographs=len(med), mic_change_a=round(float(np.sqrt(np.mean(np.square(med)))), 1),
                   mic_error_a=round(float(np.median(err)), 1))
    if "scores" in d:
        s0 = _interp_rows(d["scores"], d["offsets"], np.zeros(len(ok)))
        s1 = _interp_rows(d["scores"], d["offsets"], d["use"])
        sr = _interp_rows(d["scores"], d["offsets"], d["delta"])
        out.update(gain_applied=round(float(np.mean(s1 - s0)), 5), gain_raw=round(float(np.mean(sr - s0)), 5),
                   improved_share=round(float(np.mean(s1 > s0)), 3))
    out["verdict"] = verdict(out)
    return out
```

</details>

[celeris/ctflandscape.py lines 66-102 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/ctflandscape.py#L66-L102)

The composition of corrections down a chain of CtfRefine jobs, and the image correction itself:

<details><summary><code>celeris.optics.compose</code> · celeris/optics.py:1481 · 35 lines</summary>

```python
def compose(fits: list, groups: list) -> tuple[OpticsFit, np.ndarray]:
    """One correction equal to correct_images with fits[0], then fits[1], ... (a CtfRefine of particles that an earlier
    CtfRefine had corrected, or of Polish sums made from them): (fit, per-particle group index into its odd list).
    groups[i] (N,): each particle's group index into fits[i].odd. Images corrected by fit_1 then fit_2 are
    X2(k) = X0(M1^-1 M2^-1 k) exp(-i phi1(M1^-1 M2^-1 k) - i phi2(M2^-1 k)), i.e. one correction with M = M2 M1 and
    odd phase phi(k) = phi1(k) + phi2(M1 k). phi2(M1 k) is again a sum of the applied odd terms (homogeneous odd
    polynomials stay homogeneous of the same order under a linear map, and the basis of each order spans them), so the
    composition is exact: fitted by least squares on a polar grid, at the last fit's s_max, at the highest odd order
    of the fits. Even phases are not corrected in the images: the last fit's. The defocus of the corrected images goes
    back to the detector's frame with transform_defocus(..., inv(fit.mag))."""
    fits = list(fits)
    if len(fits) == 1:
        return fits[0], np.asarray(groups[0], np.int64)
    s_max = float(fits[-1].s_max)
    sx, sy = _polar(s_max, 12, 36)                                                # 1/A
    n_c = max(max((len(_odd_np(o)) for o in f.odd), default=6) for f in fits)
    B0 = basis_np(sx, sy, s_max, odd_order(n_c), True)
    combos, gidx = np.unique(np.stack([np.asarray(g, np.int64) for g in groups], 1), axis=0, return_inverse=True)
    odd = []
    for cmb in combos:
        ph = np.zeros(len(sx))
        M = np.eye(2)                                                # M_{i-1} ... M_1
        for f, g in zip(fits, cmb):
            c = _odd_np(f.odd[int(g)])                 # (the older 4-term layout: _odd6)
            c = c * ~family_mask(len(c), True, ("shift",))            # (the shift terms are not applied)
            q = M @ np.stack([sx, sy])                               # phi_i at M_{<i} k, in fit i's own u
            ph += basis_np(q[0], q[1], float(f.s_max), odd_order(len(c)), True) @ c
            M = np.asarray(f.mag, np.float64) @ M
        odd.append(np.linalg.lstsq(B0, ph, rcond=None)[0].tolist())
    M = np.eye(2)
    for f in fits:
        M = np.asarray(f.mag, np.float64) @ M
    out = OpticsFit(mag=M.tolist(), odd=odd, even=list(fits[-1].even), s_max=s_max, groups=list(range(len(odd))),
                    n_particles=int(len(gidx)))
    return out, np.asarray(gidx, np.int64).reshape(-1)
```

</details>

[celeris/optics.py lines 1481-1515 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/optics.py#L1481-L1515)

<details><summary><code>celeris.optics.correct_images</code> · celeris/optics.py:1405 · 74 lines</summary>

```python
def correct_images(img: torch.Tensor, fit: OpticsFit, box_a: float, group=None, odd: bool = True, mag: bool = True,
                   order: int = 6) -> torch.Tensor:
    """Images (n, B, B) (centre at B/2) with the fitted odd phase taken out and resampled so that the projection is
    at k (not M k): Y(k) = X'(M^-1 k), X' = X exp(-i phi_odd). The resampled spectrum is the exact transform of the
    box at the moved frequencies, summed as a Taylor series in the image's moments about the grid frequency q0 nearest
    q = M^-1 k: X(q0 + d) = sum_n (-2 pi i / B)^n / n! sum_{a+b=n} C(n, a) d_x^a d_y^b FT[x^a y^b f](q0) (x, y from the
    box centre), |d| <= 0.5 px. While (M^-1 - I) k < 0.5 px everywhere (a 0.3 % magnification error) q0 = k and order 6
    is exact to ~1e-4 inside the particle; a larger magnification (a RELION star's, ImportParticles) uses order >= 8.
    Frequencies q beyond the box's band are 0."""
    n, B, _ = img.shape
    dev = img.device
    fy = torch.fft.fftfreq(B, d=1.0 / B, device=dev)
    fx = torch.arange(B // 2 + 1, device=dev, dtype=torch.float32)
    kx, ky = fx[None, :].expand(B, -1), fy[:, None].expand(-1, B // 2 + 1)
    X = torch.fft.rfft2(img.float(), norm="forward")
    if odd:
        s = torch.sqrt(kx * kx + ky * ky) / box_a
        u, th = s / fit.s_max, torch.atan2(ky, kx)
        G = len(fit.odd)
        g = torch.zeros(n, dtype=torch.long, device=dev) if group is None else torch.as_tensor(group, device=dev).long()
        ph = torch.stack([fit.odd_phase(u, th, q, applied=True) for q in range(G)])          # (G, B, bh)
        X = X * torch.exp(-1j * ph[g])
    Mi = np.linalg.inv(np.asarray(fit.mag, np.float64))
    if mag and np.abs(Mi - np.eye(2)).max() > 1e-7:
        Mt = torch.as_tensor(Mi, dtype=torch.float32, device=dev)
        qx, qy = Mt[0, 0] * kx + Mt[0, 1] * ky, Mt[1, 0] * kx + Mt[1, 1] * ky                 # M^-1 k, cycles / box
        # expanded about the nearest grid frequency q0 (d = q - q0, |d| <= 0.5 px per axis), not about k: the same as
        # expanding about k while (M^-1 - I) k < 0.5 px (CtfRefine's fits), and still exact for a larger magnification
        # (a RELION star's: 5 % at box 128 moves Nyquist by 3 px, where a series about k diverges)
        q0x, q0y = torch.round(qx), torch.round(qy)
        dx, dy = qx - q0x, qy - q0y
        moved = bool((q0x != kx).any() or (q0y != ky).any())
        if moved:
            order = max(order, 8)                     # |2 pi d x| up to ~2.2 at the box corners
        neg = q0x < 0                                 # the half spectrum: X(-q) = conj X(q) (real images and moments)
        gx = torch.where(neg, -q0x, q0x).long()
        gy = torch.where(neg, -q0y, q0y).long()
        inside = (gx <= B // 2) & (gy.abs() <= B // 2)
        flat = ((gy % B) * (B // 2 + 1) + gx.clamp(max=B // 2)).reshape(-1)
        # the spectra carry the box centre's phase (-1)^(kx + ky) of their own grid point: the output's is k's, not q0's
        sign = 1.0 - 2.0 * ((kx - q0x + ky - q0y).abs().round() % 2)

        def at(S):
            if not moved:
                return S
            v = S.reshape(n, -1)[:, flat].reshape(n, B, B // 2 + 1)
            return torch.where(neg, v.conj(), v) * (inside * sign)
        f = torch.fft.irfft2(X, s=(B, B), norm="forward")
        r = torch.arange(B, device=dev, dtype=torch.float32) - B // 2
        xs, ys = r[None, :] / B, r[:, None] / B                                              # box units
        Y = at(X).clone()
        # each term's weight coef dx^a dy^b (x inside x sign) made once on the (B, bh) grid, the gathered moment's
        # conjugate taken only where q0 crossed to x < 0 (a few pixels), one multiply-add per term: the same sum as
        # Y + coef dx^a dy^b at(mom), bit for bit, in fewer passes over the n images: box 360, order 8, RTX PRO 4000
        # 0.26 -> 0.21 ms per image (a 3D job's load of particles with on-the-fly magnification is mostly this)
        neg_i = torch.nonzero(neg.reshape(-1)).squeeze(1) if moved else None
        ws = (inside * sign).to(torch.complex64) if moved else None
        for o in range(1, order + 1):
            for a in range(o + 1):
                bb = o - a
                coef = (-TWO_PI * 1j) ** o / (math.factorial(a) * math.factorial(bb))
                mom = torch.fft.rfft2(f * (xs ** a * ys ** bb), norm="forward")
                # the moment image's spectrum carries the box centre's phase (the origin is pixel 0): x measured from
                # the centre in the image already, so the product below is about the centre
                w = coef * (dx ** a) * (dy ** bb)
                if moved:
                    v = mom.reshape(n, -1)[:, flat]
                    if len(neg_i):
                        v[:, neg_i] = v[:, neg_i].conj()
                    Y.addcmul_(v.reshape(n, B, B // 2 + 1), w * ws)
                else:
                    Y.addcmul_(mom, w.to(torch.complex64))
        X = Y
    return torch.fft.irfft2(X, s=(B, B), norm="forward")
```

</details>

[celeris/optics.py lines 1405-1478 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/optics.py#L1405-L1478)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `range_a` | 1500 | Defocus offsets searched, ± this many Å. Raise it if many particles hit the edge. |
| `step_a` | 25 | The coarse grid step (Å); a fine grid of step/10 and a parabola follow. |
| `res_lo_a` | 20 | The fit band starts at this resolution (Å). |
| `res_hi_a` | 0 | The fit band ends here (Å); 0 = the refinement's resolution (sphere-masked FSC 0.143). |
| `shrink` | on | Pull each offset toward its micrograph's plane by how well it is measured. Without it, offsets of INX-6 (EMPIAR-10291) scattered 174 Å about their planes and the refined map lost 0.04 Å (3.61 to 3.65 Å). |
| `plane` | off | Use the plane alone, for few or small particles per micrograph. |
| `fit_tilt` | on | Fit beam tilt (axial coma) per exposure group. |
| `fit_trefoil` | on | Fit trefoil per exposure group. |
| `fit_mag` | on | Fit the anisotropic magnification. |
| `fit_spherical` | off | Fit a spherical aberration error. Off because it was measured on one data set only: the three even families together refined beta-galactosidase (EMPIAR-10204) from 2.917 to 2.905 Å. |
| `fit_astig4` | off | Fit fourth-order astigmatism. |
| `fit_tetrafoil` | off | Fit tetrafoil. |
| `odd_zernike` | 3 | Highest radial order of the odd terms: 3 = coma and trefoil; 5 adds the fifth-order terms (RELION's maximum Zernike order). |
| `even_zernike` | 4 | Highest radial order of the even terms: 4, or 6 to add the $u^6$ terms. |
| `optics_apply` | heldout | heldout: apply the optics when they pass the held-out test; threshold: apply when the in-sample fit rises by `optics_min_gain_pct`. |
| `optics_min_z` | 3 | The least held-out gain, in standard errors. |
| `optics_heldout_test` | t | How that $z$ is read: t = Student's $t$ on (micrographs − 1) degrees of freedom; normal = against the normal distribution, which with few micrographs passes noise more often than its nominal rate. |
| `optics_min_gain_pct` | 0.1 | The in-sample gain (%) that `optics_apply` threshold requires. |
| `optics_images` | on_the_fly | on_the_fly: nothing written, jobs downstream correct the images as they load them; stacks: corrected images written (beta-galactosidase, 5,143 particles: the same map, 2.915 against 2.917 Å, and 2.08 GB written). |
| `exposure_groups` | 0 | 0 = exposure groups from the movies' beam and image shifts (EPU .xml, SerialEM .mdoc); N = N groups by k-means of the shifts. |
| `groups_from` | auto | Where the exposure groups come from: the particles' own optics groups, else their Import job's groups, else the beam shifts; or only one of particles / import / epu_name / beam_shift; one = a single group. |
| `given_tilt` | start | A beam tilt given with the particles: start = the odd fit starts from it; apply = applied as given; ignore. |
| `optics_particles` | 20000 | Particles used for the optics fits, drawn at random. |
| `reset_tilt`, `reset_trefoil`, `reset_spherical`, `reset_astig4`, `reset_tetrafoil`, `reset_mag` | off | Drop that family of earlier corrections (earlier CtfRefine jobs, an import's RELION optics) before fitting, here and downstream; images whose stacks carry it are corrected back first. |
| `ewald_check` | on | Reconstruct flat, +1 and −1 at the refinement's poses and store the Ewald sphere sign that passes the test (ewald_fsc.png). |
| `ewald` | off | The fits' image model: off = flat; +1 / −1 = the two signs of the Ewald sphere; auto = the refinement's sign, else a stored check's, else this job's own check before the fits. Off by default: on beta-galactosidase, fitting on the sphere gained 0.001 in map-model FSC over a flat fit reconstructed with the same sign. |
| `astigmatism` | off | off / micrograph / particle: refine the astigmatism, each level behind its held-out test, into `defocus_u` / `defocus_v` / `defocus_angle`. |
| `phase_shift` | off | off / micrograph / particle: refine a phase plate's phase shift (degrees). Keep it off without a phase plate: it then absorbs a mismatch of the amplitude contrast (beta-galactosidase, no plate, passed at $z$ 9.4 with −2.0° and no gain in the map). |
| `bfactor` | off | off / micrograph: a B-factor and a scale per micrograph relative to the median one, each behind its held-out test, into `ctf_bfactor` (Å²) and `ctf_scale`. Off by default: HCN1 gained (map-model FSC 0.5825 to 0.5863 after Refine3D), beta-galactosidase did not. |
| `image_window` | auto | The images the fits read: particle = in the particle mask; box = in the box-edge window the 3D jobs use; auto = box when a local term is on. The particle mask cuts the CTF-delocalised signal in proportion to the defocus, which a B-factor fit then mistakes for a real one. |
| `cls` | 0 | For a refinement with classes: the class (1-based) whose particles and half maps are used. The job then passes on only that class's particles it fitted; on symmetry copies a particle belongs to the class of its best-fitting copy and goes on once. Jobs made before this rule passed on every particle of their input. |
| `batch` | 256 | Particles per GPU batch (fewer if memory is short). |
| `gpus` | auto | The GPUs to use. |
| `scratch` | auto | Copy the particle stacks to the scratch disk first. |

**Presets.** *Default* (defocus and optics); *Defocus only (fast)* (no optics fits); *Report even aberrations*
(the three even families on); *Fit every measured term* (every optics family, `astigmatism` micrograph and `ewald`
auto, each applied only when it passes its held-out test; not the per-particle astigmatism, refused on both measured
data sets, nor `bfactor`, which one data set gained from and the other lost; phase shift off); *Wide defocus search* (±6000 Å
in steps of 50 Å, with the band from 25 Å, for micrographs whose CTF fits are far off; run the default range after the next
refinement). A preset that also sets `astigmatism` particle and `bfactor`
micrograph (*Fit everything*) is not offered; on simulated particles with a planted per-micrograph astigmatism and B-factor that preset applied both
(astigmatism rms error 158 to 35 Å), and on particles with nothing planted it applied nothing.

## Reading the results

- `ctfrefine.png`: the offsets against the micrograph planes and per micrograph. `delta_median_a` is the median
  defocus correction (a large one says the micrograph fits are biased); `per_particle_scatter_about_plane_a` is the
  ice's roughness plus noise; with `shrink`, `tau_a` is the real spread against the median particle's
  `noise_median_a`.
- `at_search_edge`: the share of particles whose best offset was at ±`range_a`. More than a few per cent means bad
  poses for those particles or a range too small.
- `cc_improved_share` / `cc_gain_mean`: the share of particles that fit better at their own searched defocus than at the old one, and by how much. Both come from the raw search on the same images, so the share is close to 1 by construction. They do not test the offsets applied after shrinking or the plane fit; a refinement after the job does.
- `aberrations.png` and `optics.json`: beam tilt per group (mrad), trefoil, $C_s$ error, magnification anisotropy (%)
  and its axis, and whether they were applied (`apply_why`, `optics_heldout_z`). Fitted but not applied means not
  shown to be real.
- `ctf_local.png` and the summary's `ctf_local`: per micrograph the applied astigmatism change, phase shift, B-factor
  and scale, with the $z$ of every held-out test (`astigmatism_heldout_z`, `phase_shift_heldout_z`,
  `bfactor_heldout_z`, `scale_heldout_z`).
- `ewald_fsc.png` and the summary's `ewald`: the three arms' FSC, the best sign, its gain over flat with its error,
  and `use_sign`, the sign that `ewald` auto takes downstream (0: none measured).
- `defocus_landscapes.png` and the summary's `landscape` / `defocus_verdict`: the split-band $r$, the micrographs'
  change against its error and the score gain, with one sentence on what they say.

The real test is the next refinement on this job's particles. Compare by the interpolated FSC, the mean FSC over a
band near the resolution, or a map-model FSC; a 0.143 number read by the shell rule moves in steps ([[Resolution: the Fourier shell correlation|fsc]]).

## Pitfalls

- **Poor poses give poor defocus.** CtfRefine trusts the refinement's poses and map. Run it after a refinement that is
  close to its final resolution, and refine again afterwards.
- **Many particles at the search edge.** The micrograph CTF fits are far off (thick or tilted ice, filaments). Use the
  *Wide defocus search* preset, then a default run after the next refinement.
- **A phase shift without a phase plate.** It passes its test by absorbing other errors and helps nothing; leave
  `phase_shift` off.
- **A flipped hand.** The Ewald sign belongs to the map's hand; after the hand of the map is flipped, check the sign
  again.
- **A second round.** It usually finds little (in-sample gains under 0.1 % on the three data sets above); one round
  after each large improvement of the map is enough.

## References

1. Zivanov J, Nakane T, Forsberg BO, Kimanius D, Hagen WJ, Lindahl E, Scheres SH (2018) New tools for automated high-resolution cryo-EM structure determination in RELION-3. *eLife* 7:e42166. [doi:10.7554/eLife.42166](https://doi.org/10.7554/eLife.42166)
2. Zivanov J, Nakane T, Scheres SHW (2020) Estimation of high-order aberrations and anisotropic magnification from cryo-EM data sets in RELION-3.1. *IUCrJ* 7:253-267. [doi:10.1107/S2052252520000081](https://doi.org/10.1107/S2052252520000081)
3. Huber PJ (1964) Robust Estimation of a Location Parameter. *The Annals of Mathematical Statistics* 35:73-101. [doi:10.1214/aoms/1177703732](https://doi.org/10.1214/aoms/1177703732)
