# Maximum likelihood and expectation-maximisation

## In plain words

The pictures are so noisy that the program is rarely sure about a single one. Was this particle seen from the front or
from the side? Was it turned by 30° or by 35°? Forcing a yes or no for every picture would build many wrong answers
into the result.

Instead, the program keeps track of how sure it is. A picture that fits two answers about equally well counts partly
for each, and a picture that clearly fits one counts for that one. From all these weighted answers it makes a better
average, and with the better average it asks again. Doubt is largest at the beginning and shrinks from round to round.
This way of working is called **maximum likelihood**, and it is behind both 2D classification and 3D refinement in
Celeris.

## The problem

A single particle image is too noisy to say with certainty which class it belongs to, at which angle and where in its
box. Deciding anyway, and then averaging the images by those decisions, builds the errors into the classes or the map.
Maximum-likelihood methods do not decide too early: they compute, for every hypothesis, how probable the image would
be if that hypothesis were true, and build the classes or the map from all hypotheses weighted by those probabilities.
Iterating that is **expectation-maximisation** (EM). This page derives the likelihood from the noise model, shows what
the 2D classifier and the 3D refinements compute from it, explains marginalisation against hard assignment, and
describes the per-particle posterior numbers the jobs report.

## The idea in simple terms

Suppose an image could have come from one of two orientations of a reference. Neither fits perfectly, because of the
noise; but one leaves a smaller residual than the other. The likelihood turns "smaller residual" into odds: each unit
of the score (a nat) the better hypothesis wins multiplies its odds by $e \approx 2.7$. When the scores differ by a
lot, the image goes almost entirely to one hypothesis; when they differ little, it is shared. EM then rebuilds the
reference from the images placed by those odds, and asks the question again with the better reference.

The picture leaves out how the noise differs between frequencies; the model below weights every frequency by its own
noise.

## The noise model

In Fourier space ([[Fourier transforms, sampling and filters|fourier]]) an image is its model plus noise:

$$X_i(k) = c_i(k)\, e^{-2\pi i\, k \cdot t / L}\, P_{\theta}(k) + N_i(k)$$

where $\theta$ is the hidden pose (a class $j$ and an in-plane angle $\psi$ in 2D; an orientation $A$ in 3D, with $P$
the projection of [[Projections and the central slice|projection]]), $t$ the shift in a box of $L$ Å and $c_i$ the particle's CTF ([[The contrast transfer function|ctf]]). The noise is
taken as complex Gaussian, independent between Fourier pixels, with a variance $\sigma^2(k)$ that depends on the
frequency (the ice, the detector and the structural noise of neighbouring particles make it far from white). The
probability of the image given the hypothesis is then a product over frequencies, and its logarithm is

$$\log p(X_i \mid \theta, t) = -\sum_k \frac{|X_i(k) - c_i(k)\, e^{-2\pi i k \cdot t / L} P_\theta(k)|^2}{\sigma^2(k)} + \mathrm{const}$$

Expanding the square:

$$\log p = \sum_k \frac{2\,\mathrm{Re}\left(\overline{X_i}\, c_i\, e^{-2\pi i k \cdot t / L} P_\theta\right) - c_i^2 |P_\theta|^2}{\sigma^2} - \sum_k \frac{|X_i|^2}{\sigma^2} + \mathrm{const}$$

The last sum does not depend on the hypothesis, so comparing hypotheses needs two terms: a **cross-correlation** $CC$
of the image with the CTF-modulated, shifted reference, weighted by $1/\sigma^2$, and the reference's own CTF-weighted
**power** $d$. The 2D classifier computes exactly $2\,CC - d$. The sums run over the stored half spectrum, with the
$k_x = 0$ and Nyquist columns at half weight (they stand for their Friedel mates), and only over the current alignment
band.

Where the noise variance comes from:

- **2D**: at the start, the mean power spectrum of up to 20,000 particles; then, every iteration, the expected residual
  power $E|X - cP|^2$ under the posterior. By default one value per Fourier pixel in the particle frame, which
  down-weights fixed detector or extraction artefacts; one value per shell is the alternative.
- **3D**: the residual spectrum at the best poses of the last iteration. The first search uses a white noise model
  unless Refine3D's `noise_start` is on, which measures the noise from each image's background outside the particle.

## Hidden variables and the posterior

The pose is unknown, so the probability of an image under the current model is a sum over all hypotheses
$\phi = (j, \psi, t)$, each with a prior $\pi_\phi$ (the class populations; uniform over angles and shifts):

$$p(X_i) = \sum_\phi \pi_\phi\, p(X_i \mid \phi)$$

and Bayes' rule gives each hypothesis its **posterior** probability, the share of the image it explains:

$$\gamma_{i\phi} = \frac{\pi_\phi\, p(X_i \mid \phi)}{\sum_{\phi^{\prime}} \pi_{\phi^{\prime}}\, p(X_i \mid \phi^{\prime})}$$

It is computed in log space (a log-sum-exp), since the log-likelihoods of one image differ by hundreds between
hypotheses.

**A worked example.** Take one Fourier coefficient, $X = 3$, unit noise variance and unit CTF, and two hypotheses that
predict $P_A = 2$ and $P_B = 1$. Then $2\,CC - d$ is $2 \cdot 3 \cdot 2 - 4 = 8$ for $A$ and $2 \cdot 3 \cdot 1 - 1 = 5$
for $B$. With equal priors, $\gamma_A = e^8 / (e^8 + e^5) = 1 / (1 + e^{-3}) = 0.95$: three nats are odds of 20 to 1.
A real image sums such terms over thousands of coefficients, which is why its posterior is often very sharp. The
noise variance sets the scale: a variance that is too small makes every posterior too sharp, one that is too large too
broad.

## Expectation-maximisation

EM alternates two steps until the classes stop changing.

1. **E-step**: for every particle, the posterior $\gamma_{i\phi}$ of every hypothesis, given the current classes.
2. **M-step**: new classes that maximise the expected log-likelihood under those posteriors. For the noise model above
   that is a weighted least-squares problem per class and frequency, with the solution

$$A_j(k) = \frac{\sum_i \sum_{\psi, t} \gamma_{i, j\psi t}\, R_\psi^{-1} T_t^{-1} (c_i X_i)}{\sum_i \sum_{\psi, t} \gamma_{i, j \psi t}\, R_\psi^{-1} c_i^2 + \sigma^2 / \tau_j^2}$$

   every image multiplied by its own CTF (which may be astigmatic) and then rotated and shifted back into the class
   frame by each hypothesis, weighted by its posterior, and divided by the summed CTF² (rotated the same way). This is
   the exact solution when the noise variance depends only on the frequency's magnitude; with the per-pixel noise of
   the particle frame that the 2D classifier uses by default, the same form is an approximation. The last term is the Wiener regulariser of
   [[The contrast transfer function|ctf]]: $\tau_j^2$ is the class's signal power per shell (the regularised likelihood of Scheres 2012). The noise
   variance and the class populations are updated from the same posteriors.

An iteration of exact (batch) EM, with soft posteriors over all hypotheses and all particles, cannot lower the
likelihood (Dempster et al. 1977), or the regularised likelihood with the prior term. Celeris's classifier departs from
exact EM in ways that lose this guarantee: online EM on random subsets of particles in the early iterations (Cappé and
Moulines 2009), hard pose assignment on large data sets, and a resolution limit that rises over the run. Its
likelihood is therefore not monotone from iteration to iteration, although it settles in practice. Either way EM climbs
to a local optimum, which is why Celeris starts each class from the CTF-corrected, unaligned average of a random subset
of particles, reseeds empty or tiny classes early on, and lets you run several seeds and compare them.

Figure 1 shows EM at work on simulated images of one view at a pixel signal-to-noise ratio of 0.01: from a start that
is only a blob, the class takes shape within three iterations, and one image's posterior over the in-plane angle is
concentrated near its true angle (77 % of it within 10°). The same view with four times the noise power, scored with
that noise variance, has a broad posterior: 7 % of it within 10° of the true angle, and 90 % spread over 41 of the 72
angles. The image is then shared over many angles rather than forced onto one.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/ml2d-posterior.png"><img src="figures/ml2d-posterior.light.png" alt="Figure 1" width="100%"></picture>

*Figure 1.* Expectation-maximisation over the in-plane angle on 1,000 simulated images of one view (box 64 at 1 Å per pixel, pixel signal-to-noise ratio 0.01, 72 angles 5° apart, no shifts or CTF, known noise variance). Top: the view and three images. Middle: the class at the start and after iterations 1, 3 and 12. Bottom: the posterior over the angle of image 1, and of the same view with four times the noise power (scored with four times the variance), against the final class, in the frame of the noise-free view.


## What the 2D classifier computes

Class2D ([[Class2D: maximum-likelihood 2D classification|class2d]]; after Sigworth 1998 and Scheres et al. 2005) searches every class, every in-plane angle and a
window of shifts around each particle's previous offset. The rotations are applied to the references (2× upsampled in
Fourier space, then rotated), the shifts as phase ramps, separable in $x$ and $y$, so the whole E-step for a batch is two
batched complex matrix products; the M-step is the same products transposed. A few of its choices:

- **Alignment and reconstruction resolutions are separate.** The alignment limit rises from 30 Å towards `max_res_a`,
  but never past what the classes' signal currently supports; the reconstruction goes a little further. Aligning to
  noise at frequencies without signal is how classes go wrong.
- **The signal power $\tau^2$** comes from the agreement of the odd- and even-numbered particles of each class:
  $\mathrm{SSNR} = 2\,\mathrm{FRC} / (1 - \mathrm{FRC})$, not from the class's own power, which includes the noise the
  particles were aligned to. It is not allowed to rise again once it has fallen with frequency.
- **Online EM**: the early iterations use a fresh random subset of 500 particles per class; the last few are full
  passes over every particle.

## Marginalising or taking the best pose

Summing over every hypothesis is exact **marginalisation**. It matters most when the data cannot pin the pose: small or
featureless particles, early iterations. But most of the posterior mass of a good particle sits on a few hypotheses,
and with hundreds of thousands of particles the sums cost more than they gain. The 2D classifier therefore switches
automatically:

- **Soft poses** (under 20,000 particles): the full posterior over class × angle × shift.
- **Hard poses** (Class2D's `hard_pose`, automatic at 20,000 or more particles): each class takes only its best pose for
  the particle, and the particle is still shared softly among the classes by those best scores (the maximum over
  poses). The search is then coarse first (twice the angular step), then fine around the best poses of each particle's
  best two classes.
- **Class prior** (automatic): the class populations are the prior $\pi_j$ under 100,000 particles; from 100,000 on the
  prior is uniform.

The 3D refinements work with hard poses: each particle has one orientation and shift per iteration, refined by a local
search ([[Refine3D: gold-standard 3D refinement|refine3d]]). Refine3D's `marginalize` $n$ inserts each particle at its best $n$ local poses instead, weighted
by their posteriors; 4 poses moved the corrected FSC crossing of beta-galactosidase (EMPIAR-10204) from 3.030 to 3.020 Å
at box 240 and from 2.987 to 2.963 Å at box 320, and left INX-6 (EMPIAR-10291) unchanged, at 1.4 times the time.
`soft_mass` $q$ keeps, for each particle, the fewest local poses that hold the share $q$ of its local posterior;
`soft_final` $N$ keeps hard poses until the refinement has converged and then runs $N$ more iterations with that soft
support, so the final map is the soft one while the search that led to it is unchanged. These forms integrate over the
hypotheses the local search evaluates, the grid around each particle's current pose, not over the posterior of all
orientations and shifts: mass outside the grid is not represented. 3D classification ([[Class3D and HeteroRefine: sorting particles into 3D classes|class3d]]) shares each
particle softly among the models.

## The 3D score is half the log-likelihood

In 3D, the pose scores are

$$\mathrm{score} = \sum_k \frac{\mathrm{Re}\left(\overline{X}\, c\, e^{-2\pi i k \cdot t / L} P\right) - \frac{1}{2} c^2 |P|^2}{\sigma^2(k)}$$

which is exactly half of $2\,CC - d$. Choosing the best pose is unaffected, but the posteriors made from it (the
marginalisation weights and the soft multi-model assignments) are tempered: they are the posteriors at temperature 2
against the full likelihood, broader than the true ones, so a marginalised map weights more poses than it would at the
full likelihood. The marginalisation and the rescue thresholds of the refinements were tuned at this scale. Refine3D's
experimental `pose_temperature` $T$ multiplies the score by $2/T$ before the weights are formed, so $T = 1$ gives the
posterior of the full likelihood and 0 keeps the default $T = 2$. Compare 3D posterior numbers with those of programs
that use the full likelihood knowing this.

## In the code

The 2D scores: `ll = ll * 2 - d[...]` is $2\,CC - d$; the class log-prior is added, and with `particle_scale` the
contrast of each particle is fitted per hypothesis, $\max_a (2 a\, CC - a^2 d) = CC^2 / d$.

<details><summary><code>celeris.engine.Classifier2D._coarse_scores</code> · celeris/engine.py:2768 · 34 lines</summary>

```python
    def _coarse_scores(self, c, refs, z, d, lp=None):
        """Exhaustive hard-pose scores, reduced one class chunk at a time.

        Local refinement needs only a score and best pose per (class, particle).
        Keeping the full (Ty, K*R, n, Tx) likelihood and its class-major copy
        alive during refinement wastes memory and bandwidth. Each chunk contains
        complete classes so pose indices and first-maximum tie handling stay the same.
        """
        K, R, T1, b_al = self.p.n_classes, c["R"], c["T1"], c["b_al"]
        n = d.shape[0]
        kc = max(1, c["mc"] // R)
        scores = d.new_empty((K, n))
        poses = torch.empty((K, n), dtype=torch.long, device=d.device)
        for k0 in range(0, K, kc):
            k1 = min(K, k0 + kc)
            m0, m1 = k0 * R, k1 * R
            a = torch.matmul(refs[:, m0:m1], z)
            ll = torch.matmul(c["EyT"], a.view(b_al, -1)).real.reshape(T1, m1 - m0, n, T1)
            del a
            if self.p.particle_scale:
                ll = ll.clamp_min(0).square().div_(d[:, m0:m1].T.clamp_min(1e-30)[None, :, :, None])
            else:
                ll = ll * 2 - d[:, m0:m1].T[None, :, :, None]
            ll.add_(c["logprior"][None, m0:m1, None, None])
            if lp is not None:
                ll.view(T1, k1 - k0, R, n, T1).add_(lp.T[None, None, :, :, None])
            if c["temp"] != 1.0:
                ll.div_(c["temp"])
            llv = ll.view(T1, k1 - k0, R, n, T1).permute(1, 3, 2, 0, 4).reshape(k1 - k0, n, -1)
            mx, arg = llv.max(-1)
            scores[k0:k1] = torch.logsumexp(llv, -1) if c["by_evidence"] else mx
            poses[k0:k1] = arg
            del ll, llv
        return scores, poses
```

</details>

[celeris/engine.py lines 2768-2801 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/engine.py#L2768-L2801)

The full batch function shows both modes and the M-step accumulation: `q` is $\overline{X} c\, w$ (with
$w = 1/\sigma^2$ times the half-plane weights), `z` its products with every shift, `ll` the scores, `wts` the
posteriors, `numer` and `dm2` the M-step sums (the CTF² accumulated on a 2× oversampled grid so that it can be rotated
back accurately), and `sumx2` the data for the noise update.

<details><summary><code>celeris.engine.Classifier2D._batch</code> · celeris/engine.py:2803 · 136 lines</summary>

```python
    def _batch(self, dev, c, idx, acc):
        p, K = self.p, self.p.n_classes
        b, b_al, R, M, T1, mc = c["b"], c["b_al"], c["R"], c["M"], c["T1"], c["mc"]
        bh, bh_a = b // 2 + 1, b_al // 2 + 1
        hset = int(self._half(np.asarray([int(idx[0])]))[0]) if c["refs"].shape[0] == 2 else 0   # half-pure batches
        refs, r2w = c["refs"][hset], c["r2w"][hset]
        w8, tg, Ex, EyT, E2 = c["w8"], c["tg"], c["Ex"], c["EyT"], c["E2"]
        fy, fx = freqs(b, dev)
        fy_a, fx_a = freqs(b_al, dev)
        fy2, fx2 = freqs(2 * b, dev)
        ph = TWO_PI / self.box_a
        n = len(idx)
        x = self._fetch(idx, dev, b)                       # reconstruction box
        x_a = ft_resize(x, b_al)                           # alignment box
        ctfp = _take(self.ctf_p, idx).to(dev)
        ctf = self._ctf(ctfp, fy, fx, self.box_a)
        # the alignment box's CTF cropped from the reconstruction box's (bit-identical on the GPU; not for an odd box,
        # whose middle row ft_resize leaves empty)
        ctf_a = ft_resize(ctf, b_al) if b_al % 2 == 0 and b_al <= b else self._ctf(ctfp, fy_a, fx_a, self.box_a)
        t0 = _take(self.offsets, idx).to(dev)  # (n, 2) (x, y)
        new = ~_take(self.seen, idx)
        if "blob" in c and new.any():
            t0[new.to(dev)] = self._precenter(x_a[new.to(dev)], ctf_a[new.to(dev)], c["blob"], b_al)

        def ramp(fy_, fx_):
            return torch.exp(-1j * ph * (fy_[None, :, None] * t0[:, 1, None, None]
                                         + fx_[None, None, :] * t0[:, 0, None, None]))
        ramp0, ramp0_a = ramp(fy, fx), ramp(fy_a, fx_a)
        q = torch.conj(x_a) * ctf_a * w8 * ramp0_a                                   # (n, b_al, bh_a)
        # ---- E-step: CC[ty, m, n, tx] = Re sum_f q R_m Ex Ey  (two fp32 complex GEMMs)
        z = (q[..., None] * Ex[None, None]).permute(1, 2, 0, 3).reshape(b_al, bh_a, n * T1)
        d = ((ctf_a * ctf_a) * w8).reshape(n, -1) @ r2w.T                       # (n, M)
        lp = self._psi_logprior(idx, c["psi"], dev)                              # (n, R) or None
        if c.get("refine"):
            mx, arg = self._coarse_scores(c, refs, z, d, lp)
        else:
            ll = torch.empty((T1, M, n, T1), device=dev)
            for m0 in range(0, M, mc):
                m1 = min(M, m0 + mc)
                a = torch.matmul(refs[:, m0:m1], z)                                  # (b_al, mc, n*T1)
                ll[:, m0:m1] = torch.matmul(EyT, a.view(b_al, -1)).real.view(T1, m1 - m0, n, T1)
                del a
            if p.particle_scale:
                # max_a 2a CC - a^2 d = CC^2/d at a = CC/d (varying particle contrast).
                ll.clamp_(min=0).pow_(2).div_(d.T.clamp_min(1e-30)[None, :, :, None]).add_(c["logprior"][None, :, None, None])
            else:
                ll.mul_(2).sub_(d.T[None, :, :, None]).add_(c["logprior"][None, :, None, None])
            if lp is not None:
                ll.view(T1, K, R, n, T1).add_(lp.T[None, None, :, :, None])
            if c.get("lock_class"):  # polishing: refine poses inside each particle's converged class only
                cur = _take(self.cls, idx).to(dev)
                same = (torch.arange(M, device=dev)[:, None] // R) == cur[None, :]   # (M, n)
                ll.masked_fill_(~same[None, :, :, None], float("-inf"))
            if c["temp"] != 1.0:
                ll.div_(c["temp"])
        if p.hard_pose:
            # maximum over poses: soft over classes, each class takes its best pose only
            if not c.get("refine"):
                llv = ll.view(T1, K, R, n, T1).permute(1, 3, 2, 0, 4).reshape(K, n, R * T1 * T1)
                mx, arg = llv.max(-1)                                                  # (K, n)
                if c["by_evidence"]:  # class evidence summed over poses; each keeps its best pose
                    mx = torch.logsumexp(llv, -1)
            lse = torch.logsumexp(mx, dim=0)                                           # (n,)
            badn = ~torch.isfinite(lse)
            if badn.any():  # one non-finite particle would make every class NaN: park it in class 0, weight 0
                self._report_bad(idx, badn, x)
                acc["nbad"] += badn.sum()
                mx[:, badn] = float("-inf")
                mx[0, badn] = 0.0
                lse = torch.where(badn, torch.zeros_like(lse), lse)
                if c.get("refine"):
                    x = torch.nan_to_num(x, nan=0.0, posinf=0.0, neginf=0.0)
            if c.get("refine"):
                del z, q, d, ramp0, ramp0_a
                return self._batch_refine(dev, c, idx, acc, x, x_a, ctf, ctf_a, ctfp, t0, mx, arg, badn, hset)
            cpost = torch.exp(mx - lse[None])                                          # class posterior (K, n)
            cpost[:, badn] = 0.0
            r_, rest = arg // (T1 * T1), arg % (T1 * T1)
            ty_, tx_ = rest // T1, rest % T1
            kk = torch.arange(K, device=dev)[:, None].expand(K, n)
            nn = torch.arange(n, device=dev)[None, :].expand(K, n)
            ll.zero_()
            ll[ty_, kk * R + r_, nn, tx_] = cpost
            wts = ll
            sw, kord = torch.sort(cpost.T, dim=1, descending=True)                     # (n, K)
            kb = kord[:, 0]
            ar = torch.arange(n, device=dev)
            best = ((kb * R + r_[kb, ar]) * T1 + ty_[kb, ar]) * T1 + tx_[kb, ar]
        else:
            lse = torch.logsumexp(ll, dim=(0, 1, 3))                                  # (n,)
            badn = ~torch.isfinite(lse)
            if badn.any():                                                            # drop broken particles
                self._report_bad(idx, badn, x)
                acc["nbad"] += badn.sum()
                ll[:, :, badn, :] = float("-inf")
                ll[0, 0, badn, 0] = 0.0
                lse = torch.where(badn, torch.zeros_like(lse), lse)
            flat = ll.permute(2, 1, 0, 3).reshape(n, -1)                              # (n, M*Ty*Tx)
            top, best = torch.topk(flat, min(256, flat.shape[1]), dim=1)
            del flat
            wts = ll.sub_(lse[None, None, :, None]).exp_()                            # posterior, in place
            best = best[:, 0]
            sw = torch.exp(top - lse[:, None])

        if badn.any():  # a broken image must not reach the class sums
            x = torch.nan_to_num(x, nan=0.0, posinf=0.0, neginf=0.0)
            wts[:, :, badn, :] = 0.0    # (soft pose parked it at weight 1 in class 0: dm2, pop, cpost; hard: 0 already)
            sw[badn] = 0.0
        # ---- per-particle bookkeeping (best hypothesis), written back to host state
        bm_, bt = best // (T1 * T1), best % (T1 * T1)
        x2 = x_a.abs() ** 2

        # ---- M-step accumulation (exact marginalisation, transposed GEMMs).
        # Averaging only, so fp16 tensor cores with fp32 accumulation (rel. error ~5e-4 << noise).
        y = ctf * x * torch.conj(ramp0) * self.store_scale                                  # aligned to t0, O(1) scale
        wnm = wts.sum((0, 3))                                                         # (M, n)
        cp = wnm.view(K, R, n).sum(1)                                                 # class posterior (K, n)
        self._store(idx, bm_ // R, c["psi"][bm_ % R],
                    (t0 + torch.stack([tg[bt % T1], tg[bt // T1]], 1)).clamp_(-p.max_offset_a, p.max_offset_a),
                    sw[:, 0], (torch.cumsum(sw, 1) < 0.999).sum(1) + 1, lse - (x2 * w8).reshape(n, -1).sum(1), cp)
        acc["enc"] += (1.0 / (cp * cp).sum(0).clamp_min(1e-12)).sum()                 # effective no. of classes
        c2all = self._ctf(ctfp, fy2, fx2, 2 * self.box_a) ** 2              # (n, 2b, b+1), 2x oversampled
        # batches hold one odd/even half-set only (FRC regulariser); _run_pass keeps the halves apart
        g = (y.permute(1, 0, 2)[:, :, None, :] * torch.conj(c["Exr"]).T[None, None]).reshape(b, n * T1, bh)
        g1 = torch.cat([g.real, g.imag], -1).to(self._mdt)                            # (b, nT, 2bh)
        g2 = torch.cat([-g.imag, g.real], -1).to(self._mdt)
        del g
        numer = acc["numer"]
        for m0 in range(0, M, mc):
            m1 = min(M, m0 + mc)
            h = (E2 @ wts[:, m0:m1].reshape(T1, -1).to(self._mdt)).view(2, b, m1 - m0, n * T1)  # sum over ty
            numer[:, m0:m1] += (torch.bmm(h[0], g1) + torch.bmm(h[1], g2)).float() / self.store_scale
            del h
        acc["dm2"] += (wnm.to(self._mdt) @ c2all.reshape(n, -1).to(self._mdt)).float()
        acc["sumx2"] += x2.sum(0)
        acc["pop"] += wnm.view(K, R, n).sum((1, 2))
```

</details>

[celeris/engine.py lines 2803-2938 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/engine.py#L2803-L2938)

The scoring the 3D searches share: the image times its CTF and shift ramp, weighted by the inverse noise and the
half-plane weight (`X`), against the projections `P`; `pw` is the half power term, and every shift is scored in one
batched product.

<details><summary><code>celeris.abinitio.score_poses</code> · celeris/abinitio.py:3705 · 71 lines</summary>

```python
def score_poses(clf, idx: torch.Tensor, A: torch.Tensor, t: torch.Tensor, refs, half: torch.Tensor, res_a: float,
                sigma2: torch.Tensor | None = None, box: int | None = None, shifts: torch.Tensor | None = None,
                dev=None, particle_scales=None, ori_prior=None, t_blocks: int = 0):
    """Log-likelihood of given candidate orientations per particle (same objective as global_search), each with the
    best of a grid of shift offsets. A: (n, J, 3, 3); t: (n, 2) shifts (A), or (n, J, 2) one per candidate; shifts: (S, 2)
    offsets (A) added to t (None: t only). Returns ll (n, J) and the best shift (n, J, 2) (A). dev: as global_search.
    particle_scales: fixed positive contrast per row (None: unit scale), as in global_search.
    t_blocks: with t (n, J, 2), the candidates come in this many consecutive blocks of one shift each (the rescue's
    polish: each hypothesis' shift x its local rotations) - lets the fused kernel score them (0: unknown).
    A 3 x 3 offset grid (with t (n, 2), or t in t_blocks blocks) is scored by splat.score as the local search is - each
    slice scored where it is sampled, never stored (SCORE_POSES_FUSED); the same scores up to float32 summation order."""
    dev = dev or clf.dev
    box_a, b = clf.box_a, box or clf.bmax
    n, J = A.shape[:2]
    d3 = _shift_grid3(shifts) if (SCORE_POSES_FUSED and shifts is not None) else None
    if d3 is not None and (t.dim() == 2 or (t_blocks > 0 and J % t_blocks == 0)) and refs[0].ft is not None \
            and refs[0].ft.dtype == torch.float32 and splat.enabled(refs[0].ft, score=True):
        try:
            return _score_poses_fused(clf, idx, A, t, refs, half, res_a, sigma2, b, shifts, d3, dev, particle_scales,
                                      ori_prior, t_blocks if t.dim() == 3 else 1)
        except gpu.OutOfMemoryError:
            raise
        except Exception as e:                           # noqa: BLE001 - the torch path from now on
            splat.disable(e)
            print(f"[3d] fused scoring kernel unavailable ({e}): torch path", flush=True)
    scales = _search_particle_scales(particle_scales, n, dev)
    fy, fx = freqs(b, dev)
    kr = torch.sqrt(fy[:, None] ** 2 + fx[None, :] ** 2)
    band = (kr >= 1) & (kr <= box_a / res_a)
    ph = TWO_PI / box_a
    isig = torch.ones(int(band.sum()), device=dev) if sigma2 is None else 1.0 / sigma2[torch.round(kr[band]).long()]
    isig = isig * half_plane_weight(fx, band)
    sh = torch.zeros(1, 2, device=dev) if shifts is None else shifts.to(dev).float()
    Es = torch.exp(-1j * ph * (sh[:, 0, None] * fx[None, :].expand_as(kr)[band][None]
                               + sh[:, 1, None] * fy[:, None].expand_as(kr)[band][None]))        # (S, F)
    fxb, fyb = fx[None, :].expand_as(kr)[band], fy[:, None].expand_as(kr)[band]
    Fb = int(band.sum())
    npc = int(max(1, min(n, 0.15 * _free(dev) / (J * Fb * 8 * 4 + len(sh) * Fb * 8 + b * (b // 2 + 1) * 40))))
    ll = torch.full((n, J), -float("inf"), device=dev)
    bs = torch.zeros((n, J), dtype=torch.long, device=dev)
    A, t = A.to(dev), t.to(dev)
    for h in (0, 1):
        sel_h = torch.nonzero(half.to(dev) == h).squeeze(1)
        for p0 in range(0, len(sel_h), npc):
            sel = sel_h[p0:p0 + npc]
            j = idx[sel.cpu()]
            x = clf._fetch_align(j, dev, b, **_kband(clf, box_a / res_a))
            ctf = ctf_2d(clf.ctf_p[j].to(dev), clf.optics, fy, fx, box_a, bfactor=has_bfactor(clf.ctf_p))
            tt = t[sel]
            P = refs[h].project(A[sel].reshape(-1, 3, 3), band).reshape(len(sel), J, -1)    # (m, J, F)
            if t.dim() == 3:        # a shift per candidate: on the projections (Re<conj x e_t, P> = Re<conj x, e_t P>)
                X = (x.conj() * ctf)[:, band] * isig
                P = P * torch.exp(-1j * ph * (fxb[None, None] * tt[:, :, 0, None] + fyb[None, None] * tt[:, :, 1, None]))
            else:
                e_t = torch.exp(-1j * ph * (fx[None, None, :] * tt[:, 0, None, None] + fy[None, :, None] * tt[:, 1, None, None]))
                X = (x.conj() * e_t * ctf)[:, band] * isig                    # (m, F)
                del e_t
            C2 = (ctf * ctf)[:, band] * isig
            if scales is not None:
                a = scales[sel, None]
                X, C2 = X * a, C2 * a.square()
            del x, ctf
            pw = 0.5 * torch.einsum("mf,mjf->mj", C2, P.real ** 2 + P.imag ** 2)
            # every shift offset at once: one batched GEMM (m, J, F) @ (m, F, S) (a loop of einsums over the offsets
            # was 2x slower)
            v = torch.matmul(P, (X[:, None, :] * Es[None]).transpose(1, 2)).real - pw[..., None]   # (m, J, S)
            if ori_prior is not None:
                v = v + ori_prior(A[sel].to(dev))[..., None]
            ll[sel], bs[sel] = v.max(-1)
            del P, X, C2, v
    return ll, (t if t.dim() == 3 else t[:, None, :]) + sh[bs]
```

</details>

[celeris/abinitio.py lines 3705-3775 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L3705-L3775)

## Reading the posterior numbers

- **maxprob** (2D, per particle; `rlnMaxValueProbDistribution` in the exports): the largest posterior. With soft poses
  it is that of the best single (class, angle, shift); with hard poses the best class's share. Values near 1 mean the
  particle is assigned with confidence; a set whose median maxprob stays low is either noisy or has classes that look
  alike.
- **Number of significant hypotheses**: how many of the best hypotheses together make up 99.9 % of the posterior.
- **ENC**, the effective number of classes per particle, $1 / \sum_j \gamma_j^2$, logged every 2D iteration: 1 means
  every particle sits firmly in one class.
- **Changed class**: the share of particles that moved class since the last iteration; the classification has converged
  when it is small and flat.
- **Log-likelihood** per particle, without the hypothesis-independent term: comparable between particles of one run
  only, since it depends on each image's noise.

## Pitfalls

- **A high maxprob does not mean the class is right**: a particle of junk can be very sure of the junk class, and an
  underestimated noise variance makes every posterior too sharp. The posteriors say how well the current classes explain the
  images, not whether the classes are true.
- **Local optima**: EM climbs to the nearest optimum. Run a second seed and compare.
- **Posteriors from different programs** are not on one scale: the 3D scores here are half log-likelihoods, and the
  noise model and band differ between programs.

## References

1. Sigworth FJ (1998) A Maximum-Likelihood Approach to Single-Particle Image Refinement. *Journal of Structural Biology* 122:328-339. [doi:10.1006/jsbi.1998.4014](https://doi.org/10.1006/jsbi.1998.4014)
2. Scheres SHW, Valle M, Nuñez R, Sorzano COS, Marabini R, Herman GT, Carazo JM (2005) Maximum-likelihood Multi-reference Refinement for Electron Microscopy Images. *Journal of Molecular Biology* 348:139-149. [doi:10.1016/j.jmb.2005.02.031](https://doi.org/10.1016/j.jmb.2005.02.031)
3. Scheres SHW (2012) A Bayesian View on Cryo-EM Structure Determination. *Journal of Molecular Biology* 415:406-418. [doi:10.1016/j.jmb.2011.11.010](https://doi.org/10.1016/j.jmb.2011.11.010)
4. Dempster AP, Laird NM, Rubin DB (1977) Maximum Likelihood from Incomplete Data via the EM Algorithm. *Journal of the Royal Statistical Society Series B* 39:1-22. [doi:10.1111/j.2517-6161.1977.tb01600.x](https://doi.org/10.1111/j.2517-6161.1977.tb01600.x)
5. Cappé O, Moulines E (2009) On-line expectation-maximization algorithm for latent data models. *Journal of the Royal Statistical Society Series B* 71:593-613. [doi:10.1111/j.1467-9868.2009.00698.x](https://doi.org/10.1111/j.1467-9868.2009.00698.x)
