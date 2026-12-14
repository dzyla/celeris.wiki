# Class2D: maximum-likelihood 2D classification

## In plain words

After picking there are thousands of small pictures, each so noisy that a person can hardly see anything in it. Some show
the protein from the front, some from the side, and some show no protein at all. **2D classification** sorts them into
groups that look alike, turns the pictures in each group the same way round, and averages them.

There is a catch: to sort the pictures one needs to know what the groups look like, and to know that, the pictures must
be sorted first. The program starts with a poor guess and improves it in rounds. It compares every picture with every
guess at every angle, and averages again with what it learned. Each round makes the averages a little sharper, and
sharper averages make the next comparison more reliable. The result shows at a glance whether the data are good, and
lets you throw away what is not protein.

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/class2d.html#demo-piles) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). A 2D classification in three steps: 80 simulated pictures of beta-galactosidase (PDB 5A1A), 40 from the front and 40 from the side, turned at random, with little noise. Computed in your browser. Steps 1 and 2 show the third round; step 3 begins with the first. Shifts and the defocus are left out.


Three steps:

1. **Find group and angle.** Turn the two guesses until one of them looks like the picture. This answers two questions at
   once: which group, and which way round.
2. **Turn back and add.** Each picture is turned back and added to its group. The noise cancels, and the protein adds up.
3. **Repeat.** The averages are the next guesses. At the very start they are only blurs. After one round the two
   views are still mixed, and from the second round on they are separate.

### In more depth: noise, angles and shares

With more noise one often cannot say for certain which group and angle are right. The program then does not decide. It
gives every class and angle a probability and shares the picture out in these parts.

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/class2d.html#demo-class2d) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). How a 2D classification works inside: 300 simulated pictures (48 pixels of 4.5 Å) of beta-galactosidase (PDB 5A1A), a hundred each from the front, the side and the top, turned at random. Computed in your browser. Top: one picture is compared with every class at 72 angles, and the curves show how well each class explains it at each angle. Bottom: the new averages. The figure draws the picture turned back by its best angle only; in the averages it counts at every class and angle with its probability. Shifts and the defocus are left out, and the strength of the noise is known; Class2D handles all three.


Five things to try:

1. **Press "Watch one picture".** The classes turn, and each draws its curve. The highest point says which class the
   picture most probably belongs to and how it is turned. The sentence below gives the probability of each class, and the
   picture is shared out between them.
2. **Press "All pictures: one round".** The new averages fill up. Noise differs from picture to picture and cancels;
   the protein is the same and adds up. The averages are then the classes of the next round.
3. **Press "Run to the end" and compare the curves.** At first they are ragged and nearly alike, because the classes
   are only blurs. At the end there are clear peaks. Some views show two, half a turn apart, because the protein looks
   almost the same upside down.
4. **Choose two classes.** There are three views, so two of them have to share a class, and the average shows a
   mixture that does not exist. With three classes, 5 of 16 first guesses still ended like this here ("New first
   guess" tries another), and with four classes 4 of 16. This is why one asks for more classes than there are views.
5. **Choose "Too much" noise.** The highest point of the curves is now mostly an accident of the noise. The averages
   still look like something, but they no longer separate the views.

## The problem

A particle image is a noisy, CTF-modulated projection of one of a few different things (views of the molecule, ice,
aggregates, carbon edges), at an unknown in-plane angle and an unknown small offset from the box centre. The
signal-to-noise ratio of one image is far below 1, so two images cannot be aligned to each other reliably. An image can
be aligned to an *average* of many, if the averages already exist. **2D classification** solves both problems at once:
it finds $K$ class averages $A_1 \ldots A_K$ and, for every image, which class it belongs to, at which in-plane angle
$\psi$ and with which shift $t$, so that the images are explained best. The class averages show the views of the
molecule and the junk side by side, so the good particles can be chosen; the alignments are also what an ab initio
3D model starts from ([[InitialModel: an ab initio 3D map|initialmodel]]).

## The idea in simple terms

Imagine a thousand photographs of the same coin, each taken in the dark, rotated at random and blurred by heavy grain.
No single photograph shows the coin. Guess what the coin looks like (at first, the average of a few photographs),
then ask of every photograph how likely each rotation of the guess is to have produced it, and add the photograph to
a new average turned back by each rotation, weighted by that probability. The new average is sharper than the guess;
repeat, and the coin emerges. With several coins (several classes), each photograph is also shared among the guesses
by how well it fits each one.

This is **expectation-maximisation** (EM) on a **maximum-likelihood** model ([[Maximum likelihood and expectation-maximisation|likelihood]]; Sigworth 1998, Scheres et
al. 2005). The picture leaves out the CTF, the shifts and the fact that the noise power differs between frequencies;
the model below adds them.

## The model

Work in Fourier space ([[Fourier transforms, sampling and filters|fourier]]). Image $i$ with spectrum $X_i(k)$ is class $j$ turned by $\psi$ and shifted by $t$,
times the image's CTF $c_i(k)$ ([[The contrast transfer function|ctf]]), plus Gaussian noise:

$$X_i(k) = c_i(k)\, e^{-2\pi i\, k \cdot t}\, (R_\psi A_j)(k) + N_i(k), \qquad N_i(k) \sim \mathcal{N}(0, \sigma^2(k))$$

The noise variance $\sigma^2(k)$ is *coloured*: by default one value per Fourier pixel of the particle frame (one per
shell is the alternative), so that detector and extraction artefacts that sit at fixed pixels are weighted down. The
log-likelihood of a hypothesis $h = (j, \psi, t)$ is, up to a constant that does not depend on $h$,

$$\log p(X_i | h) = \sum_k w(k) \left[ 2\, \mathrm{Re}\left( \bar{X}_i\, c_i\, e^{-2\pi i k \cdot t} R_\psi A_j \right) - c_i^2\, |R_\psi A_j|^2 \right]$$

with $w(k) = 1 / \sigma^2(k)$ (half weight on the columns of the half spectrum that stand for their Friedel mates).
The first term is a noise-weighted cross-correlation $CC$, the second the power $d$ the class would put into this
image: $\log p = 2\,CC - d$. The posterior probability of each hypothesis is

$$\gamma_{ih} = \frac{\pi_j\, p(X_i | h)}{\sum_{h^{\prime}} \pi_{j^{\prime}}\, p(X_i | h^{\prime})}$$

with class priors $\pi_j$ (the class populations, or uniform). Given the posteriors, the classes that maximise the
expected log-likelihood, with a Gaussian prior on the class spectra (Scheres 2012), are Wiener-filtered averages
computed in the class frame (every image rotated and shifted back by each hypothesis):

$$A_j(k) = \frac{\sum_{i,h} \gamma_{ih}\, c_i\, X_i^{\prime}(k)}{\sum_{i,h} \gamma_{ih}\, c_i^2 + \sigma^2(k) / \tau_j^2(k)}$$

$\tau_j^2$ is the class's signal power per shell. Celeris measures it from the agreement of the class's two half sets
(particles with even and odd index; for filament segments, whole filaments, because overlapping segments share
pixels): their Fourier ring correlation (FRC, the 2D form of [[Resolution: the Fourier shell correlation|fsc]]) gives the
signal-to-noise ratio of the full class,

$$\mathrm{SSNR}_j = \frac{2\, \mathrm{FRC}_j}{1 - \mathrm{FRC}_j} \qquad \tau_j^2 = \mathrm{SSNR}_j\, \sigma^2 / \bar{d}_j$$

($\bar{d}_j$ is the shell mean of the denominator's data term), held non-increasing outward from shell 2. The
alternative, $\tau^2$ from the class's own power, includes the noise the particles were aligned to: that power rises
again in the band of the CTF zeros of empty ice, and the Wiener filter then turns it into a lattice ("honeycomb")
class. The half-set agreement does not rise there. The noise is re-estimated every iteration as the expected
residual power $E\,|X_i - c_i R_\psi A_j|^2$ under the posterior.

### Hard and soft poses

With **soft** poses every image contributes to every class at every pose, weighted by $\gamma_{ih}$. With **hard**
poses each class takes only the image's best pose for that class, and the image is shared among the classes by the
likelihoods of those best poses (the maximum over poses). Hard poses cost less, because most of the posterior of a
good particle sits on a few poses. `hard_pose` auto takes hard poses from 20,000 particles on; from 100,000 particles
the class prior is also uniform, which keeps classes from collecting only noise on large sets of low signal-to-noise
ratio.

## A worked example

Figure 1 runs the model on a toy: 1,000 copies of one projection of bovine pancreatic trypsin inhibitor (a 58-residue
protein; the public model in the repository) in a 64 Å box at 1 Å per pixel, each turned by a random in-plane angle,
with white noise at a pixel signal-to-noise ratio of 0.01. The search covers 72 angles 5° apart; there are no shifts
and no CTF, and the noise variance is known. Started from the average of 12 random images, a blob, EM finds the view
within three iterations; after 12 the class correlates 0.95 with the noise-free view. One image's posterior over the
angle puts 77 % of its weight within 10° of the true angle. The same view with four times the noise power (and that
noise variance in the likelihood) gets a broad posterior: its largest value is 0.09, only 7 % of its weight lies within
10° of the true angle, and 90 % of it is spread over 41 of the 72 angles. Such an image hardly constrains its angle on
its own, yet it still adds to the class at every angle in proportion to the posterior; this is what soft poses do
that a single best angle would not.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/ml2d-posterior.png"><img src="figures/ml2d-posterior.light.png" alt="Figure 1" width="100%"></picture>

*Figure 1.* Maximum-likelihood alignment of a simulated view. Top: the view without noise and three of the 1,000 images (pixel signal-to-noise ratio 0.01). Middle: the class at the start (12 images averaged without alignment) and after iterations 1, 3 and 12 of expectation-maximisation over 72 in-plane angles. Bottom: the posterior over the angle of image 1, and of the same view with four times the noise power, against the final class. The angles are in the frame of the noise-free view (EM finds the class up to one overall turn, removed here); the log-likelihood is $(2\,CC - d)/2\sigma^2$ of real-space pixels.


## The algorithm

1. **Load once.** The particles are read in the background, normalised by the mean and standard deviation of their
   background, masked with a soft circle of `diameter_a`, Fourier-transformed and cropped to the working box (Nyquist at
   `max_res_a`; never at the data's own Nyquist, whose last shells carry only interpolation artefacts).
   Classification starts after the first 20,000 particles; only full passes wait for the rest.
2. **Start.** Each class is the CTF-corrected, unaligned average of a random subset of particles, low-passed to 30 Å;
   the noise starts as the particles' mean power spectrum. Fixed-pixel artefacts (Fourier pixels with more than 2.5
   times their shell's mean power) are zeroed. With `init_refs`, chosen classes start from given images instead.
3. **Schedule**, every iteration. The alignment resolution rises from 30 Å to `max_res_a` over the first 60 % of the
   iterations, but never past the resolution the classes currently support (where their SSNR falls to 1, plus
   `march_margin` shells). The class averages may go 10 shells further, where the Wiener filter decides what survives:
   the alignment and reconstruction limits are separate on purpose. The in-plane step is `psi_factor` × (resolution /
   diameter) in radians, kept between `psi_step_min` and `psi_step_max` (2° and 15°); the shift step is the resolution
   / `trans_div` (4), at most `max_trans_half` (4) steps each way, so 9 × 9 positions around each image's previous
   offset.
4. **Online EM** (Cappé and Moulines 2009). Early iterations each use a fresh random subset of 500 particles per class,
   drawn from a pool of the first particles in load order that grows by a quarter of a subset per draw, so that the same
   seed gives the same classes however fast the stacks are read. The last iterations are full passes over every
   particle: 6 for up to 50,000 particles, 3 up to 500,000, 2 above (on the largest sets a third while more than 10 %
   still change class). The total is 25 iterations unless `n_iter` says otherwise.
5. **E-step**, one thread per GPU pulling batches from a queue, the two half sets one after the other. The rotated
   classes are made once per iteration on 2× upsampled images. For a batch, the cross-correlation with every rotated
   class at every shift is two complex matrix products, because the shift phase is separable,
   $e^{-2\pi i (k_x t_x + k_y t_y)/L} = E_x(k_x, t_x)\, E_y(k_y, t_y)$: the sum over $k_x$ is done for all $t_x$ in
   the first product, the sum over $k_y$ for all $t_y$ in the second. Then the posteriors, soft or hard.
6. **Local refinement** (hard poses). The global search runs at twice the angular step; for each image's 2 best
   classes a local search follows at a quarter of that step over ±1 coarse step and half-step shifts, and the class
   sums are made by rotating each image directly at its fine pose. With `preserve_rare`, more candidate classes are
   refined, up to 4, until they cover 99 % of the coarse class posterior; the other classes still receive their
   contributions at the coarse pose.
7. **M-step.** Each image, times its CTF, is accumulated per rotation (half-precision products, single-precision
   sums), the accumulators are rotated back into the class frame, and the classes are solved by the Wiener formula
   above, with a raised-cosine roll-off over the last 3 shells. The noise model is updated from the residual power.
8. **Post-process.** Classes are masked by the circle and re-centred on their density's centre of mass (after a
   background plane fitted on the mask's outer ring is removed, so that a class of an ice gradient does not walk out of
   the box); the images' offsets move with them.
9. **Reseed.** During most of the run a class holding under a quarter of the mean population is a candidate for
   replacement: the largest class is split along the first principal component of its members' images. With
   `preserve_rare`, a candidate first gets three small visits to develop. It survives when references made from the
   other half of its particles explain them better than phase-randomised copies do, and when its particles prefer it
   over competing classes; such classes can add up to two full passes while they still change.
10. **Repeats.** With `seeds` > 1 the whole run is repeated from other random starts on the same loaded spectra; the
    later runs' classes are matched to the first run's by shared members (Hungarian assignment), which gives each
    particle a reproducibility score, the idea of ISAC (Yang et al. 2012).

## In the code

The schedule of one iteration: alignment and reconstruction limits, angular and shift grids, online subset or full
pass. `res` (alignment) and `res_rec` (reconstruction) are computed apart, and `align_cap` keeps a full pass from
aligning finer than the online batches did.

<details><summary><code>celeris.engine.Classifier2D._iter_settings</code> · celeris/engine.py:2182 · 52 lines</summary>

```python
    def _iter_settings(self, it: int) -> dict:
        p = self.p
        n_march = max(1, int(round(p.march_frac * p.n_iter)) - 1)
        a = min(1.0, it / n_march)
        inv = (1 - a) / p.init_res_a + a / p.max_res_a
        # never march more than a few shells beyond the resolution the data currently support
        inv_sched = inv
        inv = min(inv_sched, 1.0 / self.est_res + p.march_margin / self.box_a)
        res = max(p.max_res_a, 1.0 / inv)                        # alignment limit
        why = dict(res_sched=1.0 / inv_sched, res_est=self.est_res,          # (what set it, for the [search] line)
                   res_march=1.0 / (1.0 / self.est_res + p.march_margin / self.box_a), res_cap=None)
        full_pass = it >= p.n_iter - p.n_full_iter or p.batch_per_class <= 0
        polish = p.polish and it == p.n_iter - 1 and it > 0
        if full_pass and p.align_cap and self.align_cap is not None and not polish:
            # alignment depends on per-PARTICLE signal; a full pass has far more particles per class, which
            # inflates the class SSNR estimate. Keep the limit the constant-size online batches established.
            res = max(res, self.align_cap)
            why["res_cap"] = self.align_cap
        elif not full_pass:
            self.align_cap = res
        klim = self.box_a / res
        b_al = min(self.bmax, int(math.ceil(klim)) * 2 + 4)
        inv_rec = max(inv, min(inv_sched, 1.0 / self.est_res + p.recon_margin / self.box_a))
        res_rec = max(p.max_res_a, 1.0 / inv_rec)                # reconstruction limit (>= alignment)
        if polish:
            res = res_rec
            b_al = min(self.bmax, int(math.ceil(self.box_a / res)) * 2 + 4)
        klim_rec = self.box_a / res_rec
        b = min(self.bmax, int(math.ceil(klim_rec)) * 2 + 4)
        klim = self.box_a / res
        step = float(np.clip(p.psi_factor * math.degrees(res / p.diameter_a), p.psi_step_min, p.psi_step_max))
        n_rot = int(math.ceil(360.0 / step))
        tstep = res / p.trans_div
        # local search around the previous offset, at most 9 x 9 positions: at high resolution the step is fine and
        # +-max_shift would mean 11 x 11 or more (cost ~ nt^2); larger offsets still accumulate over iterations
        nt = min(int(math.floor(p.max_shift_a / tstep)), p.max_trans_half)
        temp = 1.0 + (p.anneal_t0 - 1.0) * max(0.0, 1.0 - it / max(1, n_march))
        full = it >= p.n_iter - p.n_full_iter or p.batch_per_class <= 0
        if getattr(self, "_null_running", False):      # a diagnostic pass (noise_null) scores every particle it was
            full = True                                 # given: a mid-run one (preserve_rare) on a batch iteration
                                                        # left the unvisited ones with their old scores
        if full and it > p.n_iter - p.n_full_iter and it > 0:
            nt = min(nt, 2)  # every particle already has an offset from the previous full pass: refine locally
        n_sub = self.Na if full else min(self.Na, p.batch_per_class * p.n_classes)
        tgrid = torch.arange(-nt, nt + 1, device=self.dev, dtype=torch.float32) * tstep
        if p.trans_far_a > 0:   # sparse outer ring: every 2nd step beyond the local grid, out to trans_far_a (none
            # when the local grid already reaches it: a 12 A ring on a 7.5 A step - arange(4, 3, 2) raised)
            far = torch.arange(nt + 2, max(nt + 2, int(math.ceil(p.trans_far_a / tstep - 1e-6)) + 1), 2,
                               device=self.dev, dtype=torch.float32)
            tgrid = torch.cat([-far.flip(0) * tstep, tgrid, far * tstep])
        return dict(**why, polish=polish, res=res, klim=klim, b_al=b_al, res_rec=res_rec, klim_rec=klim_rec, b=b, n_rot=n_rot, psi=torch.arange(n_rot, device=self.dev) * (360.0 / n_rot),
                    tgrid=tgrid, tstep=tstep, temp=temp, n_sub=n_sub)
```

</details>

[celeris/engine.py lines 2182-2233 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/engine.py#L2182-L2233)

The E-step and M-step of one batch. `q` is the noise- and CTF-weighted conjugate image, `z` it times the $x$ shift
phases; the two `torch.matmul` calls are the separable cross-correlation, `ll = 2 CC - d` the log-likelihood, and the
`hard_pose` branch takes the best pose per class. The last loop is the M-step as transposed products (`numer`, `dm2`).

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

The rest of an iteration: the noise from the residual, the half-set FRC turned into $\tau^2$ (`ssnr0`, then the
running minimum `cummin`), the Wiener solve `ft = num_k * tau2f / (den_k * tau2f + sig)`, re-centring and reseeding.

<details><summary><code>celeris.engine.Classifier2D.iterate</code> · celeris/engine.py:2335 · 296 lines</summary>

```python
    def iterate(self, it: int):
        p, K = self.p, self.p.n_classes
        s = self._iter_settings(it)
        refine = (p.local_refine and p.hard_pose and not (p.preserve_rare and p.particle_scale) and not s["polish"]
                  and not getattr(self, "_null_global", False) and s["n_rot"] >= 16
                  and p.refine_split >= 2)
        if refine:  # coarse global stage at twice the angular step; the fine stage covers +-1 coarse step
            R_c = int(math.ceil(s["n_rot"] / 2))
            s["n_rot"], s["psi"] = R_c, torch.arange(R_c, device=self.dev) * (360.0 / R_c)
        # alignment box (E-step, noise model) and reconstruction box (M-step, classes) are separate
        b, b_al, R, klim, klim_rec = s["b"], s["b_al"], s["n_rot"], s["klim"], s["klim_rec"]
        bh, bh_a, M = b // 2 + 1, b_al // 2 + 1, K * R
        t_start = time.perf_counter()
        fy, fx = freqs(b, self.dev)
        kr = torch.sqrt(fy[:, None] ** 2 + fx[None, :] ** 2)
        fmask = ((kr <= klim_rec) & (kr > 0)).float()                  # reconstruction support
        shell = torch.round(kr).long().clamp_(max=self.nsh - 1)
        fy_a, fx_a = freqs(b_al, self.dev)
        kr_a = torch.sqrt(fy_a[:, None] ** 2 + fx_a[None, :] ** 2)
        fmask_a = ((kr_a <= klim) & (kr_a > 0)).float()                # alignment support
        shell_a = torch.round(kr_a).long().clamp_(max=self.nsh - 1)
        hw = torch.ones(bh_a, device=self.dev)
        hw[0] = hw[-1] = 0.5
        rows_a = (fy_a.long() % self.bmax)                   # alignment-box frequencies on the bmax grid
        if self.notch is not None:  # zeroed artefact pixels carry no data: leave them out of the likelihood
            fmask_a = fmask_a * self.notch.to(self.dev)[rows_a][:, :bh_a]
        if p.noise_model == "coloured":
            noise = self.noise2d[rows_a][:, :bh_a]
        else:
            noise = self.sigma2_emp[shell_a]
        w8 = fmask_a * hw[None, :] / (noise * self._sigma_factor(it)).clamp_min(1e-30)  # (b_al, bh_a)

        if self.classes_h is not None:  # one reference set per half-set
            refs_h = torch.stack([self._make_refs(b_al, s["psi"], klim, self.classes_h[h]) for h in (0, 1)])
        else:
            refs_h = self._make_refs(b_al, s["psi"], klim)[None]        # (H, b_al, M, bh_a) complex
        tg = s["tgrid"]
        T1 = len(tg)
        ph = TWO_PI / self.box_a
        ang = ph * fy[:, None] * tg[None, :]
        ctx = dict(refs=refs_h, r2w=(refs_h.abs() ** 2).permute(0, 2, 1, 3).reshape(len(refs_h), M, -1), w8=w8, tg=tg, psi=s["psi"],
                   Ex=torch.exp(-1j * ph * fx_a[:, None] * tg[None, :]).to(torch.complex64),   # (bh_a, T1)
                   EyT=torch.exp(-1j * ph * tg[:, None] * fy_a[None, :]).to(torch.complex64),  # (T1, b_al)
                   Exr=torch.exp(-1j * ph * fx[:, None] * tg[None, :]).to(torch.complex64),    # (bh, T1) M-step
                   E2=torch.cat([torch.cos(ang), torch.sin(ang)], 0).to(self._mdt),           # (2b, T1): conj(Ey)
                   logprior=torch.log(self.prior.clamp_min(1e-8)).repeat_interleave(R),       # (M,)
                   b=b, b_al=b_al, R=R, M=M, T1=T1, temp=s["temp"],
                   lock_class=s["polish"] or getattr(self, "_null_lock_class", False),
                   by_evidence=p.class_by_evidence or p.junk_classes > 0)
        if refine:
            S = p.refine_split
            st = (float(tg[1] - tg[0]) if T1 > 1 else s["res"] / p.trans_div) if not p.trans_far_a > 0 else s["tstep"]
            sg = torch.tensor([-1.0, -0.5, 0.0, 0.5, 1.0], device=self.dev) * st      # fine shifts around the coarse one
            cls_h = self.classes_h if self.classes_h is not None else self.classes[None]
            ctx.update(refine=True, C=max(1, min(p.refine_classes, K)),
                       Cmax=max(1, min(max(p.refine_classes, p.refine_classes_max) if p.preserve_rare else p.refine_classes, K)),
                       up_al=torch.stack([upsample2(ft_resize(ch, b_al), b_al) for ch in cls_h]),  # (H, K, 2ba, 2ba)
                       dpsi=(torch.arange(2 * S + 1, device=self.dev) - S) * (360.0 / R / S), sg=sg,
                       kmask_a=((kr_a <= klim).float()), logprior_k=torch.log(self.prior.clamp_min(1e-8)),
                       Exf=torch.exp(-1j * ph * fx_a[:, None] * sg[None, :]).to(torch.complex64),   # (bh_a, S)
                       EyfT=torch.exp(-1j * ph * sg[:, None] * fy_a[None, :]).to(torch.complex64))  # (S, b_al)
        if p.precenter_a > 0:  # rotationally averaged mean class, noise-weighted (no half-plane weights: irfft2)
            mc_ = ft_resize(self.classes, b_al).mean(0).real
            rad = _iadd(torch.zeros(self.nsh, device=self.dev), 0, shell_a.flatten(), mc_.flatten())
            cnt = _iadd(torch.zeros(self.nsh, device=self.dev), 0, shell_a.flatten(), torch.ones_like(mc_).flatten())
            ctx["blob"] = (rad / cnt.clamp_min(1))[shell_a] * w8 / hw[None, :]

        n_sub = s["n_sub"]
        if n_sub < self.Na:
            idx_all = self._sample(n_sub)
            n_sub = len(idx_all)
        else:
            self._wait_loaded(self.N)
            idx_all = self.active
            if not getattr(self, "_null_running", False):
                self._pool_target = self.N      # later subsets (another run on these spectra) draw from all of them
        bn = p.batch_size if p.batch_size > 0 else self._batch_budget(b, b_al, M, T1, len(refs_h))
        ctx["mc"] = max(16, int(0.4e9 / (b * bn * T1 * 8)))  # reference chunk for the GEMMs
        old_cls = _take(self.cls, idx_all)                       # (copies)
        old_psi, old_off = _take(self.psi, idx_all), _take(self.offsets, idx_all)
        seen_before = _take(self.seen, idx_all)

        def finish(h, tot):
            """Half-set h done: its share of the expected residual power (noise model), then its sums rotated
            into the class frame, so the large per-rotation accumulators of one half are freed before the next."""
            if "num" in tot:  # local refinement: sums are in the class frame already, residual computed directly
                return tot.pop("res"), (torch.fft.rfft2(tot.pop("num"), norm="forward"), tot.pop("den"))
            nr, dm2 = tot.pop("numer"), tot.pop("dm2")
            numer = torch.complex(nr[..., :bh], nr[..., bh:])
            del nr
            refs_m = refs_h[min(h, len(refs_h) - 1)].permute(1, 0, 2)
            dm1 = ft_resize(dm2.view(M, 2 * b, b + 1)[:, ::2, ::2], b_al)               # (M, b_al, bh_a)
            cross = (refs_m * torch.conj(ft_resize(numer.permute(1, 0, 2), b_al))).real.sum(0)
            r = (refs_m.abs() ** 2 * dm1).sum(0) - 2 * cross
            del dm1, cross
            return r, self._rotate_back(numer, dm2, s["psi"], b)

        halves, sumx2, pop = self._run_pass(idx_all, ctx, bn, finish)
        if self._last_nbad > 0.5 * n_sub:
            # a pass in which most likelihoods are non-finite carries no information; rebuilding the classes from it
            # would leave K identical empty classes that never separate again (a negative-stain set seed 2, it 36). Keep the state.
            for t_, v_ in ((self.cls, old_cls), (self.psi, old_psi), (self.offsets, old_off)):
                _put(t_, idx_all, v_)
            fin = lambda t: "ok" if bool(torch.isfinite(t).all()) else f"{int((~torch.isfinite(t)).sum())} non-finite"
            self.log(f"[warn] it {it + 1}: {self._last_nbad} of {n_sub} particles had non-finite likelihoods; "
                     f"classes and poses kept from the previous iteration (classes {fin(self.classes)}, "
                     f"refs {fin(ctx['refs'])}, weights {fin(w8)}, prior {fin(ctx['logprior'])}, "
                     f"offsets {fin(old_off)}, noise min {float(self.noise2d.min()):.3g})")
            badk = ~torch.isfinite(self.classes).flatten(1).all(1)
            if badk.any():  # a non-finite class would poison every later pass too: replace it by the mean class
                self.classes[badk] = self.classes[~badk].mean(0) if (~badk).any() else 0
            h = dict(self.history[-1]) if self.history else dict(
                res=s["res"], res_rec=s["res_rec"], box=b, n_rot=R, n_trans=T1 * T1, est_res=self.est_res, maxprob=0.0,
                min_pop=0, max_pop=0, reseeded=0, enc=float("nan"))
            h.update(it=it + 1, n=n_sub, time=time.perf_counter() - t_start, changed=1.0, skipped=True)
            if not getattr(self, "_null_running", False):
                self.history.append(h)
            return

        # ---- noise model (exact expected residual power per frequency)
        res2 = (sumx2 + halves[0][0] + halves[1][0]) / n_sub
        sig_new = self._shell_mean(res2, shell_a, fmask_a)
        upd = torch.zeros(self.nsh, dtype=torch.bool, device=self.dev)
        upd[torch.unique(shell_a[fmask_a > 0])] = True
        lam_s = p.sigma_decay if n_sub < self.Na else 0.0   # online: running estimate; full pass: exact
        blended = lam_s * self.sigma2_emp + (1 - lam_s) * sig_new
        self.sigma2_emp = torch.where(upd & (sig_new > 0), blended, self.sigma2_emp)
        old = self.noise2d[rows_a][:, :bh_a]
        ok = (fmask_a > 0) & (res2 > 0)
        self.noise2d[rows_a, :bh_a] = torch.where(ok, lam_s * old + (1 - lam_s) * res2, old)
        del refs_h, ctx

        # ---- reconstruction from (running) sufficient statistics in the class frame
        (num0, den0), (num1, den1) = halves[0][1], halves[1][1]
        num_k, den_k = num0 + num1, den0 + den1
        del halves
        lam = 0.0 if (n_sub == self.Na or self.S_num is None) else p.online_decay
        bm = self.bmax
        self.S_num = ft_resize(num_k, bm) + (lam * self.S_num if lam else 0)
        self.S_den = ft_resize(den_k, bm) + (lam * self.S_den if lam else 0)
        self.S_pop = pop + (lam * self.S_pop if lam else 0)
        if self.classes_h is not None:
            nh, dh = torch.stack([ft_resize(num0, bm), ft_resize(num1, bm)]), torch.stack([ft_resize(den0, bm), ft_resize(den1, bm)])
            self.S_numh = nh + (lam * self.S_numh if lam and self.S_numh is not None else 0)
            self.S_denh = dh + (lam * self.S_denh if lam and self.S_denh is not None else 0)
        num_k, den_k, pop = ft_resize(self.S_num, b), ft_resize(self.S_den, b), torch.nan_to_num(self.S_pop.clone())
        sig = self.sigma2_emp[shell]  # reconstruction uses the empirical (un-annealed) noise
        sh_b = shell.flatten()
        nsh = self.nsh
        tau2 = torch.zeros((K, nsh), device=self.dev)
        a_ = (num_k.abs() ** 2 - sig * den_k).reshape(K, -1)
        bden = (den_k ** 2).reshape(K, -1)
        _iadd(tau2, 1, sh_b, a_)
        tden = _iadd(torch.zeros((K, nsh), device=self.dev), 1, sh_b, bden)
        tau2 = (tau2 / tden.clamp_min(1e-30)).clamp_min(0)
        # a class's SSNR must not rise again once it has fallen: running minimum outward from shell 2.
        # Otherwise noise classes aligned to noise "find" signal in the CTF-zero band (Thon-ring power of
        # empty ice) and the Wiener filter turns it into a lattice.
        dmean0 = _iadd(torch.zeros((K, self.nsh), device=self.dev), 1, shell.flatten(), den_k.reshape(K, -1))
        cnt0 = _iadd(torch.zeros(self.nsh, device=self.dev), 0, shell.flatten(),
                     torch.ones(shell.numel(), device=self.dev))
        dm = (dmean0 / cnt0.clamp_min(1)).clamp_min(1e-30)
        if p.frc_reg:
            # signal = what the odd and even half-sets agree on (not the class's own power, which
            # includes noise that particles were aligned to): SSNR_full = 2 FRC / (1 - FRC)
            def _half(nm, dn):
                return nm / (dn + 0.05 * dn.mean((1, 2), keepdim=True).clamp_min(1e-30))
            A0, A1 = _half(num0, den0), _half(num1, den1)
            cr = _iadd(torch.zeros((K, nsh), device=self.dev), 1, sh_b, (A0 * A1.conj()).real.reshape(K, -1))
            p0 = _iadd(torch.zeros((K, nsh), device=self.dev), 1, sh_b, (A0.abs() ** 2).reshape(K, -1))
            p1 = _iadd(torch.zeros((K, nsh), device=self.dev), 1, sh_b, (A1.abs() ** 2).reshape(K, -1))
            frc = (cr / (torch.sqrt(p0) * torch.sqrt(p1)).clamp_min(1e-30)).clamp(0, 0.995)
            ssnr0 = 2 * frc / (1 - frc)
            self._dups = self._duplicates(A0, A1, b, s["klim"], pop) if p.log_duplicates else []
            del A0, A1
        else:
            ssnr0 = tau2 * dm / self.sigma2_emp[None]
        ssnr0[:, 2:] = torch.cummin(ssnr0[:, 2:], dim=1).values
        tau2 = ssnr0 * self.sigma2_emp[None] / dm
        tau2f = ((1.0 if p.frc_reg else p.tau2_fudge) * tau2)[:, shell]                                       # (K, b, bh)
        # raised-cosine roll-off over the last 3 shells instead of a hard cut (no ringing / lattice artefacts)
        taper = 0.5 + 0.5 * torch.cos(math.pi * ((kr - (klim_rec - 3)) / 3).clamp(0, 1))
        ft = num_k * tau2f / (den_k * tau2f + sig) * fmask * taper
        self._wien = dict(tau2f=tau2f, sig=sig, support=fmask * taper, b=b)   # this iteration's filter (_split_class)
        # a class holding less than one particle's weight (late iterations, no more reseeding) has no average: its
        # shell-mean data weight underflows (dm -> 1e-30), tau2 ~ 1e20 multiplies stray numerator values to |class|
        # ~1e15, |ref|^2 overflows in the next E-step and every particle's likelihood is NaN (a cryo set with a loose mask,
        # a negative-stain set seed 2). It keeps its previous image instead: such classes often win particles back a few
        # iterations later, which a zeroed class never does (the negative-stain set: F1 0.428 when zeroed).
        low = pop < 1.0
        if low.any():
            ft[low] = ft_resize(self.classes[low], b)
        # SSNR-based resolution estimate (population weighted)
        dmean = _iadd(torch.zeros((K, nsh), device=self.dev), 1, sh_b, den_k.reshape(K, -1))
        cnt = _iadd(torch.zeros(nsh, device=self.dev), 0, sh_b, torch.ones_like(sh_b, dtype=torch.float32))
        ssnr = tau2 * dmean / cnt.clamp_min(1) / self.sigma2_emp[None]
        wpop = pop / pop.sum()
        gssnr = (ssnr * wpop[:, None]).sum(0)
        below = torch.nonzero(gssnr[1:] < 1.0)
        kres = int(below[0]) + 1 if len(below) else nsh - 1
        self.est_res = self.box_a / max(kres, 1)
        bad = ssnr[:, 1:] < 1.0  # per-class resolution: first shell with SSNR < 1
        kk = torch.where(bad.any(1), bad.float().argmax(1) + 1, torch.full_like(bad[:, 0], nsh - 1, dtype=torch.long))
        self.class_res = (self.box_a / kk.clamp_min(1).float()).cpu()

        J = min(p.junk_classes, K - 1)
        if J > 0:  # an empty decoy would stay a zero image for good: refill it with the mean class's blob
            dead = torch.nonzero(pop[-J:] < 1e-3 * pop.sum()).flatten() + (K - J)
            if len(dead):
                wr = pop[:K - J] / pop[:K - J].sum().clamp_min(1e-12)
                ft[dead] = (ft[:K - J] * wr[:, None, None]).sum(0)
            ft = self._decoys(ft, b)
        if not torch.isfinite(ft).all():  # never let one bad value poison every later iteration
            nb = int((~torch.isfinite(ft)).flatten(1).any(1).sum())
            self.log(f"[warn] it {it + 1}: non-finite values in {nb} class(es) zeroed")
            ft = torch.nan_to_num(ft, nan=0.0, posinf=0.0, neginf=0.0)
        classes, shifts = self._postprocess(ft, b, center=p.center_classes)
        held = self._held_now(it)
        if held:                            # held starting classes: the seed itself, not re-centred, at the amplitude
            shifts[:held] = 0               # its particles support (_held_classes)
            classes[:held] = self._held_classes(ft[:held], b, shell)
        self.classes = ft_resize(classes, self.bmax)
        if self.classes_h is not None:
            # half-set classes: own data, but the signal estimate (tau2) of the full set and the same centring
            hs = []
            for h in (0, 1):
                nh, dh = ft_resize(self.S_numh[h], b), ft_resize(self.S_denh[h], b)
                fth = torch.nan_to_num(nh * tau2f / (dh * tau2f + sig) * fmask * taper, nan=0.0, posinf=0.0, neginf=0.0)
                if low.any():
                    fth[low] = ft_resize(self.classes_h[h][low], b)
                fth = self._decoys(fth, b)
                hs.append(self._postprocess(fth, b, center=p.center_classes, shifts=shifts)[0])
            self.classes_h = ft_resize(torch.stack(hs), self.bmax)
            if held:
                self.classes_h[:, :held] = self.classes[:held]
        if p.center_classes:  # keep running statistics and particles consistent with re-centred classes
            fyb, fxb = freqs(bm, self.dev)
            ramp_c = torch.exp(1j * TWO_PI / self.box_a * (
                fxb[None, None, :] * shifts[:, 0, None, None] + fyb[None, :, None] * shifts[:, 1, None, None]))
            self.S_num = self.S_num * ramp_c
            if self.S_numh is not None:
                self.S_numh = self.S_numh * ramp_c[None]
            dxy = _take(shifts.cpu(), _take(self.cls, idx_all))

            def moved(dxy, psi, off):
                a = torch.deg2rad(psi)
                ca, sa = torch.cos(a), torch.sin(a)
                rot = torch.stack([ca * dxy[:, 0] - sa * dxy[:, 1], sa * dxy[:, 0] + ca * dxy[:, 1]], 1)
                return (off + rot).clamp_(-p.max_offset_a, p.max_offset_a)
            _put(self.offsets, idx_all, _serial(moved, dxy, _take(self.psi, idx_all), _take(self.offsets, idx_all)))

        if p.class_prior:
            self.prior = (pop / pop.sum()).clamp_min(1e-4)
            self.prior /= self.prior.sum()
        if p.log_duplicates and getattr(self, "_dups", None):
            top = self._dups[:4]
            self.log(f"[dup] it {it + 1}: most similar pairs (small, large, cross/self, self_s, self_l): "
                     + ", ".join(f"({a + 1},{b_ + 1} {r:.3f} {s0:.2f} {s1:.2f})" for a, b_, r, s0, s1 in top)
                     + f"; {sum(1 for d in self._dups if d[2] >= 1.0)} pairs >= 1")
        reseeded = self._reseed(it, pop, idx_all, b, s["klim"])

        sb = seen_before.numpy()
        rare_changed = 0.0
        if sb.any():       # (torch's float32 mean of the 0 / 1 flags: an exact count over the number, in float32)
            previous, current = old_cls.numpy(), self.cls.numpy()[idx_all.numpy()]
            delta = previous != current
            ch = delta[sb]
            changed = float(np.float32(np.count_nonzero(ch)) / np.float32(len(ch)))
            for k, (checked, lower, _, _) in self._signal_cache.items():
                if lower is None or lower < p.reseed_signal_nats or it - checked > p.reseed_signal_every + 2:
                    continue
                members = sb & ((previous == k) | (current == k))
                if members.sum() >= p.reseed_signal_min:
                    rare_changed = max(rare_changed, float(delta[members].mean()))
        else:
            changed = 1.0
        _put(self.seen, idx_all, True)
        dt = time.perf_counter() - t_start
        info = dict(it=it + 1, res=s["res"], res_rec=s["res_rec"], box=b, n_rot=R, n_trans=T1 * T1, n=n_sub, time=dt,
                    est_res=self.est_res, maxprob=_take(self.maxprob, idx_all).mean().item(), changed=changed,
                    min_pop=int(pop.min().item()), max_pop=int(pop.max().item()), reseeded=reseeded, enc=self._last_enc)
        if p.preserve_rare:             # (the ordinary profile's history is as it was)
            info.update(protected=self._last_protected, rare_changed=rare_changed, posterior_scope="all_classes")
        if getattr(self, "_null_running", False):
            return  # diagnostic passes must not publish temporary progress/classes
        self.history.append(info)
        self.pop_live = pop.detach().float().cpu()    # class sizes of this iteration (dashboard live view)
        if gpu.kind() == "mps":                       # (class_images from another thread reads this host copy: MPS
            self.classes_live = self.classes.detach().cpu()   # kernels launched from a second thread segfaulted)
            self._live_thread = threading.get_ident()
        if it == 0 or it == p.n_iter - 1:              # what the job actually searched (Class2D's search settings)
            self.log(f"[search] it {it + 1}: {search_text(p, s, R, refine)}")
        self.log(f"[it {it + 1:3d}] align {s['res']:5.1f}A rec {s['res_rec']:5.1f}A box {b_al:3d}/{b:3d} rot {R:3d} ({360 / R:4.1f}deg) "
                 f"trans {T1}x{T1} n={n_sub:7d} | estRes {self.est_res:5.1f}A <Pmax> {info['maxprob']:.3f} ENC {self._last_enc:4.2f} "
                 f"changed {changed * 100:5.1f}% pop[{info['min_pop']},{info['max_pop']}]"
                 f"{' reseed ' + str(reseeded) if reseeded else ''} | {dt:6.2f}s")
```

</details>

[celeris/engine.py lines 2335-2630 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/engine.py#L2335-L2630)

How a small class is reseeded by splitting the largest one along its first principal component:

<details><summary><code>celeris.engine.Classifier2D._split_class</code> · celeris/engine.py:3478 · 45 lines</summary>

```python
    def _split_class(self, big, idx_all, b, klim, n_max=1024):
        """Two classes from the members of class `big` (particles of the last pass), split along the first
        principal component of their aligned, phase-flipped, low-passed images (the direction of the largest real
        variation inside the class: a different view, a ligand, a broken particle). Each side is reconstructed with
        the Wiener filter of the parent class. A noise-perturbed copy of the parent (the alternative) explains the
        same particles as the parent; the data cannot tell the two apart and one of them dies again once reseeding
        stops. Returns (class_k, class_big) spectra at bmax, or None if the class has too few members."""
        members = _take(idx_all, self.cls.numpy()[idx_all.numpy()] == big)
        if len(members) < 32 or getattr(self, "_wien", None) is None or self._wien["b"] != b:
            return None
        if len(members) > n_max:
            members = members[torch.randperm(len(members), generator=self.rng)[:n_max]]
        dev, ph = self.dev, TWO_PI / self.box_a
        fy, fx = freqs(b, dev)
        kr = torch.sqrt(fy[:, None] ** 2 + fx[None, :] ** 2)
        lowpass = torch.exp(-0.5 * (kr / max(klim, 1.0)) ** 2)
        al, pf, den = [], [], []
        for i in range(0, len(members), 512):
            j = members[i:i + 512]
            ps, t, ctfp = _take(self.psi, j).to(dev), _take(self.offsets, j).to(dev), _take(self.ctf_p, j).to(dev)
            c = self._ctf(ctfp, fy, fx, self.box_a)
            y = self._fetch(j, dev, b) * torch.exp(1j * ph * (fx[None, None, :] * t[:, 0, None, None]
                                                                + fy[None, :, None] * t[:, 1, None, None]))
            g = rot_grid(-ps, b, 2 * b)
            al.append(F.grid_sample(upsample2(c * y, b)[:, None], g, align_corners=False)[:, 0])
            pf.append(F.grid_sample(upsample2(torch.sign(c) * y * lowpass, b)[:, None], g, align_corners=False)[:, 0])
            den.append(self._ctf(ctfp, fy, fx, self.box_a, ang_offset_deg=ps) ** 2)
        al, pf, den = torch.cat(al), torch.cat(pf), torch.cat(den)
        mask = soft_circle(b, self.radius_a / (self.box_a / b), 3.0, dev)
        X = (pf * mask).flatten(1)
        X = X - X.mean(0)
        _, _, V = torch.pca_lowrank(X, q=1, center=False, niter=4)
        proj = X @ V[:, 0]
        side = proj > proj.median()
        if side.sum() < 8 or (~side).sum() < 8:
            return None
        w = self._wien
        tau2f = w["tau2f"][big]
        out = []
        for m in (~side, side):
            num = torch.fft.rfft2(al[m].sum(0), norm="forward")
            dn = den[m].sum(0)
            ft = num * tau2f / (dn * tau2f + w["sig"]) * w["support"]
            out.append(ft_resize(self._postprocess(ft[None], b, center=False)[0][0], self.bmax))
        return out[0], out[1]
```

</details>

[celeris/engine.py lines 3478-3522 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/engine.py#L3478-L3522)

## Subtomogram particles

A TomoExtract job (or a tomography refinement, or a selection of either) can be the *Particles* of a 2D
classification. Each particle then enters as one 2D image: its tilt image nearest 0° (the lowest $|\mathrm{tilt}|$;
among equal tilts the first acquired, so the least dose), with that image's own CTF at the particle's depth. With
`tilt_images` $n > 1$ the $n$ tilt images nearest 0° (within 10° of the nearest one) are summed.

TomoExtract writes the premultiplied stacks of RELION 5: tilt image $t$ is $x_t = w_t^2 P_t + w_t n_t$, where
$w_t = s_t\, c_t\, d_t$ is the scale, the CTF and the dose weight. For such images the CTF of the model above is
$w^2$, which is never negative:

$$c_i(k) = s_i^2\, \sin^2\chi_i(k)\, e^{-B_i |k|^2 / 4}$$

where $B_i$ is the B-factor fitted by least squares to $\ln d_i^2$ up to Nyquist. Class averages are then
$\sum w^2 x / \sum w^4$ per frequency, which is the particle and not a CTF²-filtered average. For $n$ summed tilts the
table holds one CTF at the scale-weighted mean defocus, with scale $\sum s^2$ and the B-factor of the summed dose
weights. This is exact for one tilt and approximate for several, whose defoci differ by the depth term times
$\sin(\mathrm{tilt})$.

Projections of reconstructed subtomograms are not used. A subtomogram's missing wedge lies along the beam in the
tomogram frame, so a projection of it carries the wedge in a direction set by how the particle sits relative to the
beam, and 2D classes of such projections would sort the particles by wedge orientation as much as by structure. A
tilt image near 0° has no wedge: it is an ordinary projection of the particle.

The particle table keeps the tomography identifiers, so a Select of good classes is a particle input for TomoRefine3D,
TomoReconstructParticle and TomoExtract. Those jobs take the selected particles with the poses of the tomography job
behind the classification; the 2D alignments are not used.

<details><summary><code>celeris.tomo_class2d.TomoSource._read</code> · celeris/tomo_class2d.py:296 · 21 lines</summary>

```python
    def _read(self, js: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """(js, images (len(js), box, box) float32) of these source rows, all in one stack file."""
        import mrcfile
        from . import scratch
        tp = self.tp
        P, T = tp.particles, tp.tilts
        path = tp.stack_path(int(self.index[js[0]]))
        local = tp._local.get(path)
        if local is None:
            local = tp._local[path] = scratch.local_path(path)
        out = np.zeros((len(js), self.box, self.box), np.float32)
        with mrcfile.mmap(local, permissive=True, mode="r") as m:
            d = m.data if m.data.ndim == 3 else m.data[None]
            for a, j in enumerate(js):
                i = int(self.index[j])
                base = int(P["first"][i]) if tp.layout == "series" else 0
                fr = base + np.asarray(T["frame"])[self._rows[j]].astype(np.int64)
                out[a] = np.asarray(d[np.sort(fr)], np.float32).sum(0)
        if self.flip != 1.0:
            out *= self.flip
        return js, out
```

</details>

[celeris/tomo_class2d.py lines 296-316 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_class2d.py#L296-L316)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `n_classes` | 50 | $K$. More classes split views (and junk) more finely, each with fewer particles; 50-200 is usual. A class needs a few hundred particles to average out of the noise. |
| `min_per_class` | 250 | A small set gets fewer classes: $K$ = min(`n_classes`, particles / 250), at least 2; 0 always uses `n_classes`. On the crowded apoferritin set EMPIAR-10146 (2,658 picks), 50 and 20 classes sorted the particles by their neighbours (ring classes) while 10 classes gave a right ab initio map. |
| `max_res_a` | 0 | The finest resolution used in alignment and averages (0: the particles' Nyquist, but not finer than 6 Å). Finer is slower and on noisy data lets the alignment chase noise; 2D classes rarely need better than 6-8 Å. |
| `diameter_a` | 0 | The circular mask (0: 1.25 × the extraction's particle size; filament segments: 0.86 × the box, so the lattice stays in; particles imported without a particle size: 75 % of the box, with a warning). Too small cuts the particle, too large lets neighbours and noise into the alignment: on a 10,113-particle set (a particle of about 165 Å, 379 Å box) a 284 Å mask gave classes at 8.5 Å, a 160 Å mask at 6.5 Å. |
| `seeds` | 1 | > 1: independent repeats; each particle then gets the probability of landing in a good class across them (after a selection). |
| `n_iter` | 0 | Iterations (0: 25). The last full passes are counted in them. |
| `hard_pose` | auto | on: each particle counts at its best pose per class only; off: weighted over every pose; auto: on from 20,000 particles. |
| `keep_duplicates` | off | Keep particles picked twice (centres closer than half the picking diameter on one micrograph). Off removes them, since duplicates in different half sets inflate the class resolution. |
| `gpus` | auto | auto (one free GPU), any:2 (two free), all, or a list such as 0,2. |
| `scratch` | auto | Copy the particle stacks to the scratch disk: auto (when they are on another file system), on, off. |
| `stream` | off | Classify while Extract still runs: rounds on the particles so far (from 5,000, or 100 per class), each starting from the last round's classes, the final round on all particles. |
| `one_way` | off | Write the classes turned in plane to match the largest class, whose long axis is put horizontal; the particles' angles change by the same amount. |
| `invert` | auto | Contrast. auto: a project's stack as written (Extract stores protein white); particles from outside a project are judged from their unaligned average; no: as stored; yes: inverted. |
| `particle_scale` | off | Fit a contrast per particle for each hypothesis ($\max_a 2a\,CC - a^2 d = CC^2/d$), for variable stain or ice thickness. Off by default: on negative-stain data scored against a curated selection, full runs separated good from bad particles worse with it. |
| `helical`, `helical_psi_sigma_deg`, `helical_tube_a` | auto, 5°, 0 | Filament segments: a Gaussian prior (5°, cut at 3 standard deviations) on the in-plane angle about the traced direction, either polarity, and an optional band mask of this width along the filament ([Filaments: tracing, drawing and learning filaments](filaments)). |
| `membrane_psi_sigma_deg` | 0 | Particles picked on a membrane: a Gaussian prior on the in-plane angle that turns each particle's membrane normal straight up, so every class comes out upright with the outside up (10° for side views); 0: free. |
| `filament_groups` | 0 | > 1: filaments sorted into this many groups by how their segments spread over the classes (polymorphs; Pothula et al. 2019). |
| `tilt_images` | 1 | Subtomogram particles only: 1 = each particle's tilt image nearest 0°; $n$ = the sum of its $n$ tilts nearest 0° (within 10°). |
| `preserve_rare` | off | Validate small classes before replacing them, and keep the coarse class contributions outside the fine shortlist. Slower; for minority views or particle types (below). |
| `align_cap` | on | The final full passes align no finer than the online batches did. Off: they follow the classes' resolution, which gives sharper averages on binned data at about 40 % more time, but not better-separated classes. |
| `max_shift_a` | 16 Å | How far a particle may move per iteration: shifts are searched around its last offset, at most this far. |
| `max_trans_half` | 4 | At most this many shift steps each way (4: a 9 × 9 grid; the time grows with (2 × this + 1)²). |
| `trans_div` | 4 | The shift step is the alignment resolution divided by this. |
| `max_offset_a` | -1 | The total distance a particle may move from its pick (-1: a quarter of the mask diameter). |
| `trans_far_a` | 0 | Also search a sparse ring of shifts (every second step) out to this distance, so every class can reach its own best shift for the particle, not only the class that set the offset (-1: 0.12 × the mask diameter; 0: off). For look-alike classes whose centres sit apart on the same particle. |
| `precenter_a` | 0 | On its first visit, centre each particle within this distance on the rotational average of all classes (-1: 0.15 × the mask diameter; 0: off). For picks well off their particles' centres. |
| `psi_step_min`, `psi_step_max` | 2°, 15° | The finest and coarsest in-plane step. |
| `psi_factor` | 1 | The in-plane step relative to the resolution / diameter rule (below 1: finer). |
| `march_margin` | 0 | Align this many Fourier shells past each class's resolution estimate. Classes of few particles keep the estimate, and with it the alignment, coarse; a margin helps them but costs time and can fit noise on data of low signal-to-noise ratio. |
| `init_refs` | empty | Start chosen classes from images instead of averages of random particles: another job's class averages (119 for all, 119:10 or 119:10,9 for some) or an .mrc / .mrcs file (refs.mrcs:2,5, counted from 1). They are resampled, low-passed, power-matched and masked like the random starts. |
| `init_hold_iter` | 0 | Hold those starting classes for this many iterations: each stays its image, scaled per shell to what its particles support. 0: they evolve from the first iteration. |

The engine has more parameters, each with the measurement that set its default in a comment (`Params` in
celeris/engine.py); the job type does not expose them.

## Reading the results

- **The gallery**, sorted by size: each class shows its particle count, its mean largest posterior ("confidence")
  and its resolution (the first shell where its SSNR falls below 1). Good classes show secondary structure or at least
  sharp domains at a resolution near the alignment limit; junk classes are blobs, rings, stripes (carbon edges) or
  noise.
- **Predicted quality.** The gallery can sort the classes by a predicted quality, a score from 0 to 1 shown on each
  class with its reason in a few words ("sharp; centred; stands out from the background"). It is a logistic model on
  23 features of each class: its resolution, confidence and signal over noise, its particles' assignments (posteriors,
  in-plane angles, offsets) and its image (contrast against the ring outside the mask, straight edges, a single bright
  spot, size and centring at the mask, power at fine detail). Each feature is compared with the run's other classes.
  It was trained on 13,041 labelled classes. 10,006 classes came from 258 Class2D runs, where a class was good when
  enough of its particles lay on reference particle coordinates: 37 sets, public EMPIAR / CryoPPP entries and one
  of our data sets. 3,035 classes came from 75 runs that we labelled by hand, on public sets and on our own; the two
  sources weigh half each. Trained the same way with each set left out of both sources, it ranks the classes we
  labelled good above those we labelled bad with an AUC of 0.97 (the median over 29 sets of each set's mean per-run AUC). Sorting by
  it, the user needs a median of 2 changes (90th percentile 7) to reach their own selection from the best cut through the
  sorted gallery, against 4 (90th percentile 14) from the automatic Select's classes (66 runs). It is an order to look at,
  not a decision. The cut is the user's, and the Select job's automatic mode does not use it. A class of real
  particles the user does not want (a contaminant protein, the wrong complex) looks like a good class to the score
  and is not recognised as unwanted. Scores are computed when a Class2D finishes (seconds, on the CPU) and for an older
  job when its gallery is first opened; the API's `classes(sort="quality")` and the agent tools return them.
- **The log line per iteration** reports the alignment and reconstruction resolutions, the grids, the classes'
  resolution estimate, $\langle P_{max} \rangle$ (the mean largest posterior; near 1 = confident assignments) and the
  share of particles that changed class, which should settle to a few percent in the full passes.
- **The classes are a sorting tool, not a measurement.** Their resolution is an internal SSNR estimate, not a
  gold-standard FSC. Judge a selection by what it gives in 3D ([[Refine3D: gold-standard 3D refinement|refine3d]]).
- **The noise null and the signal column.** Images of pure noise also make classes, and their resolution looks like
  that of real classes (6,000 simulated noise images, box 64 at 3 Å per pixel: 6.9-14.8 Å), because each half of a
  class was aligned to the same reference (Henderson 2013). At the end of a run the last iteration is therefore
  repeated on up to 20,000 particles: each image, and a copy with its Fourier phases randomised and the particle mask
  applied again (the same power, no structure), is scored against the classes made from the other half of the
  particles. The per-class median of the difference in log-likelihood is the class's *signal* column (nats). Pure
  noise gave 0.5-5.9 nats per class; simulated particles at a signal-to-noise ratio of 0.05 gave 22-120 nats (6,000
  particles) and 12-73 nats (24,000); beta-galactosidase (EMPIAR-10204, 3,992 particles, 50 classes) gave 21-311 nats.
  When every class stays below 10 nats, the job warns that no class holds signal, and so does an automatic Select of
  its classes. The check costs three passes over at most 20,000 particles, 1-2 s on one GPU.
- **Repeats** (`seeds`) answer "is this particle reproducibly in a good class?" better than one run's posterior: a
  particle whose class changes between seeds is limited by noise.
- **With `preserve_rare`** the noise-null sample covers the small classes and both halves first, and reports a sample
  count and a lower signal estimate per class (diagnostics, not calibrated confidence intervals). An automatic Select
  then asks for an absolute support of 20 particles instead of 0.2 % of the stack, and marks classes below it for
  review: a low count alone is not evidence of junk. Measurements are in
  [the rare-particle benchmark](https://github.com/dzyla/celeris/blob/main/docs/class2d-rare-particles.md).

## Pitfalls

- **Small classes are not automatically junk**: a rare view is small. Big, blurry classes often collect the particles
  that fit nothing well.
- **A honeycomb or lattice pattern** around a compact class is noise the particles were aligned to. Use a smaller
  mask, a coarser `max_res_a`, or fewer classes.
- **Too many classes for the data**: with few particles per class, the classes sort particles by their neighbours or
  by noise. `min_per_class` lowers $K$ for small sets; set it to 0 only on purpose.
- **A mask that cuts the particle** (`diameter_a` too small) gives sharp-looking but truncated classes and poor 3D
  starts; one far too large lets neighbouring particles drive the alignment.
- **Confident is not correct**: a high maxprob says the particle fits its class, not that the class is right; a junk
  particle can be very sure of a junk class. A noise variance that is underestimated also makes every posterior too
  sharp.

## References

1. Sigworth FJ (1998) A Maximum-Likelihood Approach to Single-Particle Image Refinement. *Journal of Structural Biology* 122:328-339. [doi:10.1006/jsbi.1998.4014](https://doi.org/10.1006/jsbi.1998.4014)
2. Scheres SHW, Valle M, Nuñez R, Sorzano COS, Marabini R, Herman GT, Carazo JM (2005) Maximum-likelihood Multi-reference Refinement for Electron Microscopy Images. *Journal of Molecular Biology* 348:139-149. [doi:10.1016/j.jmb.2005.02.031](https://doi.org/10.1016/j.jmb.2005.02.031)
3. Scheres SHW (2012) A Bayesian View on Cryo-EM Structure Determination. *Journal of Molecular Biology* 415:406-418. [doi:10.1016/j.jmb.2011.11.010](https://doi.org/10.1016/j.jmb.2011.11.010)
4. Cappé O, Moulines E (2009) On-line expectation-maximization algorithm for latent data models. *Journal of the Royal Statistical Society Series B* 71:593-613. [doi:10.1111/j.1467-9868.2009.00698.x](https://doi.org/10.1111/j.1467-9868.2009.00698.x)
5. Yang Z, Fang J, Chittuluru J, Asturias FJ, Penczek PA (2012) Iterative Stable Alignment and Clustering of 2D Transmission Electron Microscope Images. *Structure* 20:237-247. [doi:10.1016/j.str.2011.12.007](https://doi.org/10.1016/j.str.2011.12.007)
6. Pothula KR, Smyrnova D, Schröder GF (2019) Clustering cryo-EM images of helical protein polymers for helical reconstructions. *Ultramicroscopy* 203:132-138. [doi:10.1016/j.ultramic.2018.12.009](https://doi.org/10.1016/j.ultramic.2018.12.009)
7. Henderson R (2013) Avoiding the pitfalls of single particle cryo-electron microscopy: Einstein from noise. *Proceedings of the National Academy of Sciences* 110:18037-18041. [doi:10.1073/pnas.1314449110](https://doi.org/10.1073/pnas.1314449110)
