# MapScore: particles against a map and against controls

## In plain words

Among the particles you picked there is always some rubbish: ice, dirt, empty places. Comparing each picture with a
map of the protein should find it. But in such noisy pictures almost everything looks a little like the map.

This step therefore gives every particle a scrambled twin, with the same brightness and noise but no shape. A real
particle fits the map better than the twins do, and rubbish does not. From the scores of all twins the program
estimates how likely each particle is to be a false one. You decide where to draw the line.

## The problem

Picking keeps junk: ice, carbon edges, aggregates, empty background. 2D classification removes most of it, but some
junk classes look like particles at low resolution and some good views land in noisy classes. A 3D map is a strong
test, since a real particle is a projection of it at some orientation, but a raw correlation score means little on its
own: at single-particle signal-to-noise ratios every image correlates with some projection, and high-contrast junk
correlates with any object of the right size. The score needs a null distribution, the scores of images that have no
structure. *Score particles against a map* asks of every particle image whether it looks more like a projection of
the map than an image with the same power spectrum but no structure does, and reads the answer as a false-positive
rate per particle, per micrograph and per 2D class. It is a selection tool: the job proposes, the user sets the
threshold and chooses the classes, and a Select job makes the choice. The method is Celeris's own and has not been
published; the references below support its statistical ingredients (the share of nulls, the local false discovery
rate, the score intervals), not this particle-scoring pipeline as a whole.

## The idea in simple terms

Each particle gets a twin: the same image with its Fourier phases scrambled. The twin keeps the particle's contrast, its
CTF rings and its noise level, but none of its structure, much as shuffling the words of a sentence keeps its letters
but not its meaning. Both are matched against projections of the map. Real particles beat their twins; junk and empty
background score like twins. The thousands of twins together show how high a structureless image can score by chance,
and every particle's score is read against them.

The picture leaves out one kind of junk: compact objects of the particle's size and shape, which have structure and
score like particles. Reading the results says how to catch them.

## The model

**Preparing an image.** On a working box with Nyquist a little past `res_a` (pixel res_a / 2.2), the particle is
phase-flipped (multiplied by the sign of its CTF, [[The contrast transfer function|ctf]]), low-passed to `res_a` (20 Å), and normalised to zero
mean and unit norm inside a circle of the particle's diameter. Its control is the same spectrum with every phase
replaced by those of white noise (Hermitian, so the inverse transform keeps all the power):

$$X^{\mathrm{ctrl}}(k) = |X(k)|\, e^{i \varphi(k)}$$

**Score.** The map's projections over `n_dirs` directions (150) at in-plane steps of `psi_step` (10°), low-passed
and normalised the same way ([[Projections and the central slice|projection]]), are correlated with the image by FFT; the score is the best normalised
correlation over projections $p$ and shifts $t$ of up to `shift_a` in x and y:

$$s = \max_{p,\, t} \sum_r \hat{x}(r)\, \hat{T}_p(r - t)$$

**Decoy.** A map's envelope alone already scores: a blob of the right size and contrast correlates with ice and carbon.
So each image is also scored against a decoy - the map with its phases randomised beyond `decoy_res_a` (80 Å), each
shell's amplitude kept - and the value that is thresholded is the difference, for particles and controls alike:

$$v = s_{\mathrm{map}} - s_{\mathrm{decoy}}$$

and $v_0$ the same difference for the control.

Without the decoy, classes of carbon edges and thick ice can score as well as the particles.

**Calibration.** With the controls' median $m_0$ and robust spread $\sigma_0$ (1.4826 MAD):

$$z = \frac{v - m_0}{\sigma_0}$$

$$p_{\mathrm{ctrl}} = \frac{\#\{v_0 \geq v\} + 1}{n_0 + 1}$$

over the $n_0$ controls; $p_{\mathrm{ctrl}}$ is the false-positive rate of a threshold at that score. The share of particles that look like
controls is estimated as $\pi_0 = P(p_{\mathrm{ctrl}} > 0.5) / 0.5$ (Storey's estimator at $\lambda$ = 0.5, Storey 2002), and
each particle's probability of being real is one minus the local false-discovery rate (Efron et al. 2001),

$$p_{\mathrm{real}}(z) = 1 - \pi_0 \frac{f_0(z)}{f(z)}$$

from smoothed histograms of the controls ($f_0$) and the particles ($f$), made non-decreasing in $z$. Real particles that score
like controls are counted in $\pi_0$, so with weak signal $\pi_0$ is too high and $p_{\mathrm{real}}$ too low: on a
simulated set of 75 % real particles at SNR 0.02, particles with $p_{\mathrm{real}}$ 0.1-0.3 were 73 % real, 0.5-0.7
87 %. Read $p_{\mathrm{real}}$ as a ranking and a lower bound, not as a probability. The default
threshold is the controls' $1 - $ `keep_fpr` quantile (5 % of structureless images pass); at a threshold the expected
share of structureless particles among those kept is $\pi_0 \cdot \mathrm{FPR} \cdot N / N_{\mathrm{kept}}$.

**Per 2D class.** A particle "fits" when $v$ beats the controls' `quantile` (0.99): by chance 1 % of anything does.
Per class of the particles' Class2D job, the share that fits gets a 95 % Wilson score interval (Wilson 1927). A class is proposed when
the interval's lower bound exceeds both `propose_over_chance` times the chance rate (10 × 1 %) and `propose_relative`
(0.4) times the median share of the 10 best classes - the share of real particles that fits depends on the SNR, so the bar is
relative to the data set's best. The proposals are a ranking aid, not a test: the intervals are not corrected for the
number of classes, and the null is structureless noise only (compact junk of the particle's size can pass, below).

## A worked example

On the whole particle stack of INX-6 (EMPIAR-10291; 230,472 particles, a Class2D with 80 classes), scored against a
refined map at the defaults, the default threshold kept 68 % of the particles of a manual 2D selection and 12.5 % of
those the selection had rejected. All 21 proposed classes were among the 25 that the manual selection kept (precision
1.00, recall 0.89 of the particles). On a simulated set at SNR 0.1 with 75 % structured images (50 % particles, 25 %
uniform spheres of the particle's diameter), `real_share` read 71 % and the reported false-discovery rate 3.0 % against
2.8 % true; the spheres passed the default threshold at 89 %, the particles at 48 %.

## The algorithm

1. Read the particles (all, or `max_particles` at random), the map (a class of a multi-class job), and the
   Class2D job the particles descend from.
2. Build the scorer: projections on the working box, rotated in plane, low-passed, normalised in the circle, their
   spectra kept on the GPU (refused when they would not fit). The same for the decoy.
3. For every batch of particles: prepare the images and their phase-randomised controls; score both against the map
   and the decoy.
4. Calibrate: $z$, $p_{\mathrm{ctrl}}$, $p_{\mathrm{real}}$, $\pi_0$, the default threshold.
5. Per class: shares that fit, Wilson intervals, the share above the default threshold, the proposed classes.
6. Write the table (uid, scores, controls, `z`, `p_control`, `p_real`, `fits`, class), `mapscore.png`, the summary;
   with `auto_select`, a Select job of the particles above the default threshold.

## In the code

Preparing a particle and its control: phase flip, low-pass, normalisation in the circle, random phases.

<details><summary><code>celeris.mapscore.Scorer.prepare</code> · celeris/mapscore.py:159 · 10 lines</summary>

```python
    def prepare(self, imgs: torch.Tensor, ctf: torch.Tensor, gen: torch.Generator):
        """Particles (n, box, box) and their CTF (n, 6) -> (phase-flipped, low-passed, normalised images; the same
        with random phases), both at the working box."""
        b = self.bw
        F = torch.fft.rfft2(imgs.float().to(self.dev), norm="forward")
        F = crop_half(F, b, b) if b < self.box else F
        F = F * torch.sign(ctf_2d(ctf.float().to(self.dev), self.optics, self.fy, self.fx, self.box_a)) * self.lp
        rnd = random_phases(F, b, gen)
        return (_norm(torch.fft.irfft2(F, s=(b, b), norm="forward"), self.m),
                _norm(torch.fft.irfft2(rnd, s=(b, b), norm="forward"), self.m))
```

</details>

[celeris/mapscore.py lines 159-168 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/mapscore.py#L159-L168)

The best correlation over all projections and small shifts, one FFT product per batch of templates:

<details><summary><code>celeris.mapscore.Scorer.score</code> · celeris/mapscore.py:170 · 8 lines</summary>

```python
    def score(self, x: torch.Tensor) -> torch.Tensor:
        """Best normalised correlation of each prepared image over all projections and shifts up to +-s px."""
        b, s, out = self.bw, self.s, []
        for i in range(0, len(x), self.chunk):
            c = torch.fft.irfft2(self.Ft[None] * torch.fft.rfft2(x[i:i + self.chunk])[:, None], s=(b, b))
            c = torch.roll(c, (s, s), (-2, -1))[..., :2 * s + 1, :2 * s + 1]
            out.append(c.amax((1, 2, 3)))
        return torch.cat(out)
```

</details>

[celeris/mapscore.py lines 170-177 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/mapscore.py#L170-L177)

Random phases that keep the Hermitian symmetry of a real image:

<details><summary><code>celeris.mapscore.random_phases</code> · celeris/mapscore.py:180 · 6 lines</summary>

```python
def random_phases(F: torch.Tensor, b: int, gen: torch.Generator) -> torch.Tensor:
    """F's amplitudes (n, b, b // 2 + 1) with random phases that keep Hermitian symmetry (those of a white-noise
    image), so irfft2 keeps all the power. Uniform phases drawn on the half spectrum broke it in the kx = 0 (and
    Nyquist) column, and irfft2 dropped part of that column's power."""
    ph = torch.angle(torch.fft.rfft2(torch.randn((F.shape[0], b, b), generator=gen, device="cpu")))
    return F.abs() * torch.exp(1j * ph.to(F.device))
```

</details>

[celeris/mapscore.py lines 180-185 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/mapscore.py#L180-L185)

From scores to $z$, $p_{\mathrm{ctrl}}$ and $p_{\mathrm{real}}$:

<details><summary><code>celeris.mapscore.calibrate</code> · celeris/mapscore.py:218 · 27 lines</summary>

```python
def calibrate(val, cval, fpr: float = 0.05, bins: int = 200) -> dict:
    """Particle scores against their controls (one phase-randomised copy per particle). z: the score in robust
    standard deviations of the controls (1.4826 MAD) from their median; p_control: the share of controls scoring at
    least as high (the false-positive rate of a threshold at that score); p_real: 1 - the local false-discovery rate
    pi0 f0(z) / f(z) - pi0 (share of particles indistinguishable from the controls) by Storey's lambda = 0.5, the
    densities from smoothed histograms, made non-decreasing in z; threshold: the controls' 1 - fpr quantile of z."""
    val, cval = np.asarray(val, np.float64), np.asarray(cval, np.float64)
    med = float(np.median(cval))
    sd = 1.4826 * float(np.median(np.abs(cval - med))) or float(np.std(cval)) or 1.0
    z, cz = (val - med) / sd, (cval - med) / sd
    cs = np.sort(cz)
    n0 = len(cs)
    p_ctrl = (n0 - np.searchsorted(cs, z, "left") + 1) / (n0 + 1)
    pi0 = float(np.clip(np.mean(p_ctrl > 0.5) / 0.5, 0.0, 1.0))
    lo, hi = np.percentile(np.concatenate([z, cz]), [0.1, 99.9])
    hi = max(hi, lo + 1e-6)
    edges = np.linspace(lo, hi, bins + 1)
    h1 = np.histogram(np.clip(z, lo, hi), edges)[0].astype(float)
    h0 = np.histogram(np.clip(cz, lo, hi), edges)[0].astype(float)
    k = np.exp(-0.5 * (np.arange(-6, 7) / 2.0) ** 2)
    f1 = np.convolve(h1, k, "same") / max(len(z), 1)
    f0 = np.convolve(h0, k, "same") / max(n0, 1)
    pr = _isotonic(1 - np.clip(pi0 * f0 / np.maximum(f1, 1e-12), 0, 1), np.maximum(h1, 1e-3))
    p_real = np.interp(z, 0.5 * (edges[1:] + edges[:-1]), pr)
    return dict(z=z.astype(np.float32), control_z=cz.astype(np.float32), p_control=p_ctrl.astype(np.float32),
                p_real=p_real.astype(np.float32), pi0=pi0, threshold=float(np.quantile(cz, 1 - fpr)), centre=med,
                scale=sd)
```

</details>

[celeris/mapscore.py lines 218-244 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/mapscore.py#L218-L244)

The per-class shares with their Wilson intervals:

<details><summary><code>celeris.mapscore.class_shares</code> · celeris/mapscore.py:188 · 13 lines</summary>

```python
def class_shares(cls: np.ndarray, fits: np.ndarray, chance: float) -> list[dict]:
    """Per class: particles, share that fits, its 95 % Wilson interval, and the share over the chance rate."""
    out = []
    for k in np.unique(cls):
        f = fits[cls == k]
        n, p = len(f), float(f.mean())
        z = 1.96
        d = 1 + z * z / n
        c = (p + z * z / (2 * n)) / d
        h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
        out.append(dict(cls=int(k) + 1, n=n, fit=round(p, 4), lo=round(c - h, 4), hi=round(c + h, 4),
                        over_chance=round(p / max(chance, 1e-9), 2)))
    return out
```

</details>

[celeris/mapscore.py lines 188-200 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/mapscore.py#L188-L200)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `res_a` | 20 | Resolution of the comparison (Å): low resolution carries the shape; finer adds noise and time. |
| `n_dirs` | 150 | Projection directions over the sphere; memory grows with it. |
| `psi_step` | 10 | The in-plane step (degrees). |
| `shift_a` | 10 | The largest shift searched around the box centre (Å), in whole pixels of the comparison grid (`res_a` / 2.2 Å each, not finer than the particles' pixel): rounded to the nearest pixel and at least one. |
| `diameter_a` | 0 | The circle the correlation is taken in (Å); 0 = the extraction's particle size. |
| `decoy_res_a` | 80 | Score against the map minus a decoy with the map's amplitudes and phases randomised beyond this resolution (Å); 0 = the map score alone. |
| `keep_fpr` | 0.05 | The default threshold: the score this share of controls reaches. |
| `quantile` | 0.99 | A particle "fits" for the class shares when it beats this quantile of the controls. |
| `propose_over_chance` | 10 | A proposed class's lower bound must exceed this multiple of the chance rate. |
| `propose_relative` | 0.4 | ... and this multiple of the median share of the 10 best classes. |
| `auto_select` | off | Make the Select job of the particles above the default threshold when finished. |
| `map_class` | 0 | The class map of a multi-class job (1-based); 0 = the map. |
| `max_particles` | 0 | Score a random subset of this size; 0 = all. |
| `seed` | 0 | Random seed for the subset and the random phases. |
| `gpus` | auto | The GPUs to use. |
| `scratch` | auto | Copy the particle stacks to the scratch disk first. |

## Reading the results

- The histogram of $z$ for particles against controls (on the job page, with a movable threshold): real particles
  form a shoulder or a second mode to the right of the controls.
- `real_share` ($1 - \pi_0$) is a lower bound on the share of particles that differ from the controls: $\pi_0$ counts
  every particle that scores like a control, and weak real particles do. A simulated set of 75 % real particles at
  SNR 0.02 read 26 to 30 %.
- `kept_share` is the share above the threshold; `fdr` the expected share of structureless images among those kept.
  Structureless means pure noise: compact junk of the particle's size and shape scores as real.
- Per class: the share that fits with its interval, the share kept, the proposal. A class of real particles sits far
  above the chance rate; a noise-attractor class at it.
- On simulated images (600 of each kind, signal-to-noise ratio about 0.1, 16 Å), 99 % of particles, none of the
  pure-noise images and 30 % of images of another globular object of the same size fit.
- Where it helps: junk that 2D selection left in (the worked example).

## Pitfalls

- **A set already cleaned in 2D.** On INX-6 after selection (99,618 particles) the 15 % removed were
  the weakest particles, not junk (they refine to 4.25 Å against 3.97 Å for a random 15k), and the kept set refines
  like a random subset of its size (3.68 against 3.67 Å), no better than keeping all (3.65 Å). Judge a selection by
  refining it, against a random subset of the same size.
- **Compact junk of the right size** scores as real; use the per-class shares and the 2D classes to catch it.
- **The score does not identify the protein.** At 16 to 20 Å it tells particle-like density of the right size from
  empty ice and noise, not one protein from another.

## References

1. Storey JD (2002) A Direct Approach to False Discovery Rates. *Journal of the Royal Statistical Society Series B* 64:479-498. [doi:10.1111/1467-9868.00346](https://doi.org/10.1111/1467-9868.00346)
2. Efron B, Tibshirani R, Storey JD, Tusher V (2001) Empirical Bayes Analysis of a Microarray Experiment. *Journal of the American Statistical Association* 96:1151-1160. [doi:10.1198/016214501753382129](https://doi.org/10.1198/016214501753382129)
3. Wilson EB (1927) Probable Inference, the Law of Succession, and Statistical Inference. *Journal of the American Statistical Association* 22:209-212. [doi:10.1080/01621459.1927.10502953](https://doi.org/10.1080/01621459.1927.10502953)
