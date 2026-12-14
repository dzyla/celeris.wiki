# Denoise: micrographs and tomograms for the eye

## In plain words

Pictures from an electron microscope look like a television without a signal. To protect the protein, so few electrons
are used that the noise hides almost everything.

This step trains a small neural network on your own pictures to remove much of the noise, so that you can see
particles, membranes and filaments. The cleaned pictures are for your eyes and for finding particles. They are never
used to compute a map, because a network can smooth away real detail or draw detail that is not there.

## The problem

A cryo-EM micrograph at a dose of 30 to 50 e⁻/Å² has a signal-to-noise ratio of order 0.1 at the scale of a particle;
a tomogram, whose dose is split over 40 to 60 tilts, has less. A low-pass filter (the micrograph panel's slider) raises
the signal-to-noise ratio by discarding everything finer than its cutoff, including the edges that define a particle's
shape. A denoiser should instead keep whatever detail the data support at each place and remove the rest, and without
a clean image to learn from. *Denoise micrographs / tomograms* (Denoise) trains a small convolutional network on the
data set itself, in a few minutes, and returns micrographs or tomograms in which particles, membranes and filaments
are easier to see.

The denoised images are for looking at and for segmentation. A network's output is a biased estimate of the image: it
suppresses what it cannot predict and can invent texture where the data are weak. Particle extraction,
reconstruction and refinement read the raw micrographs, and no particle job accepts a Denoise job as its input.
Pickers can take positions only from the denoised images: [[Pick in tomograms: template matching, spheres, filaments and a learned picker|tomopick]] searches denoised tomograms (`tomogram`
denoised), with its cut-off taken from a phase-randomised copy because the denoised tomogram's noise is no longer
independent from voxel to voxel, and Extract tilt stacks cuts the particles from the tilt images; [[Pick and ManualPick: finding particles on micrographs|pick]] and
[[DeepPick: learned particle picking|deeppick]] pick on a finished Denoise job's micrographs with `pick_on` denoised, and Extract cuts the particles from
the motion-corrected micrographs (measured on five data sets in [[Pick and ManualPick: finding particles on micrographs|pick]]).

## The idea in simple terms

Take two photographs of the same scene, each with its own grain. A network shown the first and asked to predict the
second cannot predict the grain of the second, because it is independent of everything in the first; the best it can
do is predict the scene. Training it this way on many pairs teaches it to remove grain without ever seeing a clean
picture (Noise2Noise, Lehtinen et al. 2018). A movie gives such pairs for free: the sum of its even frames and the sum
of its odd frames see the same specimen with independent shot noise (as in Topaz-Denoise, Bepler et al. 2020); a
tomogram gives the two half tomograms (as in cryo-CARE, Buchholz et al. 2019).

The picture leaves out that the two halves are not quite alike (dose weighting makes the odd frames' sum a slightly
attenuated copy of the even one), and that a network sees small patches and cannot measure each micrograph's CTF rings;
the model below corrects for both.

## The model

**Noise2Noise.** Let $x_1 = s + n_1$ and $x_2 = s + n_2$ be two images of the same signal $s$ with independent,
zero-mean noise. For any function $f$ of $x_1$ alone,

$$E\,|f(x_1) - x_2|^2 = E\,|f(x_1) - s|^2 + E\,|n_2|^2$$

because $n_2$ is independent of $x_1$ and of $s$. The second term does not depend on $f$, so minimising the squared
error against the *other noisy half* is, in expectation, the same as minimising it against the clean signal. The even
and odd frame sums of a movie meet these conditions closely: each frame's shot noise is independent, and both sums see
the same specimen, motion-corrected and dose-weighted with the same weights. The two half tomograms (reconstructed from
the even and the odd tilts' frame halves, TomoReconstruct `halves`) do too.

**Units.** Each image is put in *half-noise units*: minus its mean, divided by the noise standard deviation $\sigma$
of one half, measured as the root-mean-square power in the band 0.6-0.95 of Nyquist, where the signal is negligible
after dose weighting. A network trained in these units applies to any micrograph of similar dose and pixel size. The
full sum $f = x_1 + x_2$ is fed as $(f/2 - \bar f/2) / \sigma$: the same signal as a half with $1/\sqrt{2}$ of its noise.

**The image's own Wiener estimate.** A micrograph's signal spectrum depends on its defocus (the CTF rings), its
astigmatism and its ice. A convolutional network sees patches of 128 pixels and cannot measure those rings, so on its
own it learns one filter for all micrographs: on four of five public data sets a network without this input was
0.04 to 0.15 dB worse than a linear filter fitted shell by shell to each test micrograph separately (table below). The
2D network therefore also reads a linear estimate made from each image's own power spectrum
(Wiener 1949):

$$W(k) = \frac{S(k)}{S(k) + N}, \qquad S(k) = \max(\bar P(k) - N, 0)$$

with $\bar P$ the image's 2D power spectrum (its mean taken out first, so that a strip's offset does not leak into the
lowest shells) smoothed by a Gaussian of 2 Fourier pixels of the image's geometric-mean side (isotropic in physical
frequency on non-square images; astigmatic rings remain) and $N$ the white noise power per pixel: 1 for a balanced half
in half-noise units, 1/2 for the full sum $f/2$. The filter is a
function of the input half alone, so Noise2Noise holds. The network's output is this estimate plus a learned
correction (`wiener_input`).

**Network.** A U-Net (Ronneberger et al. 2015; 2D for micrographs, 3D for tomograms): two $3 \times 3$ (or
$3 \times 3 \times 3$) convolutions with leaky ReLU per level, average pooling down, nearest-neighbour upsampling and
concatenated skips up, no normalisation layers (the units already fix the scale), widths $w$, $2w$, $4w$, $4w$ from the
top level down. A network trained by the job (`start` scratch, and every tomogram network) has $w$ = 32 (2D) or 16 (3D)
and three poolings (`width`, `levels`); the general network has $w$ = 32 and four poolings. The output is the
Wiener estimate (2D) or the input (3D, and 2D networks without `wiener_input`) plus a learned correction whose last
layer starts at zero, so an untrained network returns that estimate or its input.

**Training.** Random patches (128 px in 2D, 64 voxels in 3D) from the training items, each step in both directions at
random (even to odd and odd to even), with the 8 rotations and mirrors of the square in 2D and, in 3D, only the
inversion through the centre (all three axes flipped: it maps $k$ to $-k$, and a real volume's missing wedge holds both,
so any wedge - an asymmetric tilt range, a tilted lamella - is kept; a single flip or a turn would mirror or move it). Adam, learning rate $3 \cdot 10^{-4}$ with a 200-step warm-up and a cosine
decay, the gradient norm clipped at 1, mixed precision on a GPU (the loss in float32), the step count from the time
budget (`step_timing`). For micrographs (`step_timing` auto, which is warm there) the time of a step is measured
between steps 30 and 80 and the steps left fill the time left - an estimate, within the 200-20,000 step limits: on an
otherwise idle RTX PRO 4500 Blackwell (median of 3 runs) the default 300 s from scratch ended at 20,000 steps after
189 s, and the 60 s of fine-tuning the general network (`start` general) 58 s. For tomograms (first) the step time
is measured over the first 30 steps from the start; they include the process's one-off GPU costs (kernel selection,
first allocations), and a job's training is its process's first GPU work, so the training stops early: 300 s on
tomograms trained 179 s on the same GPU (and 60 s of fine-tuning with `step_timing` first, 15 s).
Every 50 steps the network is scored on fixed patches of the left halves
(in x) of the held-out items, and the weights with the lowest loss there are the ones kept; the held-out estimate below
is measured on the right halves, which did not take part in that choice (when a half is narrower than a training
patch, both use the whole held-out data and the summary says the score is optimistic). A step whose loss or gradient is not finite is skipped; 20 in a
row put the best weights back with the learning rate halved (before any checkpoint: the weights it started from - the
general network's when fine-tuning). A network trained from scratch that is not finite, or that gained less than
0.2 dB over its start on the selection half (its input, or its Wiener estimate for a two-input network), is trained
once more with the next seed. Fine-tuning is not repeated: the general network itself is the fallback, kept when the
fine-tuned one does no better on the selection half. Micrographs are binned
(exact Fourier cropping) to about 3 Å per pixel by default (`apix_a` 0), where particles are 30-100 pixels across: the
cropped size is rounded to an even number of pixels, so the pixel is close to 3 Å rather than exactly 3 Å, and
micrographs whose pixel is already 3 Å or coarser keep their own sampling.

**The general network.** Celeris ships one network for micrographs, trained on the even / odd sums of 182 micrographs
of seven public data sets: EMPIAR-10204 (beta-galactosidase), EMPIAR-10025 (T20S proteasome), EMPIAR-10288 (CB1
receptor), EMPIAR-10673 (GLP-1 receptor), EMPIAR-10031 (MAVS filaments), EMPIAR-10146 (apoferritin) and EMPIAR-10389
(urease, two sessions), each drawn equally often, at 3 Å per pixel, with the Wiener input, for 100,000 steps of 16
patches. By default (`start` scratch) a job trains a new network on its own sums instead, and uses the general network
only for micrographs without movies, which it denoises as it is, with no held-out score. With `start` general (or
auto at 3 Å) a job starts from the general network: when its training items have even / odd sums, it is fine-tuned on
them for 60 s (`time_s` 0) at a learning rate of $10^{-4}$, and the fine-tuned network is kept only when it does better
than the general one on the selection half (below); only the network kept is scored on the held-out half, so the score
reported is not the larger of two. Fine-tuning takes seconds instead of minutes, but on some data sets the fine-tuned
network shows particles fainter (below).

**Noise that is not white.** Celeris dose-weights frames so that the squared weights sum to the frame count at every
frequency, which keeps the noise of a sum white; the network and its Wiener input assume white noise. Micrographs
written by other programs (imported without movies) are often weighted so that the weights themselves sum to one,
which keeps the signal and lets the noise rise with frequency: in EMPIAR-13339's MotionCorr micrographs (TMV) the power
below 0.3 Nyquist at 3 Å was 0.2 of the noise band's. The general network then took the rising noise for signal at
low frequencies and smoothed the filaments' layer lines away. For micrographs without even / odd sums the job therefore
measures the noise's shape: per radial shell the 20th percentile of the training micrographs' power spectra (the
signal changes from one micrograph to the next, the noise of one processing does not), relative to the noise band; a
shape that falls below 0.8 between 0.1 and 0.5 Nyquist is divided out of every micrograph (whitened) before the
network and multiplied back into its output, so the written micrograph keeps its own spectral balance (summary
`training.noise_shape`). White noise (EMPIAR-10291's micrographs, INX-6) is left as it is.

**Held-out estimate.** The last `held_out` training items are left out of the training (with `held_out` 0, or a
single training item, the last eighth of every training item in y is left out instead, so that there is always a
held-out score). For each, the network
denoises the even half, $d = f(x_1)$, and is compared with the odd half, which it never saw. From the identity above,

$$E\,|d - s|^2 = E\,|d - x_2|^2 - E\,|n_2|^2$$

and $E\,|n_2|^2 \approx \frac{1}{2} E\,|x_1 - x_2|^2$ (the two halves' noise is independent, and is made equal first,
as described below), so the error of the denoised half against the unknown truth, as
a fraction of the raw half's noise, is

$$r = \frac{E\,|d - x_2|^2 - 0.5\, E\,|x_1 - x_2|^2}{0.5\, E\,|x_1 - x_2|^2}$$

reported with its gain $-10 \log_{10} r$ dB. On synthetic data with a known truth this estimate agrees with the true
ratio within 0.1. The score is the mean of both directions ($f(x_1)$ against $x_2$ and $f(x_2)$
against $x_1$): dose weighting gives each odd frame the weight of the even frame before it times $e^{-a/2}$ ($a$ the
dose per frame over the critical exposure at that frequency), so the odd sum is the even sum attenuated at high
frequency - on T20S the odd half's noise power in the noise band was 0.87 of the even half's - and one direction alone
is biased (for one network on one T20S micrograph the single-direction estimates read 18.1 dB from even to odd and
8.1 dB from odd to even; neither is a valid gain). The mean of
the two cancels the noise difference, but not the signal's: the odd half's expected image is the even half's attenuated
by $r(k) = W_{odd} / W_{even}$, so Noise2Noise's target differs between the directions (about 10 % at 6 Å for 40
frames, 18 - 32 % for an 8-frame tilt movie). The job therefore balances the halves first (`balance_halves`): their power
ratio is $r^2$ at every frequency, signal or noise alike (exactly for an even frame count), so $x_1 \sqrt{r}$ and
$x_2 / \sqrt{r}$ hold the same signal and the same noise, measured from the pair's own radial power spectra. The job also reports the Fourier ring (shell) correlation of $d$ with $x_2$
beside that of $x_1$ with $x_2$, in a low band (above 40 Å) and a middle band (40 - 8 Å). A per-shell linear filter
cannot change this correlation; a gain shows that the network uses information across frequencies and positions. A
denoiser also suppresses fine detail it cannot predict, which lowers the correlation at high frequency even where the
error against the truth falls.

## A worked example

Figure 1 is the simulated micrograph of the [[Pick and ManualPick: finding particles on micrographs|pick]] page (160 Å particles at a per-pixel signal-to-noise ratio of
0.01), Fourier-binned to 3 Å per pixel and treated as a full sum. A Gaussian low-pass shows the particles as blurred
blobs among blobs of noise of the same size. The micrograph's own Wiener estimate, which weighs each frequency by the
signal its power spectrum shows above the white noise, is sharper. The general network, which corrects that estimate,
removes most of the remaining grain; it was trained on real micrographs and has never seen this kind of simulated
particle.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/denoise-example.png"><img src="figures/denoise-example.light.png" alt="Figure 1" width="100%"></picture>

*Figure 1.* A 1,024 Å square of a simulated micrograph (160 Å particles, 300 kV, 1.5 µm defocus, per-pixel signal-to-noise ratio 0.01 at 2 Å per pixel) binned to 3 Å per pixel: as recorded, low-passed by a Gaussian with half its amplitude at 20 Å, its own Wiener estimate (`celeris.denoise.wiener_filter`) and the output of the general network shipped with Celeris (`celeris.denoise.apply_net`, no fine-tuning).


## The algorithm

1. The items: the micrographs of a MotionCtf job (only those a Curate, Starred or BestMicrographs job accepts, with
   `curate`), or the tomograms of a TomoReconstruct job.
2. The training pairs. Micrographs: the even / odd sums the MotionCtf job kept (`keep_halves`, the first 64
   micrographs by default, at 2 Å per pixel), else the job reads the training movies again and makes them.
   Tomograms: the two half tomograms. Half tomograms made from the even and odd *tilts* are refused: each holds every
   other plane of the tilt series, so at high frequency they no longer share their signal, and a network that deletes
   that band would score as perfect.
3. Train (or load the network of `network`, or a resumed job's own): a new network on the first 50 micrographs (48
   trained, 2 held out; `train_items`, `held_out`) or 20 tomograms, or the general network fine-tuned (`start`); the
   held-out scores and figure; the network is saved with the job. With fewer items the job trains on those there are.
4. Denoise every item (`apply`) from the full sum or the full tomogram, tiled with overlap. The outputs are float16
   MRC files, with a preview per micrograph on the same pixel grid as the raw preview, so that the micrograph panel can
   show the two side by side or split by a divider.
5. The micrograph panel's *Denoised* switch, where no Denoise job of the micrographs exists, makes two jobs at once:
   a quick pass (a job labelled quick: `start` general, 4 training micrographs, 20 s), which shows denoised
   micrographs within about a minute and denoises them as they come until 50 exist, and the full job with the default
   settings, which the queue starts once 50 micrographs exist or the input has ended. The full job's pictures replace
   the quick ones as it makes them.
   Until a job has a picture of the micrograph on the screen, and while no job is denoising these micrographs, the
   dashboard denoises that micrograph and the next one on its CPU with the general network as it is (one worker
   process at a lower priority, at most 8 threads, no GPU; at most two micrographs per viewer, a newer request
   replacing the older): normalised as a full sum, the network applied, written as the preview picture in the
   motion correction job's `CpuDenoised` cache folder. A job's picture is always shown in its place once it exists.
6. Beside a running motion correction, the queue starts the job once its training micrographs exist (50 by default:
   at one micrograph every 20-60 s of collection, 17-50 minutes after the session starts), so that it holds no GPU
   while it waits for them; beside a running tomogram reconstruction it starts at the first tomogram and waits for its
   training tomograms. Either way it denoises what is there and checks for new micrographs or tomograms until its
   input ends, holding its GPU until then, as other jobs that follow a running input do. A job that trains nothing
   (`network` given, or resumed with its own network) starts at the first micrograph. On a cluster lane the job is
   not started beside a running input; it starts when the input has ended. A stopped job resumes: its network and its finished items are kept.

## In the code

Each micrograph's own Wiener estimate, the network's second input:

<details><summary><code>celeris.denoise.wiener_filter</code> · celeris/denoise.py:230 · 19 lines</summary>

```python
def wiener_filter(x: torch.Tensor, smooth_px: float = 2.0, noise: float = 1.0) -> torch.Tensor:
    """A linear estimate of the signal in an image in half-noise units (2D) from its own power spectrum: the 2D power
    spectrum smoothed by a Gaussian of smooth_px Fourier pixels (so CTF rings and astigmatism stay), less white noise
    of power `noise` per pixel (1 for a half; 1 / 2 for a full sum's (f / 2)), gives the signal power S and the
    weights S / (S + N) - a Wiener filter that follows each micrograph's defocus and ice. The mean is kept."""
    xf = x.float()
    mu = xf.mean()                                   # (the mean out first: its power in the DC term would leak into
    X = torch.fft.fft2(xf - mu, norm="ortho")        # the lowest shells by the smoothing - a held-out strip's mean)
    P = X.abs() ** 2
    h, w = x.shape
    L = math.sqrt(h * w)                             # the kernel isotropic in physical frequency (non-square images:
    ky = torch.fft.fftfreq(h, device=x.device)[:, None] * L     # smooth_px Fourier pixels of the geometric-mean side)
    kx = torch.fft.fftfreq(w, device=x.device)[None, :] * L
    g = torch.exp(-0.5 * (ky ** 2 + kx ** 2) / smooth_px ** 2)      # the kernel on the spectrum's own grid
    g = g / g.sum()
    Ps = torch.fft.ifft2(torch.fft.fft2(P) * torch.fft.fft2(g)).real.clamp_min(0)   # circular smoothing of P
    S = (Ps - noise).clamp_min(0)
    W = S / (S + noise)
    return torch.fft.ifft2(X * W, norm="ortho").real + mu
```

</details>

[celeris/denoise.py lines 230-248 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/denoise.py#L230-L248)

Training: the two directions, the augmentation, the learning-rate schedule, the checkpoint chosen on the selection
half, the skipped steps:

<details><summary><code>celeris.denoise.train</code> · celeris/denoise.py:550 · 142 lines</summary>

```python
def train(net: UNet, pairs: list, val_pairs: list, dev, patch: int, batch: int, time_s: float, steps: int = 0,
          seed: int = 0, log=print, progress=None, lr: float | None = None, loss: str = "l2", augment: bool = True,
          groups=None, warm: int = WARM_STEPS, val_every: int = 50, val_patches: int = VAL_PATCHES,
          spill_dir: str = "", timing: str = "first") -> dict:
    """Noise2Noise training of net (in place) on `pairs` [(even, odd)] in half-noise units: MSE of the prediction from
    one half against the other, Adam with a warm-up (WARM_STEPS) and a cosine decay over the run, the gradient norm
    clipped at GRAD_CLIP; steps 0 = as many as time_s allows (between MIN_STEPS and MAX_STEPS), the step time
    measured (timing) "first": over the first TIMING_STEPS[0] steps from the start - which hold the process's one-off
    GPU costs (kernel selection, the first allocations), so a job's first training ran 13-62 % of its time_s;
    "warm": between steps TIMING_STEPS[0] and [1], the steps left from the time left. A fixed set of held-out patches
    (val_pairs) gives the loss curve every 50 steps, and the weights with the lowest held-out loss are the ones
    kept. Mixed precision (float16 with loss scaling) on a GPU, the loss in float32; a step whose loss or gradient
    is not finite is skipped, and STALL_STEPS of them in a row put the best weights back with the learning rate
    halved. Returns the history (hist["finite"]: the kept network is finite)."""
    torch.manual_seed(seed)
    LR = lr if lr else globals()["LR"]              # this run's rate (the module's LR when none is given)
    data = _Pairs(pairs, net.dim, dev, patch, seed, groups=groups, augment=augment, inputs=net.inputs,
                  spill_dir=spill_dir)
    val = None
    if val_pairs:
        vd = _Pairs(val_pairs, net.dim, dev, patch, seed + 1, inputs=net.inputs)
        n_val = max(8, int(val_patches))
        vb = [vd.batch(8) for _ in range(max(1, n_val // 8))]
        val = (torch.cat([v[0] for v in vb]), torch.cat([v[1] for v in vb]))
    net.train()
    opt = torch.optim.Adam(net.parameters(), lr=LR)
    lossf = F.mse_loss if loss == "l2" else F.l1_loss
    scaler = torch.amp.GradScaler(dev.type if gpu.is_gpu(dev) else "cpu", enabled=gpu.is_gpu(dev))
    total = int(steps) if steps else None
    hist = dict(step=[], train=[], val=[], t=[], val_raw=None, skipped=0, restored=0, best_step=None)
    if val is not None:
        hist["val_raw"] = float(((val[0][:, :1] - val[1]) ** 2).mean())
    t0 = time.time()
    run, n_run, it = 0.0, 0, 0
    est_at, every = 30, int(val_every)
    lr_scale, bad_run = 1.0, 0
    best = dict(val=math.inf, state=None, step=None)
    start_state = {k: v.detach().clone() for k, v in net.state_dict().items()}

    def lr_at(i):
        tot = total or max(MIN_STEPS, 10 * warm)
        w = min(1.0, (i + 1) / max(1, min(warm, max(1, tot // 5))))
        return LR * lr_scale * w * (0.02 + 0.98 * 0.5 * (1 + math.cos(math.pi * min(1.0, i / tot))))

    def val_loss():
        if val is None:
            return None
        net.eval()
        with torch.no_grad(), _autocast(dev):
            ls = [float(((net(val[0][i:i + 8]).float() - val[1][i:i + 8]) ** 2).mean()) for i in range(0, len(val[0]), 8)]
        net.train()
        return float(np.mean(ls))

    def finite_net():
        return all(bool(torch.isfinite(p).all()) for p in net.parameters())

    def snapshot():
        return {k: v.detach().clone() for k, v in net.state_dict().items()}

    def restore(why):
        nonlocal opt, lr_scale, bad_run
        if best["state"] is not None:
            net.load_state_dict(best["state"])
        else:                                        # nothing good yet: the weights it started from (the identity
            net.load_state_dict(start_state)         # start of a new network, the general one when fine-tuning)
        lr_scale *= 0.5
        opt = torch.optim.Adam(net.parameters(), lr=LR * lr_scale)
        bad_run = 0
        hist["restored"] += 1
        log(f"[denoise] step {it}: {why}; back to the weights of step {best['step'] or 0}, learning rate x {lr_scale:g}")
    while True:
        for g in opt.param_groups:
            g["lr"] = lr_at(it)
        x, y = data.batch(batch)
        with _autocast(dev):
            pred = net(x)
        loss = lossf(pred.float(), y)
        opt.zero_grad(set_to_none=True)
        it += 1
        if not bool(torch.isfinite(loss)):           # (a float16 forward pass that overflowed): no step
            hist["skipped"] += 1
            bad_run += 1
            why = "a loss"
        else:
            scaler.scale(loss).backward()
            scaler.unscale_(opt)
            gn = torch.nn.utils.clip_grad_norm_(net.parameters(), GRAD_CLIP)
            scale0 = scaler.get_scale() if scaler.is_enabled() else None
            if scaler.is_enabled() or bool(torch.isfinite(gn)):
                scaler.step(opt)                     # (the scaler skips it itself when gn is not finite)
            scaler.update()
            if not bool(torch.isfinite(gn)):
                hist["skipped"] += 1
                if scale0 is None or scaler.get_scale() < 2 ** -10:   # not just the loss scale settling
                    bad_run += 1
                why = "a gradient"
            else:
                bad_run = 0
                run += float(loss.detach())
                n_run += 1
        if bad_run >= STALL_STEPS:
            restore(f"{bad_run} steps in a row with {why} that is not finite")
        if total is None and timing == "warm" and it == TIMING_STEPS[0]:
            gpu.synchronize(dev)
            t_warm = time.time()
        if total is None and (it == est_at if timing != "warm" else it == TIMING_STEPS[1]):
            gpu.synchronize(dev)
            now = time.time()
            dt = (now - t_warm) / (TIMING_STEPS[1] - TIMING_STEPS[0]) if timing == "warm" else (now - t0) / it
            total = planned_steps(time_s, it, now - t0, dt)
            log(f"[denoise] {dt * 1000:.0f} ms a step (batch {batch}, patch {patch}): {total} steps in about "
                f"{total * dt:.0f} s")
        if it % every == 0 or (total is not None and it >= total):
            v = val_loss()
            if v is not None and not math.isfinite(v):
                v = None
                if not finite_net():
                    restore("the weights are not finite")
            elif v is not None and v < best["val"]:
                best.update(val=v, state=snapshot(), step=it)
            hist["step"].append(it)
            hist["train"].append(run / n_run if n_run else None)
            hist["val"].append(v)
            hist["t"].append(round(time.time() - t0, 1))
            run, n_run = 0.0, 0
            if progress is not None and total:
                progress(min(it, total), total)
        if total is not None and it >= total:
            break
        if not steps and time.time() - t0 > 1.5 * time_s + 30:     # a slower GPU than the first steps said
            log(f"[denoise] stopped at {it} steps: over the time budget")
            break
    if best["state"] is not None:
        net.load_state_dict(best["state"])
        hist["best_step"] = best["step"]
    net.eval()
    hist["finite"] = finite_net()
    hist["steps"] = it
    hist["seconds"] = round(time.time() - t0, 1)
    if hist["skipped"] or hist["restored"]:
        log(f"[denoise] {hist['skipped']} steps skipped (not finite), {hist['restored']} restarts from the best weights")
    return hist
```

</details>

[celeris/denoise.py lines 550-691 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/denoise.py#L550-L691)

The held-out score of both directions, in units of one half's noise:

<details><summary><code>celeris.denoise.heldout_scores</code> · celeris/denoise.py:816 · 41 lines</summary>

```python
def heldout_scores(net: UNet, val_pairs: list, dev, apix: float, tta: bool = False) -> dict:
    """For each held-out pair: the denoised even half against the raw odd half (and the other way), as the module
    docstring says - error_ratio = E|D(h1) - s|^2 / E|n|^2 estimated from E|D(h1) - h2|^2 - E|h2 - s|^2 with
    E|h2 - s|^2 = E|h1 - h2|^2 / 2, gain_db = -10 log10(error_ratio), and the shell correlations FRC(D(h1), h2) /
    FRC(h1, h2) averaged over the items (frequencies as 1/Å)."""
    if not val_pairs:
        return {}
    ratios, fd, fr, items, ccs = [], [], [], [], []
    for e, o in val_pairs:
        de, do = apply_net(net, e, dev, tta=tta), apply_net(net, o, dev, tta=tta)
        e, o = e.float().cpu(), o.float().cpu()
        raw = float(((e - o) ** 2).mean())
        n2 = 0.5 * raw
        err = 0.5 * (float(((de - o) ** 2).mean()) + float(((do - e) ** 2).mean())) - n2
        r = max(err, 1e-6 * n2) / n2 if math.isfinite(err) else math.inf
        ratios.append(r)
        ccs.append(float(torch.corrcoef(torch.stack([de.flatten(), e.flatten()]))[0, 1]))
        k, c1 = shell_correlation(de, o)
        _, c2 = shell_correlation(do, e)
        _, c0 = shell_correlation(e, o)
        fd.append(0.5 * (c1 + c2))
        fr.append(c0)
        fin = math.isfinite(r)
        items.append(dict(error_ratio=round(r, 4) if fin else None, gain_db=round(-10 * math.log10(r), 2) if fin else None))
    fd, fr = np.mean(fd, 0), np.mean(fr, 0)
    k_a = k * 0.5 / apix                              # x Nyquist -> 1/Å
    r = float(np.mean(ratios))

    def band(c, lo_a, hi_a):
        m = (k_a >= 1 / lo_a) & (k_a <= 1 / hi_a)
        return round(float(np.mean(c[m])), 4) if m.any() else None
    hi = max(2 * apix * 1.05, 2 * apix)
    lo_band = (200.0, 40.0) if apix < 8 else (500.0, 100.0)
    mid_band = (40.0, max(hi, 8.0)) if apix < 8 else (100.0, hi)
    fin = math.isfinite(r)
    return dict(error_ratio=round(r, 4) if fin else None, gain_db=round(-10 * math.log10(r), 2) if fin else None,
                items=items, cc_input=round(float(np.mean(ccs)), 5) if np.isfinite(np.mean(ccs)) else None,
                frc_k=np.round(k_a, 5).tolist(), frc_denoised=np.round(fd, 4).tolist(), frc_raw=np.round(fr, 4).tolist(),
                bands=dict(low=list(lo_band), mid=list(mid_band)),
                frc_low=dict(raw=band(fr, *lo_band), denoised=band(fd, *lo_band)),
                frc_mid=dict(raw=band(fr, *mid_band), denoised=band(fd, *mid_band)))
```

</details>

[celeris/denoise.py lines 816-856 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/denoise.py#L816-L856)

Denoising a whole image or volume in overlapping tiles:

<details><summary><code>celeris.denoise.apply_net</code> · celeris/denoise.py:418 · 47 lines</summary>

```python
@torch.no_grad()
def apply_net(net: UNet, x: torch.Tensor, dev, tile: int | None = None, overlap: int | None = None,
              tta: bool = False, noise: float = 1.0) -> torch.Tensor:
    """The network on a whole image / volume x (normalised; any device), tiled with overlap (each tile's border of
    `overlap` thrown away), reflection-padded at the edges; a tile whose float16 pass overflows is run again in float32.
    tta: the mean of the network over the 8 symmetry operations (symmetry_ops: each applied to the input, the output
    turned back), 8x the time. noise: the input's noise level in half-noise units (two-input networks: net_input).
    Returns float32 on the CPU."""
    if tta:
        out = None
        for fw, bw in symmetry_ops(net.dim):
            y = bw(apply_net(net, fw(x), dev, tile, overlap, noise=noise))
            out = y if out is None else out.add_(y)
        return out.div_(len(symmetry_ops(net.dim)))
    dim = net.dim
    m = net.multiple
    if tile is None:
        tile = tile_size(net, dev, x.shape)
    if overlap is None:
        overlap = max(m, (min(tile // 6, 32 if dim == 2 else 16) // m) * m)
    shape = tuple(x.shape)
    tiles, cores, pads = [], [], []
    for n in shape:                                   # per axis: tile, core and how many
        t = min(tile, ((n + 2 * overlap + m - 1) // m) * m)
        c = t - 2 * overlap
        k = max(1, math.ceil(n / c))
        tiles.append(t)
        cores.append(c)
        pads.append((overlap, k * c - n + overlap))
    xin = net_input(net, x.to(dev) if net.inputs > 1 else x, noise).cpu()[None]
    pad = [p for lr in reversed(pads) for p in lr]
    mode = "reflect" if all(max(p) < n for p, n in zip(pads, shape)) else "replicate"
    xin = F.pad(xin, pad, mode=mode)
    out = torch.empty(shape, dtype=torch.float32)
    counts = [math.ceil(n / c) for n, c in zip(shape, cores)]
    for idx in np.ndindex(*counts):
        src = tuple(slice(i * c, i * c + t) for i, c, t in zip(idx, cores, tiles))
        blk = xin[(slice(None), slice(None)) + src].to(dev, non_blocking=True)
        with _autocast(dev):
            y = net(blk)
        y = y.float()[0, 0]
        if not bool(torch.isfinite(y).all()):        # float16 overflow in the activations: this tile in float32
            y = net(blk.float()).float()[0, 0]
        core = tuple(slice(overlap, overlap + min(c, n - i * c)) for i, c, n in zip(idx, cores, shape))
        dst = tuple(slice(i * c, i * c + min(c, n - i * c)) for i, c, n in zip(idx, cores, shape))
        out[dst] = y[core].cpu()
    return out
```

</details>

[celeris/denoise.py lines 418-464 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/denoise.py#L418-L464)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `apix_a` | 0 | Working pixel or voxel size (Å): images are Fourier-binned to it. 0: 3 Å for micrographs, the tomogram's own voxel for tomograms. |
| `train_items` | 0 | The first this many micrographs or tomograms train the network (the held-out ones among them); 0: 50 micrographs (48 trained, 2 held out), 20 tomograms. Motion correction keeps the even / odd sums of its first 64 micrographs. |
| `held_out` | 2 | Of those, this many are kept out of the training to measure the gain; 0 (or a single item): the last eighth of every training item instead. |
| `start` | scratch | scratch: a new network on the job's sums (the shipped network as it is for micrographs without movies); general: the shipped network, fine-tuned on the job's sums (or as it is without them); auto: general at 3 Å, scratch at any other `apix_a`. Tomograms always train from scratch. Scratch is the default because it shows particles the fine-tuned network dims on some data sets (below). |
| `no_halves` | general | Micrographs without even / odd sums (imported without movies): general (the shipped network denoises them as it is) or fail. |
| `time_s` | 0 | Training time (s); 0: 300 s from scratch for micrographs (or 20,000 steps, if sooner), 150 s when `start` auto or general falls back to a new network at another pixel size, 60 s fine-tuning the general network, 300 s for tomograms. |
| `step_timing` | auto | How `time_s` becomes a step count: warm (the step time measured after the first steps, so the training takes about `time_s`), first (measured from the start, start-up costs included, so the training stops early); auto: warm for micrographs, first for tomograms. |
| `steps` | 0 | Training steps; 0: as many as `time_s` allows. |
| `patch_px`, `batch` | 0, 0 | Training patch (pixels per side) and patches per step; 0: 128 and 16 (2D), 64 and 4 (3D). |
| `width`, `levels` | 0, 0 | A new network's channels at its first level and its poolings; 0: 32 (2D) or 16 (3D), and 3. |
| `wiener_input` | on | Micrographs: the network also reads each micrograph's own Wiener estimate and corrects it. |
| `balance_halves` | on | The even and odd halves made alike frequency by frequency before training and scoring. |
| `tta` | off | Denoise each item in every orientation that keeps it valid (8 in 2D, 2 in 3D) and average: +0.02 to 0.03 dB held out on T20S and beta-galactosidase, at 8 times the time. |
| `inference` | auto | full (the full sum or tomogram), halves (tomograms only: both halves, the two results averaged); auto: full. |
| `network` | 0 | An earlier Denoise job whose network is used without training (same kind of item and working pixel). |
| `apply` | all | all, new (only items the `network` job has not denoised), training (only the training items, a quick look). |
| `curate` | 0 | A Curate, Starred or BestMicrographs job: only the micrographs it accepts. |
| `seed` | 0 | Random seed of the training (a network trained from scratch that diverges or learns nothing is trained once more with seed + 1). |
| `gpus` | auto | The GPU the queue runs the job on. |

## Reading the results

The figure shows a held-out item's even half raw, low-passed, denoised, and its odd half; the shell correlations; and
the training and held-out loss against the noise floor of one half. The held-out loss should settle above the floor;
the gap between the loss and the floor is the remaining error against the truth. A training loss well below the
held-out loss means the network has memorised its training items (train on more items, or for less time).

The job fails, and writes nothing, when a denoised item is not finite. It warns when the network learned nothing
(held-out gain below 0.2 dB with both seeds): the output is then the input rescaled. The summary's `training.attempts`
lists each seed's gain, the steps skipped and the restarts.

**How well it works.** Movies of five public data sets were motion-corrected with every even / odd sum kept, 40 movies
spread over each data set (20 for T20S); every network was trained on the first 18 (14) micrographs and scored on the
last 6, which no network saw, at 3 Å per pixel. Held-out gain in dB (both directions, as the job reports it):

| | EMPIAR-10204 | EMPIAR-10025 | EMPIAR-10288 | EMPIAR-10673 | EMPIAR-10031 | mean |
|---|---|---|---|---|---|---|
| best Gaussian low-pass (no learning) | 8.87 | 9.67 | 9.78 | 9.01 | 8.99 | 9.26 |
| linear filter fitted to each test micrograph | 9.80 | 9.98 | 10.22 | 9.60 | 9.70 | 9.86 |
| no Wiener input, own micrographs, 150 s | 9.66 | 10.23 | 10.18 | 9.49 | 9.64 | 9.84 |
| Wiener input, own micrographs, 150 s | 9.83 | 10.30 | 10.25 | 9.56 | 9.68 | 9.92 |
| shipped general network as it is (no training) | 9.61 | 10.33 | 10.28 | 9.57 | 9.70 | 9.90 |

The shipped general network's row is the network in the package (docs/training.md), its checkpoint chosen on micrographs outside these test sets. The "linear filter fitted to each test micrograph" is an oracle: it is fitted on the very micrograph it is scored on.
The general network's mix included other micrographs of these data sets. On a data set left out of the mix altogether
(EMPIAR-10673, the only K3 detector, against a general network trained on the other five): as it is 9.53 dB, fine-tuned
for about a minute 9.57 dB, a Wiener-input network from scratch on its own 18 micrographs 9.56 dB. Topaz-Denoise's
pretrained networks were not scored in this comparison.

A second comparison used eight other EMPIAR entries, of which only 10025 and 10031 were in the general network's
mix: per entry 18 training micrographs and 16 test micrographs that no network saw, two seeds per variant, at 3 Å. On
the five entries held out for the decision (10028, 10216, 10345, 10444, 10671) the general network fine-tuned for 60 s
(mean of two seeds) gave 8.44, 10.53, 13.80, 8.64 and 9.82 dB, and no other network did better on all five by more
than its run-to-run spread. A
residual U-Net (48 channels, four poolings), twice the training time, 48 training micrographs, patches of 256, a
Charbonnier loss and random partitions of the frames into halves (eight frame groups, nine partitions per movie)
stayed within 0.06 dB of it on three development entries (10025, 10031, 10097), and 48 micrographs from scratch for
300 s with `step_timing` warm (the default) gained 0.03-0.10 dB on the held-out ones at 189 s of training instead of
15 s (the general network fine-tuned with `step_timing` first, as measured); networks of NAFNet blocks (Chen et al. 2022) were 0.06-0.20 dB below in the same time. A
network trained on single halves by Neighbor2Neighbor (Huang et al. 2021), which needs no pairs, lost 0.6-6.4 dB, and
Topaz-Denoise's pretrained network (Bepler et al. 2020, `unet`, with its own normalisation, applied at 3 Å) lost
0.8-1.6 dB. The general network as it is, without fine-tuning, lost 0.05-0.91 dB on these entries.

Eleven micrographs of tobacco mosaic virus (EMPIAR-13339) imported without movies had noise that rose with frequency;
the noise shape was found and whitened, the general network denoised them at 0.32 s each, and the filaments' layer
lines remain.

Denoised micrographs are for viewing; the picking jobs read the raw micrographs. On two picking-benchmark sets
(beta-gal, T20S) the average precision of the blob picker on micrographs denoised by the general network fell (0.577
to 0.570, 0.542 to 0.423), as did DeepPick's general network, which was trained on raw micrographs (0.757 to 0.687,
0.857 to 0.781). On the five held-out entries above (52 micrographs each that no network trained on, the deposited
particles as the truth) the blob picker's average precision on micrographs denoised by the fine-tuned general network
moved by -0.05 to +0.02, and DeepPick's fell on all five (EMPIAR-10345: 0.58 on raw micrographs, 0.19 on denoised
ones).

**Why the default trains from scratch.** The held-out gain is a squared error of a denoised half against the other
half; the job writes the denoised full sum, a cleaner input than any half, and the two can differ. On EMPIAR-10216
(apoferritin) and EMPIAR-10671 (CGRP receptor) the general network fine-tuned keeps 16-67 % less power than a
network trained from scratch between 0.05 and 0.3 of Nyquist in its full-sum output, and particles are visibly
dimmer. A particle-contrast measure at the deposited particles (mean deviation from the local background in a
particle-sized disc over the background's standard deviation, less the same at empty positions; two seeds, 52
micrographs per entry that no network trained on) gave 0.80 for the fine-tuned general network and 0.96 for the
default (48 micrographs from scratch, 300 s, `step_timing` warm) on 10216, and 0.22 and 0.32 on 10671, while the held-out
gains differed by 0.07-0.08 dB. The default is not better everywhere: on EMPIAR-10444 its particle contrast was lower
(0.563 against 0.571, beyond the two seeds' spread), on EMPIAR-10345 the blob picker's average precision on its
micrographs was 0.013 lower (0.681 against 0.695), and on 10028 and 10345 the contrast was within the seeds' spread.
It trains for 189 s on an RTX PRO 4500 Blackwell (20,000 steps; up to the 300 s budget on a slower GPU); `start`
general fine-tunes for 60 s (58 s measured; 15 s with `step_timing` first, the comparison's baseline) and remains the
faster choice.

## Pitfalls

- **Denoised images are not data.** Do not judge resolution or measure distances at the limit of what is visible.
  Positions only: with `pick_on` denoised the blob picker's average precision on five EMPIAR sets was within 0.02 of
  the raw micrographs' or better (EMPIAR-10216 0.89 to 0.95), at a lower recall on two sets, while DeepPick's general
  model, trained on raw micrographs, lost on four of five ([[Pick and ManualPick: finding particles on micrographs|pick]]); the particles are always cut from the raw
  micrographs.
- **Texture where the data are weak.** A network fills empty ice with plausible grain and can sharpen noise into
  shapes; compare with the raw micrograph before reading a feature.
- **Micrographs from other programs** may be dose-weighted so that the noise is not white; the job measures and
  whitens the noise shape, but check the result on a few micrographs.
- **Even / odd tilt halves** cannot train a tomogram network; reconstruct the halves from the frame halves instead.
- **Beside a running motion correction** the job starts once its 50 training micrographs exist (or the input ends);
  set `train_items` lower, or `start` general, for a quicker first look. On a machine with one GPU and one job per
  GPU, neither this job nor the switch's quick pass can start while the motion correction holds that GPU.

## References

1. Lehtinen J, Munkberg J, Hasselgren J, Laine S, Karras T, Aittala M, Aila T (2018) Noise2Noise: learning image restoration without clean data. *Proceedings of the 35th International Conference on Machine Learning (PMLR 80)* 80:2965-2974. <https://proceedings.mlr.press/v80/lehtinen18a.html>
2. Bepler T, Kelley K, Noble AJ, Berger B (2020) Topaz-Denoise: general deep denoising models for cryoEM and cryoET. *Nature Communications* 11:5208. [doi:10.1038/s41467-020-18952-1](https://doi.org/10.1038/s41467-020-18952-1)
3. Buchholz TO, Jordan M, Pigino G, Jug F (2019) Cryo-CARE: content-aware image restoration for cryo-transmission electron microscopy data. *2019 IEEE 16th International Symposium on Biomedical Imaging (ISBI 2019)*, 502-506. [doi:10.1109/ISBI.2019.8759519](https://doi.org/10.1109/ISBI.2019.8759519)
4. Chen L, Chu X, Zhang X, Sun J (2022) Simple baselines for image restoration. *Computer Vision - ECCV 2022, Lecture Notes in Computer Science* 13667:17-33. [doi:10.1007/978-3-031-20071-7_2](https://doi.org/10.1007/978-3-031-20071-7_2)
5. Huang T, Li S, Jia X, Lu H, Liu J (2021) Neighbor2Neighbor: self-supervised denoising from single noisy images. *2021 IEEE/CVF Conference on Computer Vision and Pattern Recognition (CVPR)*, 14776-14785. [doi:10.1109/CVPR46437.2021.01454](https://doi.org/10.1109/CVPR46437.2021.01454)
6. Ronneberger O, Fischer P, Brox T (2015) U-Net: Convolutional Networks for Biomedical Image Segmentation. *Medical Image Computing and Computer-Assisted Intervention - MICCAI 2015, Lecture Notes in Computer Science*, 234-241. [doi:10.1007/978-3-319-24574-4_28](https://doi.org/10.1007/978-3-319-24574-4_28)
7. Wiener N (1949) Extrapolation, Interpolation, and Smoothing of Stationary Time Series. *The MIT Press*. [doi:10.7551/mitpress/2946.001.0001](https://doi.org/10.7551/mitpress/2946.001.0001)
