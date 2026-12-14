# DeepPick: learned particle picking

## In plain words

A simple picker looks for spots of the right size. A person does more: they recognise what a particle looks like, and
they notice the edge of the support film or a clump and ignore it. A **neural network** can learn to do the same from
examples.

Celeris comes with a network that has already seen many proteins and can be used at once. If it misses your particles,
you can train one on your own data: give it particles that you trust, for example those of good 2D classes, and it
looks for more like them. The network is only as good as its examples. If one view of the protein is missing from
them, it may be missing from the picks too.

## The problem

Blob and template pickers ([[Pick and ManualPick: finding particles on micrographs|pick]]) score how much a position looks like one fixed shape. Real micrographs hold
particles that look different from each other (different views, partial complexes) next to things that also correlate
with a shape: ice, aggregates, carbon edges, the gap between two particles. A network can learn the difference from
examples, including the context around a position (it sees the carbon edge beside a pick). *Learned picking*
(DeepPick) maps a micrograph to the probability, per pixel, that a particle is centred there. It can run the general
model that ships with Celeris as it is (no picks needed), or learn a new network in one to three minutes from
particles you trust: a selection of good 2D classes, whose rejected classes then teach it what to avoid, the particles
of a refinement, or hand picks. The quantity estimated is the same as Pick's, the set of particle centres; the catch is
the labels, because nobody has a complete list of the particles on a micrograph.

## The idea in simple terms

Show the network a micrograph with some particles marked, and ask it to mark the rest. Wherever a particle is marked,
the network is rewarded for a high probability; wherever a rejected 2D class's particle lies, for a low one. Every other
pixel is **unlabelled**: it is background, or a particle nobody marked. Calling all of it background teaches the
network that unmarked particles are background, which is wrong when only a few hundred particles are marked.
**Positive-unlabelled** learning treats the unlabelled pixels as a mixture with a known share of particles and
corrects for it (Kiryo et al. 2017; Topaz, Bepler et al. 2019, picks this way). Other trained pickers frame the task
differently: crYOLO (Wagner et al. 2019) trains an object detector on boxes.

The picture leaves out how the network sees the micrograph (binned so that a particle always spans the same number
of pixels, CTF phase-flipped), and how its output becomes picks (the local maxima of the probability map, kept above a
threshold set from particles held back from training).

## The model

**Input.** The micrograph is Fourier-binned so that the particle diameter $D$ (`diameter_a`) spans 24 pixels, the
general model's training scale, phase-flipped with its CTF ([[The contrast transfer function|ctf]]), inverted for dark particles, high-passed beyond
four diameters, and normalised by its median and robust standard deviation (1.4826 times the median absolute
deviation), clipped to ±8. Unlike Pick, there is no low-pass: the network uses the detail. The general model's best
scale differs by data set, so when it runs as it is it scores the micrograph at 16, 20, 24 and 28 pixels per
diameter and averages the four probability maps (`multiscale` auto).

**Network.** A U-Net (Ronneberger et al. 2015) with residual blocks and group normalisation, widths 32, 48, 64, 96 and
128 channels, four poolings: a receptive field of about 180 pixels, 7.5 diameters. It gives one logit $f(x)$ per pixel;
the probability is $p(x) = \sigma(f(x)) = 1/(1 + e^{-f(x)})$ after a Gaussian smoothing of one pixel, so that one
speckle pixel makes no pick.

**Labels.** On the binned grid, around every trusted particle centre:

| Region | Label |
|---|---|
| within $0.2 D$ of a centre | positive |
| $0.2 D$ to $0.5 D$ (the particle's body) | left out of the loss |
| within $0.25 D$ of a known non-particle (a rejected class's particle) | negative |
| half a diameter from the edge, padded borders | outside |
| everything else | unlabelled |

10 % of the positives on each micrograph are held back from training (left out of the loss, not called background)
to set the threshold afterwards.

**Losses.** With $\ell(f) = \log(1 + e^{-f})$, the logistic loss of calling a pixel positive, and $E_p$, $E_u$, $E_n$
the means over the positive, unlabelled and negative pixels, the cross-entropy (`loss` bce) is

$$L = \frac{1}{2} E_p[\ell(f)] + \frac{1}{2} E_u[\ell(-f)] + \frac{1}{2} E_n[\ell(-f)]$$

that is, unlabelled pixels count as background. The non-negative positive-unlabelled risk (`loss` nnpu; Kiryo et al.
2017) uses the **class prior** $\pi$, the share of pixels that are particle centres:

$$R_{pu} = \pi\, E_p[\ell(f)] + \max\left(0,\ E_u[\ell(-f)] - \pi\, E_p[\ell(-f)]\right)$$

The unlabelled pixels are background mixed with unlabelled particles; subtracting $\pi E_p[\ell(-f)]$ removes the
particles' share from the background term, and the max keeps that estimate from going negative (when it would, the
step descends on minus it instead). The known negatives add their term $E_n[\ell(-f)]$ at full weight (in $L$ it has weight one half). $\pi$ per training micrograph is
`expected_per_micrograph` times the pixels of one positive disk over the micrograph's usable pixels. The general model
was trained with $R_{pu}$.

The two losses fail in opposite directions. With a few hundred labelled particles nnPU is better, because bce calls
the many unlabelled particles background. With every particle labelled bce is better, because $\pi$ then counts
particles that are already labelled, and $R_{pu}$ subtracts them a second time. `loss` auto therefore takes nnPU only
when 100 to 1,000 particles are labelled and they cover less than half of the particles on their micrographs; a 2D
selection of every pick is nearly complete on its micrographs and trains with bce.

**How many particles per micrograph?** Without `expected_per_micrograph`, the count is estimated (Elkan and Noto
2008). A bce network is trained first. Trained with labelled against unlabelled pixels, its logit minus
$\ln(N_u / N_l)$ (unlabelled over labelled pixels) estimates the logit of $P(\mathrm{labelled} \mid x)$, and its mean
$c$ at the held-back positives, true particles it never saw, is the share of particles that are labelled. On up to 20
micrographs it was not trained on, each local maximum then counts $\min(1, P(\mathrm{labelled}) / c)$. nnPU follows
only if the coverage computed with this count is below one half; otherwise the bce network is kept. Because $c$ rests
on the held-back positives (about 10 of every 100 given), the job also reports a 95 % interval of the count from a
bootstrap over them; an interval wider than a factor of 2, or fewer than 5 held-back particles, is reported with the
advice to give `expected_per_micrograph`.

**Training.** Random crops of 128 pixels, turned by any angle, scaled by up to ±20 %, mirrored, with random contrast
(0.7 to 1.3 times) and added noise. AdamW with a one-cycle learning rate: 3,000 steps at $10^{-3}$ for a new network,
1,500 at $3 \cdot 10^{-4}$ to fine-tune the general one (`steps` 0).

**Threshold.** With positives: the probability that 95 % of the held-back positives reach (each at its best value
within $0.2 D$), at most 0.5 when no negatives were given (the background then also scores high), and within 0.02 to
0.95. For the general model as it is: 0.3.

## A worked example

Figure 1 runs the shipped general model on the simulated micrograph of the [[Pick and ManualPick: finding particles on micrographs|pick]] page (150 different random
particles of 160 Å at 2 Å per pixel, 1.5 µm defocus, per-pixel signal-to-noise ratio 0.01). At the threshold of 0.3 it keeps 169
picks, 141 of them on a particle: precision 0.83 and recall 0.94, against 0.54 and 0.98 for the blob picker on the same
micrograph. The probabilities of the candidates on particles and on background overlap only between about 0.25 and
0.35. These are simulated particles with smooth, compact domains; on real data the comparison depends on the data set
(next section).

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/deeppick-score.png"><img src="figures/deeppick-score.light.png" alt="Figure 1" width="100%"></picture>

*Figure 1.* The general model on a simulated micrograph (one quarter of the field shown). Left: the network's input, binned to 24 pixels per particle diameter, phase-flipped and normalised. Middle: the probability map, averaged over four scales, with the picks at the threshold 0.3, coloured by whether a true particle lies within half a diameter. Right: the probability at every candidate peak, on a particle or not. Computed with `celeris.picknet.score_map_multi`.


## How well the general model picks

On 100 micrographs of each of seven public data sets, with the stated particle diameter and every other setting at its
default, the general model's kept picks were matched one to one to the deposited particle coordinates within half a
diameter (the deposited sets are the authors' final selections, so precision is a lower bound). Precision / recall,
general model against the blob picker:

| Data set | DeepPick, general model | Pick, automatic blob |
|---|---|---|
| EMPIAR-10025, T20S proteasome | 0.37 / 0.97 | 0.37 / 0.79 |
| EMPIAR-10216, apoferritin | 0.95 / 0.98 | 0.65 / 0.91 |
| EMPIAR-10028, 80S ribosome | 0.82 / 1.00 | 0.78 / 0.99 |
| EMPIAR-10097, haemagglutinin, grids tilted 40° | 0.30 / 0.86 | 0.34 / 0.96 |
| EMPIAR-10671, CGRP receptor in a micelle | 0.10 / 0.99 | 0.12 / 0.90 |
| EMPIAR-10345, integrin with Fabs | 0.30 / 0.95 | 0.29 / 0.95 |
| EMPIAR-10444, CALHM1 | 0.15 / 1.00 | 0.10 / 0.99 |

The general model is the better first choice for crowded, large or symmetric particles: it finds far more of the T20S
particles at the same precision, and on apoferritin few of its picks are false; after Extract and a 2D
classification with 50 classes, 0.99 of its apoferritin particles were in good classes, against 0.65 of the blob's.
It is weak on two kinds of data. On the tilted collection (EMPIAR-10097) it misses particles on every micrograph: its
candidates reach a recall of 0.89 at most, so no threshold recovers them, and none of the inference variants tried
(no phase flip, one scale, a different diameter) reached the blob's recall at a usable precision. On the small
receptor in a micelle (EMPIAR-10671) it keeps more picks than the blob at a lower precision, and its 2D classes held
0.31 of the picks in good classes against 0.42 for the blob's. Neither picker gave a correct map from the first route
on EMPIAR-10671 or EMPIAR-10345. It is also about twice as fast as the blob picker with its random-phase copies (0.25
to 0.43 s against 0.59 to 0.80 s per micrograph). Training on your own particles changes these numbers; the trained
network is what to use once good 2D classes exist.

## The algorithm

1. Positions of the positives (a picking job's kept picks, or a particle job's particles traced back to their
   extraction) and, for a Select, of the particles it rejected.
2. `start` auto: the general model when there are no positives, a new network when there are; general: fine-tune the
   general model; scratch: a new network; picker: fine-tune the network of the DeepPick job whose picks the positives
   are.
3. Training (on the first GPU): prepare the micrographs with positives (at most `train_micrographs`), label them with
   10 % of the positives held back, choose the loss, train; the threshold from the held-back positives. The network is
   saved with the job.
4. Picking (shared among the job's GPUs): prepare each micrograph, compute the probability map, take local maxima at
   least `min_dist_frac` $\times D$ apart with the blob picker's features, inside the micrograph's real area.
5. Kept: probability at least the threshold, the contamination filters `max_std` / `max_mean`, and the region map's
   probability of ice at least 0.05 (`region_filter`; the region map is saved for the page's overlay either way).

**Retraining from a 2D selection.** The route most users repeat: a DeepPick job picks, Extract and Class2D sort its
picks, you select the good classes, and a new DeepPick job trains on that selection (*Retrain picker from this
selection*, on the Select's page and on the picker's page). The kept classes are the positives, the rejected classes'
particles the negatives. With `carry_negatives` on, the particles rejected in the picker's earlier rounds stay
negatives too: a clean round's 2D classes reject few particles, and without the earlier negatives later rounds lost
average precision. Earlier rounds are carried only when their particles lie on the same micrographs (the same motion
correction job, or one that read the movies the same way, with `flip_y` and the pixel size unchanged); a round that
does not qualify is left out, and the summary says why (`negatives_skipped`). Choose the classes for a retrain
yourself: Select's automatic mode agreed with classes judged against the deposited particles on only 0.70 of the
classes on HCN1 (EMPIAR-10081), too little to train on. A retrain starts a new network (`start` auto);
fine-tuning the picker's network (`start` picker) trains in about half the time and was slightly worse.

**Which particles a retrain trains on** (`retrain_route`, with `start` auto). *selection* (the default) trains a new
network on the kept classes, with the rejected classes as negatives. *kept_top* fine-tunes the general model (1,500
steps at a learning rate of $10^{-4}$) on the kept classes at or better than their median class resolution, leaving
out the particles the picker scored below 0.5; the rejected classes are the negatives and the other kept classes are
unlabelled. *top* runs the same fine-tuning on the classes at or better than the median resolution of all classes
holding at least 0.5 % of the particles, kept or not, so that classes you rejected can become positives. *top* helped
most where the general model is weak, but it overrides your class choice; *kept_top* was not better on every set it was
tried on. A selection whose classes have no resolutions, or a picker without scores, falls back to *selection*, and the
summary says so (`route_fallback`).

**A network used again.** With `network` set to an earlier DeepPick job, steps 1 to 3 are skipped: the job loads the
network of the job that trained it, picks at its diameter and contrast, and takes as its automatic threshold that job's
threshold as last set on its page. A job that is run again (resumed, or queued again on another machine) loads its own
saved network instead of training a new one, and skips the micrographs it has already picked.

**Beside a running job, and in Live.** A DeepPick job started beside its running motion-correction job, or made by
a Live session's pick stage, picks the micrographs already made and then checks for new ones every few seconds. Each
micrograph's picks are written as soon as they are done, so an Extract job can follow in turn. A threshold changed on
the page while the job runs is applied by the job itself.

## In the code

The input: binning to 24 pixels per diameter, the high-pass, the robust normalisation.

<details><summary><code>celeris.picknet.prepare</code> · celeris/picknet.py:39 · 25 lines</summary>

```python
def prepare(mic: torch.Tensor, apix: float, diameter_a: float, ctf=None, optics=None, dark: bool = True,
            npx: int = NPX, whiten: bool = False) -> tuple[torch.Tensor, pk.WorkApix]:
    """Micrograph at diameter / npx per pixel, phase-flipped (when a CTF is given), particles white, band-passed
    above 4 diameters, normalised by its median and MAD and clipped: (image, its pixel size: a picking.WorkApix)."""
    ny, nx = mic.shape
    wa = max(apix, diameter_a / npx)
    my = min(int(round(ny * apix / wa / 2)) * 2, ny // 2 * 2)    # (never past the image: an odd 511 at its own
    mx = min(int(round(nx * apix / wa / 2)) * 2, nx // 2 * 2)    # sampling rounded to 512, which crop_half cannot make)
    wa = pk.WorkApix(apix * ny / my, apix * nx / mx)
    Fm = crop_half(torch.fft.rfft2(mic.float(), norm="forward"), my, mx)
    if ctf is not None and optics is not None and not getattr(optics, "no_ctf", False):
        Fm = Fm * pk.ctf_sign(my, mx, wa, ctf.defocus_u, ctf.defocus_v, ctf.angle, optics, mic.device,
                            getattr(ctf, "phase_shift", 0.0) or 0.0)
    ky, kx = _grid(my, mx, wa, mic.device)
    k2 = ky * ky + kx * kx
    Fm = Fm * (1 - torch.exp(-k2 * (4 * diameter_a) ** 2)) * (-1.0 if dark else 1.0)
    Fm[0, 0] = 0
    if whiten:
        r = torch.sqrt(k2) * wa * min(my, mx)
        b = r.round().long().clamp_max(min(my, mx) // 2)
        p = torch.zeros(b.max() + 1, device=mic.device).index_add_(0, b.flatten(), (Fm.abs() ** 2).flatten())
        n = torch.zeros(b.max() + 1, device=mic.device).index_add_(0, b.flatten(), torch.ones_like(k2).flatten())
        Fm = Fm / torch.sqrt((p / n.clamp_min(1)).clamp_min(1e-20))[b]
    img = torch.fft.irfft2(Fm, s=(my, mx), norm="forward")
    return normalise(img), wa
```

</details>

[celeris/picknet.py lines 39-63 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/picknet.py#L39-L63)

The label map; note the order the regions are stamped in (left-out ring first, then negatives only on unlabelled
pixels, positives last):

<details><summary><code>celeris.picknet.label_map</code> · celeris/picknet.py:196 · 27 lines</summary>

```python
def label_map(shape, wa: float, diameter_a: float, pos_a: np.ndarray, neg_a: np.ndarray | None = None,
              bounds_a: tuple | None = None, ignore_a: np.ndarray | None = None) -> np.ndarray:
    """uint8 map on the prepared grid: unlabelled 0, positive 1 (disk POS_FRAC x diameter), left out 2 (the ring up to
    RING_FRAC x diameter around a positive: the particle's body - FilamentNet's lesson), explicit negative 3 (disk
    NEG_FRAC x diameter at a known non-particle), outside 4 (padded border, half a diameter from the edge)."""
    lab = np.zeros(shape, np.uint8)
    p = pk.xy_to_px(np.asarray(pos_a, np.float64).reshape(-1, 2), wa)
    if len(p):
        _stamp(lab, p, RING_FRAC * diameter_a / wa, LAB_IGN)
    if ignore_a is not None and len(ignore_a):
        _stamp(lab, pk.xy_to_px(np.asarray(ignore_a, np.float64).reshape(-1, 2), wa),
               RING_FRAC * diameter_a / wa, LAB_IGN)
    if neg_a is not None and len(neg_a):
        _stamp(lab, pk.xy_to_px(np.asarray(neg_a, np.float64).reshape(-1, 2), wa), NEG_FRAC * diameter_a / wa, LAB_NEG, only_if=LAB_UNL)
    if len(p):
        _stamp(lab, p, max(1.0, POS_FRAC * diameter_a / wa), LAB_POS)
    e = int(math.ceil(0.5 * diameter_a / wa))
    h, w = shape
    wx = getattr(wa, "x", wa)
    x0, x1, y0, y1 = (0.0, w * wx, 0.0, h * wa) if bounds_a is None else bounds_a
    # (clamped: an end below 0 counted from the far edge and marked rows / columns outside the bounds inside)
    ya, yb = min(max(int(y0 / wa) + e, 0), h), min(max(int(y1 / wa) - e, 0), h)
    xa, xb = min(max(int(x0 / wx) + e, 0), w), min(max(int(x1 / wx) - e, 0), w)
    out = np.ones(shape, bool)
    out[ya:yb, xa:xb] = False
    lab[out] = LAB_OUT
    return lab
```

</details>

[celeris/picknet.py lines 196-222 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/picknet.py#L196-L222)

The two risks, and the rule that chooses between them:

<details><summary><code>celeris.picknet.pu_risk</code> · celeris/picknet.py:253 · 21 lines</summary>

```python
def pu_risk(logit, lab, prior, w_neg: float = 1.0, beta: float = 0.0):
    """Non-negative PU risk (Kiryo et al. 2017, logistic loss), crop by crop with its set's prior, + the explicit
    negatives' loss. prior: (n,) per crop."""
    pos = lab == LAB_POS
    unl = lab == LAB_UNL
    neg = lab == LAB_NEG
    lp = F.softplus(-logit)              # positives called positive
    ln = F.softplus(logit)               # anything called negative
    n = logit.shape[0]
    pi = prior.view(n, 1, 1)
    # pooled over the batch with per-pixel prior weight: a batch mean of the crop-wise risks is noisy on sparse sets
    np_ = pos.sum().clamp_min(1)
    nu = unl.sum().clamp_min(1)
    rp = (lp * pos * pi).sum() / np_
    rpn = (ln * pos * pi).sum() / np_
    run = (ln * unl).sum() / nu
    r_neg = run - rpn
    loss = torch.where(r_neg >= -beta, rp + r_neg, -r_neg)
    if w_neg > 0:
        loss = loss + w_neg * (ln * neg).sum() / neg.sum().clamp_min(1)
    return loss, r_neg.detach()
```

</details>

[celeris/picknet.py lines 253-273 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/picknet.py#L253-L273)

<details><summary><code>celeris.picknet.bce_risk</code> · celeris/picknet.py:242 · 9 lines</summary>

```python
def bce_risk(logit, lab, w_neg: float = 1.0):
    """Positives against everything unlabelled, half the weight each: unlabelled treated as background. The curated
    sets miss few particles at this class balance; the scale of the output is fixed afterwards by calibration."""
    pos, unl, neg = lab == LAB_POS, lab == LAB_UNL, lab == LAB_NEG
    lp, ln = F.softplus(-logit), F.softplus(logit)
    loss = 0.5 * (lp * pos).sum() / pos.sum().clamp_min(1) + 0.5 * (ln * unl).sum() / unl.sum().clamp_min(1)
    if w_neg > 0:
        loss = loss + w_neg * 0.5 * (ln * neg).sum() / neg.sum().clamp_min(1)
    return loss, 0.0
```

</details>

[celeris/picknet.py lines 242-250 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/picknet.py#L242-L250)

<details><summary><code>celeris.picknet.choose_loss</code> · celeris/picknet.py:360 · 22 lines</summary>

```python
def choose_loss(loss: str, n_labelled: int, n_mics: int, expected: float = 0.0) -> tuple[str, str]:
    """The loss a training uses: ("bce" | "nnpu" | "estimate", why). "estimate": the expected particles per micrograph
    are needed first (auto in nnPU's range of labels, or nnpu asked for, without the user's number) - fine_tune trains
    with BCE, estimates them from that network (estimate_expected) and asks again with the estimate."""
    loss = (loss or "auto").lower()
    if loss not in LOSSES:
        raise ValueError(f"loss {loss!r}: one of {', '.join(LOSSES)}")
    if loss == "bce":
        return "bce", "set to bce"
    if loss == "auto" and not PU_POSITIVES[0] <= n_labelled <= PU_POSITIVES[1]:
        return "bce", (f"{n_labelled:,} good particles: nnPU is chosen only for {PU_POSITIVES[0]:,} - "
                       f"{PU_POSITIVES[1]:,} (fewer: no gain measured; more: the labels are near complete)")
    if not expected or expected <= 0:
        return "estimate", "the particles per micrograph are not known: estimated first"
    cover = n_labelled / max(n_mics, 1) / expected
    if loss == "nnpu":
        return "nnpu", f"set to nnpu ({cover:.0%} of the expected particles labelled on the training micrographs)"
    if cover < PU_COVERAGE:
        return "nnpu", (f"{n_labelled / max(n_mics, 1):.1f} labelled per training micrograph of ~{expected:.0f} expected "
                        f"({cover:.0%}): the labels are sparse, nnPU")
    return "bce", (f"{n_labelled / max(n_mics, 1):.1f} labelled per training micrograph of ~{expected:.0f} expected "
                   f"({cover:.0%}): the labels are near complete, BCE")
```

</details>

[celeris/picknet.py lines 360-381 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/picknet.py#L360-L381)

The threshold from the held-back positives:

<details><summary><code>celeris.picknet.held_back_threshold</code> · celeris/picknet.py:453 · 16 lines</summary>

```python
def held_back_threshold(net, samples, held, diam: float, dev, n_neg: int) -> float:
    """The automatic threshold: RECALL of the held-back positives' scores (max within the positive disk) lie above it;
    at most 0.5 without negatives (nothing labelled wrong: the held-back positives and the background both score high)."""
    sc = []
    for sample, (wa, xy) in zip(samples, held):
        if len(xy):
            img = sample.img.to(device=dev, dtype=torch.float32)
            prob = score_map(net, img)
            ij = np.round(pk.xy_to_px(xy, wa)).astype(int)
            r = max(1, int(round(POS_FRAC * diam / wa)))
            v = F.max_pool2d(prob[None, None], 2 * r + 1, 1, r)[0, 0]
            sc.append(v[ij[:, 1].clip(0, img.shape[0] - 1), ij[:, 0].clip(0, img.shape[1] - 1)].cpu().numpy())
    th = float(np.quantile(np.concatenate(sc), 1 - RECALL)) if sc else GENERAL_THRESHOLD
    if not n_neg:
        th = min(th, 0.5)
    return float(np.clip(th, 0.02, 0.95))
```

</details>

[celeris/picknet.py lines 453-468 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/picknet.py#L453-L468)

The particles rejected in a picker's earlier rounds, carried as negatives into a retrain:

<details><summary><code>celeris.deeppick.earlier_negatives</code> · celeris/deeppick.py:586 · 28 lines</summary>

```python
def earlier_negatives(project: Project, pos_job, frame=None) -> tuple[dict, list, list]:
    """The particles rejected in the earlier rounds of the picker a Select retrains: movie id -> positions (A), and the
    Select jobs they come from. Walks back picker -> the job that trained its network -> its good particles (a Select:
    its rejected classes) -> the picker of those, and so on. A later round's picks are clean, its 2D classes reject few,
    so without them the next network has few negatives (trained-picker experiments: rounds 2-3 then lost AP).
    frame: the MotionCtf job the new network trains on (frame_of); a round whose particles are on micrographs of
    another frame (frame_mismatch) is left out and listed in `skipped` as (Select, reason). (out, names, skipped)."""
    out, names, skipped, seen = {}, [], [], set()
    picker = picker_of(project, pos_job)
    while picker is not None and picker.id not in seen:
        seen.add(picker.id)
        try:
            src = network_source(project, picker)
        except ValueError:
            break
        if src is None or not src.params.get("positives"):
            break
        sj = project.job(int(src.params["positives"]))
        if sj.type == "Select" and sj.params.get("rejected_job"):
            why = frame_mismatch(project, frame_of(project, sj), frame) if frame is not None else ""
            if why:
                skipped.append((sj.name, why))
            else:
                for m, xy in negative_positions(project, sj).items():
                    out[m] = np.concatenate([out[m], xy]) if m in out else xy
                names.append(sj.name)
        picker = picker_of(project, sj)
    return out, names, skipped
```

</details>

[celeris/deeppick.py lines 586-613 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/deeppick.py#L586-L613)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `diameter_a` | 0 | The particle's short dimension (Å); it sets the binning (24 pixels per diameter). 0: the diameter of the positives' picking job. |
| `start` | auto | auto: the general model without positives, a new network with them; general: fine-tune the general model (on T20S, EMPIAR-10025, from 2D-selected picks: average precision 0.59, against 0.78 for a new network); scratch: a new network; picker: fine-tune the network of the DeepPick job that picked the positives. |
| `loss` | auto | auto: nnPU for 100 to 1,000 labelled particles covering less than half of their micrographs' particles, else bce; bce; nnpu. |
| `expected_per_micrograph` | 0 | Particles per micrograph: nnPU's class prior and the auto rule's coverage. 0: estimated when needed. |
| `train_micrographs` | 0 | Train on at most this many of the micrographs with positives (0: all). |
| `steps` | 0 | Training steps; 0: 1,500 fine-tuning the general model, 3,000 for a new network. |
| `retrain_route` | selection | A retrain from a 2D selection with `start` auto: selection, kept_top or top (above). |
| `carry_negatives` | on | A retrain keeps the particles rejected in the picker's earlier rounds as negatives. |
| `network` | 0 | An earlier DeepPick job whose network is used as it is: no training, its threshold and diameter. |
| `threshold` | empty | Empty: automatic (95 % of the held-back positives kept, or 0.3 for the general model). Changeable on the Pick page without picking again. |
| `multiscale` | auto | auto: the general model as it is scores at 16, 20, 24 and 28 pixels per diameter and averages (about three times the scoring time); on: also a trained network; off: one scale. |
| `min_dist_frac` | 0.5 | Picks closer than this times the diameter keep only the best. |
| `max_std`, `max_mean` | 2, 3 | Contamination filters, as Pick's. |
| `region_filter` | on | Leave out candidates off pickable ice, as Pick's. |
| `dark` | on | Particles darker than the background (cryo-EM); off for negative stain. |
| `seed` | 0 | The training's random choices: the same seed gives the same picker. |
| `curate` | 0 | A Curate job: only the micrographs it accepts are picked (and extracted). |
| `pick_on` | raw | raw: the motion-corrected micrographs; denoised: the copies of the newest finished [Denoise: micrographs and tomograms for the eye](denoise) job, for training and picking, fixed when the job is made; positions on the raw micrographs, Extract from them ([Pick and ManualPick: finding particles on micrographs](pick)). |
| `gpus` | auto | GPUs: training on the first, picking shared among all. |

## Reading the results

- The summary gives the route (general, fine-tuned, new, retrained), the positives and negatives trained on (with
  `negatives_carried`, `carried_from` and `negatives_skipped` for a retrain), the loss used and why (`loss_why`), the
  particles per micrograph used or estimated (`expected_interval`), the threshold and the picks per micrograph.
- Probabilities are not calibrated across networks: compare picks per micrograph and the 2D classes, not the scores of
  two jobs.
- A good picker shows in 2D: the share of its picks in good classes, and classes that hold the views the blob picker
  found too.

## Pitfalls

- **Training without negatives.** A network trained only on positives cannot tell junk that resembles particles from
  particles, and its threshold is capped at 0.5. A Select of 2D classes is the best training set: its rejected classes
  become negatives.
- **Tilted collections** (EMPIAR-10097 above): the general model misses particles. Use the blob picker, or train on
  the blob picks' good classes.
- **Small particles in detergent or nanodiscs** (EMPIAR-10671 above): the general model keeps many picks of low
  precision. Raise the threshold (0.5 kept 2D quality there), or train on your particles.
- **A wrong diameter** changes the binning, and with it what the network sees; give the short dimension, as for Pick.
- **Retraining on a careless selection** teaches the network the mistakes: keep only classes you would refine.

## References

1. Ronneberger O, Fischer P, Brox T (2015) U-Net: Convolutional Networks for Biomedical Image Segmentation. *Medical Image Computing and Computer-Assisted Intervention - MICCAI 2015, Lecture Notes in Computer Science*, 234-241. [doi:10.1007/978-3-319-24574-4_28](https://doi.org/10.1007/978-3-319-24574-4_28)
2. Kiryo R, Niu G, du Plessis MC, Sugiyama M (2017) Positive-Unlabeled Learning with Non-Negative Risk Estimator. *Advances in Neural Information Processing Systems* 30. <https://proceedings.neurips.cc/paper/2017/hash/7cce53cf90577442771720a370c3c723-Abstract.html>
3. Elkan C, Noto K (2008) Learning classifiers from only positive and unlabeled data. *Proceedings of the 14th ACM SIGKDD International Conference on Knowledge Discovery and Data Mining*, 213-220. [doi:10.1145/1401890.1401920](https://doi.org/10.1145/1401890.1401920)
4. Bepler T, Morin A, Rapp M, Brasch J, Shapiro L, Noble AJ, Berger B (2019) Positive-unlabeled convolutional neural networks for particle picking in cryo-electron micrographs. *Nature Methods* 16:1153-1160. [doi:10.1038/s41592-019-0575-8](https://doi.org/10.1038/s41592-019-0575-8)
5. Wagner T, Merino F, Stabrin M, Moriya T, Antoni C, Apelbaum A, Hagel P, Sitsel O, Raisch T, Prumbaum D, Quentin D, Roderer D, Tacke S, Siebolds B, Schubert E, Shaikh TR, Lill P, Gatsogiannis C, Raunser S (2019) SPHIRE-crYOLO is a fast and accurate fully automated particle picker for cryo-EM. *Communications Biology* 2:218. [doi:10.1038/s42003-019-0437-z](https://doi.org/10.1038/s42003-019-0437-z)
