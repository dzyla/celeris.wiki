# DensityModify: half-map density modification

## In plain words

A finished map still holds noise, but much is known about how a protein looks. The water around it is flat
and featureless, and the protein has dense places where the atoms are.

This step uses that knowledge to remove noise from the map, much as you would clean a faded page of text knowing that
the paper is white and the ink is black. The danger is seeing what one expects to see. The program therefore works on
two halves of the data separately, and judges each improved half against the untouched other half. Look at that
checked number, not at how clean the map looks.

## The problem

A half map is signal plus noise. Sharpening and FSC weighting ([[Sharpen: B-factor, FSC weighting and local resolution|sharpen]]) scale whole shells: they cannot tell the
signal from the noise within a shell, so they change no phase. Real-space knowledge can: a voxel in the solvent should
be near zero, and inside the protein a value the size of the noise is more likely noise than density. Changing voxel
values by such a rule changes the phases of every shell. **Density modification** improves a map from its two half
maps in this way, and estimates how much better the result is with a cross-validated FSC. The danger is that the rule
invents what it expects. Because the same rule is applied to both halves, whatever it makes up is common to both, so
the plain FSC of the two modified halves counts it as signal: on beta-galactosidase (EMPIAR-10204) the modified halves
read 2.53 Å by their own FSC against 2.83 Å cross-validated. The method follows Terwilliger et al. (2020), with the
density prior fitted by extreme deconvolution (Bovy et al. 2011); the cross-validated FSC is described below.

## The idea in simple terms

Think of restoring a faded, noisy photograph of a page of text when one knows that the paper is white and the ink is
black. A grey pixel in a blank margin is noise and can be set to white; a pixel inside a letter is pulled toward black.
Protein maps have the same kind of regularity: solvent is flat, and the values inside a protein follow a skewed
distribution (many near-average voxels and a tail of atoms) that noise does not have. Each half map is pulled toward
that distribution on its own, the result is mixed with the original half shell by shell in the proportion that the data
support, and the improvement is measured against the other half's untouched map, which the modification never saw.

The picture leaves out that a prior can be wrong: a weakly ordered domain looks like low density and would be pulled
toward the solvent. The local signal scale below deals with that.

## The model

For each half $i$ alone:

**1. A filtered estimate.** $x_i = F A_i$, the half map through a per-shell filter: the half maps' B-factor (Guinier
fit, as Sharpen's) times their FSC to the power $p$ (`filter_power`, 0.5). With $p = 1$, the half's Wiener filter,
a voxel is mostly signal where there is signal, but the shells near the resolution limit are damped so much that the
prior has little high-resolution density to work on; $p = 0.5$ keeps more of it (the combination in step 3 decides,
shell by shell, how much of the result to keep). Its noise is measured from the half difference,
$F(A_1 - A_2)/\sqrt{2}$: one standard deviation $\sigma$ inside the protein, one outside.

**2. A prior for the voxel values.** Inside the protein, a mixture of $K$ Gaussians (`components`, 3) for the noise-free
value $y$, fitted to the half's own voxels with the noise deconvolved (each component seen with variance
$v_k + \sigma^2$):

$$p(y) = \sum_k \pi_k\, \mathcal{N}(y;\, \mu_k, v_k)$$

and the observed value is $x = y + n$ with noise $n \sim \mathcal{N}(0, \sigma^2)$.

In the solvent, one Gaussian. The modified map is the posterior mean of every voxel,

$$E[y \mid x] = \sum_k r_k(x) \left( \mu_k + \frac{v_k}{v_k + \sigma^2}(x - \mu_k) \right)$$

with the responsibilities $r_k(x) \propto \pi_k\, \mathcal{N}(x;\, \mu_k, v_k + \sigma^2)$,

blended by a soft protein mask $M_i$: $d_i = M_i E_{\mathrm{protein}} + (1 - M_i) E_{\mathrm{solvent}}$.

One prior for the whole protein treats a weaker domain (more mobile, lower local resolution) as low density and pulls
it toward the solvent. Inside the protein the prior therefore works on $z = x / s$, with $s$ the local signal scale
(`local_scale_a`, 8 Å):

$$s^2(r) = \frac{\max\left(V_x(r) - \sigma^2,\; f\,(V_x - \sigma^2)\right)}{V_x - \sigma^2}$$

$V_x(r)$ the variance of $x$ in a Gaussian window about $r$ (weighted by the protein mask), $V_x$ that of the whole
protein, $f$ = `local_scale_floor` (0.1). Each voxel's noise is then $\sigma / s$ (the mixture is fitted with that
noise voxel by voxel), and the posterior mean is multiplied by $s$ again. For a single
Gaussian this is just a scale factor (no information); the skewed mixture makes it non-linear: noise-sized values are
lowered and the atoms kept, and the solvent is flattened. $M_i$ is half $i$'s own (that half low-passed to
max(6 Å, twice the resolution), thresholded at the half difference's noise level, +1 Å, 4 Å soft edge, inside the
solvent mask), so no voxel of one half shapes the other's prior.

**The shape of the protein prior** (`prior`, auto). A mixture fitted to the half's own values describes the half at
its own, blurred resolution. With the noise deconvolved voxel by voxel, its components can shrink to nearly single
values; the posterior mean then snaps voxels toward a few levels. On the aldolase map of the benchmark below
(EMD-76791, X-ray model 1ZAH) the modified half then correlated less with the model than its input from 3.5 Å on,
and negatively past 2.7 Å. The library prior instead takes its shape from the density histogram of protein model maps
(12 public X-ray structures, the values within 3.5 Å of an atom, standardised, `scripts/denmod_histograms.py`) at
`target_ratio` × the resolution (0.8). Histograms of known structures are the classic density prior (Zhang and Main
1990) and the default of Terwilliger et al. (2020). The histogram is placed on the half's own deconvolved signal mean
and standard deviation, so only its shape comes from the table. Because the table is sharper than the half, the
posterior mean raises the atoms. With `prior` auto, three candidates are run: library at 0.8 and 0.65 × the
resolution, and the self-fitted mixture. The one kept is the one whose modified halves agree best with the other,
untouched half over the input resolution to 0.6 Å finer, the mean of $\mathrm{FSC}(U_1, A_2)$ and
$\mathrm{FSC}(U_2, A_1)$ there. No model enters the choice. The library won on 12 of 15 development maps. The
self-fitted mixture won on a 2.2 Å map, where it was also better against the model (0.149 against 0.075). It also won
on two maps where the library was better against the model: EMD-53561, 0.296 against 0.316, and EMD-55132, 0.315
against 0.339.

The statistic the choice maximises is the numerator of the reported cross-validated FSC in the same shells, so the
reported FSC is the best of three. Each half's choice also uses the other half. Choosing on shells coarser than the
reported crossing (6 Å to the resolution, or 0.6 Å before it) was tried and picked worse: the mean loss against the
best candidate was 0.009 against 0.004 on the development maps. The optimism of the choice was therefore measured
instead, on the simulated half maps of the tests: 8 noise draws at two noise levels. Over the resolution to 0.6 Å finer,
the cross-validated FSC minus the true FSC averaged -0.026 ± 0.037 with the choice. Each candidate alone gave
-0.025 to -0.029. The reported crossing was on average 0.023 Å coarser than the true one with the choice, and 0.010 to
0.041 Å coarser for single candidates. No optimism from the choice was measurable at this sample size.

Optionally, `local_center_a > 0` first removes each half's own smooth local protein background
$b_i = G(M_i x_i) / G(M_i)$, fits and scales the residual $x_i - b_i$, and adds $b_i$ back after the posterior mean.
Residual noise is measured after the same centering operation; the solvent posterior still works on $x_i$.
The setting is the Gaussian smoothing standard deviation in Å, not a resolution cutoff. It defaults to 0 (off) and
is experimental.

**3. Combination by shell.** Write the masked spectra of the input half $A_i$ and the modified half $D_i$ as
$\alpha S + $ error, with $S$ the true signal. Products with the *other* half's input give the signal power
$P = \langle A_1 \bar{A}_2 \rangle$ and the modified map's signal scale; products within a half give the total
covariance $\Sigma$ of $(A_i, D_i)$, signal and error together, per shell. The best linear estimate of $S$ from the
pair has weights

$$w = \Sigma^{-1} g, \qquad g = (P,\; \langle D_i \bar{A}_{3-i} \rangle)$$

$$q = \frac{w \cdot g}{P}$$

and $U_i = w \cdot (A_i, D_i) / q$ is an unbiased half map again (signal scale 1); $q$ is its predicted squared
correlation with the truth. A shell where $q$ would not beat the input's, or where the modified map's covariance with
the other half reads negative (noise, past the input's FSC), keeps the input.

The weights are measured twice (`split_weights`): in the spectra masked to the protein ($M_i$) and in those masked to
the rest of the solvent mask (detergent, a nanodisc, disordered parts), and each region gets its own,
$U_i = M_i U_{\mathrm{protein}} + (1 - M_i) U_{\mathrm{rest}}$. In the rest the estimate $w \cdot (A_i, D_i)$ is left
as it is (signal scale $q$): divided by $q$ a region without signal ($q \approx 0$) would have its noise multiplied;
where it keeps the input, the input is multiplied by its own Wiener weight.
One set of weights for the whole mask let the detergent decide how much of the modified map the protein got.

**The cross-validated FSC.** $\mathrm{FSC}(U_1, A_2)$ compares modified half 1 with half 2's untouched map. The prior
and the protein mask of half 1 come from half 1 alone, but two steps use half 2: the noise level the prior is
deconvolved with is measured from the two halves' difference, and the combination weights use products with half 2's
input ($P$ and $\langle D_1 \bar{A}_2 \rangle$). $U_1$ therefore depends weakly on half 2's noise. Fitting the
weights on one checkerboard parity of voxels and applying them to the other (`cv_split`) gave the same
cross-validated FSC (beta-galactosidase 2.553 against 2.569 Å), so no in-sample bias from the weights was found.
If $\rho_X$ is a map's correlation with the truth, $\mathrm{FSC}(U_1, A_2) = \rho_{U_1} \rho_{A_2}$ and $\mathrm{FSC}(A_1, A_2) = \rho_A^2$, so the FSC two independent halves of the modified
quality would have is

$$\mathrm{FSC}_{cv} = \frac{\mathrm{FSC}(U_1, A_2)\; \mathrm{FSC}(U_2, A_1)}{\mathrm{FSC}(A_1, A_2)}$$

(all corrected masked FSCs in the solvent mask, Chen et al. 2013). For unmodified halves it is their own FSC. In the
implementation the ratio is clamped to [−1, 1] with the denominator at least 0.001; where the input FSC is 0.02 or
less (noise) the input FSC is reported as it is; and when any of the three curves had to fall back to the unmasked
FSC (a mask too tight for the correction, [[Resolution: the Fourier shell correlation|fsc]]), all three are measured unmasked. Its 0.143 crossing is the job's
resolution.

How far the ratio can be trusted was measured on simulated half maps of three structures, five noise draws each,
against the FSC of the modified map with the truth. With equal noise in both halves and an input resolution of 3.6 or
4.8 Å, the crossing was within 0.03 Å of the truth on average; at 7.0 Å the error was +0.63 ± 1.16 Å (conservative on
average, but single runs ranged from 16 shells too conservative to 11 shells too optimistic). When 10 % of the noise
power was shared by the two halves, the crossing was 0.31 ± 0.09 Å too optimistic in every run: like any FSC, the
cross-validated one assumes independent halves. The final map is the average of $U_1$ and $U_2$, scaled shell by shell
to the amplitude the input map has after Sharpen's filter, within the mask (`final_filter` match_input), cut at the
input's resolution. With `final_filter_extend` on, it continues past the input's resolution up to the cross-validated
crossing with Sharpen's filter with $\mathrm{FSC}_{cv}$: the input's B-factor and the weight
$\sqrt{2\,\mathrm{FSC}_{cv}/(1 + \mathrm{FSC}_{cv})}$ (Rosenthal and Henderson 2003). The
modification therefore changes the map's content, not its sharpening, and a per-residue Q-score compares like with
like. With `final_filter` cv the whole map goes through the $\mathrm{FSC}_{cv}$ filter; on a 4.8 Å map
(EMD-73503) that lowered Q by 0.021 against the input map, against 0.001 with the default.

**Statistics where the signal is weak** (`adaptive_stats`, on). Each shell's covariances are averaged over a window
of shells. The window widens from ± `smooth_shells` until the signal power between the halves is `adaptive_z`
standard errors above zero, up to ± `adaptive_max` shells. Near and past the resolution a single shell's signal is a
small part of its noise. A fixed ± 2 window there kept the input even where the modified half was better: on GroEL
(EMD-84326, 2.6 to 2.3 Å) the modified half correlated 0.13 to 0.15 with the X-ray model, the input 0.05. Terwilliger
et al. (2020) handle this regime by fitting the FSC and carrying error ratios over from lower shells. The prior's input
is also continued past the input FSC's end to `reach_ratio` × the resolution (0.8). There it is weighted by the FSC's
exponential tail, fitted over the shells below 0.2 as in that paper.

## Measured against independent X-ray models

The development entries of the study were the E6 benchmark entries (X-ray models docked into the input map
only), nine EMDB entries with deposited models, and CB1-Gi. Scores are the mean map-model FSC from the input's
resolution to 0.6 Å finer. "Self-fitted" is DensityModify with the self-fitted prior and `final_filter` cv, "defaults" its defaults, and
`resolve_cryo_em` is Phenix 2.1 with the reported resolution and the sequence, on the same half maps:

| Entry | Input resolution | Input | Self-fitted | Defaults | resolve_cryo_em |
|---|---|---|---|---|---|
| aldolase, EMD-76791 (vs 1ZAH) | 3.24 Å | 0.339 | 0.342 | 0.499 | 0.474 |
| AcrB, EMD-18782 (vs 4DX5) | 4.04 Å | 0.389 | 0.437 | 0.444 | 0.474 |
| haemoglobin, EMD-76804 (vs 2DN1) | 4.01 Å | 0.135 | 0.179 | 0.200 | 0.203 |
| GroEL, EMD-84326 (vs 1SS8) | 3.15 Å | 0.138 | 0.189 | 0.258 | 0.270 |
| catalase, EMD-17962 (vs 1DGF) | 3.58 Å | 0.324 | 0.350 | 0.428 | 0.427 |

On the nine EMDB entries and CB1-Gi, the defaults were at or above the self-fitted settings on all ten, and above
`resolve_cryo_em` on six. Phenix stayed ahead on four maps coarser than 3.6 Å: a 160-pixel box, two micelle-embedded
receptors, and a 4.8 Å map. The development numbers are recorded with the script
`scripts/denmod_gap.py`. The held-out test is pre-registered in
`records/data/e8-denmod-heldout-protocol.json`. The haemoglobin map's per-residue Q stays 0.011
below the input map's; with the self-fitted settings it was 0.015 below, and Phenix's was 0.013 below.

The held-out test used four EMDB entries chosen and pre-registered before download, with the method frozen first.
Scores are M1 for the input / self-fitted / defaults / `resolve_cryo_em`:

| Entry | Input | Self-fitted | Defaults | `resolve_cryo_em` |
|---|---|---|---|---|
| SHMT2, EMD-18436 (vs 8AQL) | 0.183 | 0.249 | 0.252 | 0.320 |
| alpha-hemolysin, EMD-67646 (vs 7AHL) | 0.299 | 0.279 | 0.365 | 0.421 |
| CTP synthase, EMD-42611 (vs 4ZDJ) | 0.270 | 0.330 | 0.329 | 0.379 |
| GAPDH, EMD-27579 (vs 6YND) | 0.225 | 0.336 | 0.360 | 0.350 |

On all four, the defaults were at or above the self-fitted settings (within 0.01 on two). Per-residue Q was within
0.006 of the input map. The data-omit test showed no density restored where data were removed. Phenix
`resolve_cryo_em` stayed ahead on three of the four entries, by 0.05 to 0.07. Where it is ahead, the gap lies in the
shells finer than about 0.4 Å past the input's resolution. There the other half map holds too little signal to verify
the modified map, so DensityModify keeps the input.

## A worked example with the self-fitted prior

These numbers were measured with the self-fitted prior and the final filter `cv`, not with the defaults; for the
defaults, see the section above. Mean map-model
FSC from the input's resolution to 0.6 Å finer, for the input half maps, this job, and Phenix
`resolve_cryo_em` (Terwilliger et al. 2020; Phenix 2.1, default settings, a sequence file with all copies) on the same
half maps, each against a deposited model:

| Data set | Input resolution | Model | Input | DensityModify | resolve_cryo_em |
|---|---|---|---|---|---|
| beta-galactosidase (EMPIAR-10204) | 2.98 Å | PDB 6CVM | 0.266 | 0.424 | 0.428 |
| INX-6 (EMPIAR-10291) | 3.48 Å | PDB 6KFH | 0.137 | 0.230 | 0.250 |
| HCN1 (EMPIAR-10081) | 3.70 Å | PDB 5U6O | 0.274 | 0.361 | 0.317 |
| CB1-Gi (EMPIAR-10288) | 3.81 Å | PDB 6N4B | 0.296 | 0.376 | 0.431 |

The model of INX-6 was built into a map from the same images, so it is not fully independent. DensityModify then took
about 1 s per map on one GPU, and `resolve_cryo_em` 0.7 to 1.8 min on 16 CPU cores. With the current defaults
(`prior` auto: three candidates) a job takes 0.6, 1.7 and 6.3 s at boxes 128, 200 and 300 on an RTX 5090, and a single
library candidate about 10 % more than the refinement hook's call. A prior taken from deposited density, a
protein volume from the sequence, more modification cycles and region weights by local resolution were neutral or
worse on these sets.

## The algorithm

1. Run Sharpen's post-processing on the input halves in the solvent mask: corrected FSC, B-factor, resolution.
2. Build each half's own protein mask.
3. Filter both halves by $F$; make the noise map from their difference.
4. Per half: the local signal scale; fit the protein prior (EM with the noise deconvolved, on up to 400,000 voxels)
   and the solvent prior; take posterior means; blend by the protein mask.
5. Per half and region (protein, rest of the mask): the per-shell covariances (smoothed over $\pm$ `smooth_shells`),
   the weights and the combined half; the two regions blended by the protein mask. Past the input FSC's end (its first
   shell at or below 0.01) a shell is combined only where the modified half's covariance with the other half beats the
   same covariance with that other half's phases randomised from the end on: a mask-only null, built as for the
   corrected masked FSC. In a shared mask both maps carry the mask's imprint of the lower shells; without the null,
   halves of a simulated 9.1 Å refinement came out anti-correlated with the truth past the end (FSC −0.14 on average),
   with it +0.06.
6. The cross-validated FSC, the modified halves' own FSC beside it, the final map; a directional FSC, cross-validated
   cone by cone the same way. A cone's cross-validated value is a measurement only while the input halves' FSC in that
   cone stands above three times its predicted noise (and above 0.02); past that shell the cone has no value, and a
   cone that has not crossed 0.143 by then has no crossing of its own. Where density modification extends the
   resolution, the crossings of most cones lie past that shell: the cross-validated directional FSC is then reported
   as not measured (no cFAR, sphericity or anisotropy), and the page shows the input halves' directional FSC, corrected
   for the mask, in its place.

## In the code

The noise-deconvolved Gaussian mixture (look for `tot = v + s2`: each component is seen through the noise):

<details><summary><code>celeris.denmod.fit_prior</code> · celeris/denmod.py:395 · 51 lines</summary>

```python
def fit_prior(x: torch.Tensor, w: torch.Tensor, sigma, k: int = 3, iters: int = 80, max_n: int = 400_000,
              seed: int = 0) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
    """A mixture of k Gaussians (pi, mu, v) for the noise-free values y of voxels x = y + N(0, sigma^2), weights w
    (extreme deconvolution, 1D). sigma: one number, or a map like x (each voxel's own noise: heteroscedastic). Fitted on
    at most max_n voxels (k = 1 with one sigma: on all of them, below)."""
    dev = x.device
    wide = gpu.wide(x)                            # (float32 on MPS)
    het = torch.is_tensor(sigma) and sigma.numel() > 1
    if k == 1 and not het:  # one component: the EM below depends on the weighted mean and variance alone (b - mu' =
        # v / tot (x - mean)), so the same iterations run on those two numbers of every voxel. The solvent fit was a
        # 400k sample drawn by a CPU randperm of all its voxels (16M at box 256: 0.27 s of the 0.3 s fit).
        # Running sums over chunks: the solvent is most of the box, and its voxels and weights gathered in float64
        # with their temporaries were ~12 GiB at box 604 (DensityModify out of memory on a 24 GB card)
        mean, var_x, sample = _weighted_moments(x.reshape(-1), w.reshape(-1), wide, 100_000)
        s2 = float(sigma) ** 2
        mu = float(sample.median())                                   # the start, as below: the median
        v = max(var_x - s2, 1e-6 * var_x + 1e-12)
        for _ in range(iters):
            tot = v + s2
            c = v / tot
            mu = mu + c * (mean - mu)
            v = max(c * c * var_x + v * s2 / tot, 1e-8 * var_x + 1e-12)
        one = lambda a: torch.tensor([a], device=dev, dtype=gpu.wide(dev))   # noqa: E731 (float32 on MPS)
        return one(1.0), one(mu), one(v)
    w = w.reshape(-1)
    sel = torch.nonzero(w > 0)[:, 0]
    if len(sel) > max_n:
        g = torch.Generator(device="cpu").manual_seed(seed)
        sel = sel[torch.randperm(len(sel), generator=g)[:max_n].to(dev)]
    x, w = x.reshape(-1)[sel].to(wide), w[sel].to(wide)    # (selected first, then widened: no full-size copies)
    if het:
        s2 = (sigma.reshape(-1)[sel].to(x.dtype) ** 2)[:, None]
        s2m = float(s2.mean())
    else:
        s2 = s2m = float(sigma) ** 2
    q = torch.linspace(0.5 / k, 1 - 0.5 / k, k, device=dev, dtype=x.dtype)
    mu = torch.quantile(x[:min(len(x), 100_000)], q)
    var_x = float(((x - (w * x).sum() / w.sum()) ** 2 * w).sum() / w.sum())
    v = torch.full((k,), max(var_x - s2m, 1e-6 * var_x + 1e-12) / k, device=dev, dtype=x.dtype)
    pi = torch.full((k,), 1.0 / k, device=dev, dtype=x.dtype)
    for _ in range(iters):
        tot = v + s2
        lp = torch.log(pi) - 0.5 * torch.log(2 * math.pi * tot) - 0.5 * (x[:, None] - mu) ** 2 / tot
        r = torch.softmax(lp, 1) * w[:, None]
        rs = r.sum(0).clamp_min(1e-12)
        b = mu + v / tot * (x[:, None] - mu)                 # each component's posterior mean of y
        bv = v * s2 / tot                                    # ... and variance
        pi = (rs / rs.sum()).clamp_min(1e-6)
        mu = (r * b).sum(0) / rs
        v = ((r * ((b - mu) ** 2 + bv)).sum(0) / rs).clamp_min(1e-8 * var_x + 1e-12)
    return pi, mu, v
```

</details>

[celeris/denmod.py lines 395-445 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/denmod.py#L395-L445)

The posterior mean that modifies the voxels:

<details><summary><code>celeris.denmod.posterior_mean</code> · celeris/denmod.py:448 · 14 lines</summary>

```python
def posterior_mean(x: torch.Tensor, prior, sigma, chunk: int = 4_000_000) -> torch.Tensor:
    """E[y | x] for x = y + N(0, sigma^2), y ~ the mixture prior (pi, mu, v); sigma one number or a map like x."""
    pi, mu, v = (p.float() for p in prior)
    het = torch.is_tensor(sigma) and sigma.numel() > 1
    sf = sigma.reshape(-1).float() if het else None
    out = torch.empty_like(x).reshape(-1)
    xf = x.reshape(-1)
    for i in range(0, len(xf), chunk):
        xx = xf[i:i + chunk, None]
        tot = v + (sf[i:i + chunk, None] ** 2 if het else float(sigma) ** 2)
        lp = torch.log(pi) - 0.5 * torch.log(tot) - 0.5 * (xx - mu) ** 2 / tot
        r = torch.softmax(lp, 1)
        out[i:i + chunk] = (r * (mu + v / tot * (xx - mu))).sum(1)
    return out.reshape(x.shape)
```

</details>

[celeris/denmod.py lines 448-461 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/denmod.py#L448-L461)

The local signal scale:

<details><summary><code>celeris.denmod.local_scale</code> · celeris/denmod.py:473 · 35 lines</summary>

```python
def local_scale(x: torch.Tensor, mask: torch.Tensor, sp: float, apix: float, sd_a: float,
                floor: float = 0.1, min_signal: float = 0.01) -> torch.Tensor:
    """The local signal scale of x inside the soft protein mask, relative to the whole protein's: sqrt((local variance
    of x - sp^2) / (variance of x - sp^2)), the local variance the window's own, G(x^2 w) / G(w) - (G(x w) / G(w))^2
    (G a Gaussian of sd sd_a A, w the mask), the local signal variance at least `floor` of the protein's (sp: x's
    noise sd). Ones (no scaling) when the protein's signal variance is not reliably positive (below min_signal of the
    variance of x): a ratio of local and global estimates near 0 / 0 is noise (and overflowed float32)."""
    inside = mask >= 0.5
    if not bool(inside.any()):
        return torch.ones_like(x)
    gv = float(((x - x[inside].mean()) ** 2)[inside].mean())
    sig = gv - sp ** 2
    if not (math.isfinite(sig) and sig > min_signal * gv):
        return torch.ones_like(x)
    # (the same numbers as _gauss three times, in place with one kernel: at box 604 the temporaries were ~8 GiB)
    n = x.shape[0]
    k = torch.fft.fftfreq(n, device=x.device) / apix
    kz = torch.fft.rfftfreq(n, device=x.device) / apix
    g = torch.exp(-2 * math.pi ** 2 * sd_a ** 2 * (k[:, None, None] ** 2 + k[None, :, None] ** 2 + kz[None, None, :] ** 2))

    def smooth(v):              # (v: a list holding the map, emptied here so that its memory goes before the FFT's)
        f = torch.fft.rfftn(v.pop())
        return torch.fft.irfftn(f.mul_(g), s=x.shape)

    w = mask.clamp_min(0)
    den = smooth([w.clone()]).clamp_min_(1e-3)
    lm = smooth([x * w]).div_(den)
    xxw = x * x
    xxw.mul_(w)
    del w
    lv = smooth([xxw]).div_(den)
    del den, g
    lv.sub_(lm * lm)
    del lm
    return lv.sub_(sp ** 2).clamp_min_(floor * sig).div_(sig).sqrt_()
```

</details>

[celeris/denmod.py lines 473-507 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/denmod.py#L473-L507)

The per-shell maximum-likelihood weights and the "keep the input where it is not beaten" rule:

<details><summary><code>celeris.denmod.combine</code> · celeris/denmod.py:711 · 31 lines</summary>

```python
def combine(X: list, g: torch.Tensor, P: torch.Tensor, q_in: torch.Tensor, sh, nsh, smooth: int = 2,
            sel: torch.Tensor | None = None, floor: torch.Tensor | None = None) -> dict:
    """Per-shell weights w = Sigma^-1 g of the best linear estimate of the signal from the spectra X (masked maps; X[0]
    the input), g (nsh, m) their covariance with the signal, P its power; q = w . g / P (the predicted squared
    correlation with the truth). Shells where q does not beat q_in (the input's) keep the input. sel: Sigma from
    these voxels only (0 / 1 on the spectra's grid; g, P, q_in then from the same ones). floor (nsh,): the modified
    maps' covariance with the signal must exceed it (density_modify: what the mask alone gives past the input FSC's
    end, -inf elsewhere)."""
    m = len(X)
    S = torch.empty(nsh, m, m, dtype=gpu.wide(P.device), device=P.device)
    for j in range(m):
        for k in range(j, m):
            pr = (X[j] * X[k].conj()).real
            v = _ssum(pr if sel is None else pr * sel, sh, nsh)
            S[:, j, k] = S[:, k, j] = smooth(v) if callable(smooth) else _smooth(v, smooth)
    S = S + torch.diag_embed(1e-7 * torch.diagonal(S, dim1=1, dim2=2))
    empty = torch.diagonal(S, dim1=1, dim2=2).min(1).values <= 0       # a shell without voxels (sel): the input
    S[empty] = torch.eye(m, dtype=S.dtype, device=S.device)
    ok = P > 1e-6 * P[1:].abs().max()
    Ps = torch.where(ok, P, torch.ones_like(P))
    w = gpu.back(torch.linalg.solve(gpu.exact(S), gpu.exact(g)[..., None])[..., 0], S)    # (MPS: on the CPU)
    q = (w * g).sum(1) / Ps
    good = ok & (q > q_in.clamp_min(0)) & (q <= 1.0)
    good &= (g[:, 1:] > 0).all(1)      # a modified map whose covariance with the signal reads negative is noise there
    if floor is not None:
        good &= (g[:, 1:] > floor[:, None]).all(1)
    # (past the input's FSC; CB1 map-model FSC 3.2-2.6 A 0.017 -> 0.060, the input 0.038; the res..res-0.6 A bands of
    # the four bench sets unchanged within 0.001)
    w0 = torch.zeros_like(w)
    w0[:, 0] = 1
    return dict(w=torch.where(good[:, None], w, w0), q=torch.where(good, q, q_in.clamp(0, 1)), good=good)
```

</details>

[celeris/denmod.py lines 711-741 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/denmod.py#L711-L741)

The whole: filter, modify each half, combine against the other half, and the cross-validated FSC (`f_cv`).

<details><summary><code>celeris.denmod.density_modify</code> · celeris/denmod.py:1030 · 315 lines</summary>

```python
def density_modify(h1, h2, mask, apix: float, s: DensityModifySettings | None = None, dev=None, log=print,
                   lean: bool = False, prior_inputs=None) -> dict:
    """Density modification of half maps h1, h2 (n^3) with a soft solvent mask (0..1). Returns dict(half1, half2
    (modified, unbiased), full (their average), map (final, sharpened), map_input (the input through the same kind
    of filter), fsc (curves per shell: input, cv, dm, half1_vs_input2, half2_vs_input1), resolutions, warnings).
    lean (reference_prior, every refinement iteration): only what the hook reads - half1 / half2 as tensors on dev,
    fsc input / cv, the resolutions; no final map, no map_input, no FSC of the modified halves (dm: NaN). Modified
    halves stay on dev; shell curves and fit statistics are copied to the host. The modified halves are the same
    as without it.
    Memory: planned from the free memory before anything is put on the GPU (_plan_device, BYTES_PER_VOXEL); a box that
    does not fit runs on the CPU (r["device"] "cpu", a log line), lean halves returned on dev as usual."""
    from .sharpen import SharpenSettings, postprocess
    s = s or DensityModifySettings()
    if s.box_margin_a > 0:
        return _boxed(h1, h2, mask, apix, s, dev, log, lean)
    if s.prior == "auto":
        return _auto_prior(h1, h2, mask, apix, s, dev, log, lean)
    if int(s.cycles) > 1 and prior_inputs is None:
        from dataclasses import replace
        one = replace(s, cycles=1)
        r = density_modify(h1, h2, mask, apix, one, dev=dev, log=lambda *a: None, lean=True)
        for c in range(1, int(s.cycles)):
            last = c == int(s.cycles) - 1
            r = density_modify(h1, h2, mask, apix, one, dev=dev, log=log if last else (lambda *a: None),
                               lean=lean if last else True, prior_inputs=(r["half1"], r["half2"]))
        return r
    dev = home = torch.device(dev or gpu.default())
    t0 = time.perf_counter()
    dev = _plan_device(int(np.shape(h1)[0]), dev, log)
    if dev != home:
        r = density_modify(h1.cpu() if torch.is_tensor(h1) else h1, h2.cpu() if torch.is_tensor(h2) else h2,
                           mask.cpu() if torch.is_tensor(mask) else mask, apix, s, dev=dev, log=log, lean=lean,
                           prior_inputs=None if prior_inputs is None else tuple(
                               v.cpu() if torch.is_tensor(v) else v for v in prior_inputs))
        if lean:                                        # (the modified halves where the caller's maps are)
            r["half1"], r["half2"] = r["half1"].to(home), r["half2"].to(home)
        r.update(device="cpu", seconds=round(time.perf_counter() - t0, 2))
        return r
    a1, a2, m = (v.to(dev).float() if torch.is_tensor(v) else torch.as_tensor(np.asarray(v), dtype=torch.float32,
                                                                              device=dev) for v in (h1, h2, mask))
    m = m.clamp(0, 1)
    n = a1.shape[0]
    box_a = n * apix
    nsh = n // 2 + 1
    sh = _shell_index(n, dev)
    # the input: Sharpen's numbers (corrected masked FSC, B-factor) - the code a Sharpen job runs
    pp = postprocess(a1, a2, m, apix,
                     SharpenSettings(b_factor=s.b_factor, fit_from_a=s.fit_from_a, local_res=False), dev=dev,
                     statistics_only=True)
    b = float(pp["b_factor"])
    f12 = torch.as_tensor(np.nan_to_num(pp["fsc"]["corrected"], nan=0.0), device=dev, dtype=gpu.wide(dev))
    res_in = float(pp["resolution_a"])
    if s.protein_lowpass_a >= 0:    # each half's own protein / solvent boundary: its map thresholded (halves=: the
                                    # threshold's noise level, one number, from the half difference), in the solvent mask
        from .masking import _grid, auto_mask, noise_sigma
        lp = s.protein_lowpass_a or max(6.0, 2 * res_in)
        nb_, vox_ = _grid(n, apix, lp)
        sd_ = noise_sigma(a1, a2, nb_, vox_, lp)     # the threshold's noise level: one number for both (as before)
        ks = [5.0, 5.0]
        if s.protein_mass_kda > 0:     # the protein's volume from its mass: each half's threshold set so that its
            ks = [_volume_k_sigma(h, m, apix, lp, sd_, s.protein_mass_kda) for h in (a1, a2)]     # core holds it
        half_masks = list(auto_mask(h, apix, lowpass_a=lp, k_sigma=k_, extend_a=s.protein_extend_a,
                                     soft_a=s.protein_soft_a, halves=(a1, a2), noise_sd=sd_) * m
                          for h, k_ in zip((a1, a2), ks))
    else:
        half_masks = [m, m]
    b_filt = torch.exp(-b * (torch.arange(nsh, device=dev, dtype=gpu.wide(dev)) / box_a) ** 2 / 4)
    fw = f12.clamp(0, 1).clone()
    z = torch.nonzero(fw[3:] <= 0.01)
    if len(z):
        fw[3 + int(z[0]):] = 0
    fw = fw ** float(s.filter_power)
    if s.extend_to > 0 and len(z):      # past the input's FSC, to extend_to x the resolution: a constant weight
        k0, k1 = 3 + int(z[0]), min(nsh, int(box_a / (s.extend_to * res_in)) + 1)
        if k1 > k0:
            fw[k0:k1] = float(s.extend_weight)
    if s.reach_ratio > 0 and len(z):    # past the input's FSC, to reach_ratio x the resolution: its fitted tail
        k0, k1 = 3 + int(z[0]), min(nsh, int(box_a / (s.reach_ratio * res_in)) + 1)
        ft = fsc_tail(f12, k0)
        if ft is not None and k1 > k0:
            fw[k0:k1] = ft[k0:k1].clamp(0, 1) ** float(s.filter_power)
    def lib(d_):
        pi_, mu_, v_ = library_prior(s.target_ratio * d_, s.target_envelope_a, dev=dev)
        return (pi_, mu_ * float(s.target_gain), v_ * float(s.target_gain) ** 2)
    target = None
    if s.prior == "library":
        target = lib(res_in)
        if s.target_local and int(s.target_levels) > 1:
            target = _local_targets(a1, a2, m, apix, res_in, int(s.target_levels), lib, log)
    elif s.prior != "self":
        raise ValueError(f"prior {s.prior!r}: 'self', 'library' or 'auto'")
    F = (b_filt * fw).float()[sh].reshape(n, n, nsh)
    if s.aniso_prior:                   # the prior's input without the halves' anisotropic fall-off (mean B kept)
        F = F * anisotropy_flattener(a1, a2, m, apix, res_in)
    A = [torch.fft.rfftn(a1), torch.fft.rfftn(a2)]
    P_in = A if prior_inputs is None else [torch.fft.rfftn(torch.as_tensor(v, device=dev).float()) for v in prior_inputs]
    noise_f = (P_in[0] - P_in[1]) * F / math.sqrt(2)
    noise = torch.fft.irfftn(noise_f, s=(n,) * 3)
    bands_ = None
    if int(s.band_levels) > 1:          # nested low-passes: 2 x, ... the resolution, the last = everything
        cuts = list(np.geomspace(2.0 * res_in, 1.4 * res_in, int(s.band_levels) - 1)) if int(s.band_levels) > 2 \
            else [1.6 * res_in]
        kk = sh.reshape(n, n, nsh)
        bands_ = [(d_, kk <= box_a / d_) for d_ in cuts] + [(res_in, None)]
    D, info = [], []
    for i in (0, 1):
        if bands_ is None:
            d, inf = modify(torch.fft.irfftn(P_in[i] * F, s=(n,) * 3), noise, half_masks[i], s.components, apix,
                            s.local_scale_a, s.local_scale_floor, s.local_center_a, target=target)
            D.append(torch.fft.rfftn(d))
        else:
            spec, done_ = torch.zeros_like(P_in[i]), torch.zeros(P_in[i].shape, dtype=torch.bool, device=dev)
            for d_, keep in bands_:
                lpf = keep if keep is not None else torch.ones_like(done_)
                x_b = torch.fft.irfftn(P_in[i] * F * lpf, s=(n,) * 3)
                n_b = torch.fft.irfftn(noise_f * lpf, s=(n,) * 3)
                t_b = target if (keep is None or s.prior != "library") else lib(d_)
                d, inf = modify(x_b, n_b, half_masks[i], s.components, apix, s.local_scale_a, s.local_scale_floor,
                                s.local_center_a, target=t_b)
                sel_ = lpf & ~done_
                spec = torch.where(sel_, torch.fft.rfftn(d), spec)
                done_ |= sel_
                del x_b, n_b
            D.append(spec)
        info.append(inf)
        del d                           # (its spectrum is kept)
    del noise, noise_f, F, P_in
    # a half modify() left unmodified (no protein region) is returned as its original input: no combination, no solvent
    # weighting, its cross-half FSC the input's (combining it changed it by ~14 %)
    skipped = [bool(inf.get("unmodified")) for inf in info]

    smoother = [s.smooth_shells]
    hw = torch.ones((1, 1, nsh), device=dev, dtype=torch.float32)    # Friedel weights of the rfft grid's last axis
    hw[..., 0] = 0.5
    if n % 2 == 0:
        hw[..., n // 2] = 0.5

    def x(p, q_, sel=None):
        pr = (p * q_.conj()).real
        v = _ssum(pr if sel is None else pr * sel, sh, nsh)
        return smoother[0](v) if callable(smoother[0]) else _smooth(v, smoother[0])

    # Past the input FSC's end (its first shell <= 0.01 from shell 3 on) the modified half's covariance with the other
    # half, both in one mask, holds what the mask spreads there from the lower shells. A shell there is combined only
    # where that covariance beats the same with the other half's phases randomised from that shell on (a mask-only
    # null: the shells below and the mask as they are, corrected_masked_fsc's construction, NULL_DRAWS draws). Without it
    # relion_project particles refined to 9.1 A gave modified halves anti-correlated with the truth past the end
    # (-0.33 at 7 A, the input +0.01), while beta-gal's real gains there stay (numbers at NULL_DRAWS).
    k_end = 3 + int(z[0]) if len(z) else nsh
    noise_v = None
    if k_end < nsh:
        from .abinitio import phase_noise
        noise_v = phase_noise((n,) * 3, 7, 2 * NULL_DRAWS)     # (on the host)

    def null_of(d_, j):
        """Half j with its phases randomised from shell k_end on (draw d_): made when it is used, not kept (memory)."""
        ph = torch.fft.rfftn(noise_v[2 * d_ + j].to(dev))
        ph = ph / ph.abs().clamp_min(1e-30)
        return torch.fft.irfftn(torch.where(sh.reshape(A[j].shape) >= k_end, A[j].abs() * ph, A[j]), s=(n,) * 3)

    draws = range(NULL_DRAWS) if noise_v is not None else range(0)
    past = torch.arange(nsh, device=dev) >= k_end

    def weights(i, MA, MD, sel=None, MN=None, extrap=False):
        smoother[0] = s.smooth_shells
        if s.adaptive_stats:
            pr = (MA[0] * MA[1].conj()).real
            if sel is not None:
                pr = pr * sel
            # the z-test on the signal power counts each independent Fourier term once: the kx = 0 (and Nyquist)
            # planes of the half spectrum hold each term and its Friedel mate, so half weight there
            smoother[0] = _adaptive_smoother(_ssum(pr * hw, sh, nsh), _ssum(pr * pr * hw, sh, nsh),
                                             _ssum(torch.ones_like(pr) if sel is None else sel.expand_as(pr), sh, nsh),
                                             s.smooth_shells, max(int(s.adaptive_max), s.smooth_shells), s.adaptive_z)
            del pr
        P = x(MA[0], MA[1], sel)                             # the signal power (in the mask)
        cD = x(MD[i], MA[1 - i], sel)                        # the modified half's covariance with the signal
        q_in = P / (torch.sqrt(x(MA[i], MA[i], sel)) * torch.sqrt(x(MA[1 - i], MA[1 - i], sel))).clamp_min(1e-30)
        floor = None
        if MN:                                               # the mask-only null of cD past the end
            c0 = sum(x(MD[i], mn[1 - i], sel) for mn in MN) / len(MN)
            floor = torch.where(past, c0, torch.full_like(c0, -float("inf")))
        wt = combine([MA[i], MD[i]], torch.stack([P, cD], 1), P, q_in, sh, nsh, smoother[0], sel, floor)
        if extrap and s.extrapolate and sel is None:
            vAi, vAj, vD = x(MA[i], MA[i]), x(MA[1 - i], MA[1 - i]), x(MD[i], MD[i])
            cnt = _ssum(hw.expand(MA[i].shape), sh, nsh)        # independent terms per shell
            k_x = min(nsh, int(box_a / (s.extrapolate_ratio * res_in)) + 1)
            ext = extrapolated_weights(P, cD, vAi, vAj, vD, cnt, wt, k_x, s.extrapolate_z)
            if ext is not None:
                wt, info_ext = ext
                extrap_info.append(info_ext)
        return wt

    par = _parity(n, dev) if s.cv_split else None
    extrap_info = []

    def combined(i, MA, MD, unbiased=True, MN=None):
        """Half i's combination with the weights measured in the masked spectra MA, MD (a spectrum); MN: the null's
        masked spectra (pairs)."""
        if par is None:
            return _apply([A[i], D[i]], weights(i, MA, MD, None, MN, extrap=unbiased), sh, n, unbiased=unbiased,
                          spectrum=True)
        w_all = weights(i, MA, MD, None, MN)   # each parity's voxels combined with the weights fitted on the other's
        w_odd, w_even = weights(i, MA, MD, par, MN), weights(i, MA, MD, 1 - par, MN)
        for w_ in (w_odd, w_even):              # the few voxels of the lowest shells: fitted on all of them
            for k_ in w_:
                w_[k_][:3] = w_all[k_][:3]
        return (_apply([A[i], D[i]], w_even, sh, n, unbiased=unbiased, spectrum=True) * par
                + _apply([A[i], D[i]], w_odd, sh, n, unbiased=unbiased, spectrum=True) * (1 - par))

    # (memory: weights() reads the modified spectra MD[i] and the null mn[1 - i] of half i only, so each half's loop
    # makes those alone - at box 604 every full-size map is 0.8 GiB)
    if s.split_weights and s.protein_lowpass_a >= 0:
        # per half: the protein (its own soft protein mask) and the rest of the solvent mask, each with its own weights.
        # The rest is left as the estimate itself (w . X, signal scale q): divided by q, as the protein is, a region
        # with little signal (pure solvent: q ~ 0) had its noise multiplied by up to 1 / q
        halves = [None, None]
        for i in (0, 1):
            if skipped[i]:
                halves[i] = (a1, a2)[i].clone()
                continue
            halves[i] = torch.zeros_like(a1)
            dr = torch.fft.irfftn(D[i], s=(n,) * 3)
            nl = [null_of(d_, 1 - i) for d_ in draws]
            share = torch.where(m > 1e-6, half_masks[i] / m.clamp_min(1e-6), torch.zeros_like(m)).clamp(0, 1)
            for unb in (True, False):
                r_ = share if unb else share.neg_().add_(1)    # (1 - share, in place: the same numbers)
                mr = m * r_
                MA = [torch.fft.rfftn(a * mr) for a in (a1, a2)]
                MD = {i: torch.fft.rfftn(dr * mr)}
                MN = [{1 - i: torch.fft.rfftn(v * mr)} for v in nl]     # (weights reads mn[1 - i])
                del mr
                spec = combined(i, MA, MD, unb, MN)
                del MA, MD, MN
                halves[i] += torch.fft.irfftn(spec, s=(n,) * 3).mul_(r_)
                del spec
            del dr, nl, share, r_
            D[i] = half_masks[i] = None         # (half i's own: done)
    else:
        MA = [torch.fft.rfftn(a * m) for a in (a1, a2)]
        MD = [torch.fft.rfftn(torch.fft.irfftn(x_, s=(n,) * 3) * m) for x_ in D]
        MN = [[torch.fft.rfftn(null_of(d_, j) * m) for j in (0, 1)] for d_ in draws]
        halves = [(a1, a2)[i].clone() if skipped[i] else torch.fft.irfftn(combined(i, MA, MD, True, MN), s=(n,) * 3)
                  for i in (0, 1)]
        del MA, MD, MN
    D.clear()
    A.clear()                           # (nothing below reads the spectra or the protein masks)
    half_masks = par = None
    u1, u2 = halves
    # cross-validated FSC: each modified half against the other's untouched half
    f_dm = None if lean else _fsc(u1, u2, m)
    f1o, f2o, f_cv, f12_cv, cv_support = cross_validated(a1, a2, u1, u2, m, f12,
                                                         (pp.get("fsc_dip") or {}).get("source") == "unmasked", skipped)
    if f_dm is None:
        f_dm = torch.full_like(f1o, float("nan"))
    curves = {k: v[:nsh].cpu().numpy() for k, v in dict(input=f12, cv=f_cv, dm=f_dm, half1_vs_input2=f1o,
                                                         half2_vs_input1=f2o).items()}
    if cv_support == "unmasked":
        curves["input_cv_support"] = f12_cv[:nsh].cpu().numpy()     # (the ratio's input curve, unmasked)
    k_end = int(np.argmax(np.isnan(pp["fsc"]["corrected"]))) or nsh
    for v in curves.values():
        v[k_end:] = np.nan
    res_cv, res_inp = (resolution_from_fsc(curves[k], box_a) for k in ("cv", "input"))
    if lean:
        return dict(half1=u1, half2=u2, fsc=curves, box_a=box_a, apix=apix, b_factor=b, resolution_a=res_cv,
                    cv_support=cv_support,
                    resolution_input_a=res_inp, resolution_dm_a=float("nan"), priors=info, skipped=skipped,
                    extrapolated=extrap_info, seconds=round(time.perf_counter() - t0, 2))
    res_dm = resolution_from_fsc(curves["dm"], box_a)
    full = 0.5 * (u1 + u2)
    # the final map: Sharpen's filter with the cross-validated FSC
    if s.final_filter == "cv":
        filt = _weight_filter(torch.as_tensor(np.nan_to_num(curves["cv"], nan=0.0), device=dev), b_filt, res_cv, box_a)
    elif s.final_filter == "cv_input_cut":
        filt = _weight_filter(torch.as_tensor(np.nan_to_num(curves["cv"], nan=0.0), device=dev), b_filt, res_inp,
                              box_a)
    elif s.final_filter == "input":
        filt = _weight_filter(f12, b_filt, res_inp, box_a)
    elif s.final_filter == "match_input":       # per shell, the input map's (Sharpen-filtered) amplitude in the mask:
        # the modification changes the map's content, not its sharpening (cut at the input's resolution)
        fi = _weight_filter(f12, b_filt, res_inp, box_a)
        pi_ = _ssum((torch.fft.rfftn(0.5 * (a1 + a2) * m).abs() ** 2), sh, nsh)
        pi_ = pi_ * fi.to(pi_.dtype) ** 2
        pf_ = _ssum((torch.fft.rfftn(full * m).abs() ** 2), sh, nsh)
        filt = torch.where(fi > 0, torch.sqrt(pi_ / pf_.clamp_min(1e-30)), torch.zeros_like(fi))
        if s.final_filter_extend:          # past the input's cut, to the cross-validated one: the "cv" filter there
            fcv = _weight_filter(torch.as_tensor(np.nan_to_num(curves["cv"], nan=0.0), device=dev), b_filt, res_cv,
                                 box_a)
            filt = torch.where(fi > 0, filt, fcv.to(filt.dtype))
    else:
        raise ValueError(f"final_filter {s.final_filter!r}: 'cv', 'cv_input_cut', 'input' or 'match_input'")
    if s.extrapolate and s.extrapolate_filter and extrap_info:
        filt = _extrapolated_filter(filt, extrap_info, f12, b_filt)
    sharp = torch.fft.irfftn(torch.fft.rfftn(full) * filt.float()[sh].reshape(n, n, nsh), s=(n,) * 3)
    filt_i = _weight_filter(f12, b_filt, res_inp, box_a)    # the input the same way (the figure, comparisons)
    sharp_in = torch.fft.irfftn(torch.fft.rfftn(0.5 * (a1 + a2)) * filt_i.float()[sh].reshape(n, n, nsh), s=(n,) * 3)
    warnings = [f"half {i + 1}: {inf['unmodified']}" for i, inf in enumerate(info) if inf.get("unmodified")]
    if not s.b_factor and int(pp["fit"].get("shells", 0)) < 3:    # the Guinier fit needs 3 shells: B 0 (was unsaid)
        warnings.append(f"the B-factor is 0: the Guinier fit had {int(pp['fit'].get('shells', 0))} shells between "
                        f"fit_from_a {s.fit_from_a:g} Å and the map's resolution - set b_factor, or a coarser fit_from_a")
    if res_cv > res_inp + 1e-3:
        warnings.append(f"density modification did not improve the cross-validated FSC ({res_cv:.2f} vs "
                        f"{res_inp:.2f} A)")
    i143 = min(int(round(box_a / res_cv)), nsh - 1)
    lo, hi = max(3, i143 - 5), min(nsh, i143 + 5)
    gap = float(np.nanmean(curves["dm"][lo:hi] - curves["cv"][lo:hi]))
    log(f"[denmod] FSC 0.143: input {res_inp:.2f} A, cross-validated {res_cv:.2f} A (the modified halves' own FSC "
        f"{res_dm:.2f} A: {gap:+.2f} near the crossing, what the prior made alike in both); noise sd "
        f"{info[0]['sigma_noise_protein']:.3g}, signal sd {info[0]['sigma_signal_protein']:.3g} in the protein; "
        f"{time.perf_counter() - t0:.1f} s")
    return dict(half1=u1.cpu().numpy(), half2=u2.cpu().numpy(), full=full.cpu().numpy(), map=sharp.cpu().numpy(),
                map_input=sharp_in.cpu().numpy(), mask=m.cpu().numpy(), fsc=curves, box_a=box_a, apix=apix,
                b_factor=b, resolution_a=res_cv, resolution_input_a=res_inp, resolution_dm_a=res_dm, cv_support=cv_support,
                fsc_gap=round(gap, 3), priors=info, warnings=warnings, skipped=skipped, extrapolated=extrap_info,
                seconds=round(time.perf_counter() - t0, 2))
```

</details>

[celeris/denmod.py lines 1030-1344 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/denmod.py#L1030-L1344)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `mask` | auto | The solvent mask: auto (from the half maps, as Sharpen's `halves`; a helical refinement: its own mask), input (the input job's mask), a MaskCreate job or an .mrc file. |
| `cls` | 0 | For an input with classes: the class (1-based); 0 = the class with the most particles. |
| `components` | 3 | Gaussians in the protein prior (5 gave the same on beta-galactosidase and INX-6). |
| `b_factor` | 0 | The B-factor (Å²) of the prior's input filter and of the final map; 0 = the half maps' Guinier fit, as in Sharpen. |
| `fit_from_a` | 10 | The Guinier fit starts at this resolution (Å). |
| `smooth_shells` | 2 | Per-shell statistics averaged over ± this many shells. |
| `filter_power` | 0.5 | The exponent of the FSC in the prior's input filter; 1 = the half's Wiener filter. Against the deposited models above, 0.5 raised the map-model FSC in the top 0.6 Å band by 0.002 to 0.035 over 1; 0.25 and 0.7 were worse on average. |
| `local_scale_a` | 8 | The window (Gaussian standard deviation, Å) of the local signal scale; 0 = off. |
| `local_scale_floor` | 0.1 | The local signal variance is at least this share of the protein's. |
| `local_center_a` | 0 | Experimental: remove each half's smooth local protein background (Gaussian standard deviation, Å) before the prior and add it back after; 0 = off. |
| `extend_to` | 0 | Continue the prior's input past the input FSC's end up to this multiple of the resolution, so that the prior can extrapolate into those shells; 0 = off. Off because the gain changed sign between data sets and with `extend_weight`. |
| `extend_weight` | 0.1 | The weight of those extended shells. |
| `split_weights` | on | Separate combination weights in the protein and in the rest of the solvent mask; off = one set of weights. |
| `protein_lowpass_a` | 0 | Each half's protein mask is made from that half low-passed to this resolution (Å); 0 = max(6 Å, twice the resolution); negative = the solvent mask instead. |
| `protein_extend_a` | 1 | The protein mask is grown by this much (Å). |
| `protein_soft_a` | 4 | The protein mask's soft edge (Å). |
| `prior` | auto | The protein density prior: self (a mixture fitted to the half itself), library (the histogram table at `target_ratio` × the resolution), or auto (both kinds tried; the one that agrees best with the other untouched half is kept). |
| `target_ratio` | 0.8 | The library histogram's resolution as a multiple of the input's, for prior library and for `auto_candidates` entries without a ratio. The default auto candidates are fixed: library at 0.8 and 0.65, and the self-fitted prior. |
| `target_envelope_a` | 3.5 | The table's region: values within this distance of an atom (1.5, 2.5 or 3.5 Å). |
| `adaptive_stats` | on | Combination statistics over a window that widens where a shell's signal is weak. |
| `adaptive_z` | 3 | ... until the window's signal power is this many standard errors above zero. |
| `adaptive_max` | 12 | ... at most ± this many shells. |
| `reach_ratio` | 0.8 | The prior's input continued past the input FSC's end to this multiple of the resolution, weighted by the FSC's fitted tail; 0 = off. |
| `final_filter` | match_input | The final map's filter: match_input (the input map's own amplitude per shell), cv (Sharpen's filter with the cross-validated FSC), cv_input_cut, input. |
| `final_filter_extend` | off | With match_input: past the input's resolution, Sharpen's filter with the cross-validated FSC. Chosen by a pre-registered rule over 19 entries: with it, 4 entries had more than 10 % of residues losing more than 0.05 in Q, against 1 without it (mean Q change +0.0006 with, −0.0023 without; map-model FSC the same). |
| `auto_candidates` | (empty) | With `prior` auto: the candidates, such as library:0.8,library:0.65,self; empty = those three. |
| `target_gain` | 1 | The library histogram's spread relative to the half's signal (1.2 and 1.5 were worse). |
| `target_local` | off | A library model per region at its local resolution, blended between `target_levels` levels; within ±0.004 of one model on 15 development maps. The local resolution is measured from both half maps, so each half's choice of model per region depends on the other half. That makes it a shared statistic, like the solvent mask, not each half's own. |
| `target_levels` | 3 | The number of those levels. |
| `band_levels` | 0 | A library model per resolution band (2 to 4 nested low-passes); within ±0.005 of one model; 0 = off. |
| `extrapolate` | off | Experimental. Past the shells the other half can verify, weights from the trend of the modified half's gain over the input (a lower confidence bound), up to `extrapolate_ratio` × the resolution; shells whose measured weights were accepted keep them. On the 15 development maps it raised the map-model FSC by 0.018 and 0.056 on the two 2.2 Å maps, by 0.003 to 0.008 on three others and by at most 0.0002 on the rest; scored with every map on the same amplitude profile, it was never more than 0.0002 below off. An earlier version, which also replaced accepted measured weights, raised the map-model FSC of a held-out map (TRAP, EMD-44468) by 0.008 while the amplitude-matched score fell by 0.009; a gain that is partly a change of amplitude, not of content, is why it is off until a fresh held-out set has been tested. The delivered map's Q-score does not change, because the final filter cuts those shells (`extrapolate_filter` carries them into the map, but it lowered Q on four maps and is off). The cross-validated FSC measures those shells against the other half like any others; where that half holds no signal (phase-randomised controls) its crossing did not move past the randomisation edge. Because the mask spreads each shell into its neighbours, the crossing can still move by one shell (EMD-43827: 3.51 against 3.56 Å, the curve 0.144 against 0.141 there). |
| `extrapolate_filter` | off | With `extrapolate`: the final map's filter continued into the extrapolated shells with their modelled FSC. It lowered the delivered map's Q-score on four development maps (by up to 0.087 on a 4.8 Å map). |
| `protein_mass_kda` | 0 | Optional: the protein's mass, from its sequence for example. Each half's protein region is set to hold that volume (1.21 Å³ per Da). With the models' masses on the development maps it was not uniform: −0.079 to +0.039. |
| `aniso_prior` | off | Remove the half maps' direction-dependent fall-off before the prior. It lowered the map-model FSC on most development maps. |
| `box_margin_a` | 0 | Experimental: modify only the cube around the solvent mask plus this margin. At 5 and 10 Å it was not uniform on the development maps (−0.015 to +0.025). |
| `extrapolate_ratio` | 0.7 | ... how far, as a multiple of the resolution. |
| `extrapolate_z` | 1 | ... standard errors below the fitted trend. |
| `cycles` | 1 | Modification cycles; 2 and 3 were worse on 4 of 5 benchmark maps. |
| `cv_split` | off | Fit the combination weights on one checkerboard parity of Fourier voxels and apply them to the other. Off because it changed nothing: beta-galactosidase read 2.553 Å with it and 2.569 Å without. |

## Reading the results

- `resolution_a` is the cross-validated 0.143 crossing; `resolution_input_a` the input's;
  `resolution_modified_halves_a` the modified halves' own FSC, which is optimistic by construction. The gap between the
  last two near the crossing (`fsc_gap_modified_vs_cv`) is what the prior made alike in both halves.
- `denmod.png`: the FSC curves (input, cross-validated, modified halves, each modified half against the other input
  half) and slices before and after. A warning appears when the cross-validated resolution is not better than the
  input's.
- `map_unsharpened.mrc` is the average of the modified halves before the final sharpening and FSC weighting, for
  filtering of one's own. It is still density-modified, not a raw reconstruction.
- The test that matters is a map-model FSC against an independent model, as in the worked example.

## Pitfalls

- **Detail the data do not hold.** A prior applied to both halves makes them alike. Judge the result by the
  cross-validated FSC and by a map-model FSC against an independent model, never by the modified halves' own FSC.
- **The modified half maps are not independent.** `half1_unfil.mrc` and `half2_unfil.mrc` must not be sharpened,
  mask-corrected or compared as half maps. Sharpen and a second DensityModify refuse this job as input; start from the
  half maps it came from.
- **A weak domain.** With `local_scale_a` 0 a mobile domain is pulled toward the solvent; keep the local scale on.
- **Density modification inside refinement.** Refine3D's `ref_denmod` applies density modification to the alignment
  references only, never to the reported half maps ([[Refine3D: gold-standard 3D refinement|refine3d]] has its measurements). It keeps the settings it was
  measured with: the self-fitted prior, fixed ± 2 shell statistics, no reach and one candidate. The library prior has
  not been tested inside refinement yet.

## References

1. Terwilliger TC, Ludtke SJ, Read RJ, Adams PD, Afonine PV (2020) Improvement of cryo-EM maps by density modification. *Nature Methods* 17:923-927. [doi:10.1038/s41592-020-0914-9](https://doi.org/10.1038/s41592-020-0914-9)
2. Zhang KYJ, Main P (1990) Histogram matching as a new density modification technique for phase refinement and extension of protein molecules. *Acta Crystallographica Section A* 46:41-46. [doi:10.1107/S0108767389009311](https://doi.org/10.1107/S0108767389009311)
3. Bovy J, Hogg DW, Roweis ST (2011) Extreme deconvolution: Inferring complete distribution functions from noisy, heterogeneous and incomplete observations. *The Annals of Applied Statistics* 5:1657-1677. [doi:10.1214/10-AOAS439](https://doi.org/10.1214/10-AOAS439)
4. Rosenthal PB, Henderson R (2003) Optimal Determination of Particle Orientation, Absolute Hand, and Contrast Loss in Single-particle Electron Cryomicroscopy. *Journal of Molecular Biology* 333:721-745. [doi:10.1016/j.jmb.2003.07.013](https://doi.org/10.1016/j.jmb.2003.07.013)
5. Chen S, McMullan G, Faruqi AR, Murshudov GN, Short JM, Scheres SHW, Henderson R (2013) High-resolution noise substitution to measure overfitting and validate resolution in 3D structure determination by single particle electron cryomicroscopy. *Ultramicroscopy* 135:24-35. [doi:10.1016/j.ultramic.2013.06.004](https://doi.org/10.1016/j.ultramic.2013.06.004)
