# Manifold3D: a non-linear latent space of the particles (experimental)

## In plain words

Proteins move, and each picture shows one of them at one moment. This step uses a neural network to lay all particles
out as on a chart, so that those with a similar shape lie close together. Groups on the chart are different states of
the protein, and paths between them are movements. For every point of the chart the network can draw a map.

It can describe large, curved movements that simpler methods describe badly. But it can also arrange the particles
wrongly, and in tests it was not consistently better than the simpler method ([[Modes3D and ModeMaps: modes of variation at fixed poses|modes3d]]). It is therefore
experimental, and its results need checking.

## The problem

[[Modes3D and ModeMaps: modes of variation at fixed poses|modes3d]] describes each particle's map as the mean plus a *linear* combination of $K$ modes. That is the right model
for small changes, but not for two common cases. A domain that swings far traces a curved path through the space of
maps: a linear model needs many modes for it, and its series cross-fade density instead of moving it. A set of
discrete states sits at the corners of a simplex: the linear coordinates of a mixture of states are spread out, and
clusters in them are less separated than the states are. **Manifold3D** (*Latent space, non-linear*) places every
particle at a point $z_i$ of a low-dimensional latent space (`latent_dim`, 2 to 10) and fits a decoder that makes a 3D
map for any point of it, at the fixed poses of a consensus refinement: a latent-variable model of heterogeneity as in
cryoDRGN (Zhong et al. 2021), with a decoder that makes the coefficients of a few basis maps instead of the map itself.
Discrete states come out as clusters of points, continuous motions as paths through them.

The job type is experimental and hidden from the New job list: on EMPIAR-10076 and EMPIAR-10180 it was not
consistently better than Modes3D (below). Its jobs open, run again and are made from the Python API and MCP.

## The idea in simple terms

A linear model describes the particles as the mean map plus a few sliders, each adding a fixed difference map; a
swinging arm then needs many sliders and still fades rather than moves. A non-linear model lets one knob turn several
sliders together along a curve, so one coordinate can follow the swing and a cluster of coordinates can stand for a
state. The price is a fit that can settle in a wrong arrangement, so every run is checked by fitting the two half
sets apart and comparing what they predict.

## The model

Particle $i$ at its refined pose ($A_i$, $t_i$, CTF $c_i$, contrast scale $a_i$, as in [[Modes3D and ModeMaps: modes of variation at fixed poses|modes3d]]):

$$X_i = a_i\, c_i\, e^{-2\pi i k \cdot t_i}\, P_{A_i} V(z_i) + N_i$$

$$V(z) = \mu + \sum_{m=1}^{M} \phi_m(z)\, W_m$$

with the prior $z_i \sim \mathcal{N}(0, I)$.

$\phi: R^d \to R^M$ is a small neural network (a linear map plus a three-layer MLP with SiLU activations, its last
layer started at zero, so the decoder starts linear), $W_1 \ldots W_M$ are M basis maps (`n_basis`, 16). The maps the
model can make lie on a d-dimensional curved surface inside the (M + 1)-dimensional span of $\mu$ and the $W$'s.

The fit is split in two, each half easy when the other is fixed.

**Fixed basis maps: a quadratic form per particle.** With $c = (1, \phi(z))$ and $Q_i = a_i c_i P_{A_i}[\mu, W_1
\ldots W_M]$ (the M + 1 central slices of the band), the Gaussian log-likelihood of an image is a quadratic in $c$:

$$\log p(X_i \mid z) = -\frac{1}{2} c^T G_i\, c + h_i^T c + \mathrm{const}$$

with $G_i = \mathrm{Re}(Q_i^H D Q_i)$ and $h_i = \mathrm{Re}(Q_i^H D X_i)$

($D$ = 2 / $\sigma^2$ per shell with the half-plane weight). One pass over the images gives every particle's $G_i$ and
$h_i$: (M + 1)(M + 2)/2 + M + 1 numbers. From then on the latent fit never touches an image.

**The latent fit.** Each particle has a variational posterior $q(z_i) = \mathcal{N}(m_i, \mathrm{diag}\, s_i^2)$; there
is no encoder (an auto-decoder: the $m_i$, $s_i$ are free parameters). Network and posteriors maximise the evidence
lower bound (Kingma and Welling 2014) with one reparameterised sample $z = m_i + s_i \epsilon$ per step:

$$\mathcal{L} = \sum_i E_{q}\left[\log p(X_i \mid z)\right] - \frac{1}{2}\sum_i \sum_j \left(m_{ij}^2 + s_{ij}^2 - 1 - 2 \log s_{ij}\right)$$

in minibatches of 4096 particles, Adam on the network and a lazy Adam on the per-particle rows (only the rows of the
batch move). Gradient steps alone leave a particle in whichever basin it started in, so before the fit and after
each stretch of epochs a **global search** scores every particle at 1024 latent points of other particles and moves
it to the best one where that explains its image better than its own point.

**Fixed latent points: linear basis maps.** For fixed posteriors the maps enter linearly again. $E[c_i]$ and
$E[c_i c_i^T]$ under $q$ (16 samples) go into the same voxel-wise (M + 1) x (M + 1) normal equations as Modes3D's
M-step, one back-projection pass, solved with the same regulariser (0.02 on the mean, `reg_lambda` on the basis).

**The start** is Modes3D's probabilistic PCA with M modes, with $W_m = s_m u_m$ (sd times the unit mode), so its
coordinates are $\mathcal{N}(0, I)$. The latent start is the first d principal components of the *map changes* those
coordinates make (the coordinates weighted by the basis maps' inner products: on a two-state test the plain
components lost the states), and the decoder's linear layer is the least-squares map from them back.

**The elastic model** (`model` elastic) has no network. Each particle's map is one canonical map $T$
deformed by a linear combination of $K$ = `latent_dim` (1-6) smooth displacement fields:

$$V_i(r) = T\left(r + u_i(r)\right)$$

$$u_i(r) = \sum_{k=1}^{K} z_{ik} D_k(r)$$

with $z_i \sim \mathcal{N}(0, \mathrm{diag}(s^2))$.

The fields $D_k$ (on `n_ctrl`$^3$ control points, rms 1 Å over the mask, so $z_{ik}$ is an rms displacement in Å;
the table and the model file give $z_{ik} / s_k$, in units of the prior sd, as the other latent models do) are
not trained on the images. They come from registering reconstructions: the particles are put in `elastic_bins` groups
(k-means of their coordinates: Modes3D's in the first round, the amplitudes later), each group is reconstructed at
its poses, and each group's map $W_b$ is registered to the template by maximising

$$-\frac{n_{eff}}{2\sigma_b^2} \left\Vert W_b - s_b\, T(r + u_b(r)) \right\Vert^2_{mask} - \frac{1}{2} \sum_{j \sim j'} \frac{|c_j - c_{j'}|^2}{(\mathrm{strain}\, h)^2}$$

($\sigma_b^2$ the group's noise per voxel from its two halves, $n_{eff}$ the independent resolution elements at the
low-pass, $c$ the control displacements $h$ apart), coarse to fine. The first template is the group in the middle of
the motion: the mean map is blurred where parts move, and fields that bring sharp groups onto a blur leave the average
blurred. The fields' particle-weighted mean is removed (the canonical frame is the population's mean shape), $T$
becomes the average of the groups brought back by their inverse fields, and the $D_k$ are the principal fields of the
groups. Each particle's amplitudes are then fitted to its image: around anchor points $z_c$ on a grid the map is its
first-order expansion

$$V(z_c + \delta) \approx T(r + u_c) + \sum_k \delta_k \nabla T(r + u_c) \cdot D_k(r)$$

so the log-likelihood is a quadratic form in $(1, \delta)$ from one projection pass (the statistics of the basis model
above, with the anchor map and its $K$ derivative maps as channels); per anchor the MAP $\delta$ inside one anchor
spacing and its Laplace evidence, the best anchor kept; the prior sd $s$ by EM. Three such rounds (`rounds`) take
seconds to minutes. Per-image amplitudes of a linear basis of deformations of one map were the idea of HEMNMA (Jin et
al. 2014), with normal modes of an elastic network as the basis; here the basis comes from the data.

**The motion-compensated map** is what the elastic model adds: the particles are put in `map_bins` groups by their
amplitudes, every group's two half maps are reconstructed at the full box (`map_res_a`), and for each half set alone
the groups are registered to a template (the model's, then that half's compensated map) with one field per amplitude
for all groups at once - $u_b = \sum_j \phi_j(\bar z_b) P_j$, $\phi$ the group's mean amplitudes and their products -
brought back by their inverse fields and averaged by particle count. The fields are carried by pseudo-atoms on the
density with an elastic-network prior on atom pairs, $\frac{1}{2}\sum_{ij} (e_{ij} \cdot (d_i - d_j))^2 / (\epsilon |r_{ij}|)^2$
($e_{ij}$ the pair's direction): a domain that turns as a rigid body costs almost nothing, where a smoothness prior on
a grid charges a rotation for its gradient (the energy of the anisotropic network model, Atilgan et al. 2001; elastic
networks for conformational change, Tama and Sanejouand 2001; here used as a registration prior). The two halves of
the compensated map are independent: each comes from a model fitted on that
half set alone (its own fields, template, amplitudes and groups), so their FSC is gold-standard at every resolution;
fitting the two half models costs about twice the model's time.

**Half-set check.** The model is fitted again on each gold-standard half alone. Then `half_particles` particles are
placed in both half models (decoder and maps fixed, a global search and a latent fit of their $q$ alone), and the map
change each half model predicts for each particle - $V(z)$ minus the particles' mean map, in the mask - is correlated
between the two halves. Pooled over the particles this is `agreement`: ~0 for noise, which does not reproduce.

## The algorithm

1. Particles at the consensus poses, loaded to the finer of the filter (x 0.9) and the clusters' resolution; the
   model's band box is the smallest whose Nyquist holds 1.1 x the filter frequency plus two shells.
2. Start: Modes3D's solve with M modes (`ppca_iter` iterations; on `ppca_particles` of them, the others then
   placed at the best of the subset's points), the latent start and the linear decoder from it.
3. `rounds` times: a statistics pass ($G_i$, $h_i$, scales); the latent fit (`epochs` passes over the quadratic
   forms, global searches in the first round, one in later rounds); except after the last round, the moments of
   $c$, a back-projection pass and the voxel solve for new basis maps (masked, low-passed to the filter).
4. `half_check`: steps 2-3 on each half alone, the check particles placed in both, `agreement` (warning below 0.3).
5. Clusters: a Gaussian mixture on the latent means, `n_clusters` components or (0) the number with the lowest BIC
   among 2-10. Per cluster the decoder's map at its centre (clusterNN_decoded.mrc) and, if `cluster_res_a` > 0, a
   reconstruction of its particles with gold-standard halves at their poses (classNN_ maps, for Select / Refine3D).
6. A series along the first principal component of the latent points (5th - 95th percentile, pc1_fNN.mrc with a
   ChimeraX .cxc), model.pt (the decoder and basis maps for the volume explorer, which computes the map at the
   pointer on the CPU), per-particle z_1 .. z_d, pc_1 .. pc_3, z_sd and scale.

## In the code

One pass over the images gives every particle's quadratic form: `Q` are the CTF-weighted slices of mean and basis,
`Gm` and `hm` the form's matrix and vector:

<details><summary><code>celeris.manifold.stats_pass</code> · celeris/manifold.py:131 · 40 lines</summary>

```python
def stats_pass(bd: Band, maps: torch.Tensor, idx: torch.Tensor, A: torch.Tensor, t: torch.Tensor,
               sig2b: torch.Tensor, scale: bool = True, keep_on: str = "gpu") -> dict:
    """Every particle's quadratic form in the coefficients c = (1, c_1..c_M) of maps (C, b, b, b) = [mu, W_1..W_M]:
    G (n, T) upper triangle of Re(Q^H D Q), h (n, C) = Re(Q^H D x), with Q = a CTF P_A maps; a (n,) the scale fitted
    against mu's projection; plus the per-shell power of the residual against mu alone (noise start)."""
    from .modes import _free
    dev = bd.dev
    C = maps.shape[0]
    T = C * (C + 1) // 2
    st = bd.stack(maps)
    tri = torch.triu_indices(C, C, device=dev)
    n = len(idx)
    out_dev = dev if keep_on == "gpu" else torch.device("cpu")
    Gt = torch.empty((n, T), device=out_dev)
    h = torch.empty((n, C), device=out_dev)
    a_all = torch.ones(n)
    w = bd.hw * (2.0 / sig2b)
    nb = _batch_size(bd.P, C * 8 * 4 + 64, _free(dev))
    for i in range(0, n, nb):
        j = idx[i:i + nb]
        ctf, xs, _ = bd.batch(j, A[i:i + nb], t[i:i + nb])
        Pm = _project(bd.V0, st.view(-1, bd.G, bd.G, bd.G), A[i:i + nb].to(dev).float(), bd.band)   # (m, C, P)
        Q = ctf[:, None] * Pm
        del Pm
        if scale:
            a = ((w * (Q[:, 0].conj() * xs).real).sum(1) / (w * Q[:, 0].abs() ** 2).sum(1).clamp_min(1e-30)).clamp(0.2, 5)
        else:
            a = torch.ones(len(j), device=dev)
        Q = Q * a[:, None, None]
        Qr, Qi = Q.real, Q.imag
        del Q
        Gm = (Qr * w) @ Qr.transpose(1, 2) + (Qi * w) @ Qi.transpose(1, 2)              # (m, C, C)
        hm = ((Qr * w) @ xs.real[:, :, None] + (Qi * w) @ xs.imag[:, :, None])[:, :, 0]
        Gt[i:i + nb] = Gm[:, tri[0], tri[1]].to(out_dev)
        h[i:i + nb] = hm.to(out_dev)
        a_all[i:i + nb] = a.cpu()
        del Qr, Qi, Gm, hm, xs, ctf
    del st
    release_cache()
    return dict(G=Gt, h=h, a=a_all, C=C)
```

</details>

[celeris/manifold.py lines 131-170 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/manifold.py#L131-L170)

The variational fit on those forms; note the KL term, the single sample `z = mj + exp(lj) * randn`, and that the
global search runs at the start of each stretch of epochs:

<details><summary><code>celeris.manifold.fit_latent</code> · celeris/manifold.py:321 · 50 lines</summary>

```python
def fit_latent(Gt: torch.Tensor, h: torch.Tensor, C: int, z0: torch.Tensor, dec: Decoder, epochs: int = 40,
               batch: int = 4096, lr_dec: float = 1e-3, lr_z: float = 0.03, searches: int = 3, seed: int = 0,
               logs0: torch.Tensor | None = None, log=print, tag: str = "", train_decoder: bool = True) -> dict:
    """Variational fit of the decoder and every particle's q(z) = N(m, diag s^2) to the quadratic forms (Gt, h): ELBO
    with a N(0, I) prior, minibatches of particles; a global latent search (search_latent) before the first and after
    each of `searches` stretches of epochs. Returns m (n, d), log s (n, d), history."""
    dev = z0.device
    n, d = z0.shape
    torch.manual_seed(seed)
    m = nn.Parameter(z0.clone())
    ls = nn.Parameter(torch.full((n, d), -1.5, device=dev) if logs0 is None else logs0.clone())
    opt_z = dict(lr=lr_z, state={})
    opt_d = torch.optim.Adam(dec.parameters(), lr=lr_dec) if train_decoder else None
    hist = []
    stretch = max(1, epochs // (searches + 1))
    t0 = time.time()
    g = torch.Generator(device="cpu").manual_seed(seed)
    gz = gpu.generator(seed + 1)                     # the q(z) samples: on the CPU, the same on every GPU model
    for ep in range(epochs):
        if searches and ep % stretch == 0 and ep // stretch <= searches:
            new, moved = search_latent(dec, Gt, h, C, m.detach(), seed=seed + ep)
            with torch.no_grad():
                m.copy_(new)
            hist.append(dict(epoch=ep, moved=moved))
        perm = torch.randperm(n, generator=g).to(dev)
        tot_ll = tot_kl = 0.0
        for i in range(0, n, batch):
            j = perm[i:i + batch]
            G = unpack(Gt[j].to(dev), C)
            hh = h[j].to(dev)
            mj, lj = m[j], ls[j]
            z = mj + torch.exp(lj) * gpu.randn(mj.shape, gz, dev)
            ll = loglik(G, hh, _ct(dec(z)))
            kl = 0.5 * (mj ** 2 + torch.exp(2 * lj) - 1 - 2 * lj).sum(1)
            loss = -(ll - kl).sum() / n
            m.grad = ls.grad = None
            if opt_d:
                opt_d.zero_grad(set_to_none=True)
            loss.backward()
            # Adam on the per-particle rows: only this batch's rows have gradients; the others must not move
            _sparse_adam_step(opt_z, [m, ls], j)
            if opt_d:
                opt_d.step()
            tot_ll += float(ll.detach().sum())
            tot_kl += float(kl.detach().sum())
        hist.append(dict(epoch=ep + 1, ll=tot_ll / n, kl=tot_kl / n, seconds=round(since(t0), 2)))
        if (ep + 1) % max(1, epochs // 4) == 0 or ep + 1 == epochs:
            log(f"[manifold]{tag} latent epoch {ep + 1}/{epochs}: log-lik {tot_ll / n:.3f}, KL {tot_kl / n:.3f} "
                f"per particle ({since(t0):.1f}s)")
    return dict(m=m.detach(), logs=ls.detach(), history=hist)
```

</details>

[celeris/manifold.py lines 321-370 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/manifold.py#L321-L370)

The global move: every particle scored at candidate latent points by its quadratic form, kept where it improves:

<details><summary><code>celeris.manifold.search_latent</code> · celeris/manifold.py:294 · 25 lines</summary>

```python
def search_latent(dec: Decoder, Gt, h, C, mu: torch.Tensor, n_cand: int = 1024, seed: int = 0,
                  cand: torch.Tensor | None = None) -> tuple[torch.Tensor, int]:
    """Global move: every particle scored at n_cand latent points (other particles' current points, or cand), moved
    to the best one where it fits better than its own. Returns (new points, number moved)."""
    dev = mu.device
    n = len(mu)
    g = torch.Generator(device="cpu").manual_seed(seed)
    if cand is None:
        cand = mu[torch.randperm(n, generator=g)[:n_cand].to(dev)]
    with torch.no_grad():
        cc = _ct(dec(cand))                                          # (L, C)
        out = mu.clone()
        moved = 0
        bs = max(64, int(2e8 // (C * C * 4 + C * len(cand) * 8)))
        for i in range(0, n, bs):
            G = unpack(Gt[i:i + bs].to(dev), C)
            hh = h[i:i + bs].to(dev)
            GC = G @ cc.T                                            # (m, C, L)
            ll = -0.5 * (GC * cc.T[None]).sum(1) + hh @ cc.T         # (m, L)
            best, k = ll.max(1)
            own = loglik(G, hh, _ct(dec(mu[i:i + bs])))
            mv = best > own
            out[i:i + bs][mv] = cand[k[mv]]
            moved += int(mv.sum())
    return out, moved
```

</details>

[celeris/manifold.py lines 294-318 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/manifold.py#L294-L318)

The half-model check: the predicted map changes of the same particles in the two half models, correlated through
the basis maps' inner products (`G11`, `G22`, `G12`) without forming the maps:

<details><summary><code>celeris.manifold.half_agreement</code> · celeris/manifold.py:600 · 20 lines</summary>

```python
def half_agreement(maps1, dec1, z1, maps2, dec2, z2, mask) -> dict:
    """The map change each half model predicts for the same particles (V(z) minus the particles' mean of V, in the
    mask), correlated between the half models: pooled over all particles (`agreement`) and per particle (median);
    `agreement_basis`: the same for the change each model can express at all (its basis, any coefficients)."""
    dev = maps1.device
    mk = mask.to(dev).reshape(-1)
    W1 = maps1[1:].reshape(len(maps1) - 1, -1) * mk
    W2 = maps2[1:].to(dev).reshape(len(maps2) - 1, -1) * mk
    c1 = coefficients(dec1, z1)[:, 1:].to(dev)
    c2 = coefficients(dec2, z2)[:, 1:].to(dev)
    c1 = c1 - c1.mean(0)
    c2 = c2 - c2.mean(0)
    G11, G22, G12 = W1 @ W1.T, W2 @ W2.T, W1 @ W2.T
    n11 = ((c1 @ G11) * c1).sum(1)
    n22 = ((c2 @ G22) * c2).sum(1)
    n12 = ((c1 @ G12) * c2).sum(1)
    pooled = float(n12.sum() / (torch.sqrt(n11.sum()) * torch.sqrt(n22.sum())).clamp_min(1e-30))
    per = (n12 / (torch.sqrt(n11) * torch.sqrt(n22)).clamp_min(1e-30)).cpu().numpy()
    return dict(agreement=round(pooled, 4), per_particle_median=round(float(np.median(per)), 4),
                per_particle=per)
```

</details>

[celeris/manifold.py lines 600-619 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/manifold.py#L600-L619)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `latent_dim` | 8 | Dimensions of the latent space (2 for a scatter you can read directly; elastic: 1 to 6 displacement fields, 3 when not given). |
| `model` | basis | basis: non-linear coefficients of basis maps; elastic: a linear basis of displacement fields from registered reconstructions, per-particle amplitudes, and the motion-compensated map. |
| `n_basis` | 16 | $M$, the basis maps; the maps the model can make lie in their span. More: larger changes, slower (memory about $M^2 / 2$ accumulators). |
| `filter_res_a` | 10 | Finest resolution of the heterogeneity model (Å). |
| `highpass_a` | 0 | Frequencies coarser than this are left out (Å; 0: none). |
| `rounds`, `epochs` | 3, 40 | Rounds of (latent fit, basis re-solve), each two passes over the particles; latent-fit epochs per round (seconds, no images read). |
| `ppca_iter`, `ppca_particles` | 8, 0 | The linear start: iterations, and the particles it is solved on (0: all). On EMPIAR-10076 a start on 30,000 particles was 27 % faster and separated the minor classes less well (k-NN accuracy 0.646 against 0.663 with all particles). |
| `hidden`, `layers` | 256, 3 | The decoder's size. |
| `n_ctrl`, `strain` | 0, 0.5 | Elastic: control points per axis (0: 14) and the smoothness prior. |
| `elastic_bins`, `map_bins` | 16, 24 | Elastic: groups of particles registered for the fields each round, and groups of the motion-compensated map. |
| `map_res_a` | 0 | Elastic: resolution of the motion-compensated map (Å; 0: the particles' Nyquist); it sets the loaded box and the map's. |
| `flex_poses`, `flex_pose_res_a` | off, 0 | Experimental, elastic: refine each half set's poses against its own motion-compensated map in every amplitude group's shape, at that resolution (Å, required), and make the map again. On EMPIAR-10180 (139,520 particles at 5 Å) it gained nothing. |
| `reg_lambda`, `sym`, `per_particle_scale` | 0.01, C1, on | As in Modes3D. |
| `n_clusters` | 0 | Clusters of the latent points (0: the number with the lowest BIC, 2 to 10); each becomes a class. |
| `cluster_res_a` | 6 | Resolution of the clusters' reconstructions (Å; 0: decoder maps only); the elastic model reconstructs them to the resolution of its motion-compensated map (`map_res_a`). |
| `half_check`, `half_particles` | on, 20000 | The half-model check (about twice the time) and how many particles it places. |
| `classes`, `max_particles` | (all), 0 | Only the particles of these classes of a classification; a random subset (0: all). |
| `n_frames` | 10 | Frames of the series along the first principal component of the latent points. |
| `diameter_a` | 0 | Particle diameter for the mean's sphere mask (Å; 0: from the extraction). |
| `seed`, `gpus`, `scratch` | 0, auto, auto | Random seed; the GPUs used; the scratch-disk copy of the stacks. |

## Reading the results

- **Measured.** On EMPIAR-10076 (87,327 ribosome assembly intermediates at the published poses, `latent_dim` 8, one
  RTX 4500 Ada) the published minor classes came back from the latent points as well as from cryoDRGN's published
  latent coordinates of the same particles (nearest-neighbour accuracy 0.663 vs 0.664), and a Gaussian mixture on the
  points matched the classes better than one on Modes3D's 8 modes (adjusted Rand index 0.652 vs 0.525). The run took
  25 minutes. On EMPIAR-10180 (pre-catalytic spliceosome, a continuous motion) it agreed with cryoDRGN's latent space
  less than Modes3D did (Modes3D's first two canonical correlations with it: 0.86 and 0.80). On simulated states of
  beta-galactosidase that differ by a domain turned within a mask (views and noise of EMPIAR-10204; [[Class3D and HeteroRefine: sorting particles into 3D classes|class3d]],
  "Which tool for which difference"), its clusters matched the states as well as masked Class3D at 10° and 15°
  (adjusted Rand index 0.201 and 0.456, against 0.240 and 0.496) and not at 5° (0.000); on EMPIAR-10180 with a mask on
  the SF3b region, the clusters of each half set alone agreed with those of the full set at an adjusted Rand index of
  only 0.27. For a continuous motion start with [[Modes3D and ModeMaps: modes of variation at fixed poses|modes3d]]; check clusters with it or with [[Class3D and HeteroRefine: sorting particles into 3D classes|class3d]].
- **The elastic model, measured.** On a simulated hinge (an arm of small blobs turning ±30° on a body; 20,000
  particles, box 128 at 2 Å per pixel, SNR 0.05, true poses) the arm's FSC to the truth, averaged
  over 10-6 Å, was 0.273 in the plain reconstruction and 0.737 in the motion-compensated map (0.809 for the 1,265
  particles nearest the canonical state reconstructed alone, a noisier map at 6-4.5 Å); the rest of the particle read
  0.981 and 0.984. The amplitudes predicted the true angle with R² 0.993, and the model, the two half models and the
  map took 66, 56 and 122 s on one RTX 4500 Ada. On EMPIAR-10180 (139,520 spliceosome particles at the
  deposited consensus poses, `latent_dim` 3, independent halves, 79 min on one RTX 4500 Ada) the compensated map read
  6.80 Å against 7.06 Å for the same particles reconstructed plainly in the deposited SF3b mask and 4.42 vs 4.53 Å in
  the helicase mask (corrected FSC; median local resolution 9.7 vs 10.8 Å and 7.6 vs 7.8 Å), the core and the whole
  map unchanged at 4.46 and 4.53 Å; its three amplitudes agreed with cryoDRGN's latent space less than Modes3D's four modes (first
  canonical correlations 0.81 / 0.74 against 0.86 / 0.79).
- **agreement** is the job's honesty check: the correlation of the map changes two independent half models predict
  for the same particles. Near 0 the latent space holds noise (the job warns below 0.3). It is one number for the
  whole model, not per axis.
- **Latent axes have no meaning of their own.** The prior is rotation-invariant, so z_1 is not "the first motion";
  the explorer and latent.png show the first principal components of the points, and the series along PC1 is one
  path among many. Clusters and paths are the results; individual coordinates are not.
- **Cluster resolutions are selection-dependent**: the clusters come from latent points fitted on both halves
  together, so the halves of a cluster are not independent of the classification. Refine a cluster, or compare it
  with a random subset of its size, before reading its FSC as a gain.
- **Decoded and reconstructed maps differ.** clusterNN_decoded.mrc is the model's map at the cluster centre,
  band-limited to the filter; classNN_map.mrc is the cluster's particles reconstructed at their poses, to
  `cluster_res_a`. Trust the reconstruction for detail and the decoded map for what the model thinks varies.

## Pitfalls

- **A low `agreement`**: below 0.3 the latent space holds noise; do not read clusters or paths from it.
- **Reading single coordinates**: latent axes have no meaning of their own; use clusters, paths and the decoded maps.
- **Clusters as classes without a check**: reconstruct them, compare with a random subset of the same size, and
  refine before trusting their FSC.
- **Choosing Manifold3D first**: on the data sets above it was not consistently better than [[Modes3D and ModeMaps: modes of variation at fixed poses|modes3d]], which is
  faster and simpler to read.

## References

1. Zhong ED, Bepler T, Berger B, Davis JH (2021) CryoDRGN: reconstruction of heterogeneous cryo-EM structures using neural networks. *Nature Methods* 18:176-185. [doi:10.1038/s41592-020-01049-4](https://doi.org/10.1038/s41592-020-01049-4)
2. Punjani A, Fleet DJ (2021) 3D variability analysis: Resolving continuous flexibility and discrete heterogeneity from single particle cryo-EM. *Journal of Structural Biology* 213:107702. [doi:10.1016/j.jsb.2021.107702](https://doi.org/10.1016/j.jsb.2021.107702)
3. Kingma DP, Welling M (2014) Auto-Encoding Variational Bayes. *International Conference on Learning Representations*. <https://arxiv.org/abs/1312.6114>
4. Jin Q, Sorzano COS, de la Rosa-Trevin JM, Bilbao-Castro JR, Nunez-Ramirez R, Llorca O, Tama F, Jonic S (2014) Iterative elastic 3D-to-2D alignment method using normal modes for studying structural dynamics of large macromolecular complexes. *Structure* 22:496-506. [doi:10.1016/j.str.2014.01.004](https://doi.org/10.1016/j.str.2014.01.004)
5. Atilgan AR, Durell SR, Jernigan RL, Demirel MC, Keskin O, Bahar I (2001) Anisotropy of Fluctuation Dynamics of Proteins with an Elastic Network Model. *Biophysical Journal* 80:505-515. [doi:10.1016/S0006-3495(01)76033-X](https://doi.org/10.1016/S0006-3495(01)76033-X)
6. Tama F, Sanejouand YH (2001) Conformational change of proteins arising from normal mode calculations. *Protein Engineering, Design and Selection* 14:1-6. [doi:10.1093/protein/14.1.1](https://doi.org/10.1093/protein/14.1.1)
