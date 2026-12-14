# MultiBody: rigid parts of a flexible particle, refined apart

## In plain words

Take many photographs of a person who is waving, and line them up on the body. The average shows a sharp body and a
blurred arm. The same happens to a protein with a moving part.

This step treats the protein as a few solid parts that move against each other. For each picture it removes all parts
but one, lines up what is left, and then does the same for the next part. Every part gets a map of its own, and you
learn how the parts move. A part that is too small cannot be lined up by itself, because too little of it can be seen
in a single noisy picture.

## The problem

A consensus refinement ([[Refine3D: gold-standard 3D refinement|refine3d]]) gives every particle one pose. If part of the particle moves, the pose fits the
largest, best-defined part, and the moving part is averaged over all its positions: it is blurred, and its resolution
is far worse than the rest. Masking that part and refining it alone ([[LocalRefine: a focused refinement of one region|localrefine]]) helps only if the rest of the
particle does not dominate the alignment, which it does when the moving part is small. **Multi-body refinement**
(Nakane et al. 2018) treats the particle as a few rigid bodies, a domain on a hinge or a subcomplex on a flexible
linker, and gives each body its own orientation and shift in every image, found against that body's own map on the
image with the other bodies subtracted. It returns a sharper map of each body, a composite map of the whole particle,
and the principal motions of the bodies relative to each other, written as series of maps.

MultiBody is experimental: on EMPIAR-10180 (a pre-catalytic spliceosome with four bodies), the most mobile body stays
below the consensus map by half-map FSC between 8 and 20 Å.

## The idea in simple terms

Picture a photograph of a person waving, taken many times from different directions. Averaging the photographs, each
aligned on the torso, gives a sharp torso and a blurred arm. Aligning on the arm instead would blur the torso, and the
arm is too small to align on while the torso is in the picture. Multi-body refinement erases the torso from each
photograph, using the torso map at the torso's pose, aligns the arm on what remains, and then does the same the other
way round. Each body is aligned on its own signal, and the set of poses tells how the arm moves relative to the torso.

The picture leaves out two things: where the masks of two bodies overlap, the density there must be assigned to one
of them; and a body too small to carry signal on its own cannot be aligned at all, which the job tests and reports.

## The model

Body $b$ is a map $V_b$ held centred on its mask's centre $c_b$ (the mask-weighted centre, rounded to a voxel), so its
rotations turn about $c_b$. In particle $i$ it has a pose $(A_{ib}, t_{ib})$, a rotation and an image shift in Å, and
the image is the sum of the bodies' projections ([[Projections and the central slice|projection]]), each multiplied by the particle's CTF $c_i$
([[The contrast transfer function|ctf]]), plus noise $N_i$:

$$X_i(k) = c_i(k) \sum_b e^{-2\pi i\, k \cdot t_{ib}}\, P[V_b](A_{ib})(k) + N_i(k)$$

At the start every body sits where the consensus put it: $A_{ib} = A_i$ and $t_{ib} = t_i + (A_i c_b)_{xy}$. What is
estimated is how each body departs from that, in the map frame:

$$Q_{ib} = A_i^T A_{ib}$$

$$\Delta_{ib} = t_{ib} - t_i - (A_i c_b)_{xy}$$

$Q_{ib}$ is the body's turn about its own centre (a map point $p$ goes to $c_b + Q (p - c_b)$), $\Delta_{ib}$ the move
of its centre in the image.

**Subtracting the other bodies.** To score a candidate pose of body $b$, the other bodies are subtracted at their
current poses. Where two masks overlap, the density there would otherwise be removed with the neighbour and missing
from body $b$'s image. By default (`overlap` exclusive, the rule of Nakane et al. 2018) each other body $b^{\prime}$ is
subtracted only where it lies outside body $b$'s mask $M_b$:

$$r_{ib} = X_i - c_i \sum_{b^{\prime} \neq b} e^{-2\pi i\, k \cdot t_{ib^{\prime}}}\, P\left[V_{b^{\prime}} M_{b^{\prime}} (1 - M_b)\right](A_{ib^{\prime}})$$

The overlap's density then stays in the image body $b$ is scored on, and body $b$'s map, rebuilt from those
residuals, holds all the density inside its mask. With `overlap` shared, the other bodies' whole masked maps
$V_{b^{\prime}} M_{b^{\prime}}$ are subtracted and the overlap's density is split between the bodies, a split the data
do not determine and each half set makes differently. On the deposited masks of EMPIAR-10180, which overlap by 17.5 %
of the particle, shared overlaps left the bodies' half maps uncorrelated at low resolution (the body called SF3b: FSC
between $-0.06$ and $0.06$ from 20 to 10 Å, where the consensus map in the same mask has 0.41).

**The score.** The residual is compared with the body's model $m = c_i\, e^{-2\pi i\, k \cdot t}\, P[V_b](A)$ by the
Gaussian log-likelihood ([[Maximum likelihood and expectation-maximisation|likelihood]]) plus priors on the departure from the consensus:

$$L(A, t) = s \sum_k \frac{w_k}{\sigma^2(|k|)} \left(2\, \mathrm{Re}(\bar{r}_k m_k) - |m_k|^2\right) - \frac{\theta^2}{2 \sigma_{ang}^2} - \frac{|\Delta|^2}{2 \sigma_{shift}^2}$$

Here $\theta$ is the angle of $Q$ (degrees) and $|\Delta|$ the centre's move (Å). $w_k$ counts each independent
Fourier coefficient once ($\frac{1}{2}$ on the $k_x = 0$ column of the half spectrum, which holds each coefficient and
its mate, and 1 elsewhere). $\sigma^2$ is the noise power per shell, measured from the residual of the whole model in
the previous iteration, and $s$ the share of the box inside the soft circle (1.5 times the particle radius) that
windows the residual: the window correlates neighbouring Fourier components, and $s$ keeps the likelihood from
counting them as independent. $\sigma_{ang}$ and $\sigma_{shift}$ are the prior widths.

**The maps.** Each body's map is reconstructed from the images with the other bodies subtracted at the new poses, the
back-projection of [[Reconstruct: a 3D map from images at known poses|reconstruct]] with $r_{ib}$ in place of $X_i$.

**The composite map.** The bodies' maps are stitched into one map of the whole particle. With exclusive overlaps every
body's map holds all the density in its mask, so in an overlap the maps are not added but shared out, each voxel taken
mostly from the body whose mask is strongest there:

$$w_b = \frac{M_b^4}{\sum_{b^{\prime}} M_{b^{\prime}}^4} \min\left(1, \sum_{b^{\prime}} M_{b^{\prime}}\right)$$

$$V_{comp} = \max\left(0, 1 - \sum_b M_b\right) V_{cons} + \sum_b w_b V_b$$

$V_{cons}$, the consensus map at the consensus poses, fills the box where the masks leave room. A plain average over an
overlap would mix a body's sharp density with its blurred copy in the neighbour's map. With shared overlaps each body's
map holds only its share, and the composite adds the masked maps: $\max(0, 1 - \sum_b M_b) V_{cons} + \sum_b M_b V_b$.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/multibody-overlap.svg"><img src="figures/multibody-overlap.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* Two bodies on a line, with soft masks that overlap by 20 Å (shaded). a: the map and the two masks. b: the image body A is scored on, after body B is subtracted: with exclusive overlaps (the default) only the part of B outside A's mask is removed, so the joint density stays whole; with shared overlaps half of it is removed with B. c: the weights of the composite map (exclusive overlaps): each body's map where its mask dominates, both halves in the overlap, the consensus map where the masks leave room.


## A worked example

Simulated particles show what the job recovers when the answer is known: 2,000 particles in a box of 64 pixels, with
CTF and noise, of a two-body particle in which body B turns about a hinge axis 30 Å from its centre by a known angle
per particle, uniform between $-20°$ and $20°$. After MultiBody on its defaults except `res_start_a` 12 Å (the
default would start at 10 Å here):

- the recovered angle about the hinge against the true one: correlation 0.990, slope 0.94, median error 1.03° (1.58°
  for the turn off the hinge axis);
- the first principal motion is the hinge: 97 % of the variance, its scores correlating 0.99 with the true angle;
- body B's map against the true B, mean FSC between 12 and 8 Å: 0.96, against 0.48 for the consensus map;
- body A, which does not move, is left at its consensus poses (its own poses did not explain the held-out image
  frequencies better; median turn 0.0°), and its masked resolution is 8.7 Å against 8.0 Å for the consensus in the
  same mask.

On a pair of bodies whose masks overlap by about 4 Å, exclusive overlaps against shared ones gave a hinge correlation
of 0.987 against 0.974, a median error of 1.41° against 1.65°, and body B's map against the truth 0.954 against
0.942. Figure 1 shows why: with shared overlaps the joint's density is split between the bodies by the poses.

## Gold-standard halves

Every particle keeps its half set from the consensus refinement ([[Resolution: the Fourier shell correlation|fsc]]): it is compared with and reconstructed into
its own half's body maps only, from the start (the consensus is reconstructed per half at the consensus poses) to the
end. Each body's resolution is the corrected masked FSC of its two half maps in its own mask. A common move of one
body in all particles of a half set is not a motion (it moves the body's map instead), so after every iteration the
mean turn and the mean displacement of each body are taken out of each half set's poses; left in, the two half maps
of a mobile body drift apart.

With the class-seeded start (`seed` latent) the particles are first grouped by a latent job's coordinates, which were
fitted to both half sets together. Each half set's bodies are fitted into that half set's own group maps, but the
grouping is shared, so the job's half-set record says unknown instead of verified.

## The algorithm

1. Read the consensus poses and half sets; load the particle images (unmasked, as every 3D job: [[Refine3D: gold-standard 3D refinement|refine3d]]); put
   each body mask on the working box and find its centre and radius.
2. Reconstruct the whole particle per half at the consensus poses and cut each body out with its mask (with shared
   overlaps, with the partition-of-unity weights $M_b / \max(1, \sum_{b^{\prime}} M_{b^{\prime}})$, so that the
   overlap is not counted twice). Weight the references by $\sqrt{2F / (1 + F)}$ of their FSC $F$ and low-pass them at
   the starting resolution: `res_start_a`, or the consensus resolution, at least 10 Å. The first noise spectrum comes
   from the residual of this model on the first four batches of particles.
3. Set the first angular step: `step_deg`, or the angle that moves the largest body's edge by half the starting
   resolution, between 1° and 5°. It halves every iteration from the second, down to `min_step_deg`.
4. **E-step**, every body against the others' poses of the previous iteration: $(2n+1)^3$ candidate rotations around
   $A_{ib}$ ($2n + 1$ in-plane steps times a $(2n + 1)^2$ grid of tilts, $n$ = `n_local`) times a 5 x 5 grid of
   shifts. The shift step is the move of the body's median radius under one angular step, at most a quarter of the
   alignment resolution; the $\pm 2$ steps cover a turn about a hinge away from the centre, which also moves the
   centre. Each candidate's likelihood is multiplied by the prior. The new pose is the posterior mean over the grid
   (`pose` mean): where the images do not determine a body's pose it stays put, where they do it lies between grid
   points. With `prior` learned the prior widths start narrow (1.5° and 1.5 Å, about the accuracy of the consensus
   poses) and are re-estimated every iteration from the particles' posteriors, up to `sigma_ang_deg` and
   `sigma_shift_a`.
5. **M-step**, every body: back-project the images minus the other bodies at the new poses into the body's half maps,
   each particle at its `marginalize` most probable rotations weighted by their probability (the marginalised update
   of Nakane et al. 2018) or, with 0, at the one pose that `pose` selects (the posterior mean by default). Solve with the Wiener regulariser from the body's last
   FSC ([[Reconstruct: a 3D map from images at known poses|reconstruct]]); compute the corrected masked FSC; mask, FSC-weight and low-pass the new references at the
   finest body's resolution, each body weighted by its own FSC below it. A mobile body's own FSC crossing jumps
   between iterations and is not a stable place to cut.
6. **Held-out test** (`accept` held_out, with `motion_check`): every body's poses are found again from each half of
   the image frequencies and scored on the other half against the consensus pose. A body whose own poses do not
   explain the held-out frequencies better than the consensus pose (z below 3 over the particles) is put back at the
   consensus poses, and every body is rebuilt once. The half-map FSC cannot make this decision: a motion-blurred body
   agrees with itself between its halves. The z of 3 is a fixed threshold on the mean held-out gain over its standard
   error, with no correction for the number of bodies tested.
7. After the last iteration: the relative poses $Q_{ib}$ and $\Delta_{ib}$, lifted into the map frame as
   $d_{ib} = A_i^T (\Delta_{ib}, 0)$; the composite map; the set of FSC curves of every body.
8. **Principal motions**: per particle a vector of 6 numbers per body (the rotation vector of $Q_{ib}$ in degrees and
   $d_{ib}$ in Å), centred, and its principal components by singular value decomposition. For each of the first
   `n_modes` components, `n_frames` maps from $-2$ to $+2$ standard deviations of its scores: every body at the mean
   pose plus the motion, turned and moved ($V_b(Q^T (x - c_b - d))$), and summed.

## In the code

The refinement is one function with its steps as inner functions. Look for `_models` (each body's CTF-modulated,
shifted projection), `_others` and `make_sub` (the other bodies as body $b$ sees them: outside its mask with exclusive
overlaps), the candidate grid `Rl` and shift grid `so`, `regauge` (the mean move of each half set taken out),
`reconstruct` (the M-step from the residuals) and `make_refs`:

<details><summary><code>celeris.multibody.multibody_refine</code> · celeris/multibody.py:315 · 783 lines</summary>

```python
def multibody_refine(clf, idx: torch.Tensor, A: torch.Tensor, t: torch.Tensor, half: torch.Tensor, masks: list,
                     n_iter: int = 6, res_start: float = 12.0, step_start: float = 0.0, step_min: float = 1.0,
                     n_local: int = 2, sigma_ang: float = 10.0, sigma_shift_a: float = 0.0, max_res_a: float = 0.0,
                     batch: int = 0, motion_check: bool = True, ref_prior=None, local_reg: bool = False,
                     local_reg_opts: dict | None = None, particle_scale: bool = False, pose: str = "mean",
                     shift_step_res: float = 0.25, marginalize: int = 8, ll_weight: str = "true",
                     prior: str = "learned", accept: str = "held_out", overlap: str = "exclusive",
                     pivot: str = "centre", boot_iters: int = 0, boot_res_a: float = 15.0, boot_step: float = 4.0,
                     boot_local: int = 4, boot_pose: str = "mean", seed_groups=None, seed_res_a: float = 15.0,
                     seed_rounds: int = 2, seed_max_deg: float = 20.0, seed_max_shift_a: float = 30.0,
                     seed_gain: float = 0.01, log=print) -> MultiBodyResult:
    """Multi-body refinement of the particles idx (host indices of clf, loaded with image_mask_a=-1: unmasked images)
    from consensus poses A (n, 3, 3), t (n, 2) (A), gold-standard halves half (n,) 0/1, and body masks (B tensors on
    clf's working box, consensus frame). Returns a MultiBodyResult.
    The refinement core's reference options act on every body's references (each half's own, from the second
    iteration on; the references are also what is subtracted for the other bodies): ref_prior (refine_particles' hook:
    density modification with the body's mask as the envelope), local_reg (localreg.local_regularise, noise from the
    FSC inside the body); particle_scale: one contrast scale per particle for all its bodies, fitted every iteration
    from the particle against the sum of its bodies' models (median 1 per half set).
    pose "mean" (default): each body's new pose is the posterior mean over the searched grid (likelihood x prior:
    rotation vectors and shifts averaged with the candidates' probabilities), not the best candidate ("max", the first
    version). Where the images do not determine a body's pose the mean stays at the grid's centre, so the pose does
    not walk off by a random grid step each iteration; where they do, it lies between grid points. shift_step_res:
    the shift grid's step is at most this share of the alignment resolution (the step a turn of the body's radius
    gives was 4.3 A for the spliceosome's bodies at 6.8 A - one noisy step blurred the body; 0: the step from the body's radius alone).
    marginalize K > 0: each body's half maps are made from every particle at its K most probable rotations of the
    search, weighted by their probability (each with its own mean shift), as the marginalised update of Nakane et al.
    2018 (their Eq. 6); 0: at the one pose. A body the images hardly fix (a blurred, mobile one) then keeps its
    consensus-like map and sharpens as its poses become determined; inserted at one noisy pose per particle it blurred
    further every iteration (EMPIAR-10180 SF3b: 8.8 -> 14.7 A in two iterations at 139k particles, 8.9 -> 19 A at 20k).
    prior "learned" (default): each body's prior widths start narrow (PRIOR_START_DEG / PRIOR_START_A: about the
    consensus poses' own accuracy) and are re-estimated every iteration from the particles' posteriors (the EM update
    of a Gaussian's variance: the mean posterior second moment of the turn and of the shift from the consensus), never
    above sigma_ang / sigma_shift_a. A body whose pose the images do not determine then stays at the consensus (its
    posterior is its prior); one that moves widens its own prior. "fixed": sigma_ang / sigma_shift_a as given, for all
    bodies and iterations (the first version; RELION's): with 10 deg and a body the images hardly fix, the search
    spread its poses over the whole grid and its map collapsed (EMPIAR-10180 SF3b, above).
    accept "held_out" (default, needs motion_check): a body keeps its own poses only if the poses found again from
    one half of the image frequencies explain the other half better than the consensus pose (z >= HELD_OUT_Z over the
    particles); a body that fails is put back at the consensus poses and every body rebuilt once - it ends where the
    consensus left it instead of worse (EMPIAR-10180, 20k particles at 6.8 A: helicase 6.97 -> 8.6 A and SF3b 8.9 ->
    20 A without the rule). "always": every body keeps its poses (the first version).
    overlap "exclusive" (default; Nakane et al. 2018: "only non-overlapping parts of other bodies are subtracted"):
    for body k the other bodies' models are made from their maps outside k's mask, so the density where masks overlap
    stays in the image and belongs wholly to the body being scored and rebuilt; every body's map then holds all the
    density in its mask. "shared" (the first version): the other bodies' whole masked maps are subtracted and an
    overlap's density is split between the bodies - a split the data do not fix, different in each half set: with
    masks overlapping 17.5 % (EMPIAR-10180's deposited ones) the bodies' half maps disagreed at low resolution (SF3b
    FSC 20-10 A -0.06 to 0.06 where the consensus has 0.41).
    pivot "interface": the search's rotations turn a body about its interface with the other bodies (the centroid
    of its mask's overlap with theirs; a body without overlap: its centre), not about its own centre - a body hinged
    on its neighbour then needs no centre shift of lever x angle, which the 5 x 5 shift grid cannot follow (a 100 A
    lever turned 10 deg moves the centre 17 A); the shift prior is on the pivot's displacement. "centre": about the
    body's centre (before).
    boot_iters > 0: that many first iterations at boot_res_a (A) with the step fixed at boot_step (deg) and
    (2 boot_local + 1)^3 rotations (+- boot_local x boot_step), the priors starting at sigma_ang / sigma_shift_a
    (learned from there): a body that moves by more than the fine search's reach is found before the fine
    iterations (EMPIAR-10180 SF3b: its posterior at the fine steps was flat over ~1,000 poses of a +-4.5 deg grid
    against its smeared consensus density, and it stayed at the consensus). boot_pose: the pose taken in them.
    seed_groups (n,) int labels (-1: none), the class-seeded start: a body the consensus map hardly holds (a mobile
    one: its density is smeared over its range) gives a per-particle search nothing to align to, however wide. The
    particles are grouped by conformation beforehand (the caller's labels: seed_labels, from a latent job's coordinates);
    each group's half maps are reconstructed at the consensus poses to seed_res_a; each body (its consensus density
    in its mask, of the same half set) is fitted rigidly into each group's map (seed_register: turns up to
    seed_max_deg about the body's pivot, shifts up to seed_max_shift_a), a fit kept only where its correlation
    exceeds the unmoved body's by seed_gain; every particle starts each body at its group's fit, the bodies are
    rebuilt from those poses, and (seed_rounds 2) the rebuilt bodies are fitted into the group maps once more. The
    priors are centred on the seeded poses and the searches go on from them (the motion check's too). Each half
    set's fits use its own maps; the grouping itself comes from both half sets (the caller records that).
    ll_weight "true": the log-likelihood counts every independent Fourier coefficient once (the x = 0 column of the
    half spectrum holds each coefficient and its mate: half); "double" = the first version, which counted them twice -
    posteriors twice too sharp and the priors half as strong as stated."""
    from .abinitio import (Volume, _apply_ref_prior, _regularise_solve, corrected_masked_fsc, fsc_maps, keep_fsc_info,
                           local_rotations,
                           mask_diameter, rotz)
    from .engine import TWO_PI, ctf_2d, freqs, gpu_free, soft_circle
    t_start = time.perf_counter()
    dev, box_a, b = clf.dev, clf.box_a, clf.bmax
    apix = box_a / b
    n, B = len(idx), len(masks)
    if B < 2:
        raise ValueError("multi-body refinement needs at least two bodies (masks)")
    A, t, half = A.float().to(dev), t.float().to(dev), half.long().to(dev)
    fy, fx = freqs(b, dev)
    kr = torch.sqrt(fy[:, None] ** 2 + fx[None, :] ** 2)
    sh_idx = torch.round(kr).long().clamp(max=b // 2)
    nsh = b // 2 + 1
    ph = TWO_PI / box_a
    wcol = torch.where(fx == 0, 1.0, 2.0).to(dev)[None, :].expand(b, -1)       # half-spectrum multiplicity
    if ll_weight == "true":             # the log-likelihood of independent coefficients: |r - m|^2 / sigma2 each, once
        wcol = wcol * 0.5
    circ = soft_circle(b, min(b / 2 - 1, 1.5 * clf.radius_a / apix), 0.05 * b, dev)
    ll_scale = float(circ.mean())
    masks = [torch.as_tensor(m).float().to(dev).clamp(0, 1) for m in masks]
    over = float((torch.stack(masks).sum(0) > 1.05).float().mean() / torch.stack(masks).amax(0).gt(0.5).float().mean())
    cvox = [mask_centre_vox(m) for m in masks]
    # the start references are cut from one consensus map: where masks overlap (sum > 1) the shared density would be
    # in two references and subtracted twice, so they are cut with partition-of-unity weights M_k / max(1, sum M)
    # (later references come from the residuals, which hold only each body's share: plain masks)
    msum = torch.stack(masks).sum(0)
    w_start = [m / msum.clamp_min(1.0) for m in masks]
    del msum
    cen = torch.tensor([[c[2], c[1], c[0]] for c in cvox], dtype=torch.float32, device=dev) * apix   # (B, 3) x y z A
    radius = []
    for m, c in zip(masks, cen):
        r_ = torch.arange(b, device=dev, dtype=torch.float32) - b // 2
        z_, y_, x_ = torch.meshgrid(r_, r_, r_, indexing="ij")
        dd = torch.sqrt((x_ * apix - c[0]) ** 2 + (y_ * apix - c[1]) ** 2 + (z_ * apix - c[2]) ** 2)
        radius.append(float(dd[m > 0.5].max()) if bool((m > 0.5).any()) else 20.0)
    sigma_shift = sigma_shift_a or 3.0 * apix
    learn = str(prior) == "learned"
    wide = boot_iters > 0               # (the start stage begins at the widths given, the fine one at the learned ones)
    sig_a = torch.full((B,), min(PRIOR_START_DEG, sigma_ang) if (learn and not wide) else float(sigma_ang), device=dev)
    sig_s = torch.full((B,), min(PRIOR_START_A, sigma_shift) if (learn and not wide) else float(sigma_shift), device=dev)
    # the pivot each body's search rotations turn about (x y z, A from the box centre): its interface with the others
    piv = cen.clone()
    if str(pivot) == "interface":
        r_ = torch.arange(b, device=dev, dtype=torch.float32) - b // 2
        for k in range(B):
            w_ = masks[k] * torch.stack([m for j_, m in enumerate(masks) if j_ != k]).sum(0).clamp(0, 1)
            tot_ = float(w_.sum())
            if tot_ >= max(64.0, 0.002 * float(masks[k].sum())):
                piv[k] = torch.stack([(w_.sum((0, 1)) * r_).sum(), (w_.sum((0, 2)) * r_).sum(),
                                      (w_.sum((1, 2)) * r_).sum()]) / tot_ * apix
        del r_
    lever = cen - piv                                   # (B, 3) each body's centre from its pivot
    log(f"[multibody] {n:,} particles, {B} bodies: centres (A) " + "; ".join(
        f"{i + 1}: ({c[0]:.0f}, {c[1]:.0f}, {c[2]:.0f}) r {radius[i]:.0f}" for i, c in enumerate(cen.tolist()))
        + f"; box {b} at {apix:.2f} A; masks overlap {over * 100:.1f}% of the particle"
        + ("; pivots " + ", ".join(f"{float(v.norm()):.0f}" for v in lever) + " A from the centres"
           if str(pivot) == "interface" else ""))

    def fetch(sel):
        j = idx[sel.cpu()]
        x = clf._fetch(j, dev, b)
        ctf = ctf_2d(clf.ctf_p[j].to(dev), clf.optics, fy, fx, box_a)
        return x, ctf

    def shift_ph(tt):
        return torch.exp(-1j * ph * (fx[None, None, :] * tt[:, 0, None, None] + fy[None, :, None] * tt[:, 1, None, None]))

    # images times the soft circle. The E-step's B + 1 windows per chunk (x - all, x - the others per body) are ~1 % of
    # its time (box 128-256, 2-3 bodies); windowing x and each model once instead is as many transforms
    def masked(xs):
        return torch.fft.rfft2(torch.fft.irfft2(xs, s=(b, b), norm="forward") * circ, norm="forward")

    per = batch or int(max(16, min(512, 0.05 * gpu_free(dev) / (b * (b // 2 + 1) * 8 * (B + 6)))))

    def reconstruct(Ab, tb, refs, prev_fsc, whole=False, marg=None):
        """Half maps per body (body frame), from the particles minus the other bodies (refs: their references; None
        with whole=True: the whole particle at the consensus pose, one 'body')."""
        nb = 1 if whole else B
        vols = [[Volume(b, dev, spectrum=False), Volume(b, dev, spectrum=False)] for _ in range(nb)]
        for p0 in range(0, n, per):
            sel = torch.arange(p0, min(n, p0 + per), device=dev)
            x, ctf = fetch(sel)
            hh = half[sel]
            if whole:
                xs = x * torch.conj(shift_ph(t[sel])) * ctf
                for h in (0, 1):
                    s_ = torch.nonzero(hh == h).squeeze(1)
                    if len(s_):
                        vols[0][h].insert(xs[s_], (ctf * ctf)[s_], A[sel][s_], kmax=b / 2 - 1)
                continue
            cs = ctf * pscale[sel][:, None, None]                 # the particle's CTF times its contrast scale
            mods = _models(refs, Ab[sel], tb[sel], hh, cs)
            hs_ = [torch.nonzero(hh == h).squeeze(1) for h in (0, 1)]
            for k in range(B):
                rk0 = (x - _others(mods, k, Ab[sel], tb[sel], hh, cs)) * cs
                if marg is None:
                    rk = rk0 * torch.conj(shift_ph(tb[sel, k]))
                    for h in (0, 1):
                        if len(hs_[h]):
                            vols[k][h].insert(rk[hs_[h]], (cs * cs)[hs_[h]], Ab[sel][hs_[h], k], kmax=b / 2 - 1)
                    continue
                mR, mW, mT = marg
                for q in range(mW.shape[2]):            # the particle at each of its kept rotations, by probability
                    wq = mW[sel, k, q]
                    if float(wq.max()) < 1e-4:
                        continue
                    rk = rk0 * torch.conj(shift_ph(mT[sel, k, q])) * wq[:, None, None]
                    c2 = cs * cs * wq[:, None, None]
                    for h in (0, 1):
                        if len(hs_[h]):
                            vols[k][h].insert(rk[hs_[h]], c2[hs_[h]], mR[sel, k, q][hs_[h]], kmax=b / 2 - 1)
            del mods
        out = []
        for k in range(nb):
            for h in (0, 1):
                _regularise_solve(vols[k][h], 0.02, fsc=None if prev_fsc is None else prev_fsc[k])
                vols[k][h].free_acc()
            out.append([vols[k][0].real(), vols[k][1].real()])
            vols[k] = None
        return out

    def _others(mods, k, Ab_, tb_, hh, ctf):
        """The other bodies' models as body k sees them: their plain models (overlap "shared", or no overlap with k),
        else the ones of their maps outside k's mask (subrefs)."""
        out = 0
        for bp in range(B):
            if bp == k:
                continue
            V = None if subrefs is None else subrefs[k][bp]
            if V is None:
                out = out + mods[bp]
                continue
            P = torch.empty((len(hh), b, b // 2 + 1), dtype=torch.complex64, device=dev)
            for h in (0, 1):
                s_ = torch.nonzero(hh == h).squeeze(1)
                if len(s_):
                    P[s_] = V[h].project(Ab_[s_, bp])
            out = out + P * ctf * shift_ph(tb_[:, bp])
        return out

    def _full(mods, Ab_, tb_, hh, ctf):
        """The whole particle's model (the noise spectrum, the particle scale): body 1 and the others as it sees them."""
        return mods[0] + _others(mods, 0, Ab_, tb_, hh, ctf)

    def make_sub(src, res_, f_, start=False):
        """subrefs[k][b']: body b''s references outside body k's mask (None: no overlap, or overlap "shared")."""
        if str(overlap) != "exclusive":
            return None
        pairs = [(k, bp) for k in range(B) for bp in range(B) if bp != k and float((masks[bp] * masks[k]).sum()) >= 1.0]
        vpad = 2 if 64.0 * (2 * b) ** 3 / 8 * 2 * len(pairs) < 0.3 * gpu_free(dev) else 1
        out = [[None] * B for _ in range(B)]
        for k, bp in pairs:
            out[k][bp] = make_refs(src[bp], bp, res_[bp], f_[bp], start=start, mask=masks[bp] * (1 - masks[k]), vpad=vpad)
        return out

    def _models(refs, Ab_, tb_, hh, ctf):
        """CTF-modulated, shifted projections of every body at its pose, each particle with its half's references."""
        out = []
        for k in range(B):
            P = torch.empty((len(hh), b, b // 2 + 1), dtype=torch.complex64, device=dev)
            for h in (0, 1):
                s_ = torch.nonzero(hh == h).squeeze(1)
                if len(s_):
                    P[s_] = refs[k][h].project(Ab_[s_, k])
            out.append(P * ctf * shift_ph(tb_[:, k]))
        return out

    def make_refs(maps_k, k, res_k, f_k, start=False, it=0, improve=False, mask=None, vpad=2):
        """Body-frame references [half0, half1]: masked (start: partition-of-unity weights), FSC-weighted, low-passed
        at res_k. improve (the references a body's own poses are scored against; never the ones subtracted for the
        other bodies, which stay the plain maps - density-modified maps there broke the subtraction: simulated hinge
        r 0.98 -> 0.61): with ref_prior / local_reg each half's map through the hook (its returned per-shell curve
        then weights it) and / or regularised region by region instead of by the FSC weight."""
        if mask is None:            # (overlap "exclusive": the plain mask from the start - nothing is split)
            mask = w_start[k] if (start and str(overlap) != "exclusive") else masks[k]
        mk = _roll(mask, cvox[k])
        # low-passed at the finest body's resolution, each body weighted by its own FSC below it: not at the body's own
        # FSC crossing - a mobile body's FSC lies along the threshold for many shells, its crossing jumped between
        # iterations (EMPIAR-10180 SF3b: 15, 22, 6.6 A in three iterations) and a reference cut at 22 A lost the body
        kc = box_a / (res_k if start else min(res_k, res_low[0]))
        kk = torch.arange(nsh, device=dev, dtype=torch.float32)
        low = 0.5 + 0.5 * torch.cos(math.pi * ((kk - kc) / 3).clamp(0, 1))

        def weight(curve):
            flt = torch.ones(nsh, device=dev)
            if curve is not None:
                ff = torch.as_tensor(curve, dtype=torch.float32, device=dev)[:nsh].clamp(0, 1).nan_to_num(0)
                flt = torch.zeros(nsh, device=dev)
                flt[:len(ff)] = torch.sqrt(2 * ff / (1 + ff))
            return flt * low

        hr, hp, hw = list(maps_k), list(maps_k), [None, None]
        improve = improve and not start and f_k is not None
        if improve and ref_prior is not None:
            hp, hw, _ = _apply_ref_prior(ref_prior, hr, it, dict(stage="half", mask=masks[k], fsc=f_k, res=res_k,
                                                                 apix=apix, box_a=box_a, k_al=kc))
        refs = []
        for h in (0, 1):
            x, flt = hp[h], weight(hw[h] if hw[h] is not None else f_k)
            if improve and local_reg:
                from . import localreg as lreg
                lro = {k_: v_ for k_, v_ in (local_reg_opts or {}).items() if k_ not in ("noise_region", "stats", "mask_floor")}
                x = lreg.local_regularise(hp[h], apix, res_k, h=hr[h], mask=None, fsc=f_k, weights=hw[h],
                                          k_top=min(b / 2, 1.25 * kc), diameter_a=mask_diameter(clf), **lro)
                flt = low                                   # (its gains replace the FSC weight)
            V = Volume(b, dev, pad=vpad, grid_correct=vpad == 1)
            V.set_real(_roll(x, cvox[k]) * mk)
            V.filter_shells(flt)
            refs.append(V)
        return refs

    # ---- start: the whole particle at the consensus poses, cut into bodies
    cons = reconstruct(None, None, None, None, whole=True)[0]
    f_cons = fsc_maps(cons[0], cons[1])
    pscale = torch.ones(n, device=dev)                  # per-particle contrast scale (particle_scale), all bodies
    res = [max(res_start, resolution_from_fsc(f_cons, box_a, rule="first_below"))] * B    # (alignment control)
    maps = [[cons[0] * masks[k], cons[1] * masks[k]] for k in range(B)]       # consensus frame
    fscs = [None] * B
    subrefs = None
    refs = [make_refs([cons[0], cons[1]], k, res[k], f_cons, start=True) for k in range(B)]
    subrefs = make_sub([[cons[0], cons[1]]] * B, res, [f_cons] * B, start=True)
    import os
    if os.environ.get("CELERIS_MB_START_REFS"):
        # diagnostic (not a setting; the half sets then share their start): each body's first reference from a given
        # map (one .mrc per body, comma-separated, consensus frame, body at rest) instead of the consensus map's part
        # in its mask - does the search recover a body when its reference is good?
        from .jobs import map_to_box
        from .maputil import read_mrc
        given = []
        for k, f_ in enumerate(os.environ["CELERIS_MB_START_REFS"].replace(":", ",").split(",")):
            v_ = torch.as_tensor(map_to_box(*read_mrc(f_.strip()), b, apix)).float().to(dev)
            c_ = 0.5 * (cons[0] + cons[1])
            sc_ = float((v_ * c_ * masks[k]).sum() / (v_ * v_ * masks[k]).sum().clamp_min(1e-30))
            given.append([v_ * sc_, v_ * sc_])
            log(f"[multibody] diagnostic: body {k + 1} starts from {os.path.basename(f_.strip())} (scale {sc_:.3g})")
        subrefs = None
        refs = [make_refs(given[k], k, res[k], f_cons, start=True) for k in range(B)]
        subrefs = make_sub(given, res, [f_cons] * B, start=True)
        del given
    Ab = A[:, None].repeat(1, B, 1, 1)
    tb = t[:, None] + (A[:, None] @ cen[None, :, :, None])[..., :2, 0]
    # the priors' centres: the pose each body's prior is about (the consensus; with a class-seeded start the seeded
    # pose) and its pivot's image displacement there
    PA, P2 = Ab.clone(), torch.zeros(n, B, 2, device=dev)
    Ab0, tb0 = Ab, tb
    # noise per shell for the first scores: the residual of the start model on a share of the particles
    pw0, cnt0 = torch.zeros(nsh, device=dev), torch.zeros(nsh, device=dev)
    for p0 in range(0, min(n, 4 * per), per):
        sel = torch.arange(p0, min(n, p0 + per), device=dev)
        x, ctf = fetch(sel)
        rr = masked(x - _full(_models(refs, Ab[sel], tb[sel], half[sel], ctf), Ab[sel], tb[sel], half[sel], ctf))
        pw0.index_add_(0, sh_idx.reshape(-1), (rr.abs() ** 2).sum(0).reshape(-1))
        cnt0.index_add_(0, sh_idx.reshape(-1), torch.full((b * (b // 2 + 1),), float(len(sel)), device=dev))
    sigma2 = (pw0 / cnt0.clamp_min(1)).clamp_min(1e-30)
    step = step_start or max(1.0, min(5.0, math.degrees(res_start / (2 * max(radius)))))

    def estep(Ab, tb, refs, sigma2, step, kal, keep=None, arefs=None, nl=None, how=None):
        """One local search of every body around (Ab, tb) at this step, alignment limit kal (shells): new poses,
        their scores, moved counts and the residual power per shell. keep: only these frequencies of the band
        (motion_check's split estimates)."""
        band = (kr >= 1) & (kr <= kal)
        if keep is not None:
            band = band & keep
        F_ = int(band.sum())
        fxb, fyb = fx[None, :].expand(b, -1)[band], fy[:, None].expand(-1, b // 2 + 1)[band]
        isig = 1.0 / sigma2[sh_idx[band]].clamp_min(1e-30)
        wk = wcol[band] * isig * ll_scale
        nl = n_local if nl is None else int(nl)
        how = pose if how is None else how
        inplane = torch.arange(-nl, nl + 1, dtype=torch.float32) * step
        Rl = (rotz(inplane)[:, None] @ local_rotations(step, nl)[None]).reshape(-1, 3, 3).to(dev)
        J = len(Rl)
        # shifts: a turn by one step about the body's centre moves its edge by sstep; a turn about a hinge away from the
        # centre also moves the centre, so +-2 steps are searched
        sstep = max(0.5 * apix, step * math.pi / 180 * float(np.median(radius)))
        if shift_step_res > 0:
            sstep = max(0.25 * apix, min(sstep, shift_step_res * box_a / kal))
        so = torch.tensor([(i, j) for i in range(-2, 3) for j in range(-2, 3)], dtype=torch.float32, device=dev) * sstep
        S = len(so)
        Es = torch.exp(-1j * ph * (so[:, 0, None] * fxb[None] + so[:, 1, None] * fyb[None]))     # (S, F)
        rvl = rotvec(Rl).float().to(dev)                                                       # (J, 3) the grid's rotation vectors (rad)
        post_sd = torch.zeros(B, device=dev)
        m2a, m2s = torch.zeros(B, device=dev), torch.zeros(B, device=dev)
        Km = min(int(marginalize), J) if (marginalize and keep is None) else 0
        if Km:
            mR = torch.zeros(n, B, Km, 3, 3, device=dev)
            mW = torch.zeros(n, B, Km, device=dev)
            mT = torch.zeros(n, B, Km, 2, device=dev)
        neff = torch.zeros(B, device=dev)
        newA, newt = Ab.clone(), tb.clone()
        new_scale = pscale.clone()
        score = torch.zeros(n, B, device=dev)
        pw_res = torch.zeros(nsh, device=dev)
        cnt_res = torch.zeros(nsh, device=dev)
        moved = torch.zeros(B, device=dev)
        chunk = int(max(4, min(per, 0.04 * gpu_free(dev) / (J * F_ * 8 * 3 + 1))))
        for p0 in range(0, n, chunk):
            sel = torch.arange(p0, min(n, p0 + chunk), device=dev)
            m_ = len(sel)
            x, ctf = fetch(sel)
            ctf = ctf * pscale[sel][:, None, None]              # (the models' amplitude: CTF x the particle's scale)
            hh = half[sel]
            mods = _models(refs, Ab[sel], tb[sel], hh, ctf)
            tot = _full(mods, Ab[sel], tb[sel], hh, ctf)
            if particle_scale and keep is None:
                # the scale that fits the whole model to the particle, on the band with the noise weights
                xm, tm = masked(x)[:, band], masked(tot)[:, band]
                num = (torch.conj(tm) * xm).real @ wk
                den = (tm.abs() ** 2) @ wk
                new_scale[sel] = pscale[sel] * (num / den.clamp_min(1e-30)).clamp(0.25, 4.0)
                del xm, tm
            res_full = masked(x - tot)
            pw_res.index_add_(0, sh_idx.reshape(-1), (res_full.abs() ** 2).sum(0).reshape(-1))
            cnt_res.index_add_(0, sh_idx.reshape(-1), torch.full((b * (b // 2 + 1),), float(m_), device=dev))
            for k in range(B):
                r = masked(x - _others(mods, k, Ab[sel], tb[sel], hh, ctf))[:, band]     # (m, F)
                cb = ctf[:, band]
                Ac = Rl[None] @ Ab[sel, k][:, None]                               # (m, J, 3, 3)
                P = torch.empty((m_, J, F_), dtype=torch.complex64, device=dev)
                for h in (0, 1):
                    s_ = torch.nonzero(hh == h).squeeze(1)
                    if len(s_):
                        P[s_] = (arefs or refs)[k][h].project(Ac[s_].reshape(-1, 3, 3), band).reshape(len(s_), J, F_)
                e_t = torch.exp(-1j * ph * (fxb[None] * tb[sel, k, 0, None] + fyb[None] * tb[sel, k, 1, None]))
                M = P * (cb * e_t)[:, None]                                       # (m, J, F) model before offsets
                # a turn about the pivot moves the body's centre: (Rl - 1) u, u = the centre from the pivot in the
                # particle's frame; its image part is each candidate rotation's own shift
                u = (Ab[sel, k] @ lever[k][:, None])[..., 0]                      # (m, 3)
                has_lever = float(lever[k].norm()) > 0.25 * apix
                dtj = None
                if has_lever:
                    dtj = ((Rl[None] @ u[:, None, :, None])[..., 0] - u[:, None])[..., :2]      # (m, J, 2)
                    M = M * torch.exp(-1j * ph * (fxb[None, None] * dtj[..., 0, None] + fyb[None, None] * dtj[..., 1, None]))
                X = torch.conj(r) * wk[None]                                       # (m, F)
                pw = torch.einsum("mjf,f->mj", (M.abs() ** 2), wk)                 # |m|^2 term (offsets: unit modulus)
                ll = torch.einsum("mf,sf,mjf->msj", X, Es, M).real * 2 - pw[:, None]   # (m, S, J)
                # prior on the move from the consensus
                Q = PA[sel, k].transpose(1, 2)[:, None] @ Ac                     # (m, J, 3, 3) from the prior's centre
                tr = Q.diagonal(dim1=-2, dim2=-1).sum(-1)
                ang = torch.rad2deg(torch.arccos(((tr - 1) / 2).clamp(-1, 1)))     # (m, J)
                # (the shift prior: on the pivot's displacement - the centre's less the lever's turn, the same for
                # every candidate rotation; pivot = centre: the centre's, as before)
                c_img = (A[sel] @ piv[k][:, None])[:, :2, 0] + u[:, :2]           # (m, 2)
                dl = tb[sel, k][:, None] + so[None] - t[sel][:, None] - c_img[:, None] - P2[sel, k][:, None]  # (m, S, 2)
                # (the motion check's two estimates - keep - use the learned widths too: the held-out rule then judges
                # the poses as the run makes them. With the widths as given, 10 deg, poses from half the frequencies
                # were noisier than the consensus pose and every body but the most mobile failed the rule, also one
                # whose map had improved: EMPIAR-10180 helicase, 20k particles)
                lp = -0.5 * (ang / sig_a[k]) ** 2
                ls = -0.5 * (dl ** 2).sum(-1) / sig_s[k] ** 2
                tot_ll = ll + lp[:, None] + ls[:, :, None]
                v, i = tot_ll.reshape(m_, -1).max(1)
                si, ji = i // J, i % J
                w = torch.softmax(tot_ll.reshape(m_, -1).to(gpu.wide(tot_ll)), 1).reshape(m_, S, J)
                wj, ws = w.sum(1).float(), w.sum(2).float()                       # (m, J), (m, S)
                mrv = wj @ rvl                                                    # (m, 3) posterior-mean turn
                m2a[k] += (wj * ang ** 2).sum()                                   # posterior second moments from the
                m2s[k] += (ws * (dl ** 2).sum(-1)).sum()                          # consensus: the prior's EM update
                post_sd[k] += torch.rad2deg(torch.sqrt((wj * ((rvl[None] - mrv[:, None]) ** 2).sum(-1)).sum(1))).sum()
                neff[k] += torch.exp(-(w * torch.log(w.clamp_min(1e-300))).sum((1, 2))).float().sum()
                if how == "mean":
                    newA[sel, k] = from_rotvec(mrv).float().to(dev) @ Ab[sel, k]
                    newt[sel, k] = tb[sel, k] + ws @ so
                    if dtj is not None:
                        newt[sel, k] += (wj[..., None] * dtj).sum(1)
                else:
                    newA[sel, k] = Ac[torch.arange(m_, device=dev), ji]
                    newt[sel, k] = tb[sel, k] + so[si]
                    if dtj is not None:
                        newt[sel, k] += dtj[torch.arange(m_, device=dev), ji]
                if Km:          # the K most probable rotations, each with its probability and its mean shift
                    wq, jq = wj.topk(Km, dim=1)                                   # (m, K)
                    wsj = w.float().permute(0, 2, 1).gather(1, jq[..., None].expand(-1, -1, S))     # (m, K, S)
                    mT[sel, k] = tb[sel, k][:, None] + (wsj @ so) / wq.clamp_min(1e-30)[..., None]
                    if dtj is not None:
                        mT[sel, k] += dtj.gather(1, jq[..., None].expand(-1, -1, 2))
                    mW[sel, k] = wq / wq.sum(1, keepdim=True).clamp_min(1e-30)
                    mR[sel, k] = Ac[torch.arange(m_, device=dev)[:, None], jq]
                    del wq, jq, wsj
                del w, wj, ws
                score[sel, k] = ll.reshape(m_, -1).gather(1, i[:, None])[:, 0]
                moved[k] += ((ji != J // 2) | (si != S // 2)).float().sum()
                del P, M, X, ll, tot_ll
            del mods, tot, x, ctf
        if particle_scale and keep is None:
            for h in (0, 1):                                    # median 1 per half set: the maps keep their scale
                hs = half == h
                new_scale[hs] = new_scale[hs] / new_scale[hs].median().clamp_min(1e-6)
            estep.scale = new_scale
        estep.post_sd, estep.neff = (post_sd / n).tolist(), (neff / n).tolist()
        estep.marg = (mR, mW, mT) if Km else None
        estep.m2 = (m2a / n, m2s / n)
        return newA, newt, score, moved, pw_res, cnt_res

    def regauge(Ab_, tb_):
        """Each half set's poses of every body re-centred on the consensus: the mean turn and the mean displacement of
        a body over a half set's particles are taken out. A common move of a body in all particles is no motion - it
        moves the body's map instead - and each half set is free to make its own: left in, the two half maps of a
        mobile body drifted apart (EMPIAR-10180 SF3b: FSC 0.20 at 20-10 A, -0.03 at 10-8 A, 0.22 at 8-6.8 A - the
        oscillation of two maps a few A apart)."""
        eye = torch.eye(3, device=dev)
        for k in range(B):
            for h in (0, 1):
                s_ = torch.nonzero(half == h).squeeze(1)
                if len(s_) < 2:
                    continue
                At = A[s_].transpose(1, 2)
                Q = At @ Ab_[s_, k]
                m = rotvec(Q).float().to(dev).mean(0)
                Ab_[s_, k] = A[s_] @ (Q @ from_rotvec(-m[None]).float().to(dev)[0])
                delta = tb_[s_, k] - t[s_] - (A[s_] @ cen[k][:, None])[:, :2, 0]
                d3_ = (At[:, :, :2] @ delta[..., None])[..., 0]                    # (m, 3) the seen displacement
                D = torch.linalg.solve((At[:, :, :2] @ A[s_][:, :2, :]).sum(0) + 1e-6 * eye, d3_.sum(0))
                tb_[s_, k] = tb_[s_, k] - (A[s_] @ D)[:, :2]
        return Ab_, tb_

    history, kals, steps, nls, hows = [], [], [], [], []
    arefs = None

    def quality(f):
        """A body's score for the accept rule: the mean of its corrected masked FSC over the shells to Nyquist."""
        return float(f[2:b // 2 - 1].clamp(-1, 1).nan_to_num(0).mean())

    gate = str(accept) == "held_out"
    qual = [float("-inf")] * B
    qual0 = [float("-inf")] * B
    cap_a = torch.full((B,), float(sigma_ang), device=dev)        # the widest prior each body may still take
    cap_s = torch.full((B,), float(sigma_shift), device=dev)
    res_low = [min(res)]                # the finest body's resolution (the references' low-pass, make_refs)
    def mstep(marg, it):
        """Each body rebuilt from the particles minus the others (at the poses Ab, tb, last references), then its FSC,
        resolution and the new references."""
        nonlocal fscs, res, refs, subrefs, arefs
        bodies = reconstruct(Ab, tb, refs, fscs, marg=marg)
        fscs, res, kept = [], [], []
        for k in range(B):
            mk = _roll(masks[k], cvox[k])
            h0, h1 = bodies[k]
            f = corrected_masked_fsc(h0, h1, mk)
            kept.append(True)
            qual[k] = quality(f)
            fscs.append(f)
            res.append(resolution_from_fsc(f, box_a, rule="first_below"))      # (alignment control)
            maps[k] = [_roll(h0, cvox[k], +1), _roll(h1, cvox[k], +1)]
        del bodies
        res_low[0] = min(res)
        subrefs = None
        refs = [make_refs(maps[k], k, res[k], fscs[k], it=it) for k in range(B)]
        subrefs = make_sub(maps, res, fscs)
        arefs = None                    # the references each body is scored against, when they differ from refs
        if ref_prior is not None or local_reg:
            arefs = [make_refs(maps[k], k, res[k], fscs[k], it=it, improve=True) for k in range(B)]
        return kept

    # ---- class-seeded start: each body fitted into the maps of conformational groups
    seed_info = None
    if seed_groups is not None:
        from .voltools import fourier_resize
        t_seed = time.perf_counter()
        lab = torch.as_tensor(np.asarray(seed_groups), dtype=torch.long, device=dev)
        gids = [int(g) for g in torch.unique(lab).tolist() if g >= 0]
        nb = int(min(b, 2 * math.ceil(box_a / (float(seed_res_a) / 3.0) / 2)))     # voxel = seed_res_a / 3
        vox = box_a / nb
        kseed = min(b / 2 - 1, box_a / float(seed_res_a) + 2)

        def binned(v):
            return fourier_resize(v, nb) if nb != b else v

        # each group's half maps at the consensus poses, to the start band (one pass over the particles in all)
        gmaps = {}
        for g in gids:
            vv = [Volume(b, dev, spectrum=False), Volume(b, dev, spectrum=False)]
            pg = torch.nonzero(lab == g).squeeze(1)
            for p0 in range(0, len(pg), per):
                sel = pg[p0:p0 + per]
                x, ctf = fetch(sel)
                xs = x * torch.conj(shift_ph(t[sel])) * ctf
                for h in (0, 1):
                    s_ = torch.nonzero(half[sel] == h).squeeze(1)
                    if len(s_):
                        vv[h].insert(xs[s_], (ctf * ctf)[s_], A[sel][s_], kmax=kseed)
            out_ = []
            for h in (0, 1):
                _regularise_solve(vv[h], 0.02, fsc=None)
                vv[h].free_acc()
                out_.append(binned(vv[h].real()))
                vv[h] = None
            gmaps[g] = out_
        mb_ = [binned(m).clamp(0, 1) for m in masks]
        piv_v = piv / vox
        Qg = torch.eye(3, device=dev).repeat(len(gids), 2, B, 1, 1)
        dg = torch.zeros(len(gids), 2, B, 3, device=dev)
        rounds = []
        for rnd in range(max(1, int(seed_rounds))):
            kept_n, turns = [0] * B, [[] for _ in range(B)]
            for k in range(B):
                for h in (0, 1):
                    # the body where the consensus has it: the consensus half map (first round), the body rebuilt
                    # from the seeded poses (later rounds)
                    Tk = binned(cons[h] if rnd == 0 else maps[k][h])
                    for gi, g in enumerate(gids):
                        if int(((lab == g) & (half == h)).sum()) < 50:
                            continue
                        f_ = seed_register(Tk, mb_[k], gmaps[g][h], piv_v[k], max_deg=float(seed_max_deg),
                                           max_shift_vox=float(seed_max_shift_a) / vox)
                        if f_["score"] - f_["score0"] >= float(seed_gain):
                            Qg[gi, h, k], dg[gi, h, k] = f_["Q"], f_["d"] * vox
                            kept_n[k] += 1
                        else:
                            Qg[gi, h, k], dg[gi, h, k] = torch.eye(3, device=dev), 0.0
                        turns[k].append(round(float(torch.rad2deg(rotvec(Qg[gi, h, k][None]).norm())), 1))
                    del Tk
            # every particle at its group's fit: the body turned by Q about its pivot and moved by d,
            # centre c' = p + Q (c - p) + d
            gi_of = torch.full((int(lab.max()) + 2,), -1, dtype=torch.long, device=dev)
            gi_of[torch.as_tensor(gids, device=dev)] = torch.arange(len(gids), device=dev)
            gi_p = gi_of[lab.clamp_min(0)]
            has = (lab >= 0) & (gi_p >= 0)
            Qp = torch.eye(3, device=dev).repeat(n, B, 1, 1)
            dp = torch.zeros(n, B, 3, device=dev)
            Qp[has] = Qg[gi_p[has], half[has]]
            dp[has] = dg[gi_p[has], half[has]]
            cnew = piv[None] + (Qp @ (cen - piv)[None, :, :, None])[..., 0] + dp        # (n, B, 3)
            Ab = A[:, None] @ Qp
            tb = t[:, None] + (A[:, None] @ cnew[..., None])[..., :2, 0]
            Ab, tb = regauge(Ab, tb)
            mstep(None, 0)
            rounds.append(dict(round=rnd + 1, fits_kept=kept_n, group_turns_deg=turns,
                               res_a=[round(r_, 2) for r_ in res]))
            log(f"[multibody] class-seeded start, round {rnd + 1}: {len(gids)} groups x 2 half sets fitted at "
                f"{float(seed_res_a):.0f} A (voxel {vox:.1f} A); fits kept per body " + ", ".join(str(v) for v in kept_n)
                + "; group turns (deg) " + " | ".join(
                    ", ".join(f"{v:.0f}" for v in tk_) for tk_ in turns) + "; body resolutions "
                + ", ".join(f"{r_:.1f}" for r_ in res) + " A")
        del gmaps, mb_
        PA = Ab.clone()
        P2 = tb - t[:, None] - (A[:, None] @ piv[None, :, :, None])[..., :2, 0] - (Ab @ lever[None, :, :, None])[..., :2, 0]
        Ab0, tb0 = Ab.clone(), tb.clone()
        Qs_ = A.transpose(1, 2)[:, None] @ Ab
        seed_info = dict(groups=len(gids), res_a=float(seed_res_a), rounds=rounds,
                         turn_median_deg=[round(float(torch.rad2deg(rotvec(Qs_[:, k].reshape(-1, 3, 3)).norm(dim=1)).median()), 2)
                                          for k in range(B)],
                         seconds=round(time.perf_counter() - t_seed, 1))
        del Qs_
        log(f"[multibody] class-seeded start done in {time.perf_counter() - t_seed:.0f} s: median turn from the "
            "consensus " + ", ".join(f"{v:.1f}" for v in seed_info["turn_median_deg"]) + " deg")

    _freeze = int(os.environ.get("CELERIS_MB_FREEZE", "0") or 0)
    score = torch.zeros(n, B, device=dev)
    last_marg = None
    step_fine = step
    n_total = int(boot_iters) + int(n_iter)
    for it in range(1, n_total + 1):
        t0 = time.perf_counter()
        boot = it <= boot_iters         # the start stage: coarse, wide, the step held
        kal = min(box_a / max(min(res), max_res_a or 0, 2 * apix), b / 2 - 1)
        if boot:
            kal, step = min(kal, box_a / float(boot_res_a)), float(boot_step)
        elif it == boot_iters + 1:
            step = step_fine
        nl_, how_ = (int(boot_local), str(boot_pose)) if boot else (n_local, pose)
        kals.append(kal)
        steps.append(step)
        nls.append(nl_)
        hows.append(how_)
        newA, newt, score, moved, pw_res, cnt_res = estep(Ab, tb, refs, sigma2, step, kal, arefs=arefs, nl=nl_, how=how_)
        sigma2 = (pw_res / cnt_res.clamp_min(1)).clamp_min(1e-30)
        prevA, prevt = Ab, tb
        if it > _freeze:
            Ab, tb = regauge(newA, newt)
        else:                           # (diagnostic, CELERIS_MB_FREEZE=n: the first n iterations keep the poses and
            estep.marg = None           # rebuild the bodies at them - the reconstruction and subtraction alone)
        psd_, neff_ = estep.post_sd, estep.neff
        if learn:                       # a Gaussian of 3 turn / 2 shift components: variance = second moment / 3, / 2
            sig_a = torch.minimum(torch.sqrt(estep.m2[0] / 3).clamp_min(PRIOR_MIN_DEG), cap_a)
            sig_s = torch.minimum(torch.sqrt(estep.m2[1] / 2).clamp_min(0.25 * apix), cap_s)
        if particle_scale:
            pscale = estep.scale
        last_marg = estep.marg          # (kept for the rebuild after the accept rule)
        kept = mstep(estep.marg, it)
        estep.marg = None
        if learn or gate:
            sig_a, sig_s = torch.minimum(sig_a, cap_a), torch.minimum(sig_s, cap_s)
        Qall = A.transpose(1, 2)[:, None] @ Ab
        angs = [float(torch.rad2deg(rotvec(Qall[:, k].reshape(-1, 3, 3)).norm(dim=1)).median()) for k in range(B)]
        history.append(dict(iteration=it, step_deg=round(step, 3), res_a=[round(r_, 2) for r_ in res],
                            moved=[round(float(m) / n, 3) for m in moved], angle_median_deg=[round(a, 2) for a in angs],
                            posterior_sd_deg=[round(v, 2) for v in psd_], poses_in_posterior=[round(v, 1) for v in neff_],
                            prior_deg=[round(float(v), 2) for v in sig_a], prior_shift_a=[round(float(v), 2) for v in sig_s],
                            accepted=kept, mean_fsc=[round(q, 4) for q in qual],
                            seconds=round(time.perf_counter() - t0, 1)))
        log(f"[multibody] iteration {it}/{n_total}{' (start stage)' if boot else ''}: step {step:.2f} deg x +-{nl_}, "
            f"to {box_a / kal:.1f} A, resolution " + ", ".join(
            f"{r_:.1f}" for r_ in res) + " A; moved " + ", ".join(f"{float(m) / n * 100:.0f}%" for m in moved)
            + "; median turn from the consensus " + ", ".join(f"{a:.1f}" for a in angs)
            + " deg; posterior sd " + ", ".join(f"{v:.1f}" for v in psd_)
            + " deg over " + ", ".join(f"{v:.0f}" for v in neff_) + " poses"
            + (("; prior " + ", ".join(f"{float(v):.1f}" for v in sig_a) + " deg / "
                + ", ".join(f"{float(v):.1f}" for v in sig_s) + " A") if learn else "")

            + f" ({time.perf_counter() - t0:.1f} s)")
        step = step if boot else (max(step_min, step / 2) if it - boot_iters >= 2 else step)

    def ll_at(Ab_, tb_, keep):
        """(n, B) log-likelihood of every body at the poses (Ab_, tb_) on the frequencies keep of the last band, the
        other bodies subtracted at their final poses (Ab, tb); no prior."""
        band = (kr >= 1) & (kr <= kals[-1]) & keep
        fxb, fyb = fx[None, :].expand(b, -1)[band], fy[:, None].expand(-1, b // 2 + 1)[band]
        wk = wcol[band] / sigma2[sh_idx[band]].clamp_min(1e-30) * ll_scale
        out = torch.zeros(n, B, device=dev)
        for p0 in range(0, n, per):
            sel = torch.arange(p0, min(n, p0 + per), device=dev)
            x, ctf = fetch(sel)
            ctf = ctf * pscale[sel][:, None, None]
            hh = half[sel]
            mods = _models(refs, Ab[sel], tb[sel], hh, ctf)
            for k in range(B):
                r = masked(x - _others(mods, k, Ab[sel], tb[sel], hh, ctf))[:, band]
                P = torch.empty((len(sel), int(band.sum())), dtype=torch.complex64, device=dev)
                for h in (0, 1):
                    s_ = torch.nonzero(hh == h).squeeze(1)
                    if len(s_):
                        P[s_] = (arefs or refs)[k][h].project(Ab_[sel][s_, k], band)
                M = P * ctf[:, band] * torch.exp(-1j * ph * (fxb[None] * tb_[sel, k, 0, None] + fyb[None] * tb_[sel, k, 1, None]))
                out[sel, k] = ((2 * (torch.conj(r) * M).real - M.abs() ** 2) * wk[None]).sum(1)
            del mods
        return out

    def relative(Ab_, tb_):
        """Each body's rotation relative to the consensus (map frame) and its centre's displacement (A)."""
        Q_ = A.transpose(1, 2)[:, None] @ Ab_
        delta = tb_ - t[:, None] - (A[:, None] @ cen[None, :, :, None])[..., :2, 0]
        return Q_, (A.transpose(1, 2)[:, None] @ torch.cat([delta, torch.zeros_like(delta[..., :1])], -1)[..., None])[..., 0]

    Q, d3 = relative(Ab, tb)
    split = None
    held = None
    if motion_check and kals:           # (no iterations - a seeded start alone - : nothing to find again)
        # two independent estimates of every body's pose: the same searches from the consensus (same steps and bands,
        # the final references and noise) on two disjoint sets of image frequencies - alternate 22.5 deg sectors of the
        # half spectrum, so the soft circle's coupling of neighbouring coefficients stays inside a sector. Their image
        # noise is independent; a real motion is the same in both (motion_reliability)
        t1 = time.perf_counter()
        sector = torch.floor((torch.atan2(fy[:, None].expand(-1, b // 2 + 1), fx[None, :].expand(b, -1)) + math.pi / 2)
                             / (math.pi / 8)).long() % 2
        split = []
        for part in (0, 1):
            Ab_s, tb_s = Ab0.clone(), tb0.clone()         # (from the consensus; a class-seeded start: from the seeds)
            for kal_, step_, nl_, how_ in zip(kals, steps, nls, hows):
                Ab_s, tb_s = regauge(*estep(Ab_s, tb_s, refs, sigma2, step_, kal_, keep=sector == part, arefs=arefs,
                                            nl=nl_, how=how_)[:2])
            Q_s, d_s = relative(Ab_s, tb_s)
            split.append((Q_s.cpu(), d_s.cpu()))
            if gate:        # these poses, found on one half of the frequencies, scored on the other half
                A0b = A[:, None].repeat(1, B, 1, 1)
                t0b = t[:, None] + (A[:, None] @ cen[None, :, :, None])[..., :2, 0]
                g_ = ll_at(Ab_s, tb_s, sector != part) - ll_at(A0b, t0b, sector != part)
                held = g_ if held is None else held + g_
                del A0b, t0b, g_
        log(f"[multibody] motion check: every body's pose found again on each half of the image frequencies "
            f"(alternate sectors) in {time.perf_counter() - t1:.0f} s")
    reverted, held_out = [], None
    if gate and motion_check and held is not None:
        # the accept rule: a body keeps its own poses only if poses found from one half of the image frequencies
        # explain the other half better than the consensus pose (summed log-likelihood gain per particle, z over the
        # particles >= HELD_OUT_Z). The half-map FSC cannot judge this: a motion-blurred body agrees between its halves
        # (the simulated hinge's moving body would have been sent back). A body that fails is put back at the
        # consensus poses and every body rebuilt once
        mean_g = held.mean(0)
        z_g = mean_g / (held.std(0) / math.sqrt(n)).clamp_min(1e-30)
        held_out = dict(gain_per_particle=[round(float(v), 3) for v in mean_g], z=[round(float(v), 1) for v in z_g])
        reverted = [k for k in range(B) if float(z_g[k]) < HELD_OUT_Z]
        log("[multibody] held out (poses from one half of the frequencies scored on the other, against the consensus "
            "pose): gain per particle " + ", ".join(f"{float(v):+.2f}" for v in mean_g) + " nats, z "
            + ", ".join(f"{float(v):+.1f}" for v in z_g))
        if reverted:
            A0b = A[:, None].repeat(1, B, 1, 1)
            t0b = t[:, None] + (A[:, None] @ cen[None, :, :, None])[..., :2, 0]
            for k in reverted:
                Ab[:, k], tb[:, k] = A0b[:, k], t0b[:, k]
                if last_marg is not None:           # (the body that goes back: one pose, the consensus one)
                    last_marg[1][:, k] = 0
                    last_marg[1][:, k, 0] = 1
                    last_marg[0][:, k, 0], last_marg[2][:, k, 0] = A0b[:, k], t0b[:, k]
            del A0b, t0b
            # the other bodies as the last iteration made them: from every particle at its most probable rotations
            # (marginalize). Rebuilt at the one pose a mobile body lost what the iterations had gained (EMPIAR-10180
            # 20k, class-seeded start with tight priors: SF3b 9.2 A at the last iteration, 16.0 A after this rebuild)
            bodies = reconstruct(Ab, tb, refs, fscs, marg=last_marg)
            fscs = []
            for k in range(B):
                fscs.append(corrected_masked_fsc(bodies[k][0], bodies[k][1], _roll(masks[k], cvox[k])))
                maps[k] = [_roll(bodies[k][0], cvox[k], +1), _roll(bodies[k][1], cvox[k], +1)]
            del bodies
            Q, d3 = relative(Ab, tb)
            log("[multibody] left at the consensus poses (their own poses did not explain held-out frequencies "
                "better): bod" + ("y " if len(reverted) == 1 else "ies ") + ", ".join(str(k + 1) for k in reverted)
                + "; every body rebuilt with them there")
    masked_maps = [[m_[0] * masks[k], m_[1] * masks[k]] for k, m_ in enumerate(maps)]
    res = [resolution_from_fsc(f, box_a) for f in fscs]     # reported (maputil.FSC_RULE), not the control's rule
    log(f"[multibody] done in {time.perf_counter() - t_start:.0f} s: body resolutions " + ", ".join(f"{r_:.1f}" for r_ in res)
        + " A")
    return MultiBodyResult(A=Ab.cpu(), t=tb.cpu(), Q=Q.cpu(), d=d3.cpu(),
                           maps=[[m.cpu() for m in mm] for mm in masked_maps],
                           maps_unmasked=[[m.cpu() for m in mm] for mm in maps], masks=[m.cpu() for m in masks],
                           centres_a=cen.cpu().numpy(), fsc=[keep_fsc_info(f.cpu(), f) for f in fscs], res=res,
                           consensus=[c.cpu() for c in cons], history=history, box=b, box_a=box_a, score=score.cpu(),
                           split=split, scale=pscale.cpu() if particle_scale else None, reverted=reverted,
                           held_out=held_out, seed=seed_info)
```

</details>

[celeris/multibody.py lines 315-1097 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/multibody.py#L315-L1097)

The principal motions of the relative poses, a plain SVD of the centred 6B-vectors:

<details><summary><code>celeris.multibody.principal_motions</code> · celeris/multibody.py:1151 · 19 lines</summary>

```python
def principal_motions(r: MultiBodyResult, bodies: list | None = None, rank: int = UNSEEN_RANK) -> dict:
    """PCA of the relative poses: per particle the rotation vector (deg) and centre displacement (A) of every body
    (bodies: which, default all), 6 per body, centred; each displacement's part along the particle's viewing
    direction, which the images do not measure, filled from a rank-`rank` model of the features (_fill_unseen; a
    result without poses, or rank 0: as stored). Returns components (K, 6B), variance share per component, scores (n, K), the
    feature names, mean and the standard deviation of the scores."""
    bodies = list(range(len(r.maps))) if bodies is None else list(bodies)
    X, names = _features(r.Q, r.d, bodies)
    v = view_axes(r)
    filled = v is not None and int(rank) > 0 and len(X) > 6 * len(bodies)
    if filled:
        X = _fill_unseen(X, v.to(X), len(bodies), rank)
    mu = X.mean(0)
    Xc = X - mu
    U, S, Vt = torch.linalg.svd(Xc, full_matrices=False)
    var = S ** 2 / max(len(X) - 1, 1)
    return dict(components=Vt.float(), variance=var.float(), share=(var / var.sum().clamp_min(1e-30)).float(),
                scores=(Xc @ Vt.T).float(), names=names, mean=mu.float(), sd=torch.sqrt(var).float(), bodies=bodies,
                filled=bool(filled))
```

</details>

[celeris/multibody.py lines 1151-1169 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/multibody.py#L1151-L1169)

The motion check: each motion's scores correlated between the two pose estimates from disjoint halves of the image
frequencies (alternate 22.5° sectors of the half spectrum):

<details><summary><code>celeris.multibody.motion_reliability</code> · celeris/multibody.py:1186 · 22 lines</summary>

```python
def motion_reliability(r: MultiBodyResult, pca: dict, K: int) -> list | None:
    """Per principal motion, the correlation over particles of its scores in the two independent pose estimates
    (r.split: the same searches on disjoint halves of each image's frequencies). Image noise moves the two estimates
    independently, so pose noise reads ~0 however its covariance is shaped; a motion the particles really have reads
    high. Not the half sets' PCA: pose noise has a covariance set by the bodies' shapes, the same in both half sets -
    on simulated one-state particles (8,000, two bodies) the half sets' components agreed |cc| 0.72 / 0.68
    / 0.95 / 0.52 while nothing moved. Here (relion_project particles, box 64, 3 A/px, SNR 0.05, two sphere bodies):
    one state 8,000 -0.004 / 0.030 / 0.015 (shares 22 / 21 / 19 %), a hinge (body B turned -12 .. 12 deg, 8,800)
    0.344 / 0.024 / 0.008 (34 / 17 / 16 %). Caveat: an error of the consensus pose is common to both estimates and
    shows as all bodies turning together. None without r.split."""
    if not r.split:
        return None
    Xa, _ = _features(*r.split[0], pca["bodies"])
    Xb, _ = _features(*r.split[1], pca["bodies"])
    Xa, Xb = Xa - Xa.mean(0), Xb - Xb.mean(0)
    out = []
    for k in range(K):
        v = gpu.exact(pca["components"][k])
        sa, sb = Xa @ v, Xb @ v
        den = float(torch.sqrt((sa * sa).sum() * (sb * sb).sum()))
        out.append(float((sa * sb).sum()) / den if den > 0 else 0.0)
    return out
```

</details>

[celeris/multibody.py lines 1186-1207 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/multibody.py#L1186-L1207)

The maps along a motion: each body placed at the mean pose plus $z$ standard deviations of the component. An image
shows only the part of a body's displacement across the viewing direction, so the stored displacements average to a
share of the true one (two thirds for uniformly distributed views); the maps use the displacement divided by that
share, direction by direction:

<details><summary><code>celeris.multibody.motion_series</code> · celeris/multibody.py:1241 · 32 lines</summary>

```python
def motion_series(r: MultiBodyResult, pca: dict, comp: int, n_frames: int = 7, span_sd: float = 2.0) -> list:
    """Maps along principal motion comp: frames from -span_sd to +span_sd standard deviations of its scores, every body
    at the mean pose plus the motion, summed (each body masked). Each body's displacement is the full one: the
    features' own when principal_motions filled their unseen part (pca "filled"), else full_displacement - the
    features then hold only the part of it seen in each image, whose mean over the views is
    seen_share x the displacement - with it as stored a body 30 A from its hinge moved 6.1 A where it had moved 9.0
    (uniform views), so the maps turned it about a point a third of the way to its centre."""
    apix = r.box_a / r.box
    M = seen_share(r)
    c = gpu.exact(pca["components"][comp])
    out = []
    bodies = pca["bodies"]
    vols = []
    for k in range(len(r.maps)):
        cv = mask_centre_vox(r.masks[k])
        avg = 0.5 * (r.maps[k][0] + r.maps[k][1])
        vols.append(_roll(avg, cv))                                  # body-centred
    for z in np.linspace(-span_sd, span_sd, n_frames):
        f = gpu.exact(pca["mean"]) + float(z) * float(pca["sd"][comp]) * c
        tot = 0
        for k in range(len(r.maps)):
            if k in bodies:
                j = bodies.index(k)
                rv, dd = f[6 * j:6 * j + 3], f[6 * j + 3:6 * j + 6]
                Q = from_rotvec(torch.deg2rad(rv)[None])[0].float()
                # (features with the unseen part filled - principal_motions - hold the full displacement already)
                dd = dd.cpu() if pca.get("filled") else full_displacement(M, dd.cpu())
            else:
                Q, dd = torch.eye(3), torch.zeros(3)
            tot = tot + body_map(vols[k], r.centres_a[k], Q, dd.float(), apix).cpu()
        out.append(tot)
    return out
```

</details>

[celeris/multibody.py lines 1241-1272 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/multibody.py#L1241-L1272)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `body_masks` | (none) | The bodies: two or more MaskCreate jobs ([MaskCreate: soft masks from a map](maskcreate)) or .mrc masks made on the consensus map. Together they should cover the particle and overlap a little at the joints. |
| `overlap` | exclusive | Where masks overlap: exclusive subtracts, for each body, only the other bodies' parts outside its mask, so the overlap's density belongs to the body being refined; shared subtracts their whole masked maps and splits the overlap. |
| `n_iter` | 6 | Iterations of local search and reconstruction. |
| `res_start_a` | 0 | First alignment resolution (Å); 0 = the consensus resolution, at least 10 Å. |
| `step_deg` | 0 | First angular step (°); 0 = from the starting resolution and the bodies' size (1° to 5°). Halves every iteration from the second. |
| `min_step_deg` | 1.0 | Finest angular step (°). |
| `n_local` | 2 | Steps searched on each side of the current orientation per rotation axis: $(2n+1)^3$ rotations per body and particle. Larger finds wider motions and is slower. |
| `sigma_ang_deg` | 10 | Largest prior width on each body's turn from the consensus (°). Smaller holds bodies near the consensus. |
| `sigma_shift_a` | 0 | Largest prior width on a body centre's move in the image (Å); 0 = 3 pixels. A body turning by $\theta$ about a hinge at distance $\ell$ moves its centre by about $\ell\theta$: allow for it. |
| `prior` | learned | learned: each body's prior widths start narrow and follow the data, up to the two widths above; fixed: the two widths as given, for every body and iteration. With fixed 10° and a body the images hardly determine, the poses spread over the whole search grid and the body's map collapsed (EMPIAR-10180). |
| `pose` | mean | mean: the posterior mean over the searched grid; max: the best candidate. |
| `marginalize` | 8 | Rotations per particle and body in the reconstruction, weighted by probability; 0: one pose. Inserted at one noisy pose per particle, a mobile body blurred further every iteration (EMPIAR-10180, SF3b: 8.8 to 14.7 Å in two iterations). |
| `accept` | held_out | held_out: a body keeps its own poses only if they explain held-out frequencies better than the consensus pose (needs `motion_check`); always: every body keeps them. |
| `motion_check` | on | Find every body's pose again on two disjoint halves of the image frequencies and test each principal motion against pose noise; about doubles the run time. |
| `n_modes` | 3 | Principal motions written as map series. |
| `n_frames` | 7 | Maps per motion, from $-2$ to $+2$ standard deviations. |
| `pivot` | centre | Experimental. centre: the search turns a body about its mask's centre; interface: about the centroid of its mask's overlap with the other masks, so a body hinged on its neighbour needs no centre shift. |
| `boot_iters` | 0 | Experimental wide start: that many first iterations at `boot_res_a` (15 Å) with the step held at `boot_step_deg` (4°), $\pm$ `boot_local` (4) steps per axis, the pose taken by `boot_pose` (mean), and the priors starting at the two widths. For bodies that move further than the fine search reaches. 0: off. |
| `seed` | off | Experimental class-seeded start: latent groups the particles along the coordinates of a Modes3D, ModeMaps or Manifold3D job of the same particles (the `latent` input) into `seed_groups` (8) groups of equal size, reconstructs each group's half maps at the consensus poses to `seed_res_a` (15 Å), fits every body rigidly into each group's map, and starts each particle's bodies at their group's fit. The half-set record then reads unknown. |
| `local_reg`, `ref_denmod`, `particle_scale` | off | The refinement core's reference options ([Local regularisation of refinement references](localreg), [DensityModify: half-map density modification](densitymodify)) and one contrast scale per particle. They act on the references each body is scored against, never on the maps subtracted for the other bodies. |
| `max_res_a` | 0 | Finest resolution loaded (Å; 0: Nyquist). A coarser value gives a smaller working box $b$: memory is about $450\, b^3$ bytes per body, 3.6 GB per body at $b$ = 200 and 7.5 GB at 256. |
| `diameter_a` | 0 | Particle diameter for the image window (Å); 0 = from the extraction. |
| `gpus`, `scratch` | auto | The GPUs used and whether the particle stacks are copied to the scratch disk ([Refine3D: gold-standard 3D refinement](refine3d)). |

The other settings of the refinement core (symmetry, solvent mask, global search, insertion and pose options) do not
apply: the bodies are searched jointly and locally, in C1.

## Reading the results

- **Body resolutions** (`body_resolution_a`) against `consensus_body_resolution_a`, the consensus map's resolution in
  the same body mask. A moving body should gain clearly; the largest body may lose a little (8.4 against 7.7 Å in the
  worked example, from search noise).
- A body's FSC in its own mask can flatter or mislead when the mask's soft edge reaches a neighbour's sharp density;
  judge the moving body by its map, by its FSC against a model, or by the composite map.
- **Turn from the consensus** (multibody.png, left; `turn_median_deg`): the spread of each body's rotation. A body that
  barely moves (well under a degree) was not flexible, or its signal is too weak to align alone. A body put back at
  the consensus by the held-out test is listed in `bodies_left_at_consensus` and in the log.
- **Principal motions** (middle: variance share per component; right: the scores of motions 1 and 2). A first
  component far above the rest is one dominant motion; a flat spectrum is noise or many small motions. The files
  motionNN_frameNN.mrc play the motion; motions.json holds each component's weights (which body, which axis).
- **Motion or pose noise** (`motion_split_r`, `motion_status`; the r over each bar, grey bars for noise). Pose noise
  has a covariance of its own, shaped by the bodies, so a variance share, or agreement between the two half sets'
  analyses, does not tell a motion from noise. Each particle's poses are therefore found twice, from independent
  halves of its image frequencies: image noise moves the two estimates apart, a motion the particle has is in both. A
  motion whose scores correlate below $\max(0.3, 5/\sqrt{n})$ between the two estimates ($n$ particles; pose noise
  alone reads $0 \pm 1/\sqrt{n}$) is marked noise, with a warning.

  On simulated particles (box 64 at 3 Å per pixel, SNR 0.05, two bodies), one state of 8,000 particles gave variance
  shares of 22, 21 and 19 % and r of $-0.01$, 0.03 and 0.02; a hinge of $-12°$ to $12°$ (8,800 particles) gave r 0.34,
  0.03 and 0.01; the hinge of the worked example 0.98. Both estimates share the references, the search grid and the
  consensus pose, so a bias of the search or an error of the consensus pose (all bodies turning together) is not
  excluded. A body centre's displacement is measured in the image plane only; its part along each particle's viewing
  direction is filled from a low-rank model of all the poses before the components are computed. Left at zero, that
  part made one motion look different from every view, and the view-dependent rest appeared as further components
  that the two estimates reproduced: in the worked example (one simulated motion) a second motion of 1.9 % of the
  variance read r 0.84; with the fill it reads 0.13 and the first motion holds 97 % of the variance instead of 92 %. The
  0.3 limit is an empirical rule set from these simulations, not a calibrated significance test, and a real motion
  with weak per-particle signal can read near or below it.
- The per-particle table holds every body's pose, its rotation vector, displacement and the motion scores. Select
  particles along a motion and refine or reconstruct them apart; [[Modes3D and ModeMaps: modes of variation at fixed poses|modes3d]] is the density-based alternative.

## Pitfalls

- **A body with too little signal** to align on its own wanders: its turns spread towards the prior width and its map
  does not improve over the consensus. The held-out test puts it back at the consensus poses; give it a larger mask
  that includes a rigid neighbour, or merge it with one.
- **Masks that do not cover the particle**: density outside every mask is never subtracted and stays in every body's
  residual as noise. Make the masks together cover the particle, with a few ångströms of overlap at each joint.
- **Large motions**: a body that turns by more than $n \times$ the step from the consensus is outside the first search.
  Try `boot_iters` or a class-seeded start, or classify the states first ([[Class3D and HeteroRefine: sorting particles into 3D classes|class3d]]) and refine each class.
- **Memory**: each body holds two padded reference volumes; with many bodies at a large box, set `max_res_a` to the
  resolution the bodies can reach.

## References

1. Nakane T, Kimanius D, Lindahl E, Scheres SH (2018) Characterisation of molecular motions in cryo-EM single-particle data by multi-body refinement in RELION. *eLife* 7:e36861. [doi:10.7554/eLife.36861](https://doi.org/10.7554/eLife.36861)
2. Scheres SHW, Chen S (2012) Prevention of overfitting in cryo-EM structure determination. *Nature Methods* 9:853-854. [doi:10.1038/nmeth.2115](https://doi.org/10.1038/nmeth.2115)
3. Rosenthal PB, Henderson R (2003) Optimal Determination of Particle Orientation, Absolute Hand, and Contrast Loss in Single-particle Electron Cryomicroscopy. *Journal of Molecular Biology* 333:721-745. [doi:10.1016/j.jmb.2003.07.013](https://doi.org/10.1016/j.jmb.2003.07.013)
