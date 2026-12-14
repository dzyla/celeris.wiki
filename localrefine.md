# LocalRefine: a focused refinement of one region

## In plain words

Proteins are not rigid. If one part swings while the rest stays still, lining up the pictures by the whole protein
makes the still part sharp and the moving part blurred.

A **local refinement** looks at one part only. You mark the part with a mask, and the program lines up the pictures by
that part alone, starting from the directions it already knows and allowing only small corrections. The part becomes
clearer, usually at the cost of the rest. It works when the part is large enough to be recognised in a single noisy
picture. Very small parts do not hold enough signal to be lined up on their own.

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/localrefine.html#demo-moving) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). The spike of the coronavirus SARS-CoV-2 with the receptor of a human cell bound to its arm (PDB 7A94), seen from the side. The arm is the domain that binds the receptor. It is flexible in reality; here it swings in the plane by a simulated 12° (the standard deviation). Computed in your browser from 200 simulated pictures. The yellow circle is the mask, the yellow dot the hinge. For each picture, the resting spike is subtracted and the arm is swung until it fits best. The figure subtracts the spike exactly, because it is simulated; the job subtracts what the map predicts outside the mask, which is never perfect. The job also works in three dimensions, with all three angles and the position.


Five things to try:

1. **Compare the arm in motion with the average beside it.** All pictures are lined up by the large spike. It is
   sharp, and the arm is smeared over all its positions.
2. **Press "Watch one picture".** The program already knows how the spike lies. It changes only the swing of the arm,
   by small steps near the known position, and each step gets a score. The highest point of the curve is the swing of
   this picture.
3. **Press "Line up all pictures".** Each picture is turned back by its own swing. The arm becomes clear, and now the
   spike is blurred. This is why you keep both maps.
4. **Choose "Nothing" bound, and line up again.** Without the receptor, the arm is only a quarter as large. The arm
   is lined up in about 70 % of the pictures, and with strong noise for fewer than half. A part must be large enough to
   be recognised in a single picture.
5. **Now untick "Remove the spike first".** For the small arm nothing is gained at all: the program follows the bright
   spike instead. With the receptor bound, the arms are still lined up with one another, but all are turned too far by the
   same angle. This is why the rest is subtracted from the pictures first ([[Subtract: particle images of one region|subtract]]).

## The problem

A consensus refinement ([[Refine3D: gold-standard 3D refinement|refine3d]]) aligns every particle on the whole molecule. Where one region (a domain, a
subunit, a flexible arm) moves relative to the rest, its density is averaged over many positions and comes out
blurred, while the rest of the map is sharp. **Local refinement** refines that region on its own: it starts from the
consensus poses, removes the rest of the particle from the images, and searches small rotations and shifts of the
region alone about a rotation centre inside it, the **fulcrum**. It estimates, for every particle, the small change of
pose that brings the region into register, and gives back a map of the region at the resolution its own signal
supports.

## The idea in simple terms

Picture a group photograph in which everyone stood still except one person, who turned their head. Aligning all the
photographs on the group makes the group sharp and the head a blur. To see the head, cover the rest of the group in
each photograph, centre on the neck, and turn each photograph a little until the heads line up. Three things matter:
the rest must be covered (it is much brighter and would pull the alignment back to the group), the reference must show
only the head, and the turns must be about the neck, not about the centre of the photograph, or a small turn of the
head would look like a large shift.

The picture leaves out that the region also changes the images through the microscope's CTF ([[The contrast transfer function|ctf]]) and that the
"covering" is a subtraction of a model of the rest, which is only as good as the consensus map.

## The model

In the consensus frame, particle $i$ was aligned with rotation $A_i$ and shift $t_i$ against the whole map. If a region
$R$ of the particle is rigid in itself but turns by a small, particle-specific rotation $\Delta R_i$ relative to the
rest, the image holds the rest of the particle at $(A_i, t_i)$ and the region at a slightly different pose
$(\Delta R_i A_i, t_i + \Delta t_i)$.

**Signal subtraction.** With the focus mask $m$ (1 in the region), each particle loses the projection of its own half
map outside the mask ([[Subtract: particle images of one region|subtract]] has the full description; Bai et al. 2015, Ilca et al. 2015):

$$x_i^{\prime}(k) = x_i(k) - a_i\, g(|k|)\, c_i(k)\, e^{-2\pi i\, k \cdot t_i}\, \mathcal{P}_{A_i}\left[ V_{h(i)} (1 - m) \right](k)$$

$V_{h(i)}$ is the consensus half map of the half set particle $i$ was refined in (solvent-masked, FSC-weighted and cut
at the consensus resolution, so that noise beyond it is not subtracted), $c_i$ its CTF ([[The contrast transfer function|ctf]]) and $\mathcal{P}_A$
the central-slice projection ([[Projections and the central slice|projection]]). The map's units are not the data's, so two scales are fitted on a
sample of 2,000 particles: $g(|k|)$ per shell, and $a_i$ per particle (ice and dose change the contrast), the latter
shrunk toward the median by its own reliability:

$$g(k) = \frac{\sum_i \mathrm{Re}(\bar{x}_i M_i)}{\sum_i |M_i|^2}$$

$$a_i = \bar{a} + \frac{\tau^2}{\tau^2 + v_i}\,(\hat{a}_i - \bar{a})$$

where $M_i$ is the CTF-modulated projection of the whole half map, $\hat{a}_i$ the noise-weighted least-squares scale of
particle $i$ over 40 Å to the map's resolution, $v_i$ its variance, $\bar{a}$ the median and $\tau^2$ the spread of the
true scales (the variance of the $\hat{a}_i$ minus their mean noise variance). The spectra are changed in memory; no new
stack is written.

**The focus frame.** Let $c$ be the fulcrum, in Å from the box centre. The map and the mask are moved by $-c$ on the
voxel grid, so that the fulcrum becomes the origin, and every pose is rewritten for the moved map. A point $r$ of the
moved map is the point $r + c$ of the original and projects to $(A(r + c))_{xy} + t$, so the same image is explained by

$$A^{\prime} = A, \qquad t^{\prime} = t + (A\, c)_{xy}$$

exactly. In this frame a rotation hypothesis $\Delta R\, A$ turns the region about the fulcrum, and $t^{\prime}$ is where
the fulcrum lands in the image. Under a point group the symmetry axes pass through the box centre, so a fulcrum off the
axes is moved onto them (the mean of its images under the group) and the log says by how much.

**Limits and priors.** Around the starting pose $(A_0, t_0)$, a hypothesis $(A, t)$ is searched only if

$$\theta(A, A_0) \leq \theta_{max}, \qquad |t - t_0| \leq s_{max}, \qquad \cos\theta = \frac{\mathrm{tr}(A A_0^T) - 1}{2}$$

and, with `prior` on, its score gets a Gaussian log-prior on the change:

$$\log p(A, t) = -\frac{w}{2} \left( \frac{\theta^2}{\sigma_\theta^2} + \frac{|t - t_0|^2}{\sigma_t^2} \right), \qquad w = \frac{1}{2f}$$

The factor $w$ puts the prior in the units of the refinement's score, which is half the Gaussian log-likelihood of the
spectrum over the alignment window; $f$ is the share of the box inside the circle the images are masked with. The prior
and the limits are centred on the input poses, or, with `recentre_angles` / `recentre_shifts`, on the poses at the start
of each iteration; the poses may then travel further than the limits over the run.

**Step sizes.** The first angular step turns the region's farthest point (its reach $r$ from the fulcrum) by a quarter
of the starting resolution $d_0$,

$$\Delta\theta_0 = \frac{180°}{\pi} \frac{d_0}{4 r}$$

kept between 0.5° and a quarter of `max_angle_deg`. The shift step follows the angular step, so that one angular step
and one shift step move the region's edge by the same amount ($\pi r / 180$ Å per degree). The step halves once fewer
than 30 % of the particles move, down to `min_step_deg`. Its auto value is 0.3°; the rule by which Refine3D's auto goes
one halving finer is not applied here, because the limits and priors of a focused refinement narrow the pose
posterior for reasons other than the data's precision (the summary's `step_min` says so).

A worked example: for a domain of reach $r$ = 30 Å from the fulcrum, starting at $d_0$ = 8 Å, the first step is
$\frac{180}{\pi} \cdot \frac{8}{120}$ = 3.8°. The same 3.8° turn about the box centre of a region whose centre lies 60 Å
away would move the region by about 4 Å, mostly a shift: the reason for the fulcrum.

## How it differs from Refine3D

LocalRefine runs the same refinement engine as [[Refine3D: gold-standard 3D refinement|refine3d]], with its own start, limits and frame, and with its own
defaults where they differ: `n_iter` 8 (Refine3D 10, and without the early stop), `mask` static (Refine3D auto),
`particle_scale` off (on), `drop_frac` 0.1 (0), `local_reg` off (on), and `min_step_deg` auto at 0.3° without the finer
halving. It has no global or rescue searches: the search is local about the input pose by design. With `local_reg`,
the noise of each band is measured outside the particle's sphere, since the rest of the particle lies outside the
focus mask and the FSC-based estimate inside it does not apply ([[Local regularisation of refinement references|localreg]]).

## The algorithm

1. Read the starting poses and half sets (from a SymExpand job: one row per symmetry copy, each image loaded once),
   load the particles and Fourier-crop them to the working box.
2. Choose the reference map (`reference_class`, else the class most particles are in), resample it and the focus mask
   to the working pixel size, compute the mask's centre of mass and radius, and the fulcrum.
3. Subtract the consensus outside the mask from the loaded spectra (`subtract`; skipped for the particles of a Subtract
   job, which are already subtracted, and for symmetry-expanded rows, which share one image).
4. Move to the focus frame: map and mask rolled by $-c$ and cut to the working box around the fulcrum; shifts
   $t + (A c)_{xy}$. Warn if more than 1 % of the mask falls outside that box.
5. Start from the map times the focus mask, scaled to the data by least squares; or, when the poses come with the half
   maps they were refined against, each half set from its own half map.
6. Refine for `n_iter` iterations: local search on the grid around each pose within the limits, the priors added to
   every hypothesis' score, sub-pixel shifts, optional marginalisation and contrast scales; reconstruction of each
   half; references masked by the focus mask (static) or by a mask made from the region's map every iteration finer
   than 15 Å, inside the focus mask (dynamic); optional density-modified references and local regularisation.
7. Measure the FSC of the region's halves in the focus mask, corrected by phase randomisation (Chen et al. 2013;
   [[Resolution: the Fourier shell correlation|fsc]]) from the first
   shell where the masked FSC drops below 0.95, and the same FSC of the consensus half maps cut and masked the same
   way: the region's resolution before and after. The phase randomisation starts at a masked threshold here, not where
   the unmasked FSC falls to 0.8: the unmasked FSC is that of the whole particle, and with a focus mask the corrected
   curve would dip for a few shells past that point and could cross 0.143 early.
8. Roll the maps back into the consensus frame and box (they overlay the input map; VolumeTools `composite_map`
   stitches several regions), write the poses in the consensus frame, and sharpen in the focus mask.

## In the code

The fulcrum, from the setting: the mask's centre of mass, the box centre, a point measured from the map's corner, or
another mask's centre. A point's convention is voxel $i$ at $i$ times the pixel size from the corner, as ChimeraX
places a map at the origin.

<details><summary><code>celeris.subtract.fulcrum_centre</code> · celeris/subtract.py:2021 · 17 lines</summary>

```python
def fulcrum_centre(project: Project, spec, mask_big: np.ndarray, apix: float, ref_n: int, ref_apix: float,
                   frame=False, like=None):
    """The fulcrum (x, y, z in A from the box centre voxel n//2) and a description. A point is given on the reference
    map's grid (ref_n voxels at ref_apix; voxel i at i x ref_apix from the corner, the box centre at ref_n // 2).
    frame: the frame the maps (and the focus mask) are in, a mask fulcrum moved into it as jobs.load_mask does (False:
    as stored). like: the map the grid follows (jobs.load_mask's)."""
    f = parse_fulcrum(spec)
    if f[0] == "box":
        return np.zeros(3), "box centre"
    if f[0] == "mask" and len(f) == 1:
        return mask_geometry(mask_big, apix)[0], "focus mask centre of mass"
    if f[0] == "mask":
        from .jobs import load_mask
        m = load_mask(project, f[1], mask_big.shape[0], apix, frame=frame, like=like)
        return mask_geometry(m, apix)[0], f"centre of mask {f[1]}"
    xyz = np.asarray(f[1], np.float64) * (ref_apix if f[2] == "px" else 1.0)
    return xyz - (ref_n // 2) * ref_apix, f"point ({', '.join(f'{v:g}' for v in f[1])}) {f[2]} from the corner"
```

</details>

[celeris/subtract.py lines 2021-2037 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/subtract.py#L2021-L2037)

The move to the focus frame is a roll on the voxel grid (whole voxels, so it is exact) and a cut; the inverse puts the
maps back into the consensus box at the end.

<details><summary><code>celeris.subtract._roll_crop</code> · celeris/subtract.py:222 · 7 lines</summary>

```python
def _roll_crop(v: torch.Tensor, c_vox, b: int) -> torch.Tensor:
    """The b^3 box of a map v (n^3) centred on voxel n//2 + c_vox (z, y, x integers): the map moved by -c_vox, cut,
    zeros where the box reaches past the map's edge (a cyclic roll brought the opposite side in there)."""
    ms, bs = _box_slices(v.shape[0], c_vox, b)
    out = torch.zeros((b, b, b), dtype=v.dtype, device=v.device)
    out[bs] = v[ms]
    return out
```

</details>

[celeris/subtract.py lines 222-228 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/subtract.py#L222-L228)

<details><summary><code>celeris.subtract.RecentredFrame.shifts</code> · celeris/subtract.py:580 · 2 lines</summary>

```python
    def shifts(self, A: torch.Tensor, t: torch.Tensor) -> torch.Tensor:
        return t + (A.float() @ self.c_xyz.to(A.device))[..., :2].to(t.device)
```

</details>

[celeris/subtract.py lines 580-581 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/subtract.py#L580-L581)

The in-memory subtraction: three passes over the 2,000 sample particles (the per-shell scale $g$ with a three-shell
running mean, the residual noise per shell, the spread of the per-particle scales), then the pass that shrinks each
$\hat{a}_i$ toward the median and subtracts in place.

<details><summary><code>celeris.subtract.subtract_loaded</code> · celeris/subtract.py:2072 · 123 lines</summary>

```python
def subtract_loaded(project: Project, clf, idx: torch.Tensor, A: torch.Tensor, t: torch.Tensor, half,
                    rj: Job, cls: int, mask_ref, res_lo_a: float = 40.0, n_fit: int = 2000, log=print,
                    removed_ref=None) -> dict:
    """Signal subtraction on the loaded particles (LocalRefine subtract): from the spectrum of every particle idx at its
    pose (A, t: consensus frame, shifts A from the box centre), its half's map of refinement rj outside the focus mask
    (`_band_volumes`: solvent-masked, FSC-weighted, cut at the refinement's resolution), CTF-modulated, times a per-shell
    scale g(k) (least squares of the whole map's projections, all particles) and a per-particle scale a_i (shrunk to
    the median by its reliability) - Subtract's model, without re-centring or a new box. clf.data is changed in place
    (one image per row: not for symmetry-expanded rows). removed_ref: a mask whose map the images no longer hold (a
    Subtract with mask_marks remove made them): left out of what is subtracted. Returns statistics."""
    from .engine import TWO_PI, ctf_2d, freqs, has_bfactor
    if len(np.unique(np.asarray(idx))) != len(idx):
        raise ValueError("on-the-fly subtraction needs one image per row: for symmetry-expanded copies use a Subtract "
                         "job (sym_expand, or SymExpand poses)")
    dev, b, box_a = clf.dev, clf.bmax, clf.box_a
    vols, used_res, _ = _band_volumes(project, rj, [cls], mask_ref, b, box_a / b, None, dev, log,
                                      removed_ref=removed_ref)
    res = used_res[cls]
    fy, fx = freqs(b, dev)
    kr = torch.sqrt(fy[:, None] ** 2 + fx[None, :] ** 2)
    shell = torch.round(kr).long().clamp(max=b // 2)
    nsh = b // 2 + 1
    herm = torch.where(fx[None, :].expand_as(kr) > 0, 2.0, 1.0)
    band = (kr >= box_a / res_lo_a) & (kr <= box_a / res)
    ph = TWO_PI / box_a
    half = np.asarray(half, np.int64)
    n = len(idx)
    bt = 256

    def models(rows):
        j = idx[rows]
        x = clf._fetch(j, dev, b)
        ctf = ctf_2d(clf.ctf_p[j].to(dev), clf.optics, fy, fx, box_a, bfactor=has_bfactor(clf.ctf_p))
        tt = t[rows].to(dev).float()
        e = torch.exp(-1j * ph * (fx[None, None, :] * tt[:, 0, None, None] + fy[None, :, None] * tt[:, 1, None, None]))
        A_ = A[rows].to(dev).float()
        Mf = torch.empty((len(rows), b, b // 2 + 1), dtype=torch.complex64, device=dev)
        Mo = torch.empty_like(Mf)
        for h in (0, 1):
            sel = np.flatnonzero(half[rows] == h)
            if len(sel):
                si = torch.as_tensor(sel, device=dev)
                Mf[si] = vols[cls][h][0].project(A_[si])
                Mo[si] = vols[cls][h][1].project(A_[si])
        f = ctf * e
        return j, x, Mf * f, Mo * f

    def per_shell(v):
        return torch.zeros(nsh, device=dev, dtype=gpu.wide(dev)).index_add_(
            0, shell.reshape(-1), (v * herm).sum(0).reshape(-1).to(gpu.wide(dev)))

    sub = np.sort(np.random.default_rng(0).permutation(n)[:n_fit])
    batches = [sub[i:i + bt] for i in range(0, len(sub), bt)]
    num = den = 0
    for rows in batches:                                          # g(k): least squares over all particles (a = 1)
        _, x, Mf, _ = models(rows)
        num = num + per_shell((x.conj() * Mf).real)
        den = den + per_shell(Mf.abs() ** 2)
    k_lo, k_hi = int(math.ceil(box_a / res_lo_a)), min(nsh - 1, int(box_a / res))
    g = (num / den.clamp_min(1e-30)).float()
    gs = g.clone()
    for k in range(1, nsh - 1):                                   # 3-shell running mean
        gs[k] = g[max(0, k - 1):k + 2].mean()
    g = gs.clamp(min=0)
    g[:max(1, k_lo)] = g[max(1, k_lo)]
    g[0] = g[1]
    g[k_hi + 1:] = 0
    G = g[shell]
    rp = rc = 0
    for rows in batches:                                          # noise: residual power per shell
        _, x, Mf, _ = models(rows)
        rp = rp + per_shell((x - Mf * G).abs() ** 2)
        rc = rc + per_shell(torch.ones_like(x.real))
    sig2 = (rp / rc.clamp_min(1)).float().clamp_min(1e-30)
    w = (band / sig2[shell]) * herm
    a_s, v_s = [], []
    for rows in batches:                                          # per-particle scales: their spread and noise
        _, x, Mf, _ = models(rows)
        M_ = Mf * G
        d_ = ((M_.abs() ** 2) * w).sum((1, 2)).clamp_min(1e-30)
        a_s.append(((x.conj() * M_).real * w).sum((1, 2)) / d_)
        v_s.append(1.0 / d_)
    a_s, v_s = torch.cat(a_s), torch.cat(v_s)
    a_mean = float(a_s.median())
    tau2 = scale_spread(a_s, v_s)
    d = clf.data
    a_all = np.zeros(n, np.float32)
    sgn = -1.0 if clf.flip else 1.0
    for i in range(0, n, bt):
        rows = np.arange(i, min(n, i + bt))
        j, x, Mf, Mo = models(rows)
        Mf, Mo = Mf * G, Mo * G
        d_ = ((Mf.abs() ** 2) * w).sum((1, 2)).clamp_min(1e-30)
        a = ((x.conj() * Mf).real * w).sum((1, 2)) / d_
        a = (a_mean + tau2 / (tau2 + 1.0 / d_) * (a - a_mean)).clamp(min=0)
        a_all[rows] = a.cpu().numpy()
        delta = sgn * a[:, None, None] * Mo                       # _fetch's units; the store holds the raw spectra
        if getattr(clf, "_packed", None) is not None:          # packed store (store_bits): read, changed, stored
            clf._packed.add(j, -delta, dev)
            continue
        dj = j.to(d.device)
        if clf.half:
            cur = torch.view_as_complex(d[dj].to(dev).float().contiguous()) - delta * clf.store_scale
            d[dj] = torch.view_as_real(cur).half().to(d.device)
        else:
            d[dj] = (d[dj].to(dev) - delta).to(d.device)
    if getattr(clf, "_packed", None) is not None:              # (once after the loop: a late disk write error raised)
        clf._packed.sync()
    # g in the particle box's units: a projection's amplitude grows with the box it is made at (_BandVolume) while the
    # loaded spectra do not (norm="forward" crops), so g fitted on a working box b holds a factor B / b - the same
    # subtraction, reported comparably (Modes3D at box 116 read 4.13 where its LocalRefine at the full 450 read 1.07)
    unit = b / float(getattr(clf, "B_full", b) or b)
    k_mid = (k_lo + k_hi) // 2
    out = dict(map=rj.name, cls=int(cls), map_res_a=round(res, 2), scale_median=round(float(np.median(a_all)), 4),
               **({"removed_mask": removed_ref} if removed_ref not in (None, "", 0) else {}),
               scale_spread_sd=round(math.sqrt(tau2), 4),
               shell_scale=[round(float(g[k]) * unit, 4) for k in (k_lo, k_mid, k_hi)],
               shell_scale_a=[round(box_a / max(k, 1), 2) for k in (k_lo, k_mid, k_hi)])
    log(f"[local] subtracted the map of {rj.name} outside the focus mask from {n:,} particles in memory (at "
        f"{res:.2f} A; per-shell scale {out['shell_scale'][0]} / {out['shell_scale'][1]} / {out['shell_scale'][2]} "
        f"at {' / '.join(f'{x:g}' for x in out['shell_scale_a'])} A, per-particle scale median {out['scale_median']}, "
        f"spread {out['scale_spread_sd']})")
    return out
```

</details>

[celeris/subtract.py lines 2072-2194 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/subtract.py#L2072-L2194)

The Gaussian pose priors: the angle from the trace of $A A_0^T$, the shift distance, and the recentring of both the
prior and the hard limits. `self.w` is the $1/2f$ of the model.

<details><summary><code>celeris.abinitio.PosePrior</code> · celeris/abinitio.py:4280 · 61 lines</summary>

```python
class PosePrior:
    """Gaussian priors on a local refinement's poses (refine_particles(prior=...); as RELION's
    sigma_ang / sigma_offset): every hypothesis of the local search scores
    log-likelihood - angle^2 / 2 sigma_deg^2 - |t - t_c|^2 / 2 sigma_a^2, the angle between the hypothesis and the
    prior's centre orientation and the distance of its shift from the centre shift (A). Centres: the starting poses,
    or (recentre_rot / recentre_shift) the poses at the start of every iteration - then the search limits
    (max_angle / max_shift) are re-centred there too.
    Units: refine_particles' scores are half the Gaussian log-likelihood of the unmasked spectrum (half-plane sum of
    Re(x* m) - |m|^2 / 2 over the per-coefficient noise power) and the alignment window keeps a share f of the box's
    independent pixels, so the log-prior enters divided by 2 f (as multibody's ll_scale).
    ops (S, 3, 3), e.g. the symmetry relaxation's copies: the angle is to the nearest copy cA @ S of the centre, so a
    copy search is not penalised for moving to another copy of the starting pose."""

    def __init__(self, clf, A0: torch.Tensor, t0: torch.Tensor, b: int, sigma_deg: float = 0.0, sigma_a: float = 0.0,
                 recentre_rot: bool = False, recentre_shift: bool = False, ops: torch.Tensor | None = None,
                 centre_A: torch.Tensor | None = None, centre_t: torch.Tensor | None = None):
        self.sigma_deg, self.sigma_a = float(sigma_deg or 0), float(sigma_a or 0)
        self.recentre_rot, self.recentre_shift = bool(recentre_rot), bool(recentre_shift)
        # centres: the starting poses, or given ones (LocalRefine prior_centre "origin": where a chain of local
        # refinements started); the search limits stay about the starting poses
        self.cA = (A0 if centre_A is None else torch.as_tensor(centre_A).to(A0.device)).detach().clone().float()
        self.ct = (t0 if centre_t is None else torch.as_tensor(centre_t).to(t0.device)).detach().clone().float()
        self.ops = None if ops is None or len(ops) < 2 else torch.as_tensor(ops).float()
        r_px = (1.5 if clf.p.image_mask_a else 1.0) * clf.radius_a / (clf.box_a / b)
        self.f = min(1.0, math.pi * r_px * r_px / (b * b))
        self.w = 1.0 / (2.0 * self.f)

    @classmethod
    def build(cls, prior, clf, A0, t0, b):
        if prior is None or isinstance(prior, cls):
            return prior
        return cls(clf, A0, t0, b, **dict(prior))

    def recentre(self, A: torch.Tensor, t: torch.Tensor, limit_A, limit_t):
        """At the start of an iteration (A, t: the current poses, (n, 3, 3), (n, 2)): the centres and the limits."""
        if self.recentre_rot:
            self.cA = A.detach().clone()
            limit_A = None if limit_A is None else A.detach().clone().to(limit_A.device)
        if self.recentre_shift:
            self.ct = t.detach().clone()
            limit_t = None if limit_t is None else t.detach().clone().to(limit_t.device)
        return limit_A, limit_t

    def log_prior(self, Ac: torch.Tensor, tt: torch.Tensor, sg: torch.Tensor, i: int, i2: int, d) -> torch.Tensor:
        """(nb, M, J, Sh) log-prior (score units) of hypotheses Ac (nb, M, J, 3, 3) x shifts tt (nb, M, 2) + sg (Sh, 2)
        of particles i..i2."""
        nb, M, J = Ac.shape[:3]
        out = torch.zeros((nb, M, J, len(sg)), device=d)
        if self.sigma_deg > 0 and self.ops is not None:     # to the nearest copy of the centre
            cS = self.cA[i:i2].to(d)[:, None] @ self.ops.to(d)[None]                                 # (nb, S, 3, 3)
            tr = torch.einsum("nmjab,nsab->nmjs", Ac, cS).amax(-1)                                    # (nb, M, J)
            ang = torch.rad2deg(torch.arccos(((tr - 1) / 2).clamp(-1, 1)))
            out += (-0.5 * self.w / self.sigma_deg ** 2) * (ang * ang)[..., None]
        elif self.sigma_deg > 0:
            tr = (Ac * self.cA[i:i2].to(d)[:, None, None]).sum((-1, -2))                              # (nb, M, J)
            ang = torch.rad2deg(torch.arccos(((tr - 1) / 2).clamp(-1, 1)))
            out += (-0.5 * self.w / self.sigma_deg ** 2) * (ang * ang)[..., None]
        if self.sigma_a > 0:
            dsh = tt[:, :, None, :] + sg[None, None] - self.ct[i:i2].to(d)[:, None, None]             # (nb, M, Sh, 2)
            out += (-0.5 * self.w / self.sigma_a ** 2) * (dsh * dsh).sum(-1)[:, :, None, :]
        return out
```

</details>

[celeris/abinitio.py lines 4280-4340 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L4280-L4340)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `fulcrum` | mask | The rotation centre: mask (the focus mask's centre of mass), box (the box centre), a point `x, y, z` in Å (or `x, y, z px`) from the map's corner, or `mask NNN` (the centre of another MaskCreate job's mask, for example a hinge between two domains). A turn about the wrong point is mostly a shift. |
| `max_angle_deg`, `max_shift_a` | 20°, 10 Å | Hard limits on the change from the input pose; the shift limit applies to the fulcrum's projected position. |
| `prior`, `prior_angle_deg`, `prior_shift_a` | on, 1°, 1 Å (0.5°, 0.5 Å for symmetry-expanded copies) | Gaussian priors on the change (0: a third of the limit). On expanded copies of one subunit of four symmetric assemblies 0.5° scored above 1° in every case ([Breaking symmetry: relaxation, expansion and localized reconstruction](symmetry-relaxation)). Wide priors let a rigid region's poses scatter: for the lower domain of INX-6 (EMPIAR-10291) the map-model FSC against PDB 6KFH (4.5 to 3.5 Å) was 0.449 at the consensus poses, 0.343 with a 2° prior and 0.304 with 6.7°. Raise it to the motion expected of a flexible region (for a simulated hinge turning up to 25°, 10°). |
| `recentre_angles`, `recentre_shifts` | off, off | Centre the priors and limits on each iteration's start instead of the input pose. |
| `subtract` | on | Subtract the consensus outside the mask first. Without it the region's references are fitted to whole particles: the cytoplasmic domain of HCN1 (EMPIAR-10081) fell from 4.1 Å to 8 to 10 Å. |
| `mask` | static | static (the focus mask as given) or dynamic (made from the region's map every iteration finer than 15 Å, inside the focus mask). |
| `mask_tighten` | off | With `mask` dynamic, how that mask follows the resolution, as in [Refine3D: gold-standard 3D refinement](refine3d). |
| `sym` | C1 | The point group imposed on the region (C1 for symmetry-expanded copies). |
| `n_iter` | 8 | Iterations; there is no early stop. |
| `res_start_a` | 0 | The first alignment resolution (0: the input map's, at least 8 Å). |
| `max_res_a` | 0 | The finest resolution loaded (0: Nyquist). |
| `step_deg`, `min_step_deg`, `n_local` | 0, auto, 1 | The first angular step (0: from the starting resolution and the region's reach), the finest step (auto: 0.3°) and the local grid's half-width. |
| `limit_tilt_deg`, `limit_tilt_min_deg`, `limit_tilt_max_deg` | 0, 0, 0 | The views searched, as in [Refine3D: gold-standard 3D refinement](refine3d); a starting pose outside moves to the nearest edge and the angle limit applies about it. |
| `diameter_a` | 0 | The mask diameter for the particle images (0: from the particles; the region's size for a re-centred Subtract job). |
| `ref_denmod`, `ref_denmod_from_a`, `ref_denmod_strength` | off, 6 Å, 1 | Density-modified alignment references of the region ([DensityModify: half-map density modification](densitymodify)), with the focus mask (or the dynamic mask inside it) as the envelope, from this resolution on. Map-model FSC in the region: HCN1 cytoplasmic domain 0.413 to 0.437 (PDB 5U6O), CB1 receptor (EMPIAR-10288) 0.434 to 0.467 (PDB 6N4B), a half of beta-galactosidase (EMPIAR-10204) 0.495 to 0.521 (PDB 6CVM). |
| `local_reg` | off | Local regularisation of the region's references, with the noise measured outside the particle's sphere ([Local regularisation of refinement references](localreg)). The `local_reg_*` options of [Local regularisation of refinement references](localreg) apply except `local_reg_noise`, which this rule replaces. |
| `insertion`, `marginalize`, `soft_final` | best, 0, 0 | How each particle goes into the map, as in [Refine3D: gold-standard 3D refinement](refine3d): the best pose, its K best poses weighted, or soft final iterations. |
| `particle_scale` | off | A contrast scale per particle, fitted every iteration. The **High resolution** preset sets it with `marginalize` 4 and `ref_denmod`: map-model FSC 0.476 (HCN1), 0.482 (CB1) and 0.543 (beta-galactosidase) in the regions above, at about 1.4 times the time. |
| `particle_weights`, `particle_weights_from_a` | off, 4 Å | A relative B-factor per particle, as in [Refine3D: gold-standard 3D refinement](refine3d). |
| `subpixel` | on | Shifts between grid points. |
| `prior_centre` | origin | The priors' centre: the poses the first local refinement of a chain started from (each local refinement records them), or this job's input poses. A local refinement restarted from another one's poses keeps the same priors; with the priors about each job's input, poses wandered further every time. HCN1 (EMPIAR-10081) copies of subunit A refined four times in a row, half-map FSC 4.5 - 3.6 Å in the subunit: 0.480, 0.462, 0.444, 0.430 about the input; 0.480 every time about the origin. |
| `height_defocus` | off | Each particle's defocus moved by the height of the focus mask's centre along the beam at its pose, as localized reconstruction does ([SubParticles: localized reconstruction of a part of a symmetric particle](subparticles)); symmetry-expanded copies then read their image once per copy. On expanded copies, map-model FSC of one subunit: beta-galactosidase (EMPIAR-10204, 6CVM, 3.5 - 2.8 Å) 0.523 off, 0.536 on, 0.518 with the sign reversed; HCN1 (EMPIAR-10081, 5U6O, 4.5 - 3.6 Å) 0.555 off, 0.546 on; with the High resolution preset 0.572 and 0.574. Not better on every case, so off. |
| `drop_frac` | 0.1 | The share of worst-fitting particles left out of each reconstruction. |
| `noise_model`, `noise_start`, `noise_groups` | residual, off, off | The noise spectrum, as in [Refine3D: gold-standard 3D refinement](refine3d). |
| `regulariser`, `wiener`, `pad`, `grid_correct` | fixed, 0, 0, off | How the half maps are solved and padded ([Reconstruct: a 3D map from images at known poses](reconstruct)). |
| `align_res_factor`, `local_reg_mask_floor` | 1, 1 | A wider alignment band; the micelle weighting of the reference (with `local_reg`). |
| `pose_fine`, `pose_window`, `soft_mass`, `soft_max`, `pose_temperature` | 1, 1, 0, 1024, 0 | Experimental search and insertion options, as in [Refine3D: gold-standard 3D refinement](refine3d). |
| `ewald` | off | Ewald sphere correction of the last reconstruction: off, +1, −1, both, auto ([Reconstruct: a 3D map from images at known poses](reconstruct)). |
| `sharpen`, `local_res`, `mtf`, `mtf_apix` | on, on, empty, 0 | Sharpening in the focus mask and local resolution ([Sharpen: B-factor, FSC weighting and local resolution](sharpen)). |
| `reference_class` | 0 | Which class map to start from when the reference job has classes (0: the largest). |
| `save_iterations`, `keep_duplicates`, `gpus`, `scratch` | off, off, auto, auto | Per-iteration records, duplicate handling, GPUs and the scratch copy, as in [Refine3D: gold-standard 3D refinement](refine3d). |

## Reading the results

- **Focused against consensus.** The key number is the region's corrected FSC in the focus mask (`resolution_a`)
  against the consensus half maps measured in the same frame, box and mask (`consensus_region_resolution_a`);
  focus_fsc.png draws both curves. `focus_fsc_band_mean` is the mean FSC from 1.5 times the consensus region's
  resolution up to it: one number for small differences, steadier than the 0.143 crossing.
- **Did the region move?** `angle_change_deg_median`, its 90th percentile and `shift_change_a_median` say how far the
  poses went. A region that is rigid with the rest moves a fraction of a degree. A large share at the limits
  (`at_angle_limit`, `at_shift_limit`) means the limits or priors hold the poses back, or that the poses wander in
  noise, which a focused FSC worse than the consensus's would show.
- **"The consensus FSC in the focus mask rises again"**: the mask's edge cuts through density of the consensus map;
  that correlation is not removed by phase randomisation, so the consensus number reads too good. A softer edge, or a
  mask that follows the density, gives a fair comparison.
- **Fulcrum warnings**: the fulcrum was moved onto the symmetry axes, or part of the mask lies outside the box around
  the fulcrum (the region is cut; choose a fulcrum nearer the mask's centre, or a larger box).
- The poses are written in the consensus frame, so the job's particles can go on to Class3D, CtfRefine or another
  refinement; `fulcrum_x_a` / `fulcrum_y_a` hold the fulcrum's projected position in each image.

## Pitfalls

- **A focused map worse than the consensus** usually means too little signal in the region for its own alignment,
  priors that are too wide, or subtraction turned off.
- **A mask that cuts density.** The subtraction removes what lies outside the mask; a mask edge through the region
  leaves part of it subtracted. Make the focus mask with a soft edge around the whole region ([[MaskCreate: soft masks from a map|maskcreate]]).
- **The wrong fulcrum.** A fulcrum far from the region makes turns into shifts that the shift limit then stops.
- **Comparing with Refine3D's numbers.** The region's resolution is measured in the focus mask with its own
  correction rule; compare it with `consensus_region_resolution_a`, not with the consensus refinement's global number.

## References

1. Bai XC, Rajendra E, Yang G, Shi Y, Scheres SH (2015) Sampling the conformational space of the catalytic subunit of human γ-secretase. *eLife* 4:e11182. [doi:10.7554/eLife.11182](https://doi.org/10.7554/eLife.11182)
2. Ilca SL, Kotecha A, Sun X, Poranen MM, Stuart DI, Huiskonen JT (2015) Localized reconstruction of subunits from electron cryomicroscopy images of macromolecular complexes. *Nature Communications* 6:8843. [doi:10.1038/ncomms9843](https://doi.org/10.1038/ncomms9843)
3. Chen S, McMullan G, Faruqi AR, Murshudov GN, Short JM, Scheres SHW, Henderson R (2013) High-resolution noise substitution to measure overfitting and validate resolution in 3D structure determination by single particle electron cryomicroscopy. *Ultramicroscopy* 135:24-35. [doi:10.1016/j.ultramic.2013.06.004](https://doi.org/10.1016/j.ultramic.2013.06.004)
