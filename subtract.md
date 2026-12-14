# Subtract: particle images of one region

## In plain words

Sometimes only one part of a protein is of interest, but every picture shows all of it, and the large rest gets in the
way. The rest cannot be cut away with scissors, because in a projection everything lies on top of everything else.

It can be taken away by calculation. The program knows the map and the direction each picture was taken from, so it
can compute what the unwanted part looks like in that picture and subtract it. What remains is a picture of the part
you want. It can then be sorted or refined on its own ([[Class3D and HeteroRefine: sorting particles into 3D classes|class3d]], [[LocalRefine: a focused refinement of one region|localrefine]]). The better the map and the
directions, the cleaner the result.

## What the job does

*Particle subtraction* removes part of the map from every particle image: the projection of the map on one side of a
mask, at the particle's refined pose and with its CTF. The mask marks either the region to keep (everything outside it
is subtracted, and what is left is, as far as the map can tell, an image of the masked region alone) or the density to
remove (everything inside it is subtracted: a detergent micelle, a nanodisc, a bound Fab or a flexible domain, and the
rest of the particle is kept). The job can also re-centre each new box on the region kept, cut a smaller box, and
expand by a point group (one image per symmetry copy of the region). The result is a particle job that is also a poses
job: the input for 2D classification, focused 3D classification ([[Class3D and HeteroRefine: sorting particles into 3D classes|class3d]]) or local refinement ([[LocalRefine: a focused refinement of one region|localrefine]]).
With `revert` the same job gives back the original, unsubtracted images of a subtracted particle set, with the poses
found on the subtracted images carried back to the original boxes. The method is the signal subtraction of Bai et al.
(2015) and RELION (Scheres 2016), with the re-centred, re-boxed sub-particles of localised reconstruction (Ilca et al.
2015).

## The problem

A refinement aligns a particle by everything in it. When one part moves relative to the rest, or is present on only
some particles, the big rigid part decides the poses and the classes, and the small part comes out blurred. If the
images contained only that part, a classification or a local refinement could look at it alone. The rest cannot be
cut out of a projection image (it overlaps the region along every ray), but its appearance is known: the
consensus map, at each particle's pose. Subtracting its projection removes it, up to the errors of the map, the pose
and the CTF.

## The idea in simple terms

Imagine a photograph of a person standing in front of a known building. If a photograph of the empty building taken
from exactly the same spot, with the same lens and the same light, is available, subtracting it leaves the person
alone. Subtraction does this for every particle image: the "photograph of the building" is the projection of the map
outside the mask, made at the particle's orientation and shift and blurred by its CTF. How well it works depends on
how well the map, the pose and the CTF match the image; what does not match stays behind as a faint ghost.

The picture leaves out the scales: the map and the images are in different units and the particles differ in
contrast, so the projection is scaled to each image before it is subtracted (below).

## The model

A particle image at pose $A_i$, shift $t_i$ and CTF $c_i$ ([[The contrast transfer function|ctf]], [[Projections and the central slice|projection]]) is the projection of the map
inside the mask $M$ plus that of the map outside it, plus noise:

$$X_i(k) = c_i(k)\, e^{-2\pi i\, k \cdot t_i} \left( P_{A_i}[V M] + P_{A_i}[V (1 - M)] \right)(k) + N_i(k)$$

The subtracted image takes the second term away, with two scales that put the map into the data's units:

$$Y_i(k) = X_i(k) - a_i\, g(|k|)\, c_i(k)\, e^{-2\pi i\, k \cdot t_i}\, P_{A_i}[V (1 - M)](k)$$

With `mask_marks` remove the mask marks the density to remove, and the first term is subtracted instead: $V M$ in
place of $V (1 - M)$. Everything below holds for either. Such images still hold the rest of the particle, so a local
refinement of them ([[LocalRefine: a focused refinement of one region|localrefine]], `subtract`) subtracts the rest outside its focus mask - without the part already
removed, which the images no longer hold.

- $V$ is the particle's **own half map** (the half it was aligned against, as in CTF refinement and polishing: the
  gold standard stays intact), times the refinement's solvent mask, weighted by $\sqrt{2\,\mathrm{FSC}/(1 + \mathrm{FSC})}$
  and cut at the refinement's resolution. Beyond that resolution nothing is subtracted: the map has no reliable signal
  there, and subtracting its noise would add noise. The weight is the full map's figure of merit, not the half map's
  own; inside the band its per-shell factor is absorbed by $g(s)$ below (a per-shell least-squares scale of the
  projection to the data), so the subtracted projection is the half map scaled to the data shell by shell whatever
  the weight. The half map contains the particle's own image, so a share of that particle's noise is subtracted with
  it. The share falls as the number of particles grows and is largest at high resolution, where few images cover
  each Fourier voxel; it is small for data sets of thousands of particles.
- $g(s)$, one curve for all particles, is the per-shell least-squares scale of the whole map's projection
  $m_i = c_i e^{-2\pi i k \cdot t_i} P_{A_i} V$ to the particles (the map's B-factor and units are not the data's):

$$g(s) = \frac{\sum_i \sum_{|k| = s} \mathrm{Re}(\bar{X}_i\, m_i)}{\sum_i \sum_{|k| = s} |m_i|^2}$$

  smoothed over 3 shells, clamped at 0, constant below the fit band and 0 beyond the resolution.
- $a_i$ is the particle's own scale (ice thickness, local contrast), the noise-weighted least squares of $g\, m_i$ to
  $X_i$ over the band from `res_lo_a` to the resolution, with $w(k) = 1/\sigma^2(|k|)$ from the residual power:

$$\hat{a}_i = \frac{\sum_k w\, \mathrm{Re}(\bar{X}_i\, g\, m_i)}{d_i} \qquad d_i = \sum_k w\, |g\, m_i|^2$$

  A single particle's $\hat{a}_i$ is noisy (variance $1/d_i$), so it is shrunk toward the median $\bar{a}$ by its
  reliability (empirical Bayes; $\tau^2$ = the variance of the $\hat{a}_i$ less their mean noise variance):

$$a_i = \bar{a} + \frac{\tau^2}{\tau^2 + 1/d_i}\,(\hat{a}_i - \bar{a})$$

**The model's box.** An image is cut from a micrograph: the CTF spreads the signal of density near the box edge
beyond the edge, and a shift moves density across it; both are lost from the image. A model made in the particle's own
box (CTF and shift as products of spectra) wraps them round to the opposite edge instead, and subtracts density there
that the image does not hold. The delocalisation is $\lambda \Delta f / d$: at 300 kV, 2.5 µm defocus and 4 Å it is
120 Å, of the order of the box. So each model is made as the image was: the projection is placed in a box `pad` times
the particle box (real space), multiplied there by the CTF and the shift, and cut back to the particle box. The
per-shell and per-particle scales are then fitted to these models.

**Re-centring.** The centre $c$ of the region kept (the mask's weighted centre of mass; with `mask_marks` remove, that of
the refinement's solvent mask times $1 - M$; Å from the box centre) projects to
$p_i = (A_i c)_{xy} + t_i$ in the image. Multiplying the spectrum by $e^{2\pi i k \cdot p_i}$ moves that point to the
box centre, and the new box is cut around it. The pose keeps describing the consensus map about its own centre, with
shift $t_i - p_i$; jobs that refine or classify these images against a consensus-frame map (Refine3D, Class3D,
LocalRefine) move the map, half maps and mask by $-c$ first, so they work in the region's frame. A LocalRefine of
these images writes its poses back the same way (consensus frame, about the images' box centres), so a Class3D or
Refine3D at a LocalRefine's poses works in the same Subtract's frame. Jobs that reconstruct these images at such poses without
a reference of their own (Reconstruct, Sieve, ParticleCurve) do the same: the shifts become $t + (A c)_{xy}$, a mask
or comparison map given in the consensus frame is moved by $-c$, and the job records the region's frame; CtfRefine
moves its half maps and shifts alike. MultiBody (its body masks moved by $-c$), Modes3D and the jobs made from it,
ClassAverages from 3D poses and the fixed-pose ladder of BestMicrographs work in the region's frame in the same way.
MapScore, which has no poses, compares these images with the region of a consensus-frame map: the map moved by $-c$,
kept inside the mask the Subtract job kept, and cut to the images' box. The consensus refinement's own poses, matched to the re-centred images, are in
the consensus frame too and are moved the same way. Poses that are already in the region's frame (a Refine3D, Class3D
or Reconstruct of the re-centred images, or a LocalRefine started from one) are used as they are, and the original
images at any of these poses stay in the consensus frame. HeteroRefine has no region frame: it refuses re-centred
images at consensus-frame poses and runs at the poses of a Refine3D of those images.

**Symmetry expansion.** With `sym_expand` a point group with operators $S_k$, each particle is used once per operator
at pose $A_i S_k$ ([[Symmetry and the asymmetric unit|symmetry]], [[SymExpand: one pose per symmetry copy|symexpand]]). Copy $k$ keeps the region at its $k$-th symmetry position, centred on
$(A_i S_k c)_{xy} + t_i$: each copy is a different image. Copies keep the particle's uid and half set (copies split
across halves would inflate the FSC), with a column `copy`; (uid, copy) is the row's key.

**Revert.** A subtracted particle set, or a refinement, classification or selection of one, keeps each particle's
uid. `revert` makes a particle job of the same particles on their original images: the images the first subtraction
read (an extraction, a polishing, a CTF refinement), in their original box, read where they are (no image is written,
so they are the original images bit for bit). The poses come from the poses input (default: the particles job's). Each
row's aligned centre in the micrograph is the box centre of the images its poses were found on plus its shift; the
new shift is that centre minus the original box centre, which undoes the re-centring and the new box. Poses of a
refinement in a region's frame (a Refine3D or Class3D of re-centred images, its map moved by $-c$) are first moved
back: $t - (A c)_{xy}$. The map that goes with the reverted poses is that of the refinement the subtraction used.
Symmetry-expanded rows ($A S_k$ for copy $k$) give, with `copies` best, one row per particle: the best-fitting copy's
pose turned back by its operator, $A_k S_k^{\mathsf{T}}$, a pose of the whole particle; with `copies` all, every copy
is kept as a pose of the original image, as a SymExpand job's rows.

## A worked example

Take a particle whose region of interest, a domain 30 Å across, sits 50 Å from the box centre. With `recentre` on and
the domain's centre $c$ at 50 Å along $x$, a particle seen from the top ($A_i$ the identity, $t_i = 0$) has the domain
at $p_i = (50, 0)$ Å in its image; the new box is cut around that point. A particle seen from the side, turned by 90°
about $y$, has $(A_i c)_{xy} = (0, 0)$: the domain lies on the beam axis through the box centre and the new box stays
where it was. With `sym_expand` C4 on a tetrameric channel, each particle gives four images, one per subunit, each
centred on its own subunit's domain; a 400,000-particle set becomes 1.6 million images, all copies of a particle in
its half set.

## The algorithm

1. Match the particles to the poses job by uid. A SymExpand job as poses gives one row per copy, all copies of a
   particle sharing its image; rows are sorted by micrograph and stack slice.
2. Measure the region kept on the refinement's grid (the mask, or with `mask_marks` remove the solvent mask times one
   minus the mask): centre and radius; and the mask's soft edge (`mask_edge_a`: the volume between 0.02 and 0.98 over
   its surface). Warn when the region reaches past the original box for more than 1 % of the particles, or is larger
   than the new box.
3. Apply optics an earlier CtfRefine left to be applied on the fly (images corrected as read, defocus in the
   corrected frame, even aberrations in the CTF).
4. For each class and half set, build two volumes (the whole map and the map outside the mask, or inside it, both
   solvent-masked, FSC-weighted, cut at the resolution) on a small box whose Nyquist is just past the resolution;
   their projections are zero-padded to the particle box. Each model is then made in the `pad` box (projection in
   real space, CTF and shift there, cut back).
5. On whole micrographs until at least 2,000 rows: fit $g(s)$; then the noise power per shell from the residual;
   then the spread $\tau^2$ of the per-particle scales.
6. Every micrograph (read two ahead on threads): per row, the projections, the shrunk $a_i$, a fit score (the
   noise-weighted correlation of particle and model), $Y_i$, the re-centring ramp, the inverse FFT and the crop; the
   stack is written with the table (poses, half, `sub_scale`, `score`, defocus, `copy`, class).
7. The job's particle size becomes the region's diameter when re-centred (downstream jobs mask with it).

## In the code

The model in its compact form, as LocalRefine's in-memory subtraction runs it (the job does the same, plus the
models made in the `pad` box, re-centring and new stacks; the in-memory form makes its models in the working box): look
for $g$ from the `per_shell` sums, the noise `sig2`, the shrinkage with `tau2`, and the subtracted `delta = a Mo`.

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

The map before projection: resampled, weighted by the FSC and cut at the resolution.

<details><summary><code>celeris.subtract._fsc_weighted</code> · celeris/subtract.py:826 · 9 lines</summary>

```python
def _fsc_weighted(v: np.ndarray, apix: float, b: int, apix_b: float, fsc: np.ndarray, fsc_box_a: float,
                  res_a: float, dev) -> torch.Tensor:
    """A map resampled to b^3 at apix_b, weighted by sqrt(2 FSC / (1 + FSC)) and cut at res_a (real, on dev)."""
    from .jobs import map_to_box
    v = map_to_box(v, apix, b, apix_b).to(dev)
    kr = kgrid3(b, dev, half=False) / (b * apix_b)                                     # 1/A
    f_ = np.interp((kr * fsc_box_a).cpu().numpy(), np.arange(len(fsc)), np.clip(fsc, 0, 1), right=0.0)
    w = torch.as_tensor(np.sqrt(2 * f_ / (1 + f_)), device=dev, dtype=torch.float32) * (kr <= 1 / res_a)
    return torch.fft.ifftn(torch.fft.fftn(v) * w).real
```

</details>

[celeris/subtract.py lines 826-834 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/subtract.py#L826-L834)

Each image's model made in a larger box and cut to the particle box, as the image was cut from its micrograph:

<details><summary><code>celeris.subtract.model_in_box</code> · celeris/subtract.py:186 · 13 lines</summary>

```python
def model_in_box(P: torch.Tensor, f_p: torch.Tensor, b: int, bp: int) -> torch.Tensor:
    """Image models made in a larger box and cut, as an image is cut from its micrograph: projections P (n, b,
    b//2+1; half spectra of the particles' box, norm="forward"), f_p (n, bp, bp//2+1) the CTF x shift on the grid of
    the box bp >= b -> the models' half spectra in the particles' box. Each projection is placed in the bp box (real
    space, centre pixel b//2 on bp//2), modulated there and cut back to b, so neither the CTF's spread of density near
    the edge nor the shift wraps round the box (both are lost past the edge, as in the image). bp == b: P f_p."""
    if bp == b:
        return P * f_p
    o = bp // 2 - b // 2
    p = torch.fft.irfft2(P, s=(b, b), norm="forward")
    q = torch.nn.functional.pad(p, (o, bp - b - o, o, bp - b - o))
    q = torch.fft.irfft2(torch.fft.rfft2(q, norm="forward") * f_p, s=(bp, bp), norm="forward")
    return torch.fft.rfft2(q[:, o:o + b, o:o + b].contiguous(), norm="forward")
```

</details>

[celeris/subtract.py lines 186-198 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/subtract.py#L186-L198)

The carry-back of a revert: the poses moved out of a region frame and to the original box centres, symmetry copies
turned back, the original images' rows and catalog entries reused.

<details><summary><code>celeris.subtract.run_revert</code> · celeris/subtract.py:1121 · 122 lines</summary>

```python
def run_revert(project: Project, job, s: SubtractSettings | None = None, log=print) -> dict:
    """The original images of a subtracted particle set (no image written: the table and catalog rows of the original
    particle job's images, for these particles) with the poses carried back to the original boxes: each row's aligned
    centre (the box centre of the images its poses were found on + its shift, moved out of a region frame: t - (A c)_xy)
    minus the original box centre. Symmetry-expanded rows: the best copy turned back by its operator (copies "best": A_k
    S_k^T, one row per particle), or every copy as SymExpand's rows (copies "all")."""
    from . import abinitio as ab
    from .frames import frame_of
    from .jobs import _centres, map_job, match_rows, pose_particles, selected_copies
    job = project.job(job)
    s = s or settings_of(job, SubtractSettings)
    t0 = time.perf_counter()
    pj, qj = project.job(job.params["particles"]), project.job(job.params["poses"])
    src, sub0 = project.job(job.params["source"]), project.job(job.params["subtracted"])
    chain, _ = subtractions_behind(project, sub0)
    poses = project.table(qj, "particles").read()
    pu = np.asarray(poses["uid"], np.int64)
    pc = np.asarray(poses["copy"], np.int64) if "copy" in poses else None
    # the particles input's rows (a selection of uids or of symmetry copies): only those
    sel = np.ones(len(pu), bool)
    if pj.id != qj.id:
        kc = selected_copies(project, pj)
        if kc is not None and pc is not None:
            import pandas as pd
            sel = pd.MultiIndex.from_arrays([pu, pc]).isin(pd.MultiIndex.from_arrays(list(kc)))
        else:
            sel = np.isin(pu, np.asarray(project.table(pj, "particles").read(["uid"])["uid"], np.int64))
    if not sel.any():
        raise ValueError(f"none of the particles of {pj.name} have poses in {qj.name}")
    poses = {k: np.asarray(v)[sel] for k, v in poses.items()}
    pu, pc = pu[sel], None if pc is None else pc[sel]
    A = ab.euler_to_matrix(torch.as_tensor(np.asarray(poses["rot"], np.float64)),
                           torch.as_tensor(np.asarray(poses["tilt"], np.float64)),
                           torch.as_tensor(np.asarray(poses["psi"], np.float64))).double()
    t = np.stack([poses["shift_x_a"], poses["shift_y_a"]], 1).astype(np.float64)
    # out of a region frame (a Refine3D / Class3D on re-centred images: the map moved by -c) into the frame of the map
    # the latest subtraction used
    c_of = lambda f: np.asarray(f["centre_a"], np.float64) if f else np.zeros(3)      # noqa: E731
    mj_ = map_job(project, sub0)
    c = c_of(frame_of(project, qj)) - c_of(frame_of(project, mj_))
    if np.abs(c).max() > 0:
        t = t - (A @ torch.as_tensor(c))[:, :2].numpy()
        log(f"[revert] poses of {qj.name} moved out of its region frame (centre {c[0]:.1f}, {c[1]:.1f}, {c[2]:.1f} A)")
    on = pose_particles(project, qj)                     # the images the shifts are relative to
    on_copy = pc if (pc is not None and "copy" in project.table(on, "particles").columns) else None
    t = _centres(project, on, pu, on_copy) + t - _centres(project, src, pu)
    # symmetry copies
    group = expansion_group(project, chain, qj)
    expanded = pc is not None and bool((pc > 0).any())
    copy_out = None
    if expanded and s.copies == "best":
        ops = ab.symmetry_ops(group).double()
        fit = np.asarray(poses["fit"] if "fit" in poses else np.ones(len(pu)), np.float64)
        o = np.lexsort((pc, -fit, pu))                   # per uid: the best fit first, then the lowest copy
        first = o[np.r_[True, pu[o][1:] != pu[o][:-1]]]
        if (pc[first] >= len(ops)).any():
            raise ValueError(f"copy numbers past the {len(ops)} operators of {group}")
        A = A[torch.as_tensor(first)] @ ops[torch.as_tensor(pc[first])].transpose(1, 2)
        t, pu, poses = t[first], pu[first], {k: v[first] for k, v in poses.items()}
        log(f"[revert] {len(first):,} particles: the best-fitting of their {group} copies, turned back by its operator")
    elif expanded:
        copy_out = pc
    # the rows of the original images: their own columns, these poses
    T = project.table(src, "particles").read()
    row = match_rows(T["uid"], None, pu)
    if (row < 0).any():
        raise ValueError(f"{src.name} lacks {int((row < 0).sum())} of these particles")
    movie = np.asarray(T["movie"], np.int64)[row]
    rot, tilt, psi = ab.matrix_to_euler(A.float())
    cols = {k: np.asarray(v)[row] for k, v in T.items() if k != "movie" and k not in _POSE_COLUMNS
            and not k.startswith(("anchor_", "fulcrum_"))}
    cols.update({k: np.asarray(v) for k, v in poses.items() if k not in _IMAGE_COLUMNS and k != "copy"
                 and not k.startswith(("anchor_", "fulcrum_")) and np.asarray(v).dtype.kind in "biuf"})
    cols.update(rot=rot.numpy().astype(np.float32), tilt=tilt.numpy().astype(np.float32),
                psi=psi.numpy().astype(np.float32), shift_x_a=t[:, 0].astype(np.float32),
                shift_y_a=t[:, 1].astype(np.float32), half=np.asarray(poses["half"]).astype(np.uint8),
                fit=np.asarray(poses["fit"] if "fit" in poses else np.ones(len(pu)), np.float32))
    if copy_out is not None:
        cols["copy"] = copy_out.astype(np.int16)
    # the map the reverted poses go with (map_job) is that of the subtraction: its half maps are made of its own split,
    # so the reverted halves must be those (else a refinement starting each half from its own half map, or a
    # subtraction of each particle's own half map, would cross the gold standard: half_maps_start / subtract_job)
    mj_t = project.table(mj_, "particles").read(["uid", "half"]) if "half" in project.table(
        mj_, "particles").columns else None
    if mj_t is None:
        halves_match = False
    else:
        r_ = match_rows(mj_t["uid"], None, pu)
        halves_match = bool((r_ >= 0).all() and np.array_equal(np.asarray(mj_t["half"], np.int64)[r_],
                                                               np.asarray(poses["half"], np.int64)))
    if not halves_match:
        log(f"[revert] the half sets of {qj.name} are not those of {mj_.name}, whose maps go with these poses: a "
            f"refinement of them starts both halves from one map")
    project.table(job, "particles").write(cols, movie)
    with project._db() as c_:                           # the original stacks, as the original particle job reads them
        ch = c_.execute("SELECT movie_id, table_path, stack_path, box, apix FROM chunks WHERE job_id=?",
                        (src.id,)).fetchall()
        mv, cnt = np.unique(movie, return_counts=True)
        n_of = dict(zip(mv.tolist(), cnt.tolist()))
        now = time.time()
        c_.executemany("INSERT OR REPLACE INTO chunks VALUES (?,?,?,?,?,?,?,?)",
                       [(job.id, int(m), tp, sp, int(n_of[int(m)]), int(bx), float(ap), now)
                        for m, tp, sp, bx, ap in ch if int(m) in n_of])
    project.consolidate(job)
    n_part = int(len(np.unique(pu)))
    P = project.particles(job, columns=["uid"])
    box, apix = int(P["box"].iloc[0]), float(P["apix"].iloc[0])
    dt = np.linalg.norm(t - np.stack([poses["shift_x_a"], poses["shift_y_a"]], 1), axis=1)     # (the re-centring undone)
    summ = dict(reverted=True, particles=n_part, images=n_part, rows=int(len(pu)),
                copies=int(pc.max() + 1) if copy_out is not None else 1, sym_expand=group if copy_out is not None else "C1",
                copies_mode=s.copies if expanded else None, box=box, apix=round(apix, 4), box_a=round(box * apix, 1),
                subtracted=False, recentred=False, source=src.name, subtractions=[c_.name for c_ in chain],
                poses=qj.name, map=map_job(project, job).name,
                frame_centre_a=[round(float(x), 2) for x in c] if np.abs(c).max() > 0 else None,
                halves_match_map=halves_match,
                recentring_undone_a_median=round(float(np.median(dt)), 2), seconds=round(time.perf_counter() - t0, 1),
                warnings=[])
    project.update_params(job, box=box, box_a_used=round(box * apix, 2))
    project.set_status(job, "finished", summ)
    log(f"[revert] {job.name}: the original images of {n_part:,} particles ({src.name}, box {box}), "
        f"{len(pu):,} rows with the poses of {qj.name} carried to their boxes, {summ['seconds']} s")
    return summ
```

</details>

[celeris/subtract.py lines 1121-1242 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/subtract.py#L1121-L1242)

The region's centre and radius, from which the re-centring and the box warnings follow.

<details><summary><code>celeris.subtract.mask_geometry</code> · celeris/subtract.py:89 · 16 lines</summary>

```python
def mask_geometry(mask: np.ndarray, apix: float) -> tuple[np.ndarray, float]:
    """Centre of a mask (x, y, z in A from the box centre voxel n//2, the mask-weighted mean) and its radius (A,
    farthest voxel > 0.5 from that centre, the soft edge's half-width added)."""
    m = np.clip(np.asarray(mask, np.float64), 0, 1)
    n = m.shape[0]
    r = (np.arange(n) - n // 2) * apix
    w = m.sum()
    if w <= 0:
        raise ValueError("the mask is empty")
    c = np.array([(m.sum((0, 1)) * r).sum(), (m.sum((0, 2)) * r).sum(), (m.sum((1, 2)) * r).sum()]) / w
    z, y, x = np.nonzero(m > 0.5)
    if not len(z):
        z, y, x = np.nonzero(m > 0.5 * m.max())
    d = np.sqrt((r[x] - c[0]) ** 2 + (r[y] - c[1]) ** 2 + (r[z] - c[2]) ** 2)
    soft = 0.5 * apix * max(1, int(((m > 0.02) & (m < 0.98)).sum() ** (1 / 3) / 4))
    return c, float(d.max() + soft)
```

</details>

[celeris/subtract.py lines 89-104 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/subtract.py#L89-L104)

How a downstream job works in the region's frame: maps rolled by $-c$ before the crop, shifts $t + (A c)_{xy}$.

<details><summary><code>celeris.subtract.RecentredFrame</code> · celeris/subtract.py:462 · 124 lines</summary>

```python
class RecentredFrame:
    """The frame of a re-centring Subtract job's images: its region's centre c (mask centre, A from the consensus box
    centre, rounded to the voxel grid) is their box centre, while its poses (shift = t - (A c)_xy) still describe the
    consensus map about its own centre (as do a LocalRefine's poses of those images). A job that refines or classifies
    those images at those poses against a consensus-frame map (Refine3D, Class3D) works in the region's frame instead,
    as LocalRefine does: maps and masks
    moved by -c before they are cut to the (smaller) box (_roll_crop), shifts t + (A c)_xy. Its maps and poses are
    then those of the region about the box centre."""

    def __init__(self, centre_a, apix: float, b: int):
        self.apix, self.b = float(apix), int(b)
        c = np.asarray(centre_a, np.float64)
        self.c_vox = tuple(int(round(x)) for x in (c[2] / apix, c[1] / apix, c[0] / apix))          # z, y, x
        self.c_xyz = torch.tensor([self.c_vox[2], self.c_vox[1], self.c_vox[0]], dtype=torch.float32) * self.apix
        self.n_big = self.b + 2 * max(abs(x) for x in self.c_vox)

    def _big(self, n: int, apix: float) -> int:
        return max(self.n_big, fov_box(n, apix, self.apix))

    def map(self, vol, vol_apix: float, frame: dict | None = None) -> torch.Tensor:
        """A map (any box / pixel size) on the working grid, about the region's centre. frame: the map's own frame
        (frames.frame_of; None = the consensus frame). A map made in a region's frame holds that region's centre at its
        box centre, so it is cut about this region's centre less its own - for this very region not at all: it goes on
        the grid as it is (cut about this centre as a consensus map is, the start of a refinement from such a map sat
        the region's offset away from its mask, which is placed through the same frame)."""
        from .frames import centre
        from .jobs import map_to_box
        src_vox = centre(frame)[::-1] / self.apix                    # z, y, x
        if np.abs(src_vox).max() < 1e-3:                             # same zero-shift tolerance as frames.move
            src_vox[:] = 0
        src_int = tuple(int(round(s)) for s in src_vox)
        c_vox = tuple(c - s for c, s in zip(self.c_vox, src_int))
        big = max(self._big(max(vol.shape), vol_apix), self.b + 2 * max(abs(x) for x in c_vox))
        v = map_to_box(vol, vol_apix, big, self.apix)
        frac = src_vox - src_int
        if np.abs(frac).max() < 1e-6:
            return _roll_crop(v, c_vox, self.b)
        from scipy.ndimage import shift

        # Keep a voxel around the crop for interpolation. A 0.5-voxel source offset must move the density with its mask.
        win = _roll_crop(v, c_vox, self.b + 2)
        moved = shift(win.numpy(), frac, order=1, mode="constant", cval=0.0)
        return torch.from_numpy(moved[1:-1, 1:-1, 1:-1]).contiguous()

    def mask(self, project: Project, spec, like=None) -> torch.Tensor:
        """A MaskCreate job / .mrc mask on the working grid, about the region's centre. like: the map the mask file is
        placed against (jobs.load_mask), when it is not the consensus job's map - a refinement's reference_map file or
        reference job, whose map is the start (rf.map); a mask placed against a region-frame map is in that region's
        frame and is moved to the consensus frame before the cut. Refused when the region's box keeps less than
        MASK_MIN_SHARE of the whole mask's weight (jobs.mask_weight: not of what an intermediate box holds - a mask
        clipped to nothing there passed) or nothing at all (an empty or all but empty mask)."""
        from .jobs import load_mask
        from .jobs_refine3d import mask_stats
        like = like if like is not None else getattr(self, "consensus_job", None)
        # (the intermediate box holds the region's box about its centre, with room for the mask's move from its own
        # frame to the consensus frame - cut before that move, a lobe landing in the region was lost; what lies beyond
        # it is judged below, not by load_mask's own check against that box)
        n = self.n_big + 2 * self._move_vox(project, spec, like)

        faces = []                                 # (the largest face value of each load, before its frame move)

        def load(n_):
            faces.clear()
            m = torch.as_tensor(load_mask(project, spec, n_, self.apix, frame=None, like=like, edge_check=False,
                                          placed=lambda a: faces.append(_face_max(a))))
            return m, max(faces + [_face_max(m)])  # (after the move too: a part moved off the grid leaves its rest there)
        big, face = load(n)
        out = _roll_crop(big, self.c_vox, self.b)  # (a mask made on a region-frame map: to the consensus frame first)
        kept = float(out.sum(dtype=torch.float64))  # (the cut is whole on this grid: it holds the box and the move)
        if kept <= 0:
            share = 0.0
        else:
            weight, peak = mask_stats(project, spec, self.apix)
            if kept >= MASK_MIN_SHARE * weight:
                return out                         # (the whole mask's share: nothing more to weigh)
            share = crop_share(big, self.c_vox, self.b, peak)   # (per piece the box reaches)
        del big
        from .engine import _host_available        # (a piece may reach past the grid: weighed on a wider one. The
        wide = n + self.b                          # levels are the file's and the cut's, the same on any grid, so a
        if share >= MASK_MIN_SHARE and face >= _floor(peak) and \
                RELOAD_B * wide ** 3 <= 0.5 * _host_available():   # share can only fall there: a refusal needs no
            try:                                   # wider grid. One that would not fit: weighed by its part here)
                big, _ = load(wide)
            except ValueError:
                pass
            else:
                share = crop_share(big, self.c_vox, self.b, peak)
                del big
        if kept <= 0 or share < MASK_MIN_SHARE:
            c = self.c_xyz.tolist()
            raise ValueError(f"mask {spec}: the region's {self.b}^3 box about ({c[0]:.1f}, {c[1]:.1f}, {c[2]:.1f}) A "
                             f"from the consensus centre "
                             + (f"keeps less than {100 * MASK_MIN_SHARE:g} % of the mask and at most "
                                f"{100 * share:.2g} % of any piece of it" if share > 0 else "holds none of it")
                             + " - make the mask on the region, or on the map in its frame")
        return out

    def _move_vox(self, project: Project, spec, like) -> int:
        """Voxels a mask may be moved by into the consensus frame (frames.move after load_mask's cut to its grid): the
        largest distance of the frame of the mask or of the map it is placed against from the consensus centre."""
        from .frames import centre, frame_of
        from .jobs_refine3d import like_path
        d = 0.0
        for r in (spec, like, like_path(project, like)):  # (the map file too: a SymExpand's map is its refinement's)
            if r is None:
                continue
            try:
                f = frame_of(project, getattr(r, "id", r))
            except (KeyError, ValueError, TypeError, OSError):
                continue
            d = max(d, float(np.abs(centre(f)).max()))
        return int(math.ceil(d / self.apix - 1e-6)) + 1 if d > 0 else 0   # (+1: a fractional move interpolates)

    def record(self, project: Project) -> dict:
        """The frame's summary record (frames.region): its centre, where it lies in the consensus map file."""
        from .frames import region
        return region(project, self, getattr(self, "consensus_job", None))

    def shifts(self, A: torch.Tensor, t: torch.Tensor) -> torch.Tensor:
        return t + (A.float() @ self.c_xyz.to(A.device))[..., :2].to(t.device)

    def describe(self) -> str:
        c = self.c_xyz.tolist()
        return f"({c[0]:.1f}, {c[1]:.1f}, {c[2]:.1f}) A"
```

</details>

[celeris/subtract.py lines 462-585 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/subtract.py#L462-L585)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `mask_marks` | keep | What the mask marks: keep (the region to keep; the map outside it is subtracted) or remove (the density to remove; the map inside it is subtracted and the rest of the particle kept). |
| `sym_expand` | C1 | A point group (your choice, never applied unless the user states it): one image per operator, the region at its symmetry positions. C1: none. Not with a SymExpand job as poses (already expanded). |
| `subtract` | on | Off: no subtraction, only expansion, re-centring and re-boxing. |
| `recentre` | on | Centre each new box on the mask's centre at the particle's pose (needed for a smaller box). |
| `box` | 0 | The new box (px, even, at most the particles'); 0 keeps it. Large enough for the region plus its CTF delocalisation. |
| `res_a` | 0 | The map is low-passed to this resolution (Å) before projection; 0: the refinement's resolution. |
| `scale` | particle | particle: per-shell and per-particle scales; shell: the per-shell curve only. |
| `res_lo_a` | 40 | Low end of the band the scales are fitted in (Å). |
| `pad` | 2 | The box each image's model is made in, as a multiple of the particle box (then cut to it); 1: the particle box, where the CTF's spread and the shift wrap round the edge. |
| `revert` | off | Give back the original images of the particles input (a subtracted set or a refinement, classification or selection of one) with the poses input's poses carried back to the original boxes. No image is written; the mask and the other settings are not used. |
| `copies` | best | Revert of symmetry-expanded rows: best (one pose per particle, the best copy turned back by its operator) or all (every copy as a pose of the original image). |
| `dtype` | float16 | Precision of new MRC stacks: float16 (half the disk of float32) or float32. |
| `particle_format` | project | *Particle stacks on disk* of the new stacks: as the project, MRC, compact int8, or compact int8 + zstd. |
| `batch` | 256 | Particles per GPU batch (fewer when memory is short). |
| `gpus` | auto | The GPU: auto (the one with most free memory) or a number. |
| `scratch` | auto | Copy the particle stacks to the scratch disk: auto (when they are on another file system), on, off. |

The mask input is a MaskCreate job made on the refinement's map ([[MaskCreate: soft masks from a map|maskcreate]]). What it marks is set by
`mask_marks`: the region to keep (the default) or the density to remove. Give it a soft edge and room around the
region: with keep, what the mask cuts off the region is subtracted with the rest; with remove, what it takes of the
protein next to a micelle is subtracted with the micelle.

## Measured

On a simulated two-domain particle (480 images, 64-pixel box at 1.5 Å, each cut from a field four times the box,
1.2 - 2.7 µm defocus, the map at 3.6 Å; tests/test_subtract.py), `mask_marks` remove left 0.13 % of the removed
domain's energy in the band to 3.6 Å (0.02 % of the noise's), and the kept domain's correlation with its noiseless
image was 1.000. With `pad` 1 1.6 % was left. A revert gave back the original images bit for bit and the poses to
2e-7 (matrices) and 0.0001 Å (shifts), also from a refinement in a region's frame; a reconstruction at the reverted
poses differed from the one at the original poses by 2e-5 of its peak.

On a membrane protein complex in a detergent micelle (a public EMPIAR set, 90,992 particles, 240-pixel box at
1.032 Å; one RTX 5090), removing the micelle (`mask_marks` remove; the mask from the consensus map's density near the
receptor, at least 2 Å from every atom of the deposited model) took 20 - 26 s (4,000 - 5,000 images per second, stacks in
the compact int8 format, encoded and written on threads beside the GPU work; 21 - 47 s for float16 MRC stacks, bound
by writing 9.9 GB) and left the background statistics of the images unchanged (sd 0.9996 against
0.9995). In 2D classes (50 classes) the micelle was gone and the protein's domains stood out; the classes' own
resolution estimates did not improve (median 8.0 Å against 7.7 Å). A 3D refinement from the consensus poses
(preset **Membrane or flexible**) of the subtracted particles reached 3.54 Å against 3.64 Å by half-map FSC, but its
map-model FSC against the deposited model was the same in the model's mask (mean 4.5 - 3.6 Å: 0.661 against 0.662)
and lower in the receptor (0.353 against 0.388): on this set the subtraction did not improve the map. Reverting the
subtracted particles and reconstructing them at the reverted poses gave the consensus reconstruction again (to
1e-5 of its peak, 5e-5 after a re-centred, re-boxed subtraction), and a refinement of the original particles from
the subtracted refinement's reverted poses reached 3.64 Å, map-model 0.666 (the originals' own refinement: 3.64 Å,
0.662). RELION 5.1's relion_particle_subtract (Scheres 2016) on the same particles, map and mask took 27 - 37 s on 8 CPU
processes of the same workstation in the same sessions (24 s in an earlier one). Record: records/data/subtract.json.

## Reading the results

- `scale_median` near the data's level and a narrow `scale_p05_p95`: the map fits the particles. A median at or
  below 0 is a warning: the poses do not belong to these particles.
- `scale_spread_sd` against `scale_estimate_noise_sd`: the real spread of the particles' scales and the noise of one
  estimate. When the noise dominates, the shrinkage puts most particles at the median.
- `shell_scale` (the $g$ curve) in `subtract.png`, with example particles before, the subtracted model, and after.
  After subtraction the region should stand out and the rest should look like noise; a ghost of the rest means poor
  poses or a map that does not match (another class, another conformation). A LocalRefine that subtracts in memory
  reports $g$ at 40 Å, at the middle of the band and at its last shell (`shell_scale_a`).
- `fit_cc_median`: the median correlation of particle and model in the band; per particle it is the table's `score`.
- `mask_marks`, `mask_edge_a` (the mask's soft edge, Å) and `model_box` (the box the models were made in).
- A revert's summary: `reverted`, the particles and rows, `source` (the original images), `subtractions` (the Subtract
  jobs undone), `poses`, `map` (the map that goes with the reverted poses), `frame_centre_a` (a region frame moved
  out of, or none) and `recentring_undone_a_median` (the median change of the shifts).
- `region_outside_box_share`: the share of images whose region reaches past the original box (wrapped round).
  Re-extract with a bigger box if it is more than a few percent.

## Pitfalls

- **A map that does not match.** Subtraction is only as good as the map: where the rest is flexible too, its blurred
  projection is subtracted and the residual stays in the images. Classify or refine the subtracted particles with a
  mask around the region, and look at the region's map, not the whole box.
- **A mask that is too tight.** What the mask cuts off the region is subtracted with the rest. Give the keep mask a
  soft edge and a margin of several Å around the region.
- **A box that is too small.** The CTF spreads a particle's signal beyond its edge (delocalisation, [[The contrast transfer function|ctf]]); a new
  box only just larger than the region loses that signal. The job warns when the region is larger than the new box.
- **The mask's meaning.** A mask of a micelle given with `mask_marks` keep keeps the micelle and subtracts the
  protein. Check the example images in `subtract.png`: the subtracted model should be the part you meant to remove.
- **Poses of other particles.** A scale median at or below 0 means the poses do not belong to these particles (for
  example, a refinement of another extraction).

## References

1. Bai XC, Rajendra E, Yang G, Shi Y, Scheres SH (2015) Sampling the conformational space of the catalytic subunit of human γ-secretase. *eLife* 4:e11182. [doi:10.7554/eLife.11182](https://doi.org/10.7554/eLife.11182)
2. Scheres SHW (2016) Processing of Structurally Heterogeneous Cryo-EM Data in RELION. *Methods in Enzymology* 579:125-157. [doi:10.1016/bs.mie.2016.04.012](https://doi.org/10.1016/bs.mie.2016.04.012)
3. Ilca SL, Kotecha A, Sun X, Poranen MM, Stuart DI, Huiskonen JT (2015) Localized reconstruction of subunits from electron cryomicroscopy images of macromolecular complexes. *Nature Communications* 6:8843. [doi:10.1038/ncomms9843](https://doi.org/10.1038/ncomms9843)
