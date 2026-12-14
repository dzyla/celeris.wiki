# Subtomogram averaging in 3D

## In plain words

A three-dimensional picture of a cell shows many copies of the same protein, each one noisy and incomplete. This step
lines up small cubes cut out around the copies and averages them, which gives one clearer map.

The difficulty is that each cube lacks the same part of the information, because the sample cannot be tilted all the
way round in the microscope. If one ignores that, the cubes are lined up by what is missing instead of by the protein.
The program therefore compares only what was really measured. Since the copies lie in the cell in different ways, they
fill each other's gaps.

## The problem

*Subtomogram averaging (3D)* (SubtomoRefine) aligns the 3D subtomograms of a [[Crop subtomograms: 3D cubes with their missing wedges|tomocropsubvolumes]] job to a reference
and averages them, in rounds of iterations, following the method of Dynamo (Castaño-Díez et al. 2012; Castaño-Díez
2017). Each orientation and shift is scored by a locally normalised correlation (Roseman 2003) restricted to the
Fourier components that both the particle and the turned reference have measured; each half set is aligned only to its
own half's average, and the low-pass of the next iteration follows the half-map FSC. It works on cubes cut from
tomograms, not on the tilt images: the refined poses can go on to [[Extract tilt stacks: particles as stacks of 2D images|tomoextract]] and [[Subtomogram reconstruction and refinement on tilt stacks|tomorefine]] for refinement on
the tilt images. The job is marked experimental in the dashboard.

A subtomogram holds the particle and a missing wedge: the Fourier components beyond the tilt range were never recorded
([[Reconstruct tomograms: weighted back-projection|tomoreconstruct]]). A correlation over the whole box compares the particle's empty wedge with the reference's full
spectrum, so particles whose wedges point the same way agree with one another more than with the truth, and the average
grows a wedge of its own. The search has to cover orientations at a step fine enough for the resolution, the shifts
have to stay inside the box, and the measured resolution must not come from the half maps having been aligned to each
other's noise. The quantities estimated are each particle's rotation and shift, and the two half-set averages.

## The idea in simple terms

Comparing a particle with the reference is like comparing two photographs of which one has a strip cut out: only the
parts both photographs show can be compared, or the missing strip counts as a disagreement. So the reference is first
given the same gap as the particle, turned the way the particle lies, and only then compared. When the particles are
averaged, each Fourier component is divided by the number of particles that actually measured it, so that the gaps of
differently oriented particles fill each other in (Figure 1). The picture leaves out the CTF, which the optional 3D CTF
model below adds.

## The model

**Pose.** A particle's pose is a rotation $M$ and a shift $t$ (voxels, $x, y, z$) about the cube's centre voxel
$c = \lfloor b/2 \rfloor$ of a box of $b$ voxels: the particle is $p(x) = r(M^T(x - c - t))$ for the reference $r$. Its
centre in the tomogram is the crop's centre plus $t$.

**Score.** For a candidate rotation $R$, with $\hat r_R$ the spectrum of the turned reference, $\hat p$ the particle's
spectrum, $W_p$ the particle's measured components (its wedge, in its own frame), $B$ the band-pass and $m$ the
alignment mask, both are restricted to what the particle measured,

$$\tilde p = \mathcal{F}^{-1}[B\, W_p\, \hat p] \qquad \tilde r = \mathcal{F}^{-1}[B\, W_p\, \hat r_R]$$

and the score of shift $t$ is the correlation of $\tilde p$ with $\tilde r$ moved by $t$, normalised by the local
standard deviation of $\tilde p$ under the moved mask and by that of $\tilde r$ in the mask (the fast local correlation
of Roseman 2003, all shifts at once by Fourier transforms).

**Search.** A round searches a cone of half-angle `cone_range` / 2 about the particle's current axis at `cone_sampling`,
and in-plane turns over `inplane_range` at `inplane_sampling`; a range of 360 is a global search. Each of the round's
`refine` levels searches about the best rotation over `refine_factor` times the previous sampling, at half that
sampling. Shifts are limited by `shift_modus`: 0 none, 1 a sphere of `shift_limit_px` about the box centre, 2 about the
previous position; in every mode they stay where the moved mask still fits in the box. A `shift_limit_px` of auto is
the particle's volume-equivalent radius,

$$r_p = \left(\frac{3 V}{4 \pi}\right)^{1/3} \qquad \ell = \min\left(\max(r_p, 4),\ \max\left(4, \frac{b}{4}\right)\right)$$

with $V$ the number of voxels above 0.5 of the job's mask, or else of the starting map's solvent mask. A pick is
uncertain by about $r_p$, and the global round decides the orientation in its first iterations.

**Average.** Each half set's average is the wedge-weighted mean of the particles $q_i$ turned back into the reference
frame, $q_i(y) = p_i(M_i y + c + t_i)$:

$$\hat a(k) = \frac{\sum_i W_i(M_i k)\, \hat q_i(k)}{\sum_i W_i(M_i k) + \epsilon}$$

with $\epsilon$ 0.02 times the mean of the denominator inside Nyquist: where fewer particles measured a frequency than
on average, their sum is shrunk a little instead of being divided by a small count. With a symmetry, each particle
enters once per operator.

**CTF** (`ctf_model`, off by default). With off, the wedge is the only filter. Tomograms reconstructed from tilt images
that were not CTF-corrected carry each tilt's CTF on its central slice; with raw the job models this as the 3D CTF of
subtomogram averaging (Bharat et al. 2015). For particle $i$ at centre $X_i$ and tilt $t$ with orientation $A_t$:

$$C_i(q) = \frac{\sum_t L_t(q)\, c_{t,i}(A_t q)}{\max(1, \sum_t L_t(q))} \qquad L_t(q) = \max(0, 1 - |(A_t q)_z|)$$

with $q$ in Fourier voxels and $L_t$ a linear kernel one voxel thick about tilt $t$'s central slice. $c_{t,i}$ is tilt
$t$'s 2D CTF ([[The contrast transfer function|ctf]]) at the particle's depth, $\Delta f_{t,i} = \Delta f_t + h\,(A_t X_i)_z$ with the hand $h$, times
the tilt's dose weight and amplitude scale. With flipped (tomograms of phase-flipped tilts) $c$ is $|c|$. The tilt
series' per-tilt B-factors and a phase shift (phase plate) are not part of the model. The reference in the score is then
filtered by $C_p$ instead of $W_p$, and the average takes the Wiener form

$$\hat a(k) = \frac{\sum_i C_i(M_i k)\, \hat q_i(k)}{\sum_i C_i(M_i k)^2 + \epsilon}$$

The defocus comes, per tomogram, from the picks' tilt series when it has CTF fits, else from `ctf_file` (per tilt), else
from `defocus_um` (one value per tomogram, with tilts every `tilt_step_deg` over the wedge and `dose_per_tilt_e`
accumulated from 0° outwards, an approximation of a dose-symmetric scheme; `ctf_file`'s optional fourth column states
each tilt's pre-exposure exactly). Both half sets use the same $C_i$, so an error in the defocus or the tilt sign is common
to both halves and the half-map FSC past the first zero does not test it; the job warns whenever `ctf_model` is not off.

**Low-pass.** A round's low-pass of 0 is automatic: iteration $j$ aligns at $\max(d_{j-1} - \delta, 2a)$, with
$d_{j-1}$ the resolution where the previous iteration's corrected masked half-map FSC fell below `fsc_threshold`,
$\delta$ = `pushback_a` and $a$ the voxel size.

**Gold standard.** Half sets are fixed per particle for the whole run: the picks' own, else the two $x$ halves of each
tomogram (neighbouring cubes overlap; a random split would put the same voxels into both). Half $h$ is aligned only to
its own average, so the FSC between the halves tests the alignment done in this job ([[Resolution: the Fourier shell correlation|fsc]]). When both halves start
from poses that were aligned against one reference before the split (an import, a template match), their starting
averages share that reference's band, and a crossing in or near that band is not a test. The job records this as the
**half-set record** (below).

**Multireference alignment** (`nref` above 1). Each half set keeps $K$ references; with `swap` every particle moves each
iteration to the reference it scores best against. Class maps of one half set are registered onto their
particle-weighted mean by a small rigid-body fit (rotation within 6°, shift within 2 voxels), with the particles' poses
moved alike, so that classes do not split along the particle's least-constrained rotation. The classes of half 2 are
numbered to match half 1 by the assignment (Hungarian algorithm) that maximises the summed correlation of the class
differences from the mean; that correlation after matching is each class's reproducibility $r_k$. A difference present
in the particles gives $r_k$ well above 0.3; a split of one population by noise gives $r_k$ near 0.

## A worked example

Figure 1 simulates the average with 300 subtomograms of a small protein, each measured over -60° to +60° about its own
tomogram's $y$ axis, at random orientations. In its own frame each particle lacks a third of Fourier space; in the
reference frame the 300 wedges point in 300 directions, and every frequency beyond the lowest was measured by 173 to 231
of them. Divided by that count, the average shows the model without the elongation each particle alone shows.

The default rounds for a 64-voxel box at 8.68 Å per voxel (ribosomes of EMPIAR-10045 at bin 4): the global round tries
24 in-plane turns (every 15°) about each of 188 cone axes (rings every 15° of tilt, axes at most 15° apart along each
ring), 4,512 rotations, then two finer levels about the best: ranges of 30° at 7.5° steps and 15° at 3.75° steps. The
ribosome mask gave $r_p$ = 14.6 voxels, so the automatic shift limit is min(max(14.6, 4), 16) = 14.6 voxels, 127 Å,
about the uncertainty of a pick.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/tomo-sta-wedge.png"><img src="figures/tomo-sta-wedge.light.png" alt="Figure 1" width="100%"></picture>

*Figure 1.* Top: the measured Fourier components (white) in the $k_y$ = 0 section of two of 300 simulated subtomograms, each tilted from −60° to +60° about its own tomogram's y axis and turned into the reference frame, and the number of the 300 that measured each component. Bottom: x-z slabs (7.5 Å thick) of the model (bovine pancreatic trypsin inhibitor at 1.5 Å voxels), of particle A with noise and its missing wedge, and of the wedge-weighted average of all 300 with $\epsilon$ = 2 % of the mean count, the rule of the job's average. Computed with `celeris.subvolumes.wedge_mask`.


## The algorithm

1. Load the subtomograms, their wedges and starting poses; fix the half sets.
2. Start: each half set's own average at the input poses (its FSC gives the first low-pass), or the given reference
   low-passed to its resolution (40 Å when unknown) for both.
3. For each round, for each iteration:
   1. align every particle of half $h$ against its average, in chunks sized from the device's free memory;
   2. cut again from the tomogram every particle whose shift passed half the wrap bound, so that with `shift_modus` 2
      the limit applies per iteration about the previous position;
   3. with a separation (`separation_px`, or automatic at 0.3 × $2 r_p$ in an auto-limit round with no
      `separation_px` written, when the mask does not reach the box faces): of particles of one half set closer than that, only the best-scoring is averaged;
   4. average each half set (each class), measure the FSC, its resolution and the mean FSC from a quarter to a half of
      Nyquist; write the iteration's Dynamo table and the live map;
   5. with `nref` above 1: assign, average, register and match the classes as above.
4. Final map, half maps, solvent mask, the FSC set and figures; the poses table, the picks and the half-set record.

**Final mask and resolution.** The solvent mask's cosine edge is max(6 Å, $3a$, $d$) wide, made from the average
low-passed no finer than $d$, the last iteration's resolution: a mask edge of one voxel has a spectrum reaching every
shell and, made from the sum of both halves, correlates them by itself. If the corrected FSC in that mask exceeds the
loose-mask FSC by more than 0.3 over at least 3 consecutive shells before its crossing, the resolution is read from the
loose mask. The map is $(a_1 + a_2) / 2$ weighted per shell by $\sqrt{2F/(1+F)}$ and set to 0 past the crossing.

## In the code

The alignment of one chunk of particles against the turned, wedge-filtered references:

<details><summary><code>celeris.sta3d.align</code> · celeris/sta3d.py:789 · 86 lines</summary>

```python
def align(sub: torch.Tensor, wedges: list, ref: torch.Tensor, mask: torch.Tensor, M0, t0, r: Round, dev,
          apix: float | None = None, log=None, stats: dict | None = None,
          ctf: "CTF3D | None" = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Align subtomograms sub (n, b, b, b; z y x, any device / float type) with wedges (n Wedge) against ref
    (b, b, b, reference frame) under the alignment mask (b, b, b, reference frame; turned with each candidate), from
    poses M0 (n, 3, 3; reference -> particle) and centre offsets t0 (n, 3; px, x y z: the particle's centre minus the
    box centre b // 2, as SubvolSet.shift0() / apix), by one round r: levels 0 .. r.refine of search_grid, each centred
    on the last level's best rotation; shifts per r.shift_modus / shift_limit_px (modus 2 measures from t0 at every
    level). apix (Å / px) is needed only for r.lowpass_a / highpass_a (0 = none here; the job resolves "automatic").
    Returns (M (n, 3, 3) float64, t (n, 3) float64 px x y z - same meaning as t0 -, cc (n,) float32: the local
    normalised correlation at the best pose). Shifts never leave the wrap bounds (`wrap_bounds`: the moved mask stays
    in the box); stats (a dict, if given) gets wrap_lo_px / wrap_hi_px (x y z), at_bound (the number of particles whose
    best integer shift lies on a bound - their true shift may lie beyond it) and at_bound_mask (n,) bool; both are also
    logged. ctf (a CTF3D of these n particles): the template filtered by each particle's 3D CTF instead of its wedge,
    the particle by the CTF's support (module docstring "CTF"); None: the wedges. Module docstring: score, frames,
    memory."""
    from .progress import Steps
    r.check()
    n = int(sub.shape[0])
    b = int(sub.shape[-1])
    if tuple(sub.shape[1:]) != (b, b, b) or tuple(ref.shape) != (b, b, b) or tuple(mask.shape) != (b, b, b):
        raise ValueError(f"align: subvolumes {tuple(sub.shape)}, reference {tuple(ref.shape)} and mask "
                         f"{tuple(mask.shape)} must be cubes of one box")
    if len(wedges) != n:
        raise ValueError(f"align: {len(wedges)} wedges for {n} subvolumes")
    M0 = torch.as_tensor(np.asarray(M0, np.float64).reshape(n, 3, 3))
    t0 = torch.as_tensor(np.asarray(t0, np.float64).reshape(n, 3))
    if n == 0:
        return M0.numpy(), t0.numpy(), np.zeros(0, np.float32)
    if ctf is not None and len(ctf) != n:
        raise ValueError(f"align: a CTF of {len(ctf)} particles for {n} subvolumes")
    if ctf is None:
        keys, uniq = _wedge_groups(wedges)
        Wp = torch.stack([wedge_mask(w, b, None, dev) for w in uniq])    # particle (tomogram) frame
    bp = band(b, apix, r.lowpass_a, r.highpass_a, dev)
    dims = (-3, -2, -1)
    ref_bp = torch.fft.irfftn(torch.fft.rfftn(ref.to(dev).float(), dim=dims) * bp, s=(b, b, b), dim=dims)
    mask = mask.to(dev).float()
    if float(mask.sum()) <= 0:
        raise ValueError("align: the alignment mask is empty")
    iso = isotropic(mask)
    lo, hi = wrap_bounds(mask, iso)
    modus, lim = int(r.shift_modus), float(r.shift_limit_px)
    grids = [torch.as_tensor(search_grid(r, lv)) for lv in range(int(r.refine) + 1)]
    total = n * sum(len(g) for g in grids)
    steps = Steps(total, "subtomogram alignment", log=log, what="", steps_per=1)
    b3 = b ** 3
    budget = _budget(dev)
    per_part = (PART_BYTES + (CTF_PART_BYTES if ctf is not None else 0)) * b3
    P = int(max(1, min(n, 0.4 * budget // per_part)))
    left = max(budget - P * per_part, cand_bytes(b, b, iso))
    step = int(max(1, min(64, left // (PREP_BYTES * b3))))                  # particles prepared at a time
    out_M, out_t = M0.clone(), t0.clone()
    out_s = torch.zeros(n, dtype=torch.float64)
    out_i = torch.zeros((n, 3), dtype=torch.float64)
    keys_t = torch.as_tensor(keys, device=dev) if ctf is None else None
    done = [0]
    with torch.no_grad():
        for i0 in range(0, n, P):
            i1 = min(n, i0 + P)
            if ctf is None:
                Fc, aux = _prepare(sub[i0:i1], Wp[keys_t[i0:i1]], bp, mask, iso, dev, step)
                Wb, kb = Wp, keys_t[i0:i1]
            else:                                                # each particle's own 3D CTF (tomogram frame)
                Wb, Sb = ctf.tomo(np.arange(i0, i1), b, dev)
                Fc, aux = _prepare(sub[i0:i1], Sb, bp, mask, iso, dev, step)
                del Sb
                kb = torch.arange(i1 - i0, device=dev)
            ctr = None if modus == 0 else (torch.zeros((i1 - i0, 3), dtype=torch.float64) if modus == 1
                                           else t0[i0:i1].clone())
            Mc = M0[i0:i1].clone()
            for R in grids:
                s, Mc, t, ti = _search_level(Fc, aux, iso, ref_bp, mask, Wb, kb, Mc, R, ctr,
                                             lim if modus else None, lo, hi, b, dev, left, done, steps)
            out_M[i0:i1], out_t[i0:i1], out_s[i0:i1], out_i[i0:i1] = Mc, t, s, ti
            del Fc, aux, Wb
    steps(total)
    oi = out_i.numpy()
    c = b // 2                                                  # a bound short of the box's own shifts restricts
    at = (((oi <= lo[None]) & (lo[None] > -c)) | ((oi >= hi[None]) & (hi[None] < b - 1 - c))).any(1)
    if stats is not None:
        stats.update(wrap_lo_px=lo.tolist(), wrap_hi_px=hi.tolist(), at_bound=int(at.sum()), at_bound_mask=at)
    if log is not None:
        log(f"subtomogram alignment: shifts within x {lo[0]} .. {hi[0]}, y {lo[1]} .. {hi[1]}, z {lo[2]} .. {hi[2]} px "
            f"(the mask, moved with the template, stays in the box); {int(at.sum())} of {n} particles at that bound")
    return out_M.numpy(), out_t.numpy(), out_s.float().numpy()
```

</details>

[celeris/sta3d.py lines 789-874 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/sta3d.py#L789-L874)

The wedge-weighted average:

<details><summary><code>celeris.sta3d.average</code> · celeris/sta3d.py:992 · 81 lines</summary>

```python
def average(sub: torch.Tensor, wedges: list, M, t, halves: np.ndarray, sym: str, dev,
            log=None, oversample: int = 1, ctf: "CTF3D | None" = None) -> tuple[torch.Tensor, torch.Tensor]:
    """Wedge-weighted averages (h1, h2) (b, b, b float32 on dev, reference frame) of the subvolumes in half set 1 and
    2 (`halves` values 1 / 2; any other value: left out): sum_i F[ref_est_i] W_i(M_i k) / (sum_i W_i(M_i k) + eps), each
    particle shifted by -t_i (px x y z, as align's t) and turned back by M_i in one trilinear interpolation, once per
    operator of the user's `sym` (C1: none), in chunks of (particle, operator) pairs within the memory budget
    (`average_chunk`: an I average at box 200 never holds a particle's 60 copies at once). eps = EPS_FRAC x the mean
    weight inside Nyquist. A half without particles is zeros. oversample: the rotate-back read on a grid this many
    times finer (_rotate_each; o^3 times the memory per copy). sub: a tensor, or any object with .shape and indexing
    by an index tensor that returns one (sta3d_job's particle store). ctf (a CTF3D of the n particles): the Wiener
    average sum_i F[ref_est_i] C_i(M_i k) / (sum_i C_i(M_i k)^2 + eps) instead (module docstring "CTF")."""
    from .abinitio import symmetry_ops
    from .progress import Steps
    n = int(sub.shape[0])
    b = int(sub.shape[-1])
    if len(wedges) != n:
        raise ValueError(f"average: {len(wedges)} wedges for {n} subvolumes")
    M = torch.as_tensor(np.asarray(M, np.float64).reshape(n, 3, 3))
    t = torch.as_tensor(np.asarray(t, np.float64).reshape(n, 3))
    halves = np.asarray(halves).reshape(-1)
    if len(halves) != n:
        raise ValueError(f"average: {len(halves)} half-set labels for {n} subvolumes")
    if ctf is not None and len(ctf) != n:
        raise ValueError(f"average: a CTF of {len(ctf)} particles for {n} subvolumes")
    ops = symmetry_ops(sym or "C1").double()
    S = len(ops)
    keys, uniq = _wedge_groups(wedges)
    dims = (-3, -2, -1)
    h = b // 2 + 1
    cw = gpu.wide_complex(dev)
    num = [torch.zeros((b, b, h), dtype=cw, device=dev) for _ in range(2)]
    den = [torch.zeros((b, b, h), dtype=gpu.wide(dev), device=dev) for _ in range(2)]
    use = np.flatnonzero(np.isin(halves, (1, 2)))
    ov = max(1, int(oversample))
    per = average_chunk(b, _budget(dev), ov, ctf is not None)  # (particle, operator) copies at once
    pairs = len(use) * S
    steps = Steps(max(1, pairs), "subtomogram average", log=log)
    with torch.no_grad():
        for j0 in range(0, pairs, per):
            jj = np.arange(j0, min(pairs, j0 + per))
            ids = use[jj // S]                                                         # the copy's particle
            oo = torch.as_tensor(jj % S)                                               # and operator
            ii = torch.as_tensor(ids)
            Mc = M[ii] @ ops[oo]                                                       # (B, 3, 3): M_i S_j
            v = sub[ii].to(dev).float()
            x = _rotate_each(v, Mc.float().to(dev), t[ii].float().to(dev), ov)
            del v
            Fx = torch.fft.rfftn(x, dim=dims)
            del x
            if ctf is None:
                W = torch.empty((len(jj), b, b, h), dtype=torch.bool, device=dev)
                kc = keys[ids]
                for u in np.unique(kc):
                    sel = np.flatnonzero(kc == u)
                    W[torch.as_tensor(sel, device=dev)] = wedge_masks(uniq[u], b, Mc[sel], dev)
                Fx.mul_(W)
            else:                                                # C_i(M_i S_j k) and its square
                W = ctf.posed(ids, Mc, b, dev)
                Fx.mul_(W)
                W.square_()
            hc = torch.as_tensor(halves[ids], device=dev)
            for k in (1, 2):
                s_ = hc == k
                if bool(s_.any()):
                    num[k - 1] += Fx[s_].sum(0).to(cw)
                    den[k - 1] += W[s_].sum(0).to(den[k - 1].dtype)
            del Fx, W
            steps(int(jj[-1]) + 1)
    kz = torch.fft.fftfreq(b, device=dev)[:, None, None]
    ky = torch.fft.fftfreq(b, device=dev)[None, :, None]
    kx = torch.fft.rfftfreq(b, device=dev)[None, None, :]
    inside = (kz ** 2 + ky ** 2 + kx ** 2) <= 0.25
    outs = []
    for k in range(2):
        d = den[k]
        if float(d.max()) <= 0:
            outs.append(torch.zeros((b, b, b), device=dev))
            continue
        eps = EPS_FRAC * float(d[inside].mean())
        outs.append(torch.fft.irfftn((num[k] / (d + eps)).to(torch.complex64), s=(b, b, b), dim=dims).float())
    return outs[0], outs[1]
```

</details>

[celeris/sta3d.py lines 992-1072 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/sta3d.py#L992-L1072)

The 3D CTF of a set of particles:

<details><summary><code>celeris.sta3d.ctf3d</code> · celeris/sta3d.py:324 · 64 lines</summary>

```python
def ctf3d(tc: TiltCTF, X: np.ndarray, box: int, apix: float, dev, M=None, mode: str = "raw"):
    """The 3D CTF (module docstring "CTF") of particles at centres X (B, 3; Å, x y z about the tomogram centre) of
    the tomogram tc on the rfftn grid of a box^3 subtomogram of voxel apix (Å): (C (B, b, b, b // 2 + 1) float32,
    support (same shape, bool: a slice passes)). M None: in the tomogram (particle box) frame; M (B, 3, 3): seen from
    each reference frame, C(M k). mode raw: sin(chi); flipped: |sin(chi)|."""
    from .dewedge import _kvec
    from .tomo_extract import dose_weight
    if mode not in ("raw", "flipped"):
        raise ValueError(f"ctf mode {mode!r}: raw or flipped")
    b = int(box)
    h = b // 2 + 1
    X = np.asarray(X, np.float64).reshape(-1, 3)
    B = len(X)
    A = np.asarray(tc.A, np.float64).reshape(-1, 3, 3)
    T = len(A)
    kq = _kvec((b, b, b), dev).reshape(-1, 3) * b                            # Fourier voxels (x y z)
    if M is None:
        R = np.broadcast_to(A[None], (B, T, 3, 3))
    else:
        Mn = M.detach().cpu().double().numpy() if isinstance(M, torch.Tensor) else np.asarray(M, np.float64)
        R = np.einsum("tij,bjk->btik", A, Mn.reshape(B, 3, 3))                # image frame of reference frequency k
    depth = np.einsum("tj,bj->bt", A[:, 2, :], X)                             # (B, T) Å along each beam
    df = np.asarray(tc.defocus, np.float64).reshape(T, 3)
    du = df[None, :, 0] + float(tc.hand) * depth
    dv = df[None, :, 1] + float(tc.hand) * depth
    da = np.radians(np.broadcast_to(df[None, :, 2], du.shape))
    sc = np.ones(T) if tc.scale is None else np.asarray(tc.scale, np.float64).reshape(T)
    pre = np.asarray(tc.pre_exposure, np.float64).reshape(T)
    from .engine import Optics
    op = Optics(float(tc.kv), float(tc.cs_mm), float(tc.amp_contrast))
    lam, cs = op.wavelength, float(tc.cs_mm) * 1e7
    k3 = math.atan(float(tc.amp_contrast) / math.sqrt(1 - float(tc.amp_contrast) ** 2))
    s_of = 1.0 / (b * float(apix))                                            # Fourier voxel -> 1/Å
    C = torch.empty((B, b, b, h), dtype=torch.float32, device=dev)
    S = torch.empty((B, b, b, h), dtype=torch.bool, device=dev)
    per = int(max(1, min(B, _budget(dev) // (CTF_TMP_BYTES * b * b * h))))    # C and S above already allocated
    Rt_all = torch.as_tensor(np.array(R, np.float32), device=dev)          # (B, T, 3, 3)
    for i0 in range(0, B, per):
        i1 = min(B, i0 + per)
        num = torch.zeros((i1 - i0, b * b * h), dtype=torch.float32, device=dev)
        wsum = torch.zeros_like(num)
        for t in range(T):
            g = torch.einsum("vc,bjc->bjv", kq, Rt_all[i0:i1, t])              # (P, 3, V): (A_t M q) per voxel
            L = (1.0 - g[:, 2].abs()).clamp_(min=0.0)
            sx, sy = g[:, 0] * s_of, g[:, 1] * s_of
            del g
            s2 = sx * sx + sy * sy
            dut = torch.as_tensor(du[i0:i1, t], dtype=torch.float32, device=dev)[:, None]
            dvt = torch.as_tensor(dv[i0:i1, t], dtype=torch.float32, device=dev)[:, None]
            dat = torch.as_tensor(da[i0:i1, t], dtype=torch.float32, device=dev)[:, None]
            dft = 0.5 * (dut + dvt) + 0.5 * (dut - dvt) * torch.cos(2 * (torch.atan2(sy, sx) - dat))
            chi = math.pi * lam * dft * s2 - 0.5 * math.pi * cs * lam ** 3 * s2 * s2 + k3
            c = torch.sin(chi)
            if mode == "flipped":
                c = c.abs()
            c = c * float(sc[t])
            if pre[t] > 0:
                c = c * dose_weight(torch.sqrt(s2), torch.tensor([pre[t]], dtype=gpu.wide(dev), device=dev), float(tc.kv))[0]
            num.add_(L * c)
            wsum.add_(L)
            del sx, sy, s2, dft, chi, c, L
        C[i0:i1] = (num / wsum.clamp(min=1.0)).view(i1 - i0, b, b, h)
        S[i0:i1] = (wsum > 0).view(i1 - i0, b, b, h)
    return C, S
```

</details>

[celeris/sta3d.py lines 324-387 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/sta3d.py#L324-L387)

Multireference alignment, the registration of class maps and the matching of the half sets' classes:

<details><summary><code>celeris.sta3d.align_multi</code> · celeris/sta3d.py:877 · 43 lines</summary>

```python
def align_multi(sub, wedges: list, refs, mask: torch.Tensor, M0, t0, r: Round, dev, cls0=None, swap: bool = True,
                apix: float | None = None, log=None, stats: dict | None = None, ctf: "CTF3D | None" = None):
    """Multireference alignment: `align` of every particle against each of the K references refs (K, b, b, b, or a
    list), all from the start poses M0 / t0; each particle takes the pose of its best score and that reference's
    index (swap), or - swap off - is aligned against its own class cls0's reference only (cls0: 0-based, default
    0). Ties go to the lower index. Returns (M, t, cc, cls (n,) int64). K = 1 is `align` itself (cls zeros). stats
    (a dict): align's keys, at_bound_mask / at_bound of the chosen alignments, scores (n, K) float32 (NaN where a
    reference was not tried). ctf: align's (a CTF3D of the n particles)."""
    refs = list(refs)
    K = len(refs)
    n = int(sub.shape[0])
    cls0 = np.zeros(n, np.int64) if cls0 is None else np.asarray(cls0, np.int64).reshape(n)
    if K < 1:
        raise ValueError("align_multi: at least one reference")
    if K == 1:
        M, t, cc = align(sub, wedges, refs[0], mask, M0, t0, r, dev, apix=apix, log=log, stats=stats, ctf=ctf)
        return M, t, cc, np.zeros(n, np.int64)
    M0 = np.asarray(M0, np.float64).reshape(n, 3, 3)
    t0 = np.asarray(t0, np.float64).reshape(n, 3)
    M, t = M0.copy(), t0.copy()
    cc = np.full(n, -np.inf, np.float32)
    cls = cls0.copy()
    at = np.zeros(n, bool)
    scores = np.full((n, K), np.nan, np.float32)
    st_last: dict = {}
    for k in range(K):
        idx = np.arange(n) if swap else np.flatnonzero(cls0 == k)
        if not len(idx):
            continue
        st: dict = {}
        ii = torch.as_tensor(idx)
        Mk, tk, ck = align(sub[ii], [wedges[i] for i in idx], refs[k], mask, M0[idx], t0[idx], r, dev, apix=apix,
                           log=log, stats=st, ctf=None if ctf is None else ctf.take(idx))
        scores[idx, k] = ck
        up = ck > cc[idx]
        j = idx[up]
        M[j], t[j], cc[j], cls[j] = Mk[up], tk[up], ck[up], k
        at[j] = np.asarray(st.get("at_bound_mask", np.zeros(len(idx), bool)))[up]
        st_last = st
    if stats is not None:
        stats.update({k_: v for k_, v in st_last.items() if k_ in ("wrap_lo_px", "wrap_hi_px")},
                     at_bound=int(at.sum()), at_bound_mask=at, scores=scores)
    return M, t, cc, cls
```

</details>

[celeris/sta3d.py lines 877-919 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/sta3d.py#L877-L919)

<details><summary><code>celeris.sta3d.register_classes</code> · celeris/sta3d.py:1089 · 25 lines</summary>

```python
def register_classes(maps: list, cnt, mask: torch.Tensor, dev, apix: float | None = None, lowpass_a: float = 0.0):
    """A rigid-body fit of each class map onto the particle-weighted mean (counts cnt) of the maps: `align` of the map
    (as a particle without a wedge) against the mean, within REGISTER's +-6 deg and 2 px. Returns (M (K, 3, 3), t (K, 3)
    px, the maps turned onto the mean's frame) - map_k(x) ~ mean(M_k^T (x - c - t_k)), moved(X) = map_k(c + t_k + M_k X)
    (`_rotate_each`). A class without particles keeps its map (identity). A particle at pose (M_i, t_i) against map_k is
    at (M_i M_k, t_i + M_i t_k) against the moved map."""
    K = len(maps)
    cnt = np.asarray(cnt, np.float64)
    Mk = np.repeat(np.eye(3)[None], K, 0)
    tk = np.zeros((K, 3))
    moved = [m.to(dev).float() for m in maps]
    live = np.flatnonzero(cnt > 0)
    if len(live) < 2:
        return Mk, tk, moved
    mean = sum(float(cnt[k]) * moved[k] for k in live) / float(cnt[live].sum())
    r = replace(REGISTER, lowpass_a=float(lowpass_a))
    full = Wedge(0, 0.0, 0.0, 0.0, 0.0)
    v = torch.stack([moved[k] for k in live])
    Ml, tl, _ = align(v, [full] * len(live), mean, mask, Mk[live], tk[live], r, dev, apix=apix)
    Mk[live], tk[live] = Ml, tl
    out = _rotate_each(v, torch.as_tensor(Ml, dtype=torch.float32, device=v.device),
                       torch.as_tensor(tl, dtype=torch.float32, device=v.device))
    for j, k in enumerate(live):
        moved[k] = out[j]
    return Mk, tk, moved
```

</details>

[celeris/sta3d.py lines 1089-1113 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/sta3d.py#L1089-L1113)

<details><summary><code>celeris.sta3d.match_halves</code> · celeris/sta3d.py:922 · 37 lines</summary>

```python
def match_halves(maps1: list, maps2: list, n1, n2, mask: torch.Tensor, w: torch.Tensor):
    """Pairs the K classes of half set 1 with those of half set 2: (perm, C) - perm[k] is half 2's class matched to
    half 1's class k (Hungarian assignment maximising the summed correlation), C[i, j] the correlation of half 1's class
    difference i with half 2's j. A class difference is the class map minus the particle-weighted mean (counts n1 / n2)
    of its half's classes, times the alignment mask, filtered by w (rfftn weights: the band compared, its k = 0 term
    out). A class without particles in its half has no difference (its row / column of C is 0)."""
    from scipy.optimize import linear_sum_assignment
    K = len(maps1)
    dims = (-3, -2, -1)

    def diffs(maps, cnt):
        cnt = np.asarray(cnt, np.float64)
        if cnt.sum() <= 0:
            return [None] * K
        mean = sum(float(c) * m.float() for c, m in zip(cnt, maps)) / float(cnt.sum())
        dev_ = mask.device
        return [None if cnt[k] <= 0 else
                torch.fft.rfftn(((maps[k].float() - mean) * mask).to(dev_), dim=dims) * w for k in range(K)]
    d1, d2 = diffs(maps1, n1), diffs(maps2, n2)
    C = np.zeros((K, K))
    for i in range(K):
        for j in range(K):
            a, b = d1[i], d2[j]
            if a is None or b is None:
                continue
            # rfftn half spectrum: the kx = 0 plane counts once, the others twice (both mates)
            wt = torch.full(a.shape[-1:], 2.0, device=a.device)
            wt[0] = 1.0
            if a.shape[-3] % 2 == 0:
                wt[-1] = 1.0
            num = float(((a.conj() * b).real * wt).sum())
            den = math.sqrt(float((a.abs().square() * wt).sum()) * float((b.abs().square() * wt).sum()))
            C[i, j] = num / den if den > 0 else 0.0
    ii, jj = linear_sum_assignment(-C)
    perm = np.empty(K, np.int64)
    perm[ii] = jj
    return perm, C
```

</details>

[celeris/sta3d.py lines 922-958 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/sta3d.py#L922-L958)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `rounds` | two rounds (below) | The rounds in order, each a set of Dynamo's round parameters. |
| `reference_class` | 0 | With a reference job of several classes or models: the 1-based class to start from (0: its main map). The reference job itself is the job's input `reference` (empty: each half set's own average at the input poses). |
| `reference_map` | (none) | A starting map file (.mrc) instead of a job. |
| `mask` | auto | The alignment mask: auto is a soft sphere of 3/8 of the box; or a mask job or file. |
| `sym` | C1 | The point group imposed on the averages (the user's choice; nothing is detected). |
| `gold_standard` | on | Each half set aligned to its own average; off: both to the joint average. |
| `join_halves_a` | 0 | With `gold_standard`, both half sets' references share their average at resolutions coarser than this (Å), so the two halves stay in one frame; one reference (`nref` 1) only; 0: never. |
| `fsc_threshold` | 0.143 | The FSC threshold of the automatic low-pass and of the resolution per iteration. |
| `pushback_a` | 0 | The automatic low-pass at the FSC resolution minus this (Å). |
| `separation_px` | 0 | Of particles closer than this (voxels) in a tomogram only the best-scoring is averaged; 0 leaves the default global round its automatic separation and every other round without one. |
| `oversample` | 1 | The turned-back read on a grid this many times finer (Fourier padding). |
| `nref` | 1 | References per half set; above 1: multireference alignment. |
| `swap` | on | With `nref` above 1: each particle moves to the reference it scores best against. |
| `check_halves` | on | With `nref` above 1: the reproducibility of each class from the two half sets. |
| `seed` | 0 | The random split of each half set into the starting classes. |
| `ctf_model` | off | off: the wedge alone; raw: the signed 3D CTF (tomograms not CTF-corrected); flipped: its absolute value. |
| `defocus_um` | (empty) | The defocus (µm) without a tilt series: one value, or one per tomogram. |
| `ctf_file` | (empty) | Per-tilt values: lines of tomogram, tilt angle, defocus (µm) and an optional pre-exposure (e/Å²). |
| `tilt_step_deg` | 3.0 | With `defocus_um`: the tilt step over the wedge's range. |
| `dose_per_tilt_e` | 0 | With `defocus_um`: the dose per tilt (e/Å²; 0: no dose weighting). |
| `kv`, `cs_mm`, `amp_contrast` | 300, 2.7, 0.1 | The optics for `defocus_um` and `ctf_file`. |
| `gpus` | auto | The device. |

The keys of one round, with the two default rounds:

| Key | Round 1 | Round 2 | What it sets |
|---|---|---|---|
| `cone_range` | 360 | 30 | Aperture (°) of the cone of the reference's $z$ axis about its current direction. |
| `cone_sampling` | 15 | 5 | Angular step (°) in the cone. |
| `inplane_range` | 360 | 30 | Range (°) of the turn about the axis. |
| `inplane_sampling` | 15 | 5 | Step (°) of the in-plane turn. |
| `refine` | 2 | 2 | Finer levels after the first. |
| `refine_factor` | 2 | 2 | Each level's range in units of the previous step. |
| `iterations` | 3 | 3 | Iterations of the round. |
| `shift_limit_px` | auto | 4 | Shifts searched within this radius (voxels); auto: $\ell$ above. |
| `shift_modus` | 2 | 2 | 0 no limit, 1 from the box centre, 2 from the previous position. |
| `lowpass_a` | 0 | 0 | Low-pass (Å); 0: automatic from the FSC. |
| `highpass_a` | 0 | 0 | High-pass (Å); 0: none. |
| `cone_flip`, `inplane_flip` | off | off | Also every axis turned over, every in-plane angle + 180° (first level only). |
| `separation_px` | (not written) | (not written) | The round's own separation (voxels). |

The default rounds write only the keys `cone_range`, `cone_sampling`, `inplane_range`, `inplane_sampling`, `refine`,
`iterations`, `shift_limit_px` and `shift_modus`; the others take the values shown. A round whose `shift_limit_px` is
auto and which has no `separation_px` written gets the automatic separation at $0.3 \cdot 2 r_p$, provided the job's
`separation_px` is 0 and another round follows it. A `separation_px` of 0 written in the round turns the automatic
separation off.

## Reading the results

- **Per iteration** (the summary's history and rounds.png): the FSC resolution, the low-pass aligned to, the mean
  half-map FSC in the fixed band, the share of particles whose orientation moved by more than the round's finest step,
  the particles at the shift limit and those cut again. A share moved near zero means the round has converged; many
  particles at the shift limit mean the limit is too tight or the reference is off centre.
- **Neighbours.** After each iteration the job counts pairs of one half set closer than $0.3 \cdot 2 r_p$ and the
  particles' displacement from their picks; a pair left at the end is a warning, since its density counts twice in that
  half's average.
- **The half-set record** states what the FSC between the two half maps tests; it is a statement about the split, not
  about the map's agreement with the structure:
  - *verified*: each half set was aligned to its own average, the band the halves shared at the start ends more than 6
    shells before the crossing, and no particle lies in both halves;
  - *unknown*: the evidence does not show independence, for example poses imported from Dynamo or a template match, or
    `gold_standard` off; a crossing inside or near the shared band is marked "not a test";
  - *compromised*: more than 2 % of the particles have a particle of the other half set closer than 0.15 mask diameters.
- **The CTF warning.** With `ctf_model` off, the FSC of tomograms that are not CTF-corrected falls at the first CTF zero
  and rises past it; the job names this. With raw or flipped, a rising FSC past its crossing points to a wrong defocus,
  tilt geometry or hand.
- **Classes** (`nref` above 1): the class table (particles, half sets, resolution, reproducibility $r$, half-set record
  per class) and one map and FSC per class. Fewer than two reproduced classes means the classes may be one population
  split by noise.
- dynamo/refined_table_ref_001_ite_NNNN.tbl holds the poses after each iteration in Dynamo's format ([[Export to Dynamo: picks and poses as a Dynamo table|tomoexportdynamo]]).
  For picks that are not a Dynamo import the tables number the tomograms from 1 (the series' index + 1) and
  dynamo/tomograms.doc lists each number's tomogram file, as the export of the same job does.

**Measured comparison with Dynamo.** Dynamo 1.1.582 was run on the same subtomograms with matched rounds, each half set
a separate project; Dynamo's tables were read back ([[Import from Dynamo: a Dynamo particle table as picks in 3D|tomoimportdynamo]]) and averaged by this job without a search, so
that every map comes from one averaging code. On 1,000 subtomograms simulated with Dynamo's own tutorial generator (C8
test particle, box 64, ±60° wedge), started 4.7° and 2.9 voxels (median) from the truth, two local rounds:

| Noise | Median orientation error, this job / Dynamo | Median centre error (voxels), this job / Dynamo |
|---|---|---|
| 0.5 | 0.61° / 0.73° | 0.19 / 0.29 |
| 1 | 1.17° / 1.34° | 0.27 / 0.36 |
| 2 | 2.38° / 2.49° | 0.46 / 0.56 |

On EMPIAR-10045 (seven tomograms, 2,974 ribosomes inside them, not CTF-corrected), a global search at bin 4 (8.68 Å
voxels) from the PDB 4V88 model map at 40 Å, then a local round at bin 2, scored in one mask against the 4V88 map and
against the orientations of the deposited RELION refinement:

| Run | Map-model FSC, 40-26 / 25-20 / 20-15 Å | Within 10° of RELION |
|---|---|---|
| Average at RELION's poses | 0.602 / 0.722 / 0.312 | 100 % |
| This job, global (bin 4), averaged at bin 2 | 0.595 / 0.707 / 0.304 | 90.1 % |
| Dynamo, global | 0.588 / 0.681 / 0.280 | 93.2 % |
| This job, local round | 0.598 / 0.710 / 0.305 | 90.0 % |
| Dynamo, local round | 0.599 / 0.716 / 0.298 | 93.2 % |
| This job, local round, `ctf_model` raw | 0.865 / 0.863 / 0.709 | 90.0 % |

The maps are equally close to the model; with the shift limit of 4 voxels used here, Dynamo's global search left 3 percentage
points fewer particles more than 10° from RELION's orientations (6.8 % against 9.9 %). With the 3D CTF the half-map
FSC passed the first CTF zero (12.6 Å against 16.3 Å in the common mask). The maps made without the CTF carry its sign,
so their model FSC in the table is multiplied by the sign of the CTF averaged over the tomograms' defoci (3.3 to 4.5 µm,
weighted by particles); the map made with the 3D CTF is compared without that sign. Part of the model-FSC gain is that an
uncorrected average of tomograms at different defoci loses signal where their CTFs disagree (on one tomogram of one
defocus the bands did not improve). The automatic shift limit raised the share within 10° after the global round from
90.3 % (a fixed 4 voxels) to 98.2 % (14.6 voxels), against Dynamo's 93.8 % (phase-flipped tomograms of the same data,
one run; the limit was set on these data). Run times are not compared until both programs have been timed under the
idle protocol (record dynamo-referee).

## Pitfalls

- **A shift limit too tight** for the picks: many particles at the limit. Use auto in the global round, or a limit
  about the pick uncertainty.
- **Reading an unknown half-set record as a resolution.** A crossing near the band the halves shared at the start is
  not a test of the map.
- **Aligning past the first CTF zero with one defocus per tomogram.** Most particles then share the zero, the half-map
  FSC dips there, and the automatic low-pass stays below it: give the round a fixed low-pass.
- **Mirrored tilt ranges.** A `ctf_file` whose tilt range mirrors an asymmetric wedge is warned about; check the sign of
  the tilt angles (Dynamo's ytilt convention).
- **Duplicates.** Pairs of one half set within $0.3 \cdot 2 r_p$ double-count density; the separation of the global
  round removes them, a mask that reaches the box faces (a lattice, a membrane) turns that off.

## References

1. Castaño-Díez D, Kudryashev M, Arheit M, Stahlberg H (2012) Dynamo: a flexible, user-friendly development tool for subtomogram averaging of cryo-EM data in high-performance computing environments. *Journal of Structural Biology* 178:139-151. [doi:10.1016/j.jsb.2011.12.017](https://doi.org/10.1016/j.jsb.2011.12.017)
2. Castaño-Díez D (2017) The Dynamo package for tomography and subtomogram averaging: components for MATLAB, GPU computing and EC2 Amazon Web Services. *Acta Crystallographica Section D: Structural Biology* 73:478-487. [doi:10.1107/S2059798317003369](https://doi.org/10.1107/S2059798317003369)
3. Roseman AM (2003) Particle finding in electron micrographs using a fast local correlation algorithm. *Ultramicroscopy* 94:225-236. [doi:10.1016/S0304-3991(02)00333-9](https://doi.org/10.1016/S0304-3991(02)00333-9)
4. Bharat TAM, Russo CJ, Löwe J, Passmore LA, Scheres SHW (2015) Advances in Single-Particle Electron Cryomicroscopy Structure Determination applied to Sub-tomogram Averaging. *Structure* 23:1743-1753. [doi:10.1016/j.str.2015.06.026](https://doi.org/10.1016/j.str.2015.06.026)
