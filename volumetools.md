# VolumeTools: operations on a map

## In plain words

This is the toolbox for maps. Maps from different sources rarely match: one is the mirror image of the other, or has a
different size, or sits in another place. Here you can mirror, move, resize, filter, align or combine them.

Most of these tools change how a map is stored and not what it shows, and they are made to lose as little detail as
possible. One thing needs care. A map belongs to the particles it was made from. If you move the map, the notes about
where each particle belongs must move with it, or the two no longer fit together.

## The problem

*Map tools* does one operation on a map and, when it has them, on its half maps, and writes the result as a map job
that every other job can take: flip the hand, resample to another pixel size or box, align the map onto another one,
stitch focused refinements into a composite map, move the density in its box or cut a new box about a point, filter,
invert, symmetrise with a point group you give, subtract or add a map, list its statistics, fetch a map from the
EMDB, or show the map's local scale and a copy with weak regions amplified or attenuated for viewing. Most of these are a few lines of arithmetic; this page explains the four that carry real geometry (hand,
resampling, alignment, composite) and the rule that keeps a refinement's particles consistent with a moved map.

Maps from different jobs and programs rarely sit in the same frame. An ab initio map has an arbitrary hand; a
deposited map has another pixel size and box; a focused refinement's map is good in its mask and blurred elsewhere;
the part you want to refine is off-centre. Each fix must be exact: a resampling that damps high frequencies, a mirror
that moves the map by one voxel or a rotation that interpolates away the last shells all change the FSC you then
measure. And when the map belongs to a refinement, its particles' poses must move with it, or a later Reconstruct or
refinement no longer matches the new map.

## The idea in simple terms

A map is a box of numbers on a grid. Most operations here move those numbers without losing any: a mirror is a
reflection of the grid about its centre, a change of pixel size is done in Fourier space, where it only adds or removes
the finest frequencies, and a move by a fraction of a voxel is a phase ramp. Interpolation, which averages
neighbouring voxels and so blurs the map, is avoided where an exact route exists, and used once where none does
(rotations). The second idea is bookkeeping: a map and the poses of its particles describe the same frame, so moving
one without the other breaks their agreement.

The picture leaves out the noise in the maps: two maps aligned onto each other agree only as well as their noise
allows, which limits how finely the alignment can be judged.

The local-scale operations are the exception to "without losing any": they multiply each voxel by a factor that
varies slowly through the map, so that a partly occupied subunit or a flexible domain shows at one contour level with
the rest (amplify), or fades (attenuate). A factor that is nearly constant over a region changes no correlation, FSC or
Q-score inside it: the map holds no more information than before, only a different balance between regions.

## The model

Arrays are $(z, y, x)$, the map's centre is voxel $c = n // 2$ of each axis and positions $(x, y, z)$ are measured from
it (the convention everywhere in Celeris; [[Projections and the central slice|projection]]).

**Hand.** The mirror image along z about the centre voxel is $V'(x, y, z) = V(x, y, -z)$, on the grid
$i \to (2c - i)$ modulo $n$. For an even box this is a flip *and* a roll by one voxel: the plain array flip
($n - 1 - i$) also moves the map by one voxel along z, which a refinement started from it has to undo. The hand
cannot be read from the images. With $M = \mathrm{diag}(1, 1, -1)$ the mirror and $D = \mathrm{diag}(-1, -1, 1)$, the
mirrored map at pose $D A D$ projects to the same image as the map at pose $A$, because $M D = -I$:

$$\int V\left(M D A^T D\, \mathbf{p}\right) dz = \int V\left(A^T (x, y, -z)\right) dz = \int V\left(A^T (x, y, z)\right) dz$$

So reconstruction from projections finds the structure up to a mirror. The hand is decided by something
outside the images: a model ([[FitModel: placing an atomic model in a map|fitmodel]]: alpha helices are right-handed), a known structure, or tilt pairs.

**Resampling** is exact Fourier cropping or padding ([[Fourier transforms, sampling and filters|fourier]]). With the centre moved to voxel 0, the spectrum of
an $n^3$ map is cut to (or zero-padded to) $m^3$; values are kept by the factor $(m / n)^3$ of the DFT normalisation:

$$V'(\mathbf{x}) = \left(\frac{m}{n}\right)^3 \mathrm{IDFT}_m\left[\hat V(\mathbf{k})\, \mathbf{1}_{|k_i| < \min(n, m)/2}\right] \qquad a' = a\, \frac{n}{m}$$

Every Fourier shell below the smaller Nyquist is the same shell of the same field of view, so the FSC of two resampled
maps equals theirs. The Nyquist plane of the smaller grid is split between $\pm$Nyquist when padding and summed when
cropping, so pad-then-crop is the identity. A pixel-size ratio no box reaches ($n a / a'$ not an integer) is reached
by first padding the map in real space with its edge value to a size $n_p$ that makes $n_p a / a'$ an integer within
$10^{-4}$; the job reports the pixel size reached. The result is windowed to the box asked.

**Alignment** finds the rotation $R$, translation $t$ and hand $h$ that put map $V$ onto a reference $W$, by the
normalised cross-correlation inside a mask (a soft sphere of 0.42 of the box about the reference's centre of mass, or
a mask you give):

$$\max_{R,\, t,\, h}\; \mathrm{NCC}_{M}\left[V_h\left(R(\mathbf{x} - t)\right),\; W(\mathbf{x})\right]$$

both low-passed (Gaussian) to the comparison resolution. The result is `aligned`$(\mathbf{x}) = V_h(R(\mathbf{x} - t))$
on the reference's grid (the moving map is resampled to it first), interpolated once, trilinearly on a 2x
Fourier-upsampled copy where it fits so that the interpolation does not cost high-resolution FSC. The default
search is global over all rotations and both hands, so the two maps need not be placed close to each other first.
Without a mask, the global search scores each rotation at its best position anywhere in the box, by a correlation
normalised locally: under the moving map's envelope (its density above 5 % of its peak), the reference's variance
there floored as in **Fit model into map**. So neither the two centres of mass (they differ when the moving map is one
part of a crowded reference, a model map of one subunit, say) nor a brighter region of the reference of another shape
decides the place. A hexon trimer model map (PDB 5TX1, chains A-C) in a 192-pixel localized reconstruction of the
adenovirus capsid (1.31 Å/px; the map's centre of mass 27 Å from the trimer's) was placed 111° off when the search
matched the two centres of mass, and within 0.17 Å (C-alpha) of the placement given by the sub-particle geometry with the current search.
Whole maps aligned onto their other half (beta-galactosidase, 20S proteasome, CB1, INX-6, HCN1; a random turn, either
hand) gave the same scores, hands and FSC both ways; an unmasked global alignment takes about 24 s instead of 14 s on
an RTX A5000. With a mask, and with `local`, the alignment is as before. For an atomic model, **Fit model into map** is
the job to use; it also places one 20S proteasome subunit among the 28, which this map search does not.

**Composite map.** $K$ focused maps $V_k$ (LocalRefine, MultiBody, Refine3D or another map job) with masks $M_k$ are stitched into the consensus
$V_0$ with weights that sum to one everywhere:

$$w_k = \frac{\mathrm{clip}(M_k, 0, 1)}{\max(1, \sum_j \mathrm{clip}(M_j, 0, 1))} \qquad w_0 = \max\left(0,\, 1 - \sum_j \mathrm{clip}(M_j, 0, 1)\right)$$

$$V = w_0 V_0 + \sum_k w_k\, s_k V_k \qquad s_k = \frac{\sum_{\mathbf{x}} w_k (V_0 - e_0)}{\sum_{\mathbf{x}} w_k (V_k - e_k)}$$

Overlapping masks are averaged. The scale $s_k$ (`match_scale`) matches the integrated density above each map's
box-edge level $e$ inside the mask: blurring keeps the integral, so a consensus blurred in the flexible region still
gives the right scale (a least-squares fit of voxel values is biased low by the blur). The half maps get the same
weights and scales, so the composite halves give a composite FSC and local resolution.

**Poses that move with the map.** A map moved as $V'(\mathbf{r}) = V_h(R\mathbf{r} + \mathbf{c})$ ($\mathbf{c}$ in Å)
gives the same particle images when every pose $(A, t)$ becomes

$$A' = \tilde{A} R \qquad t' = t + (\tilde{A} \mathbf{c})_{xy} \qquad \tilde{A} = D A D \;\mathrm{(mirrored)}\; \mathrm{or}\; A$$

A shift of the density by $\mathbf{d}$ is $R = I$, $\mathbf{c} = -\mathbf{d}$: $t' = t - (A\mathbf{d})_{xy}$. With
`move_poses` (on by default) the job writes these poses into its own particle table, so it holds poses: a Reconstruct,
Refine3D or LocalRefine continues in the new frame, and an Extract with the job as its picks re-centres the boxes.

## A worked example

A map of 200 px at 1.06 Å per pixel is to be compared with a deposited map at 0.83 Å. The ratio $1.06 / 0.83$ needs
$n a / a' = 200 \times 1.06 / 0.83 = 255.4$ voxels, not an integer. The job pads the map with its edge value to the
smallest size $n_p$ for which the pixel size reached, $n_p \times 1.06 / \mathrm{round}(n_p \times 1.06 / 0.83)$, is
within a relative $10^{-4}$ of 0.83 Å: $n_p = 202$, which Fourier-pads to 258 voxels at 0.82992 Å. The result is
windowed to the box asked (by default 255 voxels, the original field of view), and the pixel size reached is reported.
The Fourier pad itself keeps every Fourier coefficient of the padded map, but the padding with the edge value and the
final window change the map in real space, so an FSC against another map can differ slightly after resampling; compare
maps resampled the same way.

## The algorithm

Per operation (`operation`):

1. **flip_hand**: the map and halves mirrored along z about voxel $n // 2$.
2. **resample**: the padding size $n_p$ for an exact ratio (up to twice the box), Fourier crop / pad, window to `box`
   (0: the same field of view), halves the same.
3. **align**: both maps on the reference's grid. Global: 48$^3$ copies, a rotation grid of 6° (sphere directions ×
   in-plane turns). Without a mask: the moving map turned about its centre of mass and put at every voxel of the box
   by FFT; a shortlist of 200 rotations (at least 9° apart) by its correlation under its envelope over the
   reference's variance under a sphere about its centre (the same for every rotation), then the local correlation
   under its envelope (the grid padded so that nothing wraps round onto the reference); the 4 best distinct starts
   (more than 2 steps apart) refined locally by the same correlation at 3° on 48$^3$ and 1.5° / 0.75° on 64$^3$,
   turning about the moving map's centre where it lies, the translation from the cross-correlation peak of the moving
   map centred under its envelope within 2 voxels (kept when the local correlation rises). With a
   mask: each map's centre of mass on the box centre, the NCC in the mask, the 4 best starts refined in the same steps
   about the reference's centre of mass, the translation from the cross-correlation peak. Sub-voxel by a parabola per
   axis; both hands with `check_hand`; the score reported is the NCC in the mask. The best then
   refined at 0.4° / 0.2° / 0.1° on copies up to 160$^3$ (the full grid below that). `local`: no global search, local
   steps from `max_angle_deg` / 4 down to 0.5°, rotations about the mask's centre (the box centre without a mask). The final transform applied once to
   the full map and its halves; the FSC against the reference (unmasked and in the mask). `maps`: each further map
   aligned onto the same reference as a job of its own.
4. **composite**: each focused map (and halves) resampled to the consensus grid, optionally aligned onto it inside
   its mask (`align_locals`, local search), scaled, weighted and summed.
5. **shift / crop_pad**: the point `centre_on` (centre of mass above the contour, a mask's centre, a point picked on
   the map) moved to the box centre, then `shift_x/y/z` added; Fourier phase ramp (exact, periodic: what leaves one
   face comes in at the other) or whole-voxel roll. crop_pad pads with the edge value first, so neither a larger box
   nor an off-centre point brings in wrapped density. A report of how much density above the contour wrapped round
   or came within `edge_margin_a` of the edge.
6. **filter**: $\exp(-B s^2 / 4)$ ($s$ in 1/Å: $B < 0$ sharpens, $B > 0$ blurs, as Sharpen's B) times a raised-cosine
   low-pass two Fourier shells wide at `filter_res_a`. **invert**: $-V$.
7. **symmetrize**: the mean of the map over the given point group's operators about the box centre (RELION's axes:
   Cn about z, the Dn 2-fold about x), each copy on a 2x upsampled map; each operator's copy correlated with the map
   over the density above the contour. The point group is never applied unless the user states it.
8. **arithmetic**: the reference put on the map's grid by Fourier resampling (not aligned), scaled and offset by least
   squares, $V \approx sW + o$, inside the mask (else over both maps' density above the contour), then
   $V - (sW + o)$, $V + sW$ or $sW + o$.
9. **stats**: mean, sd, the solvent (box faces) mean and sd, the volume enclosed at 1-6 sd and at a contour, and with
   `mass_kda` the level enclosing that mass at 1.21 Å$^3$ per dalton.
10. **fetch_emdb**: the primary map and the half maps when deposited, from the fastest of the PDBj, RCSB and wwPDB
    mirrors (a 1 MB range timed on each), the EBI only when all three fail (it is not timed), checked as gzip and MRC.
11. **local_scale / amplify / attenuate** (after OccuPy, Forsberg et al. 2023): the map low-passed to
    `scale_lowpass_a`; on a grid of about a third of that per voxel, the local level of each voxel is the maximum over
    a ball of $k$ voxels across ($k$ the smallest odd integer above $2 \times$ `scale_lowpass_a` over the voxel size,
    or `scale_kernel_a`), divided by the full scale: the largest, over $20^3$ regions of 12 Å spread over the box, of the
    $\tau$-th percentile, with $\tau$ the positive root of $x^n + x - 1 = 0$ ($n$ voxels in the ball). The scale
    $S \in [0, 1]$ is brought back to the map's grid. The solvent: a Gaussian at the histogram's mode, its width from
    the values below the mode; a voxel's confidence $C$ is the share of the histogram at its value that the solvent
    Gaussian does not explain. local_scale writes $S$ (and $C$ as local_scale_confidence.mrc); amplify writes
    $V \, (C \min(S^{1/\gamma - 1}, c) + 1 - C)$ and attenuate $V \, (C S^{\gamma - 1} + 1 - C)$, with $\gamma$ =
    `scale_gamma` and $c$ = `scale_cap` ($C = 1$ everywhere with `solvent_guard` off). No half maps are written.

## In the code

The mirror about the centre voxel: a flip, and for an even box a roll by one.

<details><summary><code>celeris.voltools.flip_hand</code> · celeris/voltools.py:83 · 10 lines</summary>

```python
def flip_hand(vol, axis: int = 0):
    """The mirror image of a map along one array axis (0 = z), about the centre voxel n // 2: voxel i -> (2 c - i) mod n
    (for an even box the first plane i = 0 has no partner and stays). Same type (numpy / torch) as the input."""
    is_np = not torch.is_tensor(vol)
    v = torch.as_tensor(np.asarray(vol)) if is_np else vol
    n = v.shape[axis]
    out = torch.flip(v, [axis])
    if n % 2 == 0:
        out = torch.roll(out, 1, dims=axis)
    return out.numpy() if is_np else out
```

</details>

[celeris/voltools.py lines 83-92 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/voltools.py#L83-L92)

Fourier crop / pad along one axis: frequencies below the smaller Nyquist copied, the Nyquist plane split or folded.

<details><summary><code>celeris.voltools._resize_axis</code> · celeris/voltools.py:96 · 23 lines</summary>

```python
def _resize_axis(X: torch.Tensor, m: int, dim: int) -> torch.Tensor:
    """An unshifted spectrum along dim (length n) cropped / zero-padded to length m. Frequencies |k| < min(n, m) / 2
    are kept; an even smaller size's Nyquist component is split between +-m/2 when padding, summed when cropping."""
    n = X.shape[dim]
    if m == n:
        return X
    k = min(n, m)
    h = (k - 1) // 2                                        # 0..h and -h..-1: below the smaller Nyquist
    shape = list(X.shape)
    shape[dim] = m
    out = torch.zeros(shape, dtype=X.dtype, device=X.device)
    out.narrow(dim, 0, h + 1).copy_(X.narrow(dim, 0, h + 1))
    if h:
        out.narrow(dim, m - h, h).copy_(X.narrow(dim, n - h, h))
    if k % 2 == 0:
        q = k // 2
        if m < n:                                           # crop: +-q of the input fold onto the output's Nyquist
            out.narrow(dim, q, 1).copy_(X.narrow(dim, q, 1) + X.narrow(dim, n - q, 1))
        else:                                               # pad: the input's Nyquist split between +-q
            half = 0.5 * X.narrow(dim, q, 1)
            out.narrow(dim, q, 1).copy_(half)
            out.narrow(dim, m - q, 1).copy_(half)
    return out
```

</details>

[celeris/voltools.py lines 96-118 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/voltools.py#L96-L118)

The exact pixel-size ratio: look for the loop over padded sizes `n_p` and the edge-value window before the resize.

<details><summary><code>celeris.voltools.resample</code> · celeris/voltools.py:154 · 25 lines</summary>

```python
def resample(vol, apix_in: float, apix_out: float, box_out: int = 0, max_pad: float = 1.0, dev=None):
    """A map at apix_in resampled to apix_out (exact Fourier crop / pad) and windowed to box_out (0: the same field of
    view). Returns (map as a tensor on dev (default: the GPU if there is one), the pixel size reached). If no box size
    gives apix_out exactly, the map is padded with its edge value first (up to max_pad x its size) to one that does
    (pixel size within 1e-4); otherwise the nearest size is used and the pixel size reached differs a little."""
    v = _tensor(vol, dev)
    n = v.shape[0]
    ratio = float(apix_in) / float(apix_out)
    if abs(ratio - 1) < 1e-6:
        out, ap = v, float(apix_in)
    else:
        best = None
        for n_p in range(n, n + int(max_pad * n) + 1):
            m = max(2, int(round(n_p * ratio)))
            err = abs(n_p * apix_in / m / apix_out - 1)
            if best is None or err < best[0] - 1e-12:
                best = (err, n_p, m)
            if err < 1e-4:
                break
        _, n_p, m = best
        if n_p != n:
            v = window(v, n_p, edge_value(v))
        out, ap = fourier_resize(v, m), n_p * apix_in / m
    b = box_out or int(round(n * apix_in / ap))
    return window(out, b, edge_value(out) if b > out.shape[0] else 0.0), ap
```

</details>

[celeris/voltools.py lines 154-178 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/voltools.py#L154-L178)

The local search of the alignment (with a mask, or `local`): rotations about the reference's centre of mass, the
translation from the cross-correlation peak after each step (`u2 = u - R @ d`), coarse to fine.

<details><summary><code>celeris.voltools._refine</code> · celeris/voltools.py:357 · 27 lines</summary>

```python
def _refine(lv: _Level, R, u, c_ref, steps, max_shift_px, n_rep: int = 3):
    """Coarse-to-fine local search of R (rotations about c_ref; for a _Part level about mov's centre of mass where it
    lies, so an off-centre part does not swing sideways) with the translation re-estimated after each step."""
    dev = c_ref.device
    best = float(lv.scores(R[None], u, c_ref)[0])
    for step in steps:
        for _ in range(n_rep):
            cand = R[None] @ _local_rotations(step).to(dev)        # R dR: turns about c_ref in the reference frame
            if isinstance(lv, _Part):
                # mov's centre stays: cand (p - c) + u' = c_mov with p - c = R^T (c_mov - u)
                uc = lv.c_mov[None] - (cand @ (R.T @ (lv.c_mov - u))[None, :, None]).squeeze(-1)
            else:
                uc = u[None].expand(len(cand), 3)
            sc = lv.scores(cand, uc, c_ref)
            i = int(sc.argmax())
            moved = float(sc[i]) > best + 1e-7
            if moved:
                R, u, best = cand[i], uc[i], float(sc[i])
            d = lv.shift(R, u, c_ref, max_shift_px)
            if float(d.norm()) > 1e-3:
                u2 = u - R @ d
                s2 = float(lv.scores(R[None], u2, c_ref)[0])
                if s2 > best:
                    u, best, moved = u2, s2, True
            if not moved:
                break
    return R, u, best
```

</details>

[celeris/voltools.py lines 357-383 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/voltools.py#L357-L383)

The composite: partition-of-unity weights, the integrated-density scale, the halves with the same weights.

<details><summary><code>celeris.voltools.composite_map</code> · celeris/voltools.py:718 · 30 lines</summary>

```python
def composite_map(consensus, local_maps: list, local_masks: list, apix: float = 1.0, consensus_halves=None,
                  local_halves=None, match_scale: bool = True, log=print) -> dict:
    """The consensus and K focused maps (same grid, the consensus frame) stitched with partition-of-unity weights
    (w_k = mask_k, w_0 = 1 - sum w_k; overlaps averaged). match_scale: each focused map (and its halves) scaled to the
    consensus over its mask first. consensus_halves / local_halves: (h1, h2) per map -> composite halves.
    Returns map, half1, half2 (or None), weights (consensus, per map), scales."""
    dev = _dev()
    c = _tensor(consensus, dev)
    maps = [_tensor(v, dev) for v in local_maps]
    if len(maps) != len(local_masks):
        raise ValueError(f"{len(maps)} focused maps but {len(local_masks)} masks")
    for v in maps:
        if v.shape != c.shape:
            raise ValueError(f"focused map {tuple(v.shape)} is not on the consensus grid {tuple(c.shape)}")
    w0, ws = composite_weights(local_masks, dev=dev)
    scales = [(_match_scale(v, c, w) if match_scale else 1.0) for v, w in zip(maps, ws)]
    out = w0 * c
    for v, w, s in zip(maps, ws, scales):
        out = out + w * (s * v)
    halves = [None, None]
    if consensus_halves is not None and local_halves is not None and all(h is not None for h in local_halves):
        for h in range(2):
            hv = w0 * _tensor(consensus_halves[h], dev)
            for lh, w, s in zip(local_halves, ws, scales):
                hv = hv + w * (s * _tensor(lh[h], dev))
            halves[h] = hv
    log(f"[voltools] composite of the consensus and {len(maps)} focused map(s); scales "
        + ", ".join(f"{s:.3f}" for s in scales) + "; share of the box per map "
        + ", ".join(f"{float(w.mean()) * 100:.1f}%" for w in [w0] + ws))
    return dict(map=out, half1=halves[0], half2=halves[1], weights=(w0, ws), scales=scales)
```

</details>

[celeris/voltools.py lines 718-747 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/voltools.py#L718-L747)

The poses moved with the map (the mirror's $DAD$ and the rigid move):

<details><summary><code>celeris.voltools.poses_for</code> · celeris/voltools.py:955 · 10 lines</summary>

```python
def poses_for(A: torch.Tensor, t_a: torch.Tensor, R=None, c_a=None, flipped: bool = False):
    """Poses (A (n, 3, 3), shifts t (n, 2) in A) moved with their map, so the particles give the same images against
    the new map: new map out(r) = vol_h(R r + c) (r, c in A, x y z; vol_h the z-mirrored map when flipped) ->
    (A' R, t + (A' c)_xy), A' = diag(-1, -1, 1) A diag(-1, -1, 1) when flipped (helical.transform_poses /
    flip_hand_poses). A shift of the density by d (out(r) = vol(r - d)) is R = I, c = -d: t' = t - (A d)_xy."""
    from .helical import flip_hand_poses, transform_poses
    A = flip_hand_poses(A) if flipped else A
    R = torch.eye(3) if R is None else torch.as_tensor(R, dtype=torch.float32).reshape(3, 3)
    c = torch.zeros(3) if c_a is None else torch.as_tensor(c_a, dtype=torch.float32).reshape(3)
    return transform_poses(A, t_a, R, c)
```

</details>

[celeris/voltools.py lines 955-964 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/voltools.py#L955-L964)

The local scale: the low-pass, the ball maximum over the full scale, the solvent confidence.

<details><summary><code>celeris.localscale.estimate</code> · celeris/localscale.py:198 · 30 lines</summary>

```python
def estimate(x: torch.Tensor, apix: float, lp_a: float = LP_A, tau: float | None = None,
             n_regions: int = REGIONS, region_a: float = REGION_VOXELS * REGION_REF_A,
             exclude: torch.Tensor | None = None, binned: bool = True, kernel_a: float = 0.0,
             solvent_guard: bool = True) -> dict:
    """The local scale of map x (n^3, A per voxel apix). Returns dict(scale (n^3, [0, 1]), confidence (n^3, [0, 1]),
    full (the full-scale value), tau, k (kernel voxels across, on the estimate's grid), apix_est, solvent (mean, sd),
    lp_a). exclude: voxels left out of the solvent fit only. kernel_a: the kernel's diameter (A; 0: 2 lp_a, the
    paper's rule). solvent_guard False: confidence 1 everywhere."""
    if not lp_a > 0:
        raise ValueError("the local scale's low-pass must be positive (A)")
    x = x.float()
    n = x.shape[0]
    lpm = _lowpass(x, apix, lp_a)
    m = n
    if binned:
        m = min(n, max(16, 2 * int(math.ceil(n * apix * BIN_PER_LP / lp_a / 2))))
    xe = fourier_resize(lpm, m) if m != n else lpm
    ap = apix * n / m
    k = kernel_size(lp_a, ap) if not kernel_a or kernel_a <= 0 else kernel_size(kernel_a / 2.0, ap)
    nv = len(ball_offsets(k))
    t = tau_n(nv) if tau is None else float(tau)
    full = full_scale(xe, t, int(round(region_a / ap)), n_regions)
    if not full > 0:
        raise ValueError("the map has no positive full scale (empty or inverted map)")
    mx = max_filter_ball(xe, k)
    s = (mx / full).clamp(0, 1)
    s = _upsample(s, n).clamp(0, 1)
    conf, solv = solvent_confidence(lpm, exclude=exclude)
    c = conf(lpm) if solvent_guard else torch.ones_like(lpm)
    return dict(scale=s, confidence=c, full=full, tau=t, k=k, n_kernel=nv, apix_est=ap, solvent=solv, lp_a=lp_a)
```

</details>

[celeris/localscale.py lines 198-227 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/localscale.py#L198-L227)

The amplification factor, capped and blended with the solvent confidence.

<details><summary><code>celeris.localscale.amplify_factor</code> · celeris/localscale.py:230 · 6 lines</summary>

```python
def amplify_factor(est: dict, gamma: float = GAMMA, cap: float = CAP) -> torch.Tensor:
    """The voxel factor of amplification: C x min(S^(1/gamma - 1), cap) + 1 - C (gamma = inf: 1 / S)."""
    s, c = est["scale"], est["confidence"]
    e = -1.0 if not math.isfinite(gamma) else 1.0 / gamma - 1.0
    f = s.clamp_min(1e-6).pow(e).clamp(max=cap)
    return c * f + (1.0 - c)
```

</details>

[celeris/localscale.py lines 230-235 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/localscale.py#L230-L235)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `operation` | flip_hand | Which operation: flip_hand, resample, align, composite, shift, crop_pad, filter, invert, symmetrize, arithmetic, stats, fetch_emdb. |
| `map_path` | empty | An .mrc file instead of the map input (absolute, or relative to the project). |
| `cls` | 0 | For a map input with classes: the class (1-based); 0 takes the class with most particles. |
| `apix` | 0 | resample: the new pixel size (Å); 0: unchanged. |
| `box` | 0 | resample: the new box (px; 0: the same field of view); crop_pad: the new box. |
| `reference_path` | empty | align / arithmetic: an .mrc file instead of the reference input. |
| `check_hand` | on | align: also try the mirrored map and keep the hand that correlates better. |
| `local` | off | align: the maps are already close (a focused map and its consensus): local search only. |
| `max_angle_deg` | 10 | align: the range of the local search (degrees). |
| `mask` | empty | align: the comparison mask and the masked FSC; shift / crop_pad: the mask whose centre is used; arithmetic: where the scale is fitted; stats: values inside it. |
| `maps` | empty | align: more maps aligned onto the same reference, each into a job of its own. |
| `shift_x`, `shift_y`, `shift_z` | 0 | shift: how far the density moves along each axis (+ towards higher coordinates). |
| `shift_units` | A | shift: Å or px. |
| `shift_mode` | fourier | shift / crop_pad: fourier is an exact sub-voxel shift (periodic); roll moves whole voxels, without interpolation. |
| `centre_on` | none | shift / crop_pad: put the centre of mass (com), a mask's centre (mask) or a picked point (point) at the box centre first. |
| `centre_point` | empty | centre_on point: "x, y, z" in Å from the map's corner (picked on the map). |
| `edge_margin_a` | 10 | shift / crop_pad: warn when density above the contour comes this close (Å) to the box edge or wraps round. |
| `move_poses` | on | shift / crop_pad / align of a refinement's map: write its particles' poses moved with it; stored off for other operations and for maps with no particles behind them. |
| `filter_res_a` | 0 | filter: low-pass resolution (Å, raised-cosine edge); 0: none. |
| `bfactor` | 0 | filter: B-factor (Å²) in $\exp(-B s^2 / 4)$: negative sharpens, positive blurs. |
| `arith` | subtract | arithmetic: subtract (map − reference), add (map + reference) or match (the reference scaled to the map). |
| `arith_scale` | on | arithmetic: fit the reference's scale and offset to the map by least squares first. |
| `sym` | C1 | symmetrize: the point group you impose, in RELION's axes about the box centre. |
| `contour` | 0 | stats: the level whose enclosed volume is reported; 0: above the solvent. |
| `mass_kda` | 0 | stats: the particle's mass (kDa); the level enclosing its expected volume is reported. |
| `locals` | empty | composite: the jobs whose focused maps are stitched into the map. |
| `local_masks` | empty | composite: a mask per focused map (MaskCreate job or .mrc); empty: each job's own mask. |
| `match_scale` | on | composite: scale each focused map to the consensus over its mask first. |
| `align_locals` | off | composite: align each focused map to the consensus within its mask first (local search). |
| `halves` | on | Apply the operation to the half maps too, so the result can be sharpened or used for local resolution. |
| `emdb_id` | empty | fetch_emdb: the entry (for example 11638 or EMD-11638). |
| `scale_gamma` | 2 | amplify / attenuate: the strength; 1 changes nothing. |
| `scale_cap` | 5 | amplify: the largest factor any voxel is multiplied by. |
| `scale_lowpass_a` | 8 | local_scale / amplify / attenuate: the low-pass (Å) of the copy the scale is measured on; coarser than the map's resolution. |
| `scale_kernel_a` | 0 | local_scale / amplify / attenuate: the diameter (Å) of the region whose highest value sets a voxel's level; 0: twice `scale_lowpass_a`. |
| `solvent_guard` | on | amplify / attenuate: change each voxel in proportion to how unlikely its value is for solvent; off: the solvent's noise is changed too. |

## Reading the results

- **align**: `rotation_deg`, `shift_a`, `hand_flipped`, `score` (NCC of the low-passed maps in the mask) and
  `score_other_hand`. When the two hands score within 0.02, the comparison does not decide the hand (too low a
  resolution) and the job warns. `fsc_05_a` / `fsc_0143_a` (and the masked ones) are the FSC of the aligned map
  against the reference: a measure of agreement between two maps, not the resolution of either. It is limited by
  the worse of the two, and by real differences (a different state, a different ligand). Two maps made from the same
  particles share their noise, so their FSC overstates the agreement.
- **The hand in practice**: at a resolution where helices are resolved, a map of the wrong hand fits an atomic
  model of the right hand far worse than the mirrored map does: alpha helices turn the wrong way. After flip_hand,
  refine from the flipped map; poses of the old hand do not fit it unless they are moved ($DAD$) with `move_poses` on
  an align job.
- **resample**: a warning when the pixel size reached differs from the one asked by more than $10^{-4}$. Resampling
  never adds information: upsampling a 4 Å map to a finer pixel interpolates it exactly, it does not sharpen it.
- **composite**: `scales` (each focused map's scale to the consensus: near 1 when the maps were made alike),
  `weight_share` (the share of the box each map owns), `composite_weights.mrc` (which map wins each voxel: check that
  the masks cover what you expect) and the FSC of the composite halves next to the consensus halves. The composite's
  FSC is a mixture of the regions' resolutions; read local resolution on it rather than one number.
- **shift / crop_pad**: `edge` reports the share of density that wrapped round or ended near the edge; a wrapped
  share > 0 means the move needs a bigger box first.
- **symmetrize**: `operator_cc` per operator; any below 0.5 warns that the map does not hold that symmetry in RELION's
  axes about the box centre. Align it to the symmetry frame first, or the result averages unrelated density
  ([[Symmetry and the asymmetric unit|symmetry]]).
- **local_scale / amplify / attenuate**: the summary and the job page mark the map "modified for display";
  `scale_in_density` gives the scale's 10 / 50 / 90 % in the density (confidence above one half) and, for amplify /
  attenuate, `factor_in_density` the factors used there. A region far below the rest in the scale map is partly
  occupied or flexible, or both; the scale does not tell which, and it is not a resolution.
- `resolution_unmasked_a`: the unmasked FSC of the output halves. A map operation does not test the halves'
  independence; that is a property of the job the maps came from.

## Pitfalls

- **Symmetrising a map that is not in the symmetry frame.** The operators act about the box centre in RELION's axes
  (Cn about z, the Dn two-fold about x). A map off that frame is averaged with rotated copies of itself that do not
  match; `operator_cc` below 0.5 warns of it.
- **Deciding the hand from two maps at low resolution.** When the two hands score within 0.02, the alignment does not
  decide the hand; a model fit at a resolution where helices are resolved does.
- **Moving a map without its poses.** A shifted or re-boxed map whose particles kept their old poses no longer
  matches them; keep `move_poses` on for a refinement's map.
- **Reading resolution into an alignment FSC.** The FSC of two aligned maps measures their agreement, and maps made
  from the same particles share noise.
- **Using an amplified map for anything but viewing.** It adds no information. In tests on public data sets with
  independent models, amplified maps gave no gain over global or local sharpening in per-residue agreement with the
  model, amplified alignment references lowered the map-model FSC, model refinement into an amplified half map fitted
  the other half no better, and docking weak-region chains found the same placements. Amplifying a sharpened map can
  also carry model-like content past the data's resolution. Refine, sharpen, measure the FSC, the local resolution
  and the model's fit on the input map.
- **Trusting the solvent guard everywhere.** It works per value: a solvent voxel whose value is also common at the
  faint edges of the density is changed in part, so some noise far from the particle is raised too. Judge weak
  density against the solvent around it in the same map.
