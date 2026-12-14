# Extract tilt stacks: particles as stacks of 2D images

## In plain words

After the proteins have been found in a three-dimensional picture of a cell, one could cut them out of that picture.
But it is already a blurred mixture of all the photographs taken while tilting the sample.

This step goes back to the photographs. For each protein it works out where it appears in every one of them, cuts out
a small square there, and keeps the squares together as a set. Each square can then be corrected for its own focus,
and the later photographs, in which the protein is already damaged by the electrons, can count less. Keeping the
photographs apart is what makes fine detail possible later.

## The problem

*Extract tilt stacks* (TomoExtract) cuts every picked particle out of every tilt image it is seen in, at its
projected position, multiplies each cut-out by the CTF at the particle's own depth and by the tilt's dose weight, and
keeps the images of one particle as a 2D stack. These are RELION's **pseudo-subtomograms** (Zivanov et al. 2022) in
RELION 5's `--stack2d` form: the 3D jobs ([[Subtomogram reconstruction and refinement on tilt stacks|tomorefine]], [[Per-tilt CTF refinement and tilt polishing|tomoctfrefine]]) work on them, not on the tomogram. The
job's stacks match RELION 5's extraction output (relion_tomo_subtomo `--stack2d`, Burt et al. 2024), grey scale
included, so that RELION 5 can refine from the job's `relion/` folder as it is (with `layout` relion, one stack file per
particle). With `layout` series (one stack per tilt series) the job writes no `relion/` folder: RELION 5 reads a 2D-stack
particle's whole file, and a stack name with an index (`n@stack`) selects a single image, so the particles of a series
stack cannot be named in a particles STAR file. An **Export particles** job (or the Python and MCP export) then cuts
each particle's frames into its own stack, in the series stack's precision and after a disk check, and writes the
RELION 5 files from one snapshot of the job's tables. The job is marked experimental in the dashboard.

Averaging subtomograms cut from a tomogram throws information away: the tomogram was binned, its tilts were
summed with one CTF per image although the defocus changes with depth, and every tilt counts the same although late
tilts carry little high-resolution signal. Keeping each particle's tilt images separate keeps all of it: each image
can get its own CTF (at the particle's depth), its own dose weight and later its own shift, and the 3D reconstruction
weights them properly. What the extraction has to get right is the bookkeeping: where in each tilt the particle is,
at what defocus, how damaged, and in which tilts it is visible at all.

## The idea in simple terms

Instead of cutting a small cube out of the blurred, stretched tomogram, go back to the original photographs. For each
particle, work out where it appears in every tilt image, cut a small square there, and keep the squares together as
that particle's stack. Each square can then be treated by what is known about its own tilt: its defocus at the
particle's height, how much dose the specimen had already received, and later a correction of its position. The
picture leaves out the CTF's delocalisation, which is why each square is cut larger than the particle and cropped after
the CTF is applied.

## The model

For particle $p$ at $X$ (Å, alignment frame) and an enabled tilt $t$ with matrix $A_t$ and shift $s_t$:

$$x_{pt} = \left[ A_t X \right]_{xy} + s_t + d_t(x_{pt}) \qquad z_{pt} = \left[ A_t X \right]_z$$

the position in the tilt image (Å from the image centre) and the depth along the beam; $d_t$ is the tilt's image
warp, if a [[Per-tilt CTF refinement and tilt polishing|tomoctfrefine]] (TomoPolish) fitted one, plus the refinement's own per-image shifts when re-extracting
from a refinement with local motion (`local_shifts`). The defocus at the particle follows RELION 5's tilt-series
convention and its defocus handedness (Burt et al. 2024):

$$U_{pt} = U_t + h\, z_{pt} \qquad V_{pt} = V_t + h\, z_{pt}$$

with $h$ the hand. $U_t$ is here the defocus of the tomogram origin $X = 0$, which projects to the tilt's shift
$s_t$. A strip fit of TomoMotionCtf measures the specimen at the image centre instead; for a series recorded so
(`ctf_at`, jobs made since the record exists) the origin's defocus is the fitted one plus the camera-height
difference between the two points, $h \tan\theta_t$ times the shift across the tilt axis (300 Å at 60° for 173 Å;
`tomo_io.ctf_origin_offset`). A RELION star's values are read as the origin's, as RELION reads them. The image is cut, Fourier-cropped to the binned box, shifted to the box centre, and multiplied in
Fourier space by

$$W_{pt}(k) = \pm\, c_{pt}(k)\, a_t\, \exp\left(-\frac{N_t}{2 N_e(k)}\right)$$

($c$ the CTF in RELION's convention, $a_t$ the tilt's amplitude scale, 1 when none was fitted, $N_t$ the tilt's
pre-exposure and $N_e$ the critical exposure of Grant and Grigorieff (2015); the sign -1 makes particles white, RELION's
default). A premultiplied image is therefore $x = W^2 P + W n$ for projection $P$ and noise $n$: the 3D jobs
use exactly that ([[Subtomogram reconstruction and refinement on tilt stacks|tomorefine]]).

A particle is **visible** in a tilt when its whole crop window (bin x crop / 2 tilt-image pixels around it) lies
inside the image and the tilt's pre-exposure is at most `max_dose`; it is kept when it is visible in at least
`min_frames` tilts.

**Half sets** come with the picks and are kept by every later job: the picks' own (RELION's rlnRandomSubset, a
refinement's halves, or those [[Pick in tomograms: template matching, spheres, filaments and a learned picker|tomopick]] gave each pick when it first made it). For picks without them they are decided
here: for sphere picks by object, so that particles of one membrane stay in one half; otherwise the two halves of the
series in $x$. Neighbouring particles share background pixels in every tilt, so a random split would put the same noise
into both half maps. An object holding more than two thirds of a series' picks (touching vesicles joined into one) is
cut by a plane through the median of its picks along its longest extent, so that only the particles near the cut have
neighbours in the other half. Picks that carry RELION's random subsets keep them.

## A worked example

On the RELION 5 tutorial data (EMPIAR-10164, tilt images of 1.35 Å per pixel), the defaults `bin` 6, `box` 192 and
`crop` 96 give 8.1 Å pixels, a 1,555 Å square cut and CTF-multiplied, and a 778 Å stack image. The CTF moves the signal
of resolution $d$ sideways by $\lambda \Delta f / d$; at 4 µm defocus and the binned Nyquist resolution of 16.2 Å that is
$0.0197 \cdot 40000 / 16.2$ = 49 Å, well inside the margin between box and crop. A particle is visible in a tilt only
when the whole crop window, 6 × 96 / 2 = 288 tilt-image pixels (389 Å) either side of it, lies inside the image.

The dose weight of a tilt recorded after 50 e/Å² (`max_dose`) is $\exp(-50 / 2N_e)$: with $N_e$ = 14.1 e/Å² at 10 Å it
is 0.17, with $N_e$ = 38.7 e/Å² at 20 Å it is 0.52. Late tilts keep their low-resolution signal and lose their fine
detail, and the 3D jobs weight them accordingly.

## The algorithm

Per tilt series (the picks' own, or the `tilts` input: a newer alignment, a corrected series):

1. Project every pick into every enabled tilt; add the warp and per-image shifts; depths; visibility; per-particle
   CTF (defocus at depth, angle, scale, and a per-tilt B-factor if one was fitted).
2. Per tilt image (on the GPU), for the particles that see it:
   1. a square of bin x box tilt-image pixels around the rounded position (halves rounded away from zero, as RELION;
      pixels past the border repeated);
   2. its FFT with the origin at the square's centre, Fourier-cropped to box (exact binning);
   3. the sub-pixel rest of the position moved to the box centre by a phase ramp;
   4. multiplied by $\pm w$, $w$ = CTF x dose weight (or just the sign, with `premultiply_ctf` off); `ctf` sets the
      CTF in $w$: fitted (the tilt's fitted CTF), flip ($\mathrm{sign}(\mathrm{CTF})$ x scale), none (the dose weight
      alone). The defocus is $U_t + h\,z$ at the particle's depth $z$, with the hand $h$ of the tilt series unless
      `hand` sets +1 or -1;
   5. back to real space, divided by the binning (RELION's grey scale);
   6. the mean of the pixels outside the crop circle subtracted, a soft circle (5-pixel cosine edge) of the crop
      diameter applied, and the central crop x crop pixels kept.
3. Write each particle's stack (one file per particle, `layout` relion, or one per series), the particle table
   (positions, poses, priors, half set, tilts seen) and the per-image table (tilt, position, depth, defocus, dose,
   scale), and RELION's particles.star / optimisation_set.star / tomograms.star.

## In the code

Projection of the 3D picks into the tilts, in tilt-image pixels, with their depths:

<details><summary><code>celeris.tomo_extract.project_px</code> · celeris/tomo_extract.py:91 · 8 lines</summary>

```python
def project_px(A: np.ndarray, shifts_a: np.ndarray, X: np.ndarray, apix: float, shape: tuple[int, int]):
    """Positions (T, P, 2) in tilt-image pixels (x = column, y = row; image centre at n // 2) and depths (T, P) Å of
    points X (P, 3) Å in tilts A (T, 3, 3), shifts (T, 2) Å; shape = (ny, nx) of the tilt images."""
    q = np.einsum("tij,pj->tpi", np.asarray(A, np.float64), np.asarray(X, np.float64))
    xy = (q[..., :2] + np.asarray(shifts_a, np.float64)[:, None, :]) / apix
    xy[..., 0] += shape[1] // 2
    xy[..., 1] += shape[0] // 2
    return xy, q[..., 2]
```

</details>

[celeris/tomo_extract.py lines 91-98 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_extract.py#L91-L98)

The per-series plan: warp and per-image shifts added (`d`), visibility, the defocus at depth `du + hand * depth`.

<details><summary><code>celeris.tomo_extract.plan_series</code> · celeris/tomo_extract.py:346 · 38 lines</summary>

```python
def plan_series(ts_set, ts: int, X: np.ndarray, apix: float, shape: tuple, g: ExtractGeometry, max_dose: float,
                min_frames: int, image_shifts: np.ndarray | None = None, hand=None) -> SeriesPlan:
    """Projected positions, depths, visibility and per-particle CTF of the points X (P, 3) Å in a series. Each
    position is moved by the tilt series' image warp (tomo_warp: TomoPolish fields) and by image_shifts (T, P, 2) Å
    (a refinement's per-image shifts) when given; plan.shift holds the sum (T, P, 2) Å. hand: TomoExtract's
    override (auto / +1 / -1; None: the series' own)."""
    from .tomo_warp import warp_shifts
    ser = ts_set.series[ts]
    rows, A, sh = ts_set.geometry(ts)
    xy, depth = project_px(A, sh, X, apix, shape)
    d = warp_shifts(ts_set, rows, xy, shape)
    if image_shifts is not None:
        d = d + np.asarray(image_shifts, np.float64)
    xy = xy + d / apix
    pre = np.asarray(ts_set.tilts["pre_exposure"], np.float64)[rows]
    vis = visible(xy, shape, g.bin * g.out_box / 2.0, pre, max_dose)
    keep = vis.sum(0) >= max(1, min_frames)
    hand = hand_of(ser, hand)
    if ser.get("ctf"):
        from .tomo_io import ctf_origin_offset
        from .tomo_reconstruct import tilts_without_ctf
        bad = tilts_without_ctf(ts_set, rows) & vis[:, keep].any(1)     # (the tilts a kept particle is cut from)
        if bad.any() and g.ctf != "none" and g.premultiply:   # (premultiplied: NaN images. ctf none or premultiply
            #                                 off: the images do not use the CTF and are cut as before - the NaN
            #                                 defocus stays in its columns; TomoCtfRefine refuses such stacks)
            raise ValueError(f"{ser.get('name')}: {int(bad.sum())} tilts used have no CTF values (tilt angles "
                             f"{', '.join(f'{a:g}' for a in np.asarray(ts_set.tilts['tilt_deg'])[rows][bad][:6])}): "
                             f"leave them out (TomoAlign exclude) or give their defocus")
        d0 = ctf_origin_offset(ser, A, sh, hand)[:, None]      # (a strip fit's defocus: the image centre's)
        du = ts_set.column("defocus_u")[rows][:, None] + d0 + hand * depth
        dv = ts_set.column("defocus_v")[rows][:, None] + d0 + hand * depth
        ang = np.broadcast_to(ts_set.column("defocus_angle")[rows][:, None], du.shape)
    else:
        du = dv = ang = np.full(depth.shape, np.nan)
    sc = np.broadcast_to(ctf_scale(ts_set, rows)[:, None], du.shape)
    bf = np.broadcast_to(np.nan_to_num(ts_set.column("ctf_bfactor", default=0.0)[rows])[:, None], du.shape)
    ctf = np.stack([du, dv, ang, sc, bf], -1)
    return SeriesPlan(rows, keep, vis[:, keep], xy[:, keep], depth[:, keep], ctf[:, keep], pre, shape, apix, d[:, keep])
```

</details>

[celeris/tomo_extract.py lines 346-383 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_extract.py#L346-L383)

One tilt's particles: look for the rounded `origin`, the sub-pixel `frac` and its phase ramp, the CTF on the binned
box `ctf_2d(..., ky * sb, kx * sb, sb * apix_b)` (frequencies in cycles per box), the division by the binning and the circle crop.

<details><summary><code>celeris.tomo_extract.extract_tilt</code> · celeris/tomo_extract.py:244 · 75 lines</summary>

```python
def extract_tilt(img: torch.Tensor, xy_px: np.ndarray, apix: float, g: ExtractGeometry, ctf: np.ndarray | None = None,
                 optics: Optics | None = None, dose: float = 0.0, chunk: int = 0) -> torch.Tensor:
    """Particle images (P, crop, crop) float32 on img's device cut from one tilt image (ny, nx) at positions xy_px
    (P, 2) (tilt-image pixels, x = column). ctf (P, 4): defocus U, V (Å), angle (deg), scale per particle (None or
    premultiply off: no CTF; a fifth column: a B-factor, Å^2); dose: the tilt's pre-exposure (e/Å^2) for the dose
    weight; chunk: particles per batch (0: from the free memory)."""
    dev = img.device
    C, B, S = g.out_box, int(g.box), g.big
    if S < 1:
        raise ValueError(f"bin {g.bin:g} x box {B} rounds to an empty square")
    pos = np.asarray(xy_px, np.float64).reshape(-1, 2)
    P = len(pos)
    if P == 0:
        return torch.zeros((0, C, C), dtype=torch.float32, device=dev)
    plane = img.float()
    ny, nx = plane.shape
    # the tilt-image pixel nearest each position (halves away from zero) sits at index S // 2 of the square
    near = np.sign(pos) * np.floor(np.abs(pos) + 0.5)
    # where the exact position lands in the binned box (pixel j of the binned box = S-box coordinate j S / B), and
    # the translation (binned pixels) that brings it to the centre pixel B // 2
    lands = (S // 2 + (pos - near)) * (B / S)
    move = (B // 2) - lands                                                   # (P, 2): x, y
    sgn = -1.0 if g.invert else 1.0
    fy, fx = freqs(B, dev)
    pix_b = float(apix) * float(g.bin)                                        # Å per binned pixel
    box_a = B * pix_b
    if g.premultiply and ctf is not None and optics is not None:
        tab = np.asarray(ctf, np.float64).reshape(P, -1)
        bfac = tab[:, 4] if tab.shape[1] > 4 else np.zeros(P)
        par = np.zeros((P, 6), np.float64)
        par[:, 0], par[:, 1], par[:, 2], par[:, 5] = tab[:, 0], tab[:, 1], tab[:, 2], tab[:, 3]
        par[:, 4] = np.nan_to_num(bfac)
        par_t = torch.as_tensor(par, dtype=torch.float32, device=dev)
        has_bf = bool(np.any(par[:, 4] != 0))
        opt_w = ctf_optics(optics, g.ctf)                                     # the mode's CTF factor
        kmag = torch.sqrt(fy[:, None] ** 2 + fx[None, :] ** 2) / box_a
        dw = dose_weight(kmag, torch.tensor([float(dose)], device=dev), optics.voltage_kv)[0]
        common = sgn * dw                                                     # sign x dose weight (B, B//2+1)
    else:
        par_t = common = None                                                 # the sign alone
    out = torch.empty((P, C, C), dtype=torch.float32, device=dev)
    if chunk <= 0:
        per = S * S * 4 * 8 + B * B * 4 * 8                                  # bytes per particle, with room
        chunk = max(1, int(gpu_free(dev) // (2 * per))) if gpu.is_gpu(dev) else 64
    if g.circle_crop:
        disc, rim = soft_circle(B, C / 2.0, EDGE_FALLOFF, dev)
        rim = rim if bool(rim.any()) else None                                # (a box with no pixel past the radius)
    lo = B // 2 - C // 2
    ar = torch.arange(S, device=dev)
    for a in range(0, P, chunk):
        b = min(P, a + chunk)
        n0 = torch.as_tensor(near[a:b] - S // 2, dtype=torch.long, device=dev)            # first column / row
        cols = (n0[:, 0:1] + ar[None, :]).clamp_(0, nx - 1)                    # edge pixels repeated past the border
        rows = (n0[:, 1:2] + ar[None, :]).clamp_(0, ny - 1)
        sq = plane[rows[:, :, None], cols[:, None, :]]                         # (n, S, S)
        spec = torch.fft.rfft2(sq, norm="forward")
        if S > B:
            spec = crop_half(spec, B, B)
        elif S < B:                                                           # bin < 1: zero-padded spectrum
            spec = ft_resize(spec, B)
        d = torch.as_tensor(move[a:b], dtype=torch.float32, device=dev)
        ph = -2.0 * math.pi * (fx[None, None, :] * d[:, 0, None, None] + fy[None, :, None] * d[:, 1, None, None]) / B
        spec = spec * torch.polar(torch.ones_like(ph), ph)
        if par_t is not None:
            c = ctf_2d(par_t[a:b], opt_w, fy, fx, box_a, bfactor=has_bf)
            spec = spec * (c * common)
        else:
            spec = spec * sgn
        x = torch.fft.irfft2(spec, s=(B, B), norm="forward") / float(g.bin)
        if g.circle_crop:
            if rim is not None:
                x = x - x[:, rim].mean(1)[:, None, None]
            x = x * disc
        out[a:b] = x[:, lo:lo + C, lo:lo + C]
    return out
```

</details>

[celeris/tomo_extract.py lines 244-318 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_extract.py#L244-L318)

The dose weight (shared by the reconstruction, the 3D jobs and the per-tilt fits):

<details><summary><code>celeris.tomo_extract.dose_weight</code> · celeris/tomo_extract.py:116 · 12 lines</summary>

```python
def dose_weight(k: torch.Tensor, dose: torch.Tensor, kv: float = 300.0) -> torch.Tensor:
    """Grant & Grigorieff dose weights exp(-dose / (2 Ne(k))) for frequencies k (1/Å) and doses (n,) -> (n, *k); Ne
    x preprocess.exposure_voltage_factor(kv) (beta^2 ratio to 300 kV: 0.802 at 200, 0.571 at 120; as preprocess and
    tomo_reconstruct; RELION's tomography weights have no voltage term, so 300 kV data stay RELION-exact). dose = the
    tilt's pre-exposure, RELION's convention everywhere (extraction, refinement, CTF fits, tomograms)."""
    from .preprocess import exposure_voltage_factor
    ne = DOSE_A * k.clamp_min(1e-12) ** DOSE_B + DOSE_C
    f = exposure_voltage_factor(kv)
    if f != 1.0:
        ne = f * ne
    w = torch.exp(-0.5 * dose.reshape(-1, *([1] * k.dim())) / ne)
    return torch.where(k == 0, torch.ones_like(w), w)
```

</details>

[celeris/tomo_extract.py lines 116-127 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_extract.py#L116-L127)

The half sets:

<details><summary><code>celeris.tomo_extract._subsets</code> · celeris/tomo_extract.py:618 · 18 lines</summary>

```python
def _subsets(cols: dict, regroup_spheres: bool = False) -> np.ndarray:
    """Gold-standard halves: the picks' own (RELION rlnRandomSubset, a refinement's halves; spheres: by object,
    `tomo_pick.sphere_halves`), else the two x-halves of the series (neighbouring particles share background: never
    split them randomly). regroup_spheres: the halves of a spheres pick made again by object (picks made before
    sphere_halves split by sphere id alone: two shells fitted to one vesicle could land in different halves, the same
    membrane images in both half maps)."""
    from .tomo_pick import sphere_halves
    sph = np.asarray(cols["sphere"])
    has_spheres = len(sph) and (sph >= 0).all()
    if regroup_spheres and has_spheres:
        return sphere_halves(np.c_[cols["x_a"], cols["y_a"], cols["z_a"]], sph)
    sub = np.asarray(cols["subset"], np.int8)
    if len(sub) and (sub > 0).all():
        return sub
    if has_spheres:
        return sphere_halves(np.c_[cols["x_a"], cols["y_a"], cols["z_a"]], sph)
    from .tomo_pick import x_halves
    return x_halves(cols["x_a"], cols.get("uid"))
```

</details>

[celeris/tomo_extract.py lines 618-635 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomo_extract.py#L618-L635)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `bin` | 6 | Output pixel = bin × the tilt images' pixel. RELION 5's tutorial goes from 6 (first map) to 2, then 1. |
| `box` | 192 | Area cut and CTF-multiplied (binned pixels). It must hold the CTF's delocalisation at the tilts' defocus, not only the particle. |
| `crop` | 96 | Output size after the CTF (0: the box). The CTF multiplication refocuses part of the delocalised signal ($c^2 = (1 - \cos 2\chi)/2$ has a focused constant part), so it runs on the larger box; the crop keeps what landed near the centre. |
| `max_dose` | 50 | Tilts with more pre-exposure (e/Å²) are left out (0: all); late tilts add mostly noise. |
| `min_frames` | 1 | Particles seen in fewer tilts are dropped. |
| `premultiply_ctf` | on | Multiply by the CTF and dose weight (RELION 5's stacks are; the 3D jobs require it). |
| `ctf` | fitted | The CTF in the weight: fitted, flip (its sign only) or none (the dose weight alone). The 3D jobs rebuild the same weight, so a map from flip or none stacks is not CTF-corrected; [Per-tilt CTF refinement and tilt polishing](tomoctfrefine) refuses such stacks. |
| `hand` | auto | The defocus gradient with depth: auto (each series' own; RELION's -1 unless the series says otherwise), +1 or -1. The wrong hand puts the far side of a thick sample at the wrong defocus; comparing both tests the hand. |
| `invert` | on | White particles (off: dark, as recorded). |
| `circle_crop` | on | A soft circle of the crop diameter, with the background mean outside it subtracted. |
| `local_shifts` | on | Picks from a refinement with local motion, or tilts from a polishing with per-particle motion: each tilt image cut at its own position. |
| `include_dropped` | on | Picks from a refinement that left its worst-fitting particles out of the map (`drop_frac`): those particles are cut again too, at their last poses, so that the next refinement chooses afresh from all of them. Off, each refinement with `drop_frac` removes a further share (a re-cut refined with 0.2 again kept 15,417 of about 19,000 particles). Duplicates stay out either way. Jobs made before this setting cut only the used particles. |
| `layout` | relion | One stack per particle (RELION reads the job as it is) or one per series (far fewer files). |
| `dtype` | float16 | Stacks on disk: float16 or float32. |
| `gpus` | auto | auto: one free GPU; "all", "any:n" or a list share the series among GPUs. |
| `erase_gold` | off | auto: the gold disks marked by [Reconstruct tomograms: weighted back-projection](tomoreconstruct) filled with the same noise. Off because erasing also takes the particle signal under each disk, while the beads, at a different place relative to each particle, average out. |

## Reading the results

- **`frames_mean`** (tilts per particle): close to the number of tilts under `max_dose` in the middle of the field,
  fewer near the edges, where high tilts move the particle out of the image.
- **`ctf` flip / none** (summary `ctf`, a warning): a test of the CTF, not a better map. A map from fitted stacks that
  is not better than from flip / none ones at a resolution says the fitted CTF adds no information there (defocus,
  hand or astigmatism off, or no signal); fitted should win wherever the CTF's oscillations are resolved.
- **The stacks figure** shows a few particles' tilt images. Premultiplied images look like CTF-filtered noise with
  rings of the CTF in their spectra; that is how they should look. Particles should sit in the box centre in every
  tilt; a drift with tilt angle means the alignment or the hand is off.
- **Scale**: the amplitude scale is 1 when the tilt series has none, as in RELION; no cos(tilt) factor is applied.
- **Re-extraction**: with a [[Subtomogram reconstruction and refinement on tilt stacks|tomorefine]] job as picks, the job cuts again at the refined positions $X - M_s o$ and
  poses, for example at a finer binning; with a [[Per-tilt CTF refinement and tilt polishing|tomoctfrefine]] job as tilts, it cuts with the corrected defocus,
  shifts and warp. On EMPIAR-10164, cutting again at a refinement's local shifts gave 3.81 Å, against 3.84 Å without
  them.
- **Half sets**: the summary gives both halves' particle counts (`halves`) and warns when the smaller is less than half
  the larger, naming the most unequal series.

## Pitfalls

- **A box too small for the defocus.** The CTF's delocalised signal must fit in `box`; at high defocus and fine pixels
  raise it.
- **The wrong hand.** Thick samples then have their far side at the wrong defocus; extract with both hands and compare
  the refined maps.
- **flip or none stacks** are a test of the CTF, not a better map; a fitted map that is no better than them means the
  fitted CTF adds nothing at that resolution.
- **Random half sets on crowded picks** would share background between halves; let the job split by object.

## References

1. Zivanov J, Otón J, Ke Z, von Kügelgen A, Pyle E, Qu K, Morado D, Castaño-Díez D, Zanetti G, Bharat TA, et al. (2022) A Bayesian approach to single-particle electron cryo-tomography in RELION-4.0. *eLife* 11:e83724. [doi:10.7554/eLife.83724](https://doi.org/10.7554/eLife.83724)
2. Burt A, Toader B, Warshamanage R, von Kügelgen A, Pyle E, Zivanov J, Kimanius D, Bharat TAM, Scheres SHW (2024) An image processing pipeline for electron cryo-tomography in RELION-5. *FEBS Open Bio* 14:1788-1804. [doi:10.1002/2211-5463.13873](https://doi.org/10.1002/2211-5463.13873)
3. Grant T, Grigorieff N (2015) Measuring the optimal exposure for single particle cryo-EM using a 2.6 Å reconstruction of rotavirus VP6. *eLife* 4:e06980. [doi:10.7554/eLife.06980](https://doi.org/10.7554/eLife.06980)
