# Extract: cutting particle images out of the micrographs

## In plain words

Once the particles are found, each is cut out of the micrograph as a small square picture. From here on the program
works with this stack of small pictures and no longer with the large ones.

Two choices matter. The first is the size of the square. It must be clearly larger than the protein, because taking
the picture out of focus spreads the fine detail beyond the protein's outline ([[The contrast transfer function|ctf]]). The second is how finely the
picture is stored. Small, coarse pictures make the first rounds of sorting fast, and the full detail is needed only
for the final map. It is normal to extract twice: coarse first, and fine once the good particles are known.

## The problem

*Extract particles* (Extract) cuts a box around every kept pick of a picking job ([[Pick and ManualPick: finding particles on micrographs|pick]], [[DeepPick: learned particle picking|deeppick]],
[[TemplateMatch: high-resolution 2D template matching|templatematch]], [[Filaments: tracing, drawing and learning filaments|filaments]]), centres it to a fraction of a pixel, optionally bins it by Fourier cropping, makes
the protein white and normalises it on the background. The result is a particle stack plus a table (position,
defocus, score, filament columns) that every 2D and 3D job reads. It can also re-extract the particles of a 2D or 3D
alignment at their *aligned* centres. Two numbers decide most of what comes after: the box size and the pixel size.

A particle's image is not confined to the particle. The CTF spreads every point of the object into rings
([[The contrast transfer function|ctf]]): in real space, signal at resolution $d$ is displaced sideways by about $\lambda \Delta f / d$. A box that
holds only the particle cuts that spread signal off at high resolution, and the lost part cannot be recovered by any
later CTF correction. A box much larger than needed costs memory and time in every later job (3D volumes grow as the
cube of the box) and, on crowded micrographs, brings neighbours in. Binning trades resolution (Nyquist $2 \times$ the
pixel size) for speed, which is right for early 2D and ab initio work and wrong for the final refinement.

## The idea in simple terms

Out of focus, a sharp point becomes a set of faint rings, like the ripples around a pebble dropped into water: the
finer the detail, the wider its rings spread. To keep the fine detail of a particle, the box must hold those rings
too, not only the particle. The box is cut a little larger than the particle plus the spread of the finest detail you
want to keep, and the image is then scaled so that its noise, measured in the empty ring around the particle, has a
standard deviation of one. The picture leaves out that the spread depends on defocus and resolution (the next section
gives the formula), and that a larger box also takes in neighbouring particles.

## The model

**Box size.** For a particle of longest dimension $L$ (`particle_a`; 0 means 1.3 times the picker's diameter, which
is the short dimension), the automatic box edge in Å is

$$B = \max\left(1.5 L,\ L + \frac{2 \lambda \Delta f}{d}\right)$$

with $\Delta f$ the 90th percentile of the fitted micrographs' defocus (the larger of the two axes), at most 2 µm (2 µm
until 30 micrographs are fitted), and $d$ = `box_res_a` (5 Å): the particle plus its CTF-delocalised signal up to $d$ on both
sides ($\lambda$ the electron wavelength, [[The contrast transfer function|ctf]]). At 300 kV ($\lambda$ = 0.0197 Å) and 2 µm the delocalisation term is about 158 Å, so a 160 Å particle gets a box of
about 318 Å. The box in micrograph pixels is the next FFT-friendly even size ($2^a 3^b 5^c$). With a negative-stain job
without CTF (`ctf` none) nothing is delocalised and the box is 1.5 $L$.

The measured cost of a small box at about 3 Å: on beta-galactosidase (EMPIAR-10204) Refine3D reached 2.99 Å instead
of 3.03 Å (corrected FSC at 0.143) when the box grew from 212 to 283 Å. On crowded micrographs a larger box was
neutral to worse (INX-6, EMPIAR-10291, 296 to 394 Å: the neighbours came in). The automatic box is a balance; the
Extract job warns when its box is under 1.5 times the particle.

**Fourier cropping.** A box of $n$ pixels at pixel size $a$, Fourier-cropped to $m < n$ pixels, has pixel size
$a\, n / m$ exactly: keeping the low frequencies of the spectrum (rows $0 \ldots \lceil m/2 \rceil - 1$ and the last
$\lfloor m/2 \rfloor$, columns up to $m/2$) is exact downsampling, with no aliasing and no interpolation blur
([[Fourier transforms, sampling and filters|fourier]]). `raw_box` is $n$ (micrograph pixels), `box_px` is $m$; the particles' pixel size follows.

**Sub-pixel centring.** A pick at $(x, y)$ Å lies between pixels. The box is cut at the nearest pixel and moved by the
remaining fraction $(\delta_x, \delta_y)$ by a phase ramp,

$$P(\mathbf{k}) \leftarrow P(\mathbf{k})\, e^{2\pi i\, (k_x \delta_x + k_y \delta_y)}$$

before cropping, so no pick is left off-centre by up to half a pixel.

**Contrast and normalisation.** The images are not CTF-corrected or phase-flipped: every later job models the CTF
itself. Dark particles (cryo-EM) are inverted so the protein is white. Each image is set to zero mean and unit
standard deviation over its *background*: the pixels farther than 0.55 times the pick diameter from the centre (and
always those beyond 0.9 of the box radius),

$$x \leftarrow \frac{x - \mu_{bg}}{\sigma_{bg}}$$

so the noise level, not the particle, sets the scale. With `junk_mask` on, only the ring's ice pixels (by the region
map) are used where they are at least 30 % of the ring. Filament segments are normalised on the background beside the
tube (more than 0.6 width from the axis, inside the box's inscribed circle), because a ring around the box centre
would hold the filament itself where it leaves the box.

**Per-particle defocus.** When the MotionCtf job applied a local-defocus plane to a micrograph, each particle gets the
micrograph's defocus plus the plane at its position; otherwise the micrograph's. A phase plate's shift is carried too.

**CTF refocusing (experimental).** With `refocus` 2 or 3, each particle is cut in a window of 2 or 3 times the box,
normalised there, multiplied by its CTF, and only the centre box is stored. The product $c^2 s$ holds a part of the
signal that lies on the particle whatever the defocus, so a compact box keeps signal that the CTF had spread beyond it
([[The contrast transfer function|ctf]]). The CTF in the product is the one the particle's table row gets. For an extraction from picks it is the
MotionCtf job's, as above. For an extraction from the particles of a refinement, a CtfRefine or a Polish job
(re-centred on them, or a Select job's particles), it is each particle's own refined defocus, astigmatism and phase
shift; a particle without a refined value takes the MotionCtf job's. A CTF B-factor and scale, where the particles
carry them, are copied into the table and applied by the later jobs, not multiplied into the image. Because the CTF is
part of the stored image, jobs with an image model of their own (CtfRefine, Subtract and others) do not take refocused
particles: extract with `refocus` 0, refine and run CtfRefine or Polish on those particles, then extract again with
`refocus` from them. Particles whose images CtfRefine corrects for beam tilt, trefoil, magnification or even
aberrations are refused, because the window is cut from the uncorrected micrograph and those corrections would be
lost.

**Re-centring.** A 2D or 3D alignment models each particle as its class or map shifted by $t$ inside the box, so the
particle's true centre is the old box centre plus $t$. Re-extracting at $c + t$ puts the particle in the middle of the
new box (needed before a larger box or a finer pixel size, where an off-centre particle wastes the box). Particles
whose new centres (or picked centres) come closer than `dedup_a` keep only the best-scoring one: two picks of one
particle converge on the same centre. The default is the duplicate distance every 3D job uses: half the pick diameter,
half the pick spacing for TemplateMatch picks, half the segment step for filaments. Re-centred particles whose new
centre lies outside the micrograph are not extracted; a window that only partly leaves the micrograph is filled by
reflection, as for any pick near the edge.

## A worked example

A particle 160 Å long, picked on micrographs of 1.0 Å per pixel at 300 kV whose 90th percentile defocus is 2 µm or
more: the automatic box is
$\max(240, 160 + 158)$ = 318 Å, which becomes 320 pixels, the next even size of the form $2^a 3^b 5^c$. For a first 2D
classification `box_px` 160 crops it to 2.0 Å per pixel (Nyquist 4.0 Å), a quarter of the pixels and of the memory.
For the final refinement the same picks, re-centred, are extracted again without cropping: 1.0 Å per pixel, Nyquist
2.0 Å. Aiming at 3 Å, `box_res_a` 3 gives a box of 450 pixels, because the spread at 3 Å is
$2 \cdot 0.0197 \cdot 20000 / 3$ = 263 Å.

Figure 1 shows why. A small protein (adenylate kinase, about 60 Å, from PDB 1AKE) imaged at 2 µm defocus, without
noise and low-passed to about 4 Å, rings far beyond its edge (left); the automatic box of 240 Å holds those rings.
Phase flipping (middle) gathers much of the signal back onto the particle, but not what the CTF's zeros removed. The
right panel is the automatic box against particle size: for small particles the spread dominates, and the box grows
with defocus more than with the particle.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/extract-box.png"><img src="figures/extract-box.light.png" alt="Figure 1" width="100%"></picture>

*Figure 1.* Left: the projection of a 60 Å particle imaged at 300 kV and 2 µm defocus (noise-free, low-passed to about 4 Å) in its automatic box of 240 Å, with the particle and the start of the background ring on which the image is normalised. Middle: the same image phase-flipped. Right: the automatic box edge from `celeris.picking.box_for` against the particle's longest dimension, for 1, 2 and 3 µm defocus and signal up to 5 Å; the dashed line is the lower limit of 1.5 times the particle.


## The algorithm

1. Fix the boxes when the job is made (or when its Pick job gets a diameter): `raw_box` or the automatic box, `box_px`
   or no binning, the pixel size from them.
2. Per micrograph: the picking job's kept picks (only a Select's particles with `select`; only micrographs within the
   MotionCtf panel's limits with `micrograph_limits` panel), or, with `recenter`, the aligned particles' new centres
   de-duplicated.
3. Gather all boxes of a chunk from the dose-weighted micrograph (reflect-padded at the edges) in one indexed read.
4. FFT, sub-pixel phase shift, Fourier crop to `box_px`, inverse FFT, invert for dark particles.
5. Normalise on the background (filaments: beside the tube).
6. Write the stack (float16 by default) and the particles' rows: position, pick position, score, local standard
   deviation, defocus columns, phase shift, filament columns; optionally RELION / cryoSPARC files at the end.

## In the code

The automatic box from the particle and its CTF delocalisation:

<details><summary><code>celeris.picking.box_for</code> · celeris/picking.py:42 · 5 lines</summary>

```python
def box_for(particle_a: float, defocus_a: float, res_a: float = 4.0, wavelength_a: float = 0.0197) -> float:
    """Box edge (A) that holds the particle and its CTF-delocalised signal up to res_a: a point of the particle
    spreads by lambda * defocus / d at resolution d, on both sides; at least 1.5 x the particle.
    T20S (150 A long, 1.7 um defocus, 4 A): 320 A."""
    return max(1.5 * particle_a, particle_a + 2 * wavelength_a * defocus_a / res_a)
```

</details>

[celeris/picking.py lines 42-46 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/picking.py#L42-L46)

The job's box arithmetic in pixels (the Extract form runs the same arithmetic in JavaScript):

<details><summary><code>celeris.pipeline_jobs.box_numbers</code> · celeris/pipeline_jobs.py:419 · 24 lines</summary>

```python
def box_numbers(s: ExtractSettings, mic_apix: float, wavelength: float, pick_diameter: float = 0.0,
                box_defocus_a: float = BOX_DEFOCUS_A) -> dict:
    """The boxes of these Extract settings, in pixels: src_box, the box cut from the micrograph (micrograph pixels:
    raw_box, or the automatic one - the smallest FFT-friendly box holding the particle and its CTF-spread signal,
    picking.box_for at box_defocus_a: box_inputs, measured_box_defocus), and box, the box saved after Fourier
    cropping (box_px, at most src_box; 0: src_box); the
    pixel size follows (out_apix = mic_apix x src_box / box) and the box edge (box_a_used = src_box x mic_apix, A,
    for information). {} without a particle size or raw box. web/extractbox.js XBox.numbers is the same arithmetic
    for the Extract form (tests/test_extract_box.py runs both)."""
    particle_a = s.particle_a or 1.3 * pick_diameter            # as mcp_server
    if not particle_a > 0 and not s.raw_box:
        return {}
    if s.raw_box:
        raw = nice_box(s.raw_box)
    else:
        auto_a = pk.box_for(particle_a, box_defocus_a, max(s.box_res_a, 2 * mic_apix), wavelength)
        n = math.ceil(auto_a / mic_apix)
        raw = next((b for b in EVEN_BOXES if b >= n), 0)
        if not raw:
            raise ValueError(f"the automatic box ({auto_a:.0f} A) is over {EVEN_BOXES[-1]} px at the micrograph's "
                             f"{mic_apix:.4g} A/px: set the raw box (px)")
    box = min(nice_box(s.box_px), raw) if s.box_px else raw
    return dict(particle_a=particle_a, src_box=raw, box=box, out_apix=raw * mic_apix / box,
                box_a_used=round(raw * mic_apix, 1))
```

</details>

[celeris/pipeline_jobs.py lines 419-442 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/pipeline_jobs.py#L419-L442)

Exact Fourier cropping of a half spectrum (note the odd-size middle row):

<details><summary><code>celeris.preprocess.crop_half</code> · celeris/preprocess.py:563 · 6 lines</summary>

```python
def crop_half(ft: torch.Tensor, ny: int, nx: int) -> torch.Tensor:
    """Crop rfft2 spectra (..., NY, NX//2+1) to (..., ny, nx//2+1): exact Fourier downsampling (norm='forward'). Rows
    0 .. (ny - 1) // 2 and the last ny // 2 (an odd ny keeps its middle row)."""
    hp, hn = (ny + 1) // 2, ny // 2
    parts = [ft[..., :hp, : nx // 2 + 1]] + ([ft[..., -hn:, : nx // 2 + 1]] if hn else [])
    return torch.cat(parts, -2)
```

</details>

[celeris/preprocess.py lines 563-568 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/preprocess.py#L563-L568)

The extraction itself: one gather per chunk, the phase-ramp centring, the crop, the background normalisation.

<details><summary><code>celeris.picking.extract</code> · celeris/picking.py:916 · 31 lines</summary>

```python
def extract(mic: torch.Tensor, apix: float, xy_a: np.ndarray, box: int, out_apix: float | None = None,
            dark: bool = True, diameter_a: float | None = None, ice=None, refocus=None) -> np.ndarray:
    """Particles (n, b, b) float32 cut at the (sub-pixel) positions, white protein, normalised to zero mean and
    unit standard deviation over the background (outside 0.55 diameter, or outside 0.8 of the box radius).
    out_apix > apix: Fourier-binned to about that pixel size (box is then in output pixels; the exact pixel size is
    binned_apix(box, apix, out_apix)). ice = (P(ice) map (h, w), (height_a, width_a) it covers): the background
    statistics from the ring's ice pixels only (P >= 0.5) where they are at least ICE_BG_MIN of the ring (Extract
    junk_mask "on"). refocus = (window, rows (n, 6) CTF rows, optics): EXPERIMENTAL CTF refocusing (engine
    refocus_images) - each particle is cut in a window of `window` x the box, normalised there,
    multiplied by its plain CTF and only the centre box kept (not windowed, not whitened: the loader does both), so
    the box holds the signal the CTF spread up to (window - 1) / 2 boxes beyond it."""
    from . import particleimage as pim
    if int(box) % 2:                       # (an even source window cropped to an odd box puts the centre between
        raise ValueError(f"box {box} px: extraction cuts even boxes only "      # pixels: half a pixel off)
                         "(an odd box would move the particle centre by half a pixel)")
    dev = mic.device
    bi = source_box(box, apix, out_apix)                                  # box at the micrograph pixel size
    out_apix = bi * apix / box                                              # exact pixel size of the result
    box_keep = box
    if refocus is not None:                # the same pixel size: window x both the box and its source box
        win, rf_rows, rf_opt = refocus
        box, bi = int(win) * box, int(win) * bi
        rf_rows = pim.refocus_rows(rf_rows, dev)
    out = np.empty((len(xy_a), box_keep, box_keep), np.float32)    # (host memory, chunk by chunk: all the particles
    bg = pim.background_ring(box, out_apix or apix, diameter_a, dev)
    for sl, p in pim.cut_windows(mic, apix, xy_a, bi, box, dark):
        p = pim.normalise(p, bg, None if ice is None else pim.ice_at(ice, np.asarray(xy_a)[sl], box, out_apix))
        if refocus is not None:
            p = pim.refocus_cut(p, rf_rows[sl], rf_opt, out_apix, box_keep)
        out[sl] = p.float().cpu().numpy()                           # on the device were 8.4 GB for 8,000 of 512 px)
    return out
```

</details>

[celeris/picking.py lines 916-946 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/picking.py#L916-L946)

Re-centring: the aligned centre is the centre in the extraction the alignment used plus its shift.

<details><summary><code>celeris.pipeline_jobs._aligned_centres</code> · celeris/pipeline_jobs.py:747 · 14 lines</summary>

```python
def _aligned_centres(project: Project, rj: Job):
    """_centres of all an alignment job's particles, kept for the last few alignments read (by the stamps of both
    tables)."""
    key = (project.root, rj.id, aligned_stamps(project, rj))
    with _shift_lock:
        if key in _shift_cache:
            return _shift_cache[key]
    out = _centres(project, rj)
    with _shift_lock:
        _shift_cache.pop(key, None)
        _shift_cache[key] = out
        while len(_shift_cache) > 4:
            _shift_cache.pop(next(iter(_shift_cache)))
    return out
```

</details>

[celeris/pipeline_jobs.py lines 747-760 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/pipeline_jobs.py#L747-L760)

Filament segments' normalisation beside the tube:

<details><summary><code>celeris.filament.normalize_segments</code> · celeris/filament.py:1414 · 32 lines</summary>

```python
def normalize_segments(imgs: np.ndarray, psi_deg, width_px: float, info: dict | None = None) -> np.ndarray:
    """Segments normalised to zero mean, unit standard deviation over the background beside the tube (more than
    0.6 width from the axis, inside the box's inscribed circle) - picking.extract's background ring holds the
    filament itself where it leaves the box. An image with too little background beside the tube (NORM_MIN_BG: a box
    too tight for the filament) or a flat one keeps its input normalisation (picking.extract's); info (a dict, given)
    gets no_background = how many."""
    x = np.asarray(imgs, np.float32)
    n, b, _ = x.shape
    psi = np.broadcast_to(np.atleast_1d(np.asarray(psi_deg, np.float64)), (n,))
    c = np.arange(b) - b // 2
    disk = (np.sqrt(c[:, None] ** 2 + c[None, :] ** 2) < 0.48 * b).astype(np.float32)
    yy, xx = np.meshgrid(c.astype(np.float32), c.astype(np.float32), indexing="ij")
    out = np.empty_like(x)
    min_bg = max(32.0, NORM_MIN_BG * float(disk.sum()))
    kept = 0
    ch = max(1, int(2e7 // (b * b)))              # masks and products of a chunk at once (~80 MB at a time)
    for i in range(0, n, ch):
        d = direction_from_psi(psi[i:i + ch]).astype(np.float32)
        # beside the tube: distance across the axis > 0.6 width (tube_mask(1.2 width, soft 0) < 0.5), in the disk
        bg = (np.abs(xx[None] * d[:, 1, None, None] - yy[None] * d[:, 0, None, None]) > 0.6 * width_px) * disk[None]
        xi = x[i:i + ch]
        cnt = bg.sum((1, 2), dtype=np.float64)
        m1 = np.einsum("nij,nij->n", xi, bg, dtype=np.float64) / np.maximum(cnt, 1)
        m2 = np.einsum("nij,nij->n", xi * xi, bg, dtype=np.float64) / np.maximum(cnt, 1)
        sd = np.sqrt(np.maximum(m2 - m1 * m1, 0.0))
        ok = (cnt >= min_bg) & (sd > 1e-6)
        out[i:i + ch] = np.where(ok[:, None, None], (xi - m1[:, None, None].astype(np.float32))
                                 / np.where(ok, sd, 1.0)[:, None, None].astype(np.float32), xi)
        kept += int((~ok).sum())
    if info is not None:
        info["no_background"] = kept
    return out
```

</details>

[celeris/filament.py lines 1414-1445 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/filament.py#L1414-L1445)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `particle_a` | 0 | Longest particle dimension (Å): the automatic box and the 2D particle mask. 0: 1.3 times the picking job's diameter. |
| `raw_box` | 0 | Box in micrograph pixels (moved to the nearest FFT-friendly even size); 0: automatic. |
| `box_px` | 0 | Box saved after Fourier cropping (at most `raw_box`): binning. The pixel size is the micrograph's times `raw_box` / `box_px`; 0: no cropping. Binned for 2D and ab initio, unbinned (or nearly) for the final refinement. |
| `box_res_a` | 5 | The resolution (Å) whose delocalised signal the automatic box holds. Lower it for a refinement aiming beyond 5 Å. |
| `dark` | pick | pick: as the picking job found the particles (cryo-EM: inverted to white protein; stain: kept); on: invert; off: keep. |
| `select` | 0 | Extract only a Select job's particles (by uid). |
| `recenter`, `dedup_a` | 0, -1 | Re-extract a 2D / 3D alignment's particles at their aligned centres; the de-duplication distance (Å; -1: the distance every 3D job uses; 0: keep all). |
| `refocus` | 0 | Experimental: 2 or 3 cuts each particle in a window of that many boxes, multiplies it by its CTF and stores the box; 0: off. |
| `micrograph_limits` | panel | panel: leave out micrographs outside the MotionCtf page's limits or rejected there by hand (micrographs only flagged are extracted and counted); none: every picked micrograph. |
| `junk_mask` | auto | columns: per-particle `junk_box` (the share of the box on thick ice, edges or contamination by the region map) and `junk_dist_a` (Å to the nearest such region) for filters; on: also normalise on the ice of the background ring only; off: neither. auto: columns on cryo-EM (filament segments too), off on negative stain. A region map that calls more than 75 % of its micrograph junk is not believed: its particles get no values (NaN), and a range rule that keeps the clean side (`junk_box` up to a value, `junk_dist_a` from a value) keeps particles without a value, while a rule that keeps the junk side does not. A column to look at and to filter on (ParticleSets rules, the Live gate), not a rule. |
| `membrane_subtract` | off | Subtract traced membranes (vesicles, enveloped particles) from the micrograph before cutting, so that the bilayer, much denser than the proteins on it, does not drive their alignment. |
| `particle_format`, `dtype` | project, float16 | Particle stacks on disk: as the project's setting, MRC, compact int8 (half the size of float16) or int8 with zstd (about 2.6 times smaller); `dtype` (float16 or float32) applies to MRC only. |
| `export` | none | Also write particles.star (RELION) and / or particles.cs (cryoSPARC) at the end. |
| `gpus` | auto | GPUs the queue runs the job on; several share the micrographs. |

## Reading the results

- The form's preview shows averaged picked particles with the box drawn and the CTF spread around them: the box
  should hold the particle with room to spare, and the averages should be centred. Off-centre averages after a 2D
  classification are what re-centring fixes.
- The summary gives particles, the boxes (raw and saved), the pixel size and its Nyquist ($2 \times$ the pixel size):
  no job after this can resolve finer than that Nyquist.
- An Extract warns when the box is under 1.5 times the particle: CTF-delocalised signal is lost at high resolution.
- Re-centring reports how far the aligned centres moved from the picks (median and 95th percentile): a few Å is
  normal; tens of Å mean the picks were systematically off (or picked on a neighbour) and re-centring was worth it.
- Next: [[Class2D: maximum-likelihood 2D classification|class2d]] on a binned extraction; later re-extract a selection, re-centred and with a larger, finer box, for
  [[Refine3D: gold-standard 3D refinement|refine3d]].

## Pitfalls

- **A box that is too small** for the resolution you aim at loses the delocalised signal for good; no later job can
  recover it. Lower `box_res_a` before the final extraction.
- **Binning for the final refinement.** Nyquist is twice the pixel size: a 2 Å pixel cannot give a map better than
  4 Å. Re-extract from the micrographs, not from a binned stack, when you need the high frequencies.
- **The wrong contrast.** `dark` pick follows the picking job; negative-stain picks treated as dark give inverted
  particles. Check the averages in the form's preview.
- **Duplicates after re-centring.** Two picks of one particle converge on one centre; `dedup_a` removes them, and the
  3D jobs remove them again before any half split.
