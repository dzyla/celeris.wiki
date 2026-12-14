# Filaments: tracing, drawing and learning filaments

## In plain words

Some proteins do not float around as single particles but join into long threads, or **filaments**. Examples are the
fibres found in Alzheimer's disease, and many viruses.

A thread is not picked as one object. The program finds its line in the picture, follows it through bends and
crossings, and cuts it into many short, overlapping pieces. Each piece then serves as one particle. In a noisy picture
a thread is like a faint road on a grainy aerial photograph: a short stretch is invisible, but following it along its
length brings it out. You can let the program trace the threads, draw them by hand, or teach a neural network with
examples.

## The problem

Helical specimens (amyloid fibrils, tobacco mosaic virus, actin, microtubules) are picked as *filaments*, not as
particles: the filament's axis is traced on the micrograph and overlapping boxes, **segments**, are placed every
`filament_step_a` along it, each with the in-plane direction of the axis and the id of its filament. A filament is
long, thin and often bent; it crosses other filaments, lies beside them in bundles, ends inside the field of view and
runs out of the micrograph. Its contrast per unit length is low, but it is coherent along the axis: integrating along
the right direction raises the signal-to-noise ratio, integrating along the wrong one destroys it. Filament picking
therefore needs the *direction* at every point, and a way to follow a filament through a crossing without jumping
onto the other one. Two more things matter downstream: the in-plane angle of each segment is a prior for refinement,
and all segments of one filament must stay in one gold-standard half set, because neighbouring segments overlap and
share signal ([[Resolution: the Fourier shell correlation|fsc]]).

Celeris has three ways to the same segments: a **Pick** job with `filament_width_a` above 0 traces filaments with an
oriented bar; **FilamentPick** (*Pick filaments by hand*) places them along curves you click; **FilamentNet**
(*Learned filament picking*) trains a U-Net (Ronneberger et al. 2015) on filaments you trust and traces its probability
map with the same tracer. [[Extract: cutting particle images out of the micrographs|extract]], the helical [[Refine3D: gold-standard 3D refinement|refine3d]], the RELION export and the gold-standard halves read
all three alike. Established alternatives are RELION's helical auto-picking (He and Scheres 2017), crYOLO's filament
mode (Wagner et al. 2020) and general pickers trained on filament segments; no like-for-like comparison with them has
been made. Filament picking is experimental in Celeris.

## The idea in simple terms

A filament in a noisy micrograph is like a faint road on a grainy aerial photograph: any small patch of it is lost in
the grain, but a ruler laid along the road collects the faint signal over its whole length. The bar tracer lays a short
ruler at every position and angle, keeps the angle that collects most, and walks along the road one step at a time,
allowing gentle bends but refusing to turn onto a crossing road. FilamentNet learns what a filament looks like from
examples you trust and gives the tracer a cleaner map to walk on.

## The model

**The bar score** (Pick in filament mode). The micrograph's slow variation is removed first (a Gaussian of 4 widths
with mirrored edges: otherwise a carbon edge on one side wraps around in the Fourier filters into a strong straight
"filament" along the opposite border). It is then prepared as for particle picking ([[Pick and ManualPick: finding particles on micrographs|pick]]: binned to width / 10 per
pixel, phase-flipped, white protein, band-passed), weighted by the CTF's magnitude $|\sin \chi|$ once more (with the
flip, the CTF applied twice: the matched filter for white noise) and low-passed to the bar's scale. The template is an oriented bar: a solid cylinder's projected profile across,

$$b(u, v) = \frac{\sqrt{R^2 - v^2}}{R} \qquad (|v| \leq R = w/2)$$

flat along $u$ for a length of 4 widths, zero mean and unit norm in its window, at 36 angles over 180°. Each *half* of
the bar (ahead of and behind the centre) is correlated on its own and the position's score is

$$S_\theta(x) = \sqrt{2}\, \min\left( c^{+}_\theta(x),\ c^{-}_\theta(x) \right)$$

so a bar centred beside a filament that crosses it with one end does not score. Scores are normalised by the
micrograph's *typical* local variance (the median over the micrograph), not each position's own: a filament's
contrast raises its own variance, and per-position normalisation made the score peak on a halo beside it. Finally
the score is a robust $z$ over the micrograph (median and 1.4826 MAD of the best-angle score).

**Tracing** (shared by the bar tracer and FilamentNet). Seeds are local maxima of $S$ over
position *and* angle with $z \geq 5$: two filaments crossing at one pixel are two seeds, each at its own angle. From
each seed, strongest first, the trace steps a quarter width along its direction in both senses; at each step it scores
the angles within the allowed bend (20° per width) and offsets up to 0.4 width across, and goes straight on unless
turning scores better by more than 5 %. It stops where the score stays below 2.5 for more than a width, at the
micrograph's real area less half a width, or where it runs into an already traced filament *at a similar angle*
(within half a width and 15° of that filament's own direction). A filament crossing at 30° or more, or running beside
another a width away, is therefore free to be traced on its own. The ends are then continued to the filament's real
end: where the trace stopped, the half bar ahead still overlaps the filament, and its score is linear in that overlap.
Spurs within half a width of earlier traces are trimmed, traces shorter than 3 widths dropped, side lobes (traces
within 2 widths of a stronger one, parallel, at under 0.6 of its score: the CTF-filtered image rings beside a strong
filament) dropped, and the rest smoothed along their length (Gaussian, sigma one width).

**Edges.** A carbon or ice edge scores like a filament on its bright side. On an image without CTF correction or
high-pass, a filament has the same background on both sides; at a step edge the two flanks (0.65 - 1.0 width either
side) differ by more than 1.5 times the axis contrast all along. Filaments with more than 70 % of their length like
that are not kept.

**Segments.** Centres every `filament_step_a` along the smoothed trace (equal leftovers at both ends), each with

$$\psi_{prior} = \mathrm{atan2}(d_y, -d_x)$$

for the trace direction $(d_x, d_y)$: the in-plane angle at which a side view (tilt 90°) of a map with its helical
axis along $z$ projects that axis along the filament (RELION's rlnAnglePsiPrior; He and Scheres 2017). The trace's
direction is arbitrary, so the polarity is unknown: refinement tries $\psi$ and $\psi + 180°$ and keeps one per
filament. Every segment of a filament carries the filament's score (the median of its segments' scores), so a
threshold keeps or drops whole filaments.

**Gold-standard halves.** Filaments are dealt to the two half sets in a random order, each to the half with fewer
segments so far, so every filament is in one half.

**FilamentPick.** Clicked points (start, bends, end) are joined by a centripetal Catmull-Rom spline, with knots spaced
by the square root of the distance between points, $t_{i+1} = t_i + |p_{i+1} - p_i|^{1/2}$. It passes through every
point, and the centripetal spacing guarantees no cusps or self-intersections within a stretch between two points, even
for unevenly spaced points (Yuksel et al. 2011). It can still overshoot a little: through $(0, 0)$, $(1, 0)$, $(2, 0)$
and $(3, 1)$ the curve dips to $y = -0.057$ between the middle two points. Segments are placed along it as along a trace. The job
can start from traced filaments, which you keep, delete or redraw (with a score threshold).

**FilamentNet.** A U-Net with three poolings (receptive field about 5 widths) on the micrograph binned to width / 16,
phase-flipped, gives $P$(filament axis) per pixel. Labels are drawn on the fly on random crops turned by any angle,
some with a second crop added (crossings, filaments side by side), from the filaments as line segments:

| Distance from a trusted axis | Label |
|---|---|
| up to 0.15 width | positive |
| 0.15 - 0.3 width | left out |
| 0.3 - 0.6 width (the filament's body, where the axis is not) | negative |
| within 0.6 width of another filament candidate on a training micrograph | left out |
| elsewhere | unlabelled |

The loss is the non-negative positive-unlabelled risk (Kiryo et al. 2017; [[DeepPick: learned particle picking|deeppick]]) with the class prior
$\pi$ = 0.15 x the trusted share of pixels (0.05 x with `trace_positives` off), plus the logistic loss of the
negatives, in single precision on every device. Every other filament candidate on a training micrograph is left
out of the loss: the bar tracer's filaments, kept or not; the filaments of a second, generous tracing (seeds from
$z$ = 3.5, traces from 1.5 widths, up to the micrograph's edge), which also follows the short pieces and the pieces
at the edges that nobody marks; and the stored candidates of the picking job the trusted filaments come from. Left
unlabelled, they would teach the network that the filaments nobody marked are background. The loss fixes only a
relation between the background's level and the probability on the trusted axes, and one training can end with
the probability low on every filament. After training, the job therefore measures the network: the median
probability on the trusted axes of its training micrographs, and the share of the unlabelled area at or above the
threshold, on the training micrographs and on up to 10 micrographs it was not trained on (the larger of the two
counts). While the first is below 5/3 of the threshold (0.5 for the default 0.3), the training is repeated with
a prior 4, 16 and 64 times larger; when the first network marks more than 15 % of the unlabelled area, once with a
quarter of the prior; and up to twice between two priors when the smaller one is too low and the larger one marks
the background. The first network that passes is kept, else the low one with the highest probability on its axes,
else the one that marks the least background, and the job warns when the network kept is low or marks the
background. With `trace_positives`, the bar tracer's confident filaments
($z \geq$ `trace_score`, 8) on up to 20 other micrographs are positives too; without it, half of the training crops
come from up to 20 other micrographs that hold no trusted filament, with every candidate on them left out
(background that the marked micrographs do not show). For picking, $P$ is averaged along lines
(two widths, each half on its own, the smaller kept) at 36 angles and traced by the same `trace_stack` (seeds at 0.5,
followed while above 0.15), ends cut back where the trace's probability falls under half its median. A filament's
score is its median line-mean probability.

## The algorithm

Pick in filament mode, per micrograph:

1. Flatten, prepare (bin to width / 10, flip, invert, band-pass), weight by $|\mathrm{CTF}|$.
2. Bar score stack at 36 angles, each half bar separately; robust $z$.
3. Seeds over position and angle; trace each, strongest first, with the direction-aware occupancy; extend the ends;
   trim spurs; drop short traces and side lobes; smooth.
4. Edge test on the uncorrected image; segments every step with $\psi_{prior}$, filament id, track length, bend.
5. Kept: filaments scoring at least the threshold (`threshold`, default 4), not edges, not in extreme-mean regions.
   With `region_filter` (default on, off on negative stain) traces are cut where they lie on contamination of the
   micrograph's region map before scoring (checked every eighth of a map pixel along the trace), and pieces shorter
   than the minimum length are dropped (also FilamentNet). The pieces of one trace stay one filament: one filament
   number, track lengths along the trace with the gap in them, one score, so a gold-standard split keeps them in one
   half. A map that calls more than 75 % of its micrograph junk is not believed and leaves the traces whole.
   `max_std` is not applied (a filament raises its own local standard deviation).

FilamentNet: build the training set (trusted filaments, the other candidates to leave out, the tracer's confident
ones on other micrographs or background micrographs), train (1000 steps of 8 crops of 128 pixels), then per micrograph the probability map, line stack,
trace, segments; the probability and direction maps are saved for the page.

**A network used again.** With `network` set to an earlier FilamentNet job, training is skipped: the job loads the
`filamentnet.pt` of the job that trained that network (followed through jobs that themselves reuse one) and traces at
its filament width and contrast. The width is fixed because the network sees the micrograph binned to width / 16; the
segment distance may differ. A job run again (resumed, or started again by the Live session) loads its own saved
network and skips the micrographs it has already traced.

**Beside a running job, and in Live.** The traced Pick and FilamentNet can also run beside a running motion
correction job or as the pick stage of a Live session: they trace the micrographs made so far, then new ones as they
appear, and keep every filament's segments in one half set as segments join later rounds.

FilamentPick: waits for you; Finish writes the picks table (drawn segments marked manual) as a Pick job's.

## In the code

The bar template: the cylinder's profile across, the soft ends along, the half-bar windows.

<details><summary><code>celeris.filament.bar_templates</code> · celeris/filament.py:154 · 17 lines</summary>

```python
def bar_templates(width_a: float, length_a: float, wa: float, angles_deg: np.ndarray, size: int, dev,
                  half: int = 0) -> tuple:
    """Zero-mean, unit-norm bar templates (n, size, size), centred at size // 2, and their window size (pixels):
    a solid cylinder's projected profile across (width_a), flat along (length_a, soft ends), inside a window twice the
    width across. half +1 / -1: only the half of the bar ahead of / behind the centre (along the angle)."""
    u, v = kernel_axes(size, wa, angles_deg, dev)         # along the bar, across
    R = 0.5 * width_a
    prof = torch.sqrt((R * R - v * v).clamp_min(0)) / R
    along = torch.sigmoid((0.5 * length_a - u.abs()) / (0.1 * width_a))
    win = ((v.abs() <= width_a) & (u.abs() <= 0.5 * length_a + 0.2 * width_a)).float()
    if half:
        win = win * (half * u >= 0).float()
    t = prof * along * win
    nwin = win.sum((1, 2), keepdim=True)
    t = (t - (t * win).sum((1, 2), keepdim=True) / nwin) * win
    t = t / t.flatten(1).norm(dim=1).clamp_min(1e-12)[:, None, None]
    return t, float(nwin.mean())
```

</details>

[celeris/filament.py lines 154-170 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/filament.py#L154-L170)

The score stack: low-pass to the bar's scale, normalisation by the micrograph's median local variance, the smaller
half-bar score.

<details><summary><code>celeris.filament._score_stack</code> · celeris/filament.py:225 · 30 lines</summary>

```python
def _score_stack(img: torch.Tensor, wa: float, width_a: float, length_a: float, n_angles: int, halves: bool = True,
                 keep_halves: list | None = None):
    """Correlation of the image, low-passed to the bar's scale (Gaussian, sigma width / 8: a filament's texture is
    noise to a smooth bar), with the bar at every angle, normalised by the micrograph's typical local variance (the
    median over discs of the bar's half length): (n_angles, h, w), the angles (deg, [0, 180)) and the local variance
    map. Not normalised by each position's own variance, as the blob picker is: a filament's own contrast raised the
    variance on its axis, and the score peaked on a halo beside it (simulated filaments). halves: each half of the bar
    scored on its own, sqrt(2) x the smaller (a bar centred beside a filament and crossing it with one end does not
    score); False: the whole bar. keep_halves: a list that gets each half's own score (the half towards the angle,
    then the other), in the same units as the result / sqrt(2)."""
    dev, (h, w) = img.device, img.shape
    img = _lowpass(img, wa, width_a / 8)
    angles = np.arange(n_angles) * 180.0 / n_angles
    size = int(2 * math.ceil(0.6 * max(length_a, 2 * width_a) / wa) + 1)
    yy = (torch.arange(h, device=dev) - h // 2).float()[:, None] * wa
    xx = (torch.arange(w, device=dev) - w // 2).float()[None, :] * wa
    disc = ((yy * yy + xx * xx) <= (0.5 * max(length_a, 2 * width_a)) ** 2).float()
    nd = float(disc.sum())
    Fi = torch.fft.rfft2(img)
    mu = pk._conv(Fi, disc, (h, w)) / nd
    var = (pk._conv(torch.fft.rfft2(img * img), disc, (h, w)) / nd - mu * mu).clamp_min(1e-6)
    v0 = float(var.median())
    out = None
    for half in ((1, -1) if halves else (0,)):    # both halves of the bar must score: a bar that crosses a filament
        t, nwin = bar_templates(width_a, length_a, wa, angles, size, dev, half)   # with one end does not
        num = _correlate(img, t) / math.sqrt(v0 * nwin)
        if keep_halves is not None:
            keep_halves.append(num)
        out = num if out is None else torch.minimum(out, num)
    return out * (math.sqrt(2.0) if halves else 1.0), angles, var
```

</details>

[celeris/filament.py lines 225-254 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/filament.py#L225-L254)

The tracer driver: seeds, the occupancy test, trimming, extension, side lobes.

<details><summary><code>celeris.filament.trace_stack</code> · celeris/filament.py:635 · 78 lines</summary>

```python
def trace_stack(S: np.ndarray, angles: np.ndarray, width_px: float, step_px: float, t_seed: float, t_low: float,
                bounds, E: np.ndarray | None = None, t_ext: float | None = None, max_bend_deg: float = 20.0,
                min_len_px: float = 0.0, max_gap_px: float | None = None, max_ext_px: float | None = None,
                max_failed: int = 200, extender=None, stats: dict | None = None,
                shadows: tuple = (SHADOW_NEAR, SHADOW_RATIO), trim_frac: float = 0.0,
                straight_tol: float = STRAIGHT_TOL, trim_stack: np.ndarray | None = None) -> list:
    """Filaments traced on an oriented score stack S (n_angles, h, w; numpy; any units - the bar's robust z, or a
    probability map's mean along lines), orientation by orientation: seeds at the local maxima of S over position and
    angle >= t_seed (seeds_3d: a filament crossing another at the same pixel is its own seed), strongest first, each
    followed both ways at its own angle while the score stays >= t_low (gaps of up to max_gap_px, default a width),
    turning at most max_bend_deg per width - so at a crossing the trace keeps its direction and passes through, and
    each filament keeps its own id -, stopping where it runs into a filament already traced at a similar angle
    (Occupancy: within SAME_FRAC x width, so a filament running beside a traced one a width away is traced on its
    own); then continued from its ends on E (a short-bar stack, >= t_ext) up to max_ext_px (default 2.5 widths) - or
    by extender(pts, occupancy) instead. Segment centres stay inside bounds (x0, x1, y0, y1 px). Ends within half a
    width of an earlier trace (a filament ending on another's side, a spur into a crossing one) are trimmed, traces
    shorter than min_len_px dropped, side lobes beside a stronger trace dropped (shadows: (near x width, score
    ratio); None keeps every trace). trim_frac > 0: ends cut back to where the trace's own score (on trim_stack,
    default S) reaches trim_frac x its median (_trim_weak_ends). stats: gets the seeds (angle index, y, x, fate), the traces' stop reasons and
    places, the traces dropped (short / shadows). Returns the traces as smoothed polylines (m, 2) px (x, y)."""
    na, h, w = S.shape
    max_gap_px = width_px if max_gap_px is None else max_gap_px
    max_ext_px = 2.5 * width_px if max_ext_px is None else max_ext_px
    seeds = seeds_3d(S, width_px, t_seed, bounds)
    occ = Occupancy(na, (h, w), SAME_FRAC * width_px)
    tried = np.zeros((h, w), bool)              # seeds whose trace was too short (not tried again; they block nothing)
    traces = []
    failed = 0
    bend_step = max_bend_deg * step_px / width_px
    st = stats if stats is not None else {}
    st.update(seeds=[], stops=[], short=[], shadows=[])
    for ai, y, x in seeds:
        a0 = float(angles[ai])
        # a seed on a traced filament at a similar angle is that filament; at another angle, one crossing it
        if tried[y, x] or occ.similar((x, y), a0):
            st["seeds"].append((int(ai), int(y), int(x), "tried" if tried[y, x] else "traced"))
            continue
        if failed >= max_failed:                # the rest are noise peaks
            break
        why = []
        pts = np.array(_trace(S, angles, (int(y), int(x)), t_low, width_px, step_px, bend_step, occ, bounds,
                              max_gap_px, a0=a0, why=why, straight_tol=straight_tol,
                              bend_per_width=max_bend_deg))
        # ends within half a width of a traced filament (any angle) are spurs or overlaps: trimmed
        inb = occ.near_any(pts)
        if inb.all():
            pts = pts[:0]
        elif inb.any():
            i0, i1 = int(np.argmin(inb)), len(inb) - int(np.argmin(inb[::-1]))
            pts = pts[i0:i1]
        if trim_frac > 0 and len(pts) > 2:
            pts = _trim_weak_ends(pts, S if trim_stack is None else trim_stack, angles, width_px, step_px, trim_frac)
        if extender is not None and len(pts) > 1:
            pts = extender(pts, occ)
        elif E is not None and len(pts) > 1:
            pts = _extend(pts, E, angles, t_ext if t_ext is not None else t_low, width_px, step_px, bounds, occ,
                          max_ext_px)
        L = float(np.sum(np.linalg.norm(np.diff(pts, axis=0), axis=1))) if len(pts) > 1 else 0.0
        if L < min_len_px:
            r = int(math.ceil(0.25 * width_px))
            tried[max(0, y - r):y + r + 1, max(0, x - r):x + r + 1] = True
            failed += 1
            st["seeds"].append((int(ai), int(y), int(x), "short"))
            if len(pts) > 1:
                st["short"].append(pts)
            continue
        failed = 0
        st["seeds"].append((int(ai), int(y), int(x), "seed"))
        st["stops"] += why
        sm_pts = _smooth(pts, width_px, 0.5 * step_px)
        occ.stamp(sm_pts)
        traces.append(sm_pts)
    if not traces:
        return []
    if shadows is None:
        return traces
    keep = _drop_shadows(traces, None, width_px, shadows[0], shadows[1], S=S, angles=angles, stats=st)
    return [traces[i] for i in keep]
```

</details>

[celeris/filament.py lines 635-712 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/filament.py#L635-L712)

The psi prior and the hand-drawn curve:

<details><summary><code>celeris.filament.psi_from_direction</code> · celeris/filament.py:80 · 4 lines</summary>

```python
def psi_from_direction(dx, dy):
    """psi prior (deg, (-180, 180]) of a filament running along (dx, dy) in the micrograph (x = column, y = row):
    the angle at which a side view (tilt 90) projects the map's z axis along it (see the module docstring)."""
    return np.degrees(np.arctan2(np.asarray(dy, np.float64), -np.asarray(dx, np.float64)))
```

</details>

[celeris/filament.py lines 80-83 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/filament.py#L80-L83)

<details><summary><code>celeris.filament.curve</code> · celeris/filament.py:1145 · 32 lines</summary>

```python
def curve(points, spacing: float) -> np.ndarray:
    """A smooth curve through clicked points (m, 2) sampled every ~spacing along it: a straight line for two points,
    a centripetal Catmull-Rom spline through them for more (it passes through every point and forms no cusps or loops
    between unevenly spaced ones; it can swing slightly past a straight run before a bend: through (0,0), (1,0), (2,0),
    (3,1) it reaches y = -0.057)."""
    p = np.asarray(points, np.float64).reshape(-1, 2)
    keep = np.r_[True, np.linalg.norm(np.diff(p, axis=0), axis=1) > 1e-6]
    p = p[keep]
    if len(p) < 2:
        return p
    if len(p) == 2:
        L = float(np.linalg.norm(p[1] - p[0]))
        t = np.linspace(0, 1, max(2, int(math.ceil(L / spacing)) + 1))[:, None]
        return p[0] + t * (p[1] - p[0])
    q = np.concatenate([2 * p[:1] - p[1:2], p, 2 * p[-1:] - p[-2:-1]])
    out = []
    for i in range(1, len(q) - 2):
        p0, p1, p2, p3 = q[i - 1], q[i], q[i + 1], q[i + 2]
        t0 = 0.0
        t1 = t0 + max(np.linalg.norm(p1 - p0), 1e-6) ** 0.5
        t2 = t1 + max(np.linalg.norm(p2 - p1), 1e-6) ** 0.5
        t3 = t2 + max(np.linalg.norm(p3 - p2), 1e-6) ** 0.5
        n = max(2, int(math.ceil(np.linalg.norm(p2 - p1) / spacing)) + 1)
        t = np.linspace(t1, t2, n)[:, None]
        a1 = (t1 - t) / (t1 - t0) * p0 + (t - t0) / (t1 - t0) * p1
        a2 = (t2 - t) / (t2 - t1) * p1 + (t - t1) / (t2 - t1) * p2
        a3 = (t3 - t) / (t3 - t2) * p2 + (t - t2) / (t3 - t2) * p3
        b1 = (t2 - t) / (t2 - t0) * a1 + (t - t0) / (t2 - t0) * a2
        b2 = (t3 - t) / (t3 - t1) * a2 + (t - t1) / (t3 - t1) * a3
        c = (t2 - t) / (t2 - t1) * b1 + (t - t1) / (t2 - t1) * b2
        out.append(c if not out else c[1:])
    return np.concatenate(out)
```

</details>

[celeris/filament.py lines 1145-1176 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/filament.py#L1145-L1176)

Filaments into half sets:

<details><summary><code>celeris.filament.half_sets</code> · celeris/filament.py:1209 · 16 lines</summary>

```python
def half_sets(filament_key, seed: int = 1) -> np.ndarray:
    """Gold-standard halves (0 / 1 per segment) with every filament in one half: filaments in a random order, each to
    the half with fewer segments so far. filament_key: (n,) or (n, k) per segment (e.g. micrograph id and
    filament_id: filament ids are per micrograph)."""
    key = np.asarray(filament_key)
    key = key.reshape(len(key), -1)
    _, inv, cnt = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    inv = inv.reshape(-1)
    order = np.random.default_rng(seed).permutation(len(cnt))
    tot = [0, 0]
    half_of = np.zeros(len(cnt), np.int64)
    for f in order:
        hh = int(tot[1] < tot[0])
        half_of[f] = hh
        tot[hh] += cnt[f]
    return half_of[inv]
```

</details>

[celeris/filament.py lines 1209-1224 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/filament.py#L1209-L1224)

FilamentNet's labels from line segments:

<details><summary><code>celeris.filamentnet.label_maps</code> · celeris/filamentnet.py:380 · 52 lines</summary>

```python
def label_maps(segs: torch.Tensor, shape: tuple, width_px: float, n_out: int, chunk: int = 64, split: bool = False):
    """Labels of the pixels of a (h, w) grid from segment rows (n, 5: x0, y0, x1, y1, kind; px; kind 0 a trusted
    filament's axis, 1 a filament neither trusted nor rejected): (positive, ignored, negative), each (n_out, h, w)
    booleans. Positive in channel k: within POS_FRAC x width of a trusted axis running within POS_DEG of channel k's
    direction (with one channel: any direction); left out: the same axis at POS_DEG - IGN_DEG from it, the band out to
    IGNORE_FRAC x width around a trusted axis in its own channels, and NEG_FRAC x width around an untrusted one;
    negative: a trusted filament's body (IGNORE_FRAC - NEG_FRAC x width from its axis: no axis there), and the channels
    of a trusted axis' band whose direction is far from it (beyond IGN_DEG). Two filaments crossing are each positive
    in their own channel where they overlap. split: also the second kind of negatives alone (a fourth map)."""
    dev = segs.device
    h, w = shape
    yy, xx = torch.meshgrid(torch.arange(h, device=dev, dtype=torch.float32),
                            torch.arange(w, device=dev, dtype=torch.float32), indexing="ij")
    P = torch.stack([xx.reshape(-1), yy.reshape(-1)], 1)
    inf = torch.full((h * w,), 1e9, device=dev)
    dpos, dign = inf.clone(), inf.clone()
    chan = torch.full((n_out, h * w), 1e9, device=dev)         # distance to a trusted axis in each channel's range
    side = torch.full((n_out, h * w), 1e9, device=dev)         # ... at a neighbouring direction
    da = 180.0 / n_out
    cen = torch.arange(n_out, device=dev, dtype=torch.float32) * da
    for i0 in range(0, len(segs), chunk):
        s = segs[i0:i0 + chunk]
        p0, d = s[:, None, 0:2], (s[:, 2:4] - s[:, 0:2])[:, None]
        L2 = (d * d).sum(-1).clamp_min(1e-9)
        t = (((P[None] - p0) * d).sum(-1) / L2).clamp(0, 1)
        dist = (P[None] - (p0 + t[..., None] * d)).norm(dim=-1)                # (n, h w)
        pos = s[:, 4] == 0
        if pos.any():
            dp = dist[pos]
            dpos = torch.minimum(dpos, dp.min(0).values)
            if n_out > 1:
                ang = torch.rad2deg(torch.atan2(d[pos, 0, 1], d[pos, 0, 0])) % 180
                diff = ((ang[:, None] - cen[None] + 90) % 180 - 90).abs()[..., None]   # (n_pos, n_out, 1)
                big = torch.tensor(1e9, device=dev)
                chan = torch.minimum(chan, torch.where(diff <= POS_DEG, dp[:, None], big).min(0).values)
                side = torch.minimum(side, torch.where((diff > POS_DEG) & (diff <= IGN_DEG), dp[:, None],
                                                       big).min(0).values)
        if (~pos).any():
            dign = torch.minimum(dign, dist[~pos].min(0).values)
    r_pos, r_ign, r_neg = POS_FRAC * width_px, IGNORE_FRAC * width_px, NEG_FRAC * width_px
    if n_out == 1:
        chan = dpos[None]
    pos = chan <= r_pos
    near = (dpos <= r_ign)[None]
    # on a trusted axis, the channels far from its direction (and from any other trusted axis there): negative - with
    # them unlabelled the PU risk let every channel fire on every filament (no direction learnt)
    negdir = near & (chan > r_ign) & (side > r_ign) & (dign > r_neg)[None]
    ign = ((side <= r_ign) | (near & ~negdir) | (dign <= r_neg)[None]) & ~pos
    body = ((dpos > r_ign) & (dpos <= r_neg) & (dign > r_neg))[None]
    neg = (negdir | body) & ~pos & ~ign
    out = pos.view(n_out, h, w), ign.view(n_out, h, w), neg.view(n_out, h, w)
    return out + ((negdir & neg).view(n_out, h, w),) if split else out
```

</details>

[celeris/filamentnet.py lines 380-431 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/filamentnet.py#L380-L431)

## Settings

Pick in filament mode (the other Pick settings are described in [[Pick and ManualPick: finding particles on micrographs|pick]]):

| Setting | Default | What it changes |
|---|---|---|
| `filament_width_a` | 0 | Above 0 turns a Pick job into filament tracing (Å); the filament's diameter sets the bar, the binning, the spacing and Extract's box. |
| `filament_step_a` | 0 | Distance between segment centres along a filament (Å), usually a whole number of helical rises; 0: half the width. |
| `threshold` | (empty: 4) | The filament score kept (robust $z$ of the bar score); empty: 4. Every traced filament is stored, so the Pick page's slider keeps more or fewer whole filaments without tracing again. |
| `max_mean` | 3.0 | Drops segments in very dark or bright regions (thick ice, carbon): the largest local mean, in micrograph standard deviations. |

FilamentPick:

| Setting | Default | What it changes |
|---|---|---|
| `filament_width_a` | 0 | Filament diameter (Å); 0: the traces job's (needed without one). |
| `filament_step_a` | 0 | Distance between segment centres (Å); 0: the traces job's, or half the width. |
| `threshold` | (empty) | The traced filaments kept from this score on when you begin editing (each micrograph's own can be set on the page); empty: the traces job's own picks. |

FilamentNet:

| Setting | Default | What it changes |
|---|---|---|
| `filament_width_a`, `filament_step_a` | 0, 0 | Diameter and segment distance (Å); 0: the positives' picking job's (the step: or half the width). |
| `threshold` | 0.3 | Median line-mean probability kept. The probabilities are not calibrated: on TMV (the set under *Reading the results*), recall of the refined segments 0.90 at 0.2, 0.89 at 0.3, 0.88 at 0.4 and 0.84 at 0.5. |
| `network` | 0 | An earlier FilamentNet job whose network is used as it is: no training, its width and contrast. 0: train on the positives. |
| `trace_positives` | on | Also learn from the bar tracer's confident filaments on other micrographs ... |
| `trace_score` | 8 | ... those scoring at least this (robust $z$; the tracer keeps 4 and above) ... |
| `trace_micrographs` | 20 | ... on at most this many micrographs without positives. With `trace_positives` off: this many micrographs without positives give background crops, their traced filaments left out. |
| `train_micrographs` | 0 | Use at most this many micrographs with positives (0: all). |
| `steps` | 1000 | Training steps (8 crops of 128 pixels each). |
| `max_mean` | 3.0 | Contamination filter: the largest local mean, in micrograph standard deviations. |
| `dark` | on | Protein darker than the background (cryo); off for negative stain. |
| `curate` | 0 | A Curate job: only the micrographs it accepts are picked. |
| `seed`, `gpus` | 0, auto | Random seed of the training (runs vary: recall 0.86 to 0.92 on TMV over ten seeds); the GPU used. |

## Reading the results

- On TMV (EMPIAR-13339, 236 micrographs of 2048 pixels at 0.91 Å), on 58 filaments checked by eye on 17
  micrographs with crossings and bundles, the bar tracer's recall was 0.92 and its precision 0.97, and all 7
  X-shaped crossings were traced through. The reference for the other numbers is the 12,284 segments of a helical
  refinement on these micrographs (a segment found when within half a 28 Å step); it was made from the bar
  tracer's own picks, so the tracer's recall against it is 1 by construction, and a third of the tracer's picks
  were not extracted, so "precision" against it is at most about 0.66. FilamentNet, trained on 21 filaments of
  that refinement on 6 micrographs outside the 236 (mean and range over ten random seeds, default settings),
  found 0.89 (0.86 to 0.92) of the refined segments with 0.58 of its segments on them, 0.91 (0.84 to 0.96) of the
  checked filaments with precision 0.94, and 6.2 of the 7 crossings (5 to 7), after 21 s of training on an RTX
  4500 Ada. With `trace_positives` off: 0.91 of the refined segments (0.90 to 0.92), 0.93 (0.89 to 0.97) of the
  checked filaments with precision 0.94, 6.5 crossings. With trusted filaments taken from 6 other micrographs of
  the same refinement (23 filaments) the prior ladder trained 1 to 6 times: with default settings 0.89 of the
  refined segments and 0.92 (0.88 to 0.94) of the checked filaments over eight seeds, 6.9 crossings; with
  `trace_positives` off 0.37 to 0.91 of the refined segments over ten runs. The job's warnings say when the network kept
  is of the weaker kind (low probability on its own filaments).
- The micrograph figure draws each filament in its own colour with its id: a crossing should show two ids passing
  through, a bundle one id per filament. One id jumping between filaments at a crossing is the failure the tracer is
  built against.
- Segments overlap by design (step < box): their images share pixels. Never split one filament's segments between
  half sets, and expect the plain average of a whole Extract's power spectra to show lines at the segment step, not
  only at the helical layer lines.
- Use FilamentPick to clean up a few micrographs, then FilamentNet trained on them, when the bar tracer follows edges
  or misses filaments in your data; otherwise the tracer alone is the faster route.

## Pitfalls

- **Edges and gradients traced as filaments**: carbon and ice edges score like filaments on their bright side; the
  edge test removes most. Draw a few filaments by hand and train FilamentNet when the tracer follows edges.
- **Splitting a filament between half sets**: neighbouring segments overlap and share pixels; Celeris keeps every
  filament in one half set, and so must any export or re-split.
- **Polarity**: the trace's direction is arbitrary; the refinement decides between $\psi$ and $\psi + 180°$ per
  filament.

## References

1. He S, Scheres SHW (2017) Helical reconstruction in RELION. *Journal of Structural Biology* 198:163-176. [doi:10.1016/j.jsb.2017.02.003](https://doi.org/10.1016/j.jsb.2017.02.003)
2. Wagner T, Lusnig L, Pospich S, Stabrin M, Schönfeld F, Raunser S (2020) Two particle-picking procedures for filamentous proteins: SPHIRE-crYOLO filament mode and SPHIRE-STRIPER. *Acta Crystallographica Section D* 76:613-620. [doi:10.1107/S2059798320007342](https://doi.org/10.1107/S2059798320007342)
3. Ronneberger O, Fischer P, Brox T (2015) U-Net: Convolutional Networks for Biomedical Image Segmentation. *Medical Image Computing and Computer-Assisted Intervention - MICCAI 2015, Lecture Notes in Computer Science*, 234-241. [doi:10.1007/978-3-319-24574-4_28](https://doi.org/10.1007/978-3-319-24574-4_28)
4. Kiryo R, Niu G, du Plessis MC, Sugiyama M (2017) Positive-Unlabeled Learning with Non-Negative Risk Estimator. *Advances in Neural Information Processing Systems* 30. <https://proceedings.neurips.cc/paper/2017/hash/7cce53cf90577442771720a370c3c723-Abstract.html>
5. Yuksel C, Schaefer S, Keyser J (2011) Parameterization and applications of Catmull-Rom curves. *Computer-Aided Design* 43:747-755. [doi:10.1016/j.cad.2010.08.008](https://doi.org/10.1016/j.cad.2010.08.008)
