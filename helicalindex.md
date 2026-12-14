# HelicalIndex: candidate helical symmetries from layer lines

## In plain words

In many filaments the same protein repeats like the steps of a spiral staircase. To compute a map you need to know the
staircase: how high each step is, and how far it turns.

A regular pattern leaves regular lines when a picture is split into waves, and the positions of these lines depend on
the steps. This job reads the lines and lists the staircases that could have made them. Often several fit, so the
result is a list of candidates and not an answer. Test the best ones; a wrong staircase gives a wrong map that can
still look convincing.

## The problem

Helical refinement needs the **rise** (Å per subunit along the axis), the **twist** (degrees per subunit about it)
and the point group $C_n$ about the axis before it starts, and a C1 map of filament segments may not resolve them: its
subunits are blurred about the axis, and a screw search on it ([[HelicalSearch: the helical symmetry of a map|helicalsearch]]) can return a multiple of the true
screw or a screw along a groove. The power spectra of the segments carry the symmetry independently of any map.
**HelicalIndex** (*Helical symmetry from layer lines*) lists candidate symmetries from the layer lines of filament power
spectra. Its inputs are filament segments (a 2D classification of them, a selection of its classes, or their
extraction), a map of the filament, or both. The job proposes; the user chooses one candidate on its page, and from
then on the job is the `helix` input of a helical refinement. Several lattices explain the same lines (lattices of
the same pitch whose Bessel orders differ by one; the two hands), so the answer is a ranked list of candidates to
test, not a determination: on the data below, the true symmetry was not always ranked first, and sometimes not among
the first ten. Helical work is experimental in Celeris.

## The idea in simple terms

A helix scatters like a set of stacked diffraction gratings. Its Fourier transform is not spread over the plane but
concentrated on horizontal lines, the **layer lines**, whose heights are set by the helix's pitch and rise and whose
patterns across the axis are set by how many helices of subunits wind past each other (Figure 1). Reading the heights
and the first peaks of the lines and finding the lattice that predicts them is called **indexing**. It is the classical
way to determine a helical symmetry, and it works from the segments' images alone, before any map exists.

The picture leaves out the hand: a power spectrum is the same for a helix and its mirror image, so indexing gives
$|\Delta\phi|$ and the hand must come from a map.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/helical-layerlines.svg"><img src="figures/helical-layerlines.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* The power spectrum of a side view of a simulated helix (rise 10 Å, twist 65.45°, radius 40 Å, 11 subunits in 2 turns): the intensity lies on layer lines at $Z = l / (110$ Å$)$, in Å⁻¹, each carrying a Bessel function of the order $n$ given beside it. Low orders peak close to the meridian, high orders far from it; the meridian at $1/10$ Å⁻¹ is the rise.


## The model

The index follows Klug, Crick and Wyckoff (1958) and Diaz et al. (2010). A helix with rise $p$ and twist
$\Delta\phi$ has layer lines at heights

$$Z(n, m) = \frac{n}{P} + \frac{m}{p}$$

$$P = \frac{360°\, p}{\Delta\phi}$$

where $P$ is the pitch of the 1-start helix and $n$ and $m$ are integers. A line carries the Bessel function
$J_n(2\pi r R)$ of the subunits at radius $r$. Its first maximum from the meridian lies at $2\pi r R_1 = x_n$
($x_1 = 1.84$, $x_{10} = 11.8$, about $n + 0.81 n^{1/3}$). With Cn symmetry, only orders that are multiples of $n$
occur. A power spectrum shows $|n|$ and $|\Delta\phi|$ but not their signs, so the hand is not determined.

Two pictures are made from a set of segments, each turned so that the axis is vertical ([[Fourier transforms, sampling and filters|fourier]]):

- the **sum of power spectra** $\sum_i |F_i|^2$: independent of each segment's azimuth and of its register along the
  axis, so its layer lines survive where an average blurs them;
- the **power spectrum of the sum** $|\sum_i F_i|^2$: coherent, so it keeps only what the segments share in
  register.

For a map, the side views at azimuths $\phi$ about the axis take the place of the segments: by the projection
theorem each view's transform is the central plane of the map's 3D transform at angle $\phi$, so the mean of the
views' power spectra is the cylindrical average of the map's 3D power spectrum, and the power spectrum of their mean
is the coherent counterpart. A projection at $\phi + 180°$ is the mirror of the one at $\phi$, so views are grouped
over 180°.

## The algorithm

Segments: the 2D classification's stored spectra (written at the end of its run, from the particles it holds) are
used when their grid reaches `res_a`; else the spectra are computed from the particle images (each segment's power
spectrum turned by its class angle and in-plane angle, 2x padded). A selection of classes keeps those classes.

Map: the map is Fourier-cropped to the spectra's grid (at most 512 points with the padding), its density's long axis
is put on z (`axis` auto), it is projected along y after turning it about z by each of `azimuths` angles, and each
view is windowed (the whole length with a cosine taper at the ends, across the axis the filament's radius plus a
margin). White noise of 0.1 times the map's voxel standard deviation (projected, seeded) is added to the views: in a
noise-free map (a model's map, a masked one) the window's side lobes between the lines read as lines once the power
is on a log scale (a synthetic C3 helix: no line found without it, 7 lines and the truth first with it).
A symmetrised map shows every layer line of its repeat, so lines fill about a third of the rows: when the rule of
step 1 finds fewer than 4 lines in a map's views, the lines are found again with a running 20th percentile as the
background and the noise measured from the rows below the median only (TMV's helical map: 0 lines by the plain rule,
25 by this one; the synthetic C3 helix keeps the plain rule, which ranks its truth higher).

Indexing, the same for segments and maps:

1. **Lines.** The spectrum, divided by its ring median, is folded over $\pm Z$ and $\pm R$. Each row's mean of its
   strongest tenth, less a running median along $Z$, is expressed in robust standard deviations; the maxima at
   $z \geq 3.5$ are the lines. For each line, $R_1$ is the first maximum of its profile across the axis, measured
   against the rows beside it. With the outer radius $r_{\mathrm{out}}$ (half the picking's filament width, else the
   edge of the class average), the line's lowest order $n$ satisfies $x_n \leq 1.15 \cdot 2\pi r_{\mathrm{out}} R_1$
   plus one Fourier pixel, and $x_n$ is at least 0.5 of that value. A line that peaks on the meridian is $n = 0$: a
   meridional reflection at $m / p$.
2. **Lattices.** Each $(p, |\Delta\phi|, C_n)$ gains the weight $w_i$ (the line's $z$, at most 12) of every observed
   line whose lowest predicted order lies in that line's range. It loses 0.5 times the median weight for each
   predicted line of order $|n| \leq 2$ that is not observed, and 0.1 times it for each other unobserved predicted
   line. Candidates are generated from the three strongest lines, where every assignment $(n, m)$ gives $\Delta\phi$
   exactly at each rise, and from meridional lines, which give the rise $m / Z$. Each candidate is refined on finer
   local grids.
3. **Order shifts.** On lines with $m \ne 0$, the lattice $1/p' = 1/p + d/P$ (the same pitch) predicts the same line
   positions with every order changed to $n - m d$. Only $R_1$ separates such lattices, through the radius that their
   high orders imply. A candidate whose orders of 8 and above imply a radius other than 0.92 $r_{\mathrm{out}}$ loses
   the median weight per 5 % of difference, at most 1.5 times. Candidates of the same pitch are marked "same lines as
   #k, orders shifted by d".
4. **Consensus.** Lines are found in all segments and in the largest four classes. Candidates are generated on each
   set and ranked by the mean over the classes of score / line weight, each value clipped at 0. Summing classes that
   are turned slightly differently smears the near-meridian peaks across $R$: for MAVS (EMPIAR-10031), the 18 Å line
   read $|n|$ 3 to 8 in all segments and 1 in its individual classes.
5. **Coarse operators.** For each candidate $g = (p, \Delta\phi)$ and a resolution $d$, two coarse operators are
   listed. The first is $k g$ (twist wrapped to $(-180°, 180°]$) for the smallest $k$ with $k p \geq d$. The second is
   the $k$ with the smallest $|k \Delta\phi|$, which spans about an integer number of turns. Each operator comes with
   its $k$ fine candidates $\left(k p / k,\ (k\Delta\phi + 360° m)/k\right)$, $m = 0 \ldots k-1$. For TMV,
   $5 g$ = 7.04 Å / 110.15°, $16 g$ = 22.53 Å / -7.52° and $49 g$ = 69.0 Å / -0.53° (the axial repeat).

The choice: *Choose…* stores the rise, twist, point group and the candidate it came from in the job's summary. A
refinement's `helix` input reads it and fills the helical settings left at their defaults;
a value that differs is refused, except the twist's sign (the hand is not in a power spectrum). Once a job was made
with the choice, a new choice makes a copy of this job instead, so a refinement's input never changes under it.

## In the code

The map's side views and their spectra:

<details><summary><code>celeris.helindexjob.map_spectra</code> · celeris/helindexjob.py:508 · 55 lines</summary>

```python
def map_spectra(vol, apix: float, s: HelicalIndexSettings, dev, log=print) -> tuple[dict, torch.Tensor, dict]:
    """The spectra of a map's side views (_result kind "map", linear), the map with its axis on z (on the spectra's
    box) and what was done (axis, radius, grid)."""
    from . import helical as hx
    from .helsearch import _outer_radius
    t0 = time.perf_counter()
    v = torch.as_tensor(np.asarray(vol, np.float32) if not torch.is_tensor(vol) else vol, dtype=torch.float32).to(dev)
    n0 = int(v.shape[0])
    b = hs.grid_box(n0, float(apix), float(s.res_a or 0))
    v = fourier_crop(v, b)
    ap = n0 * float(apix) / b
    if s.lowpass_a:
        v = hx._lowpass(v, ap, float(s.lowpass_a))
    axis = dict(mode=str(s.axis).lower())
    if axis["mode"] == "auto":
        a, com = hx._principal_axis(v)
        v = hx.moved_map(v, hx._rot_to(a), com)
        axis.update(tilt_deg=round(math.degrees(math.acos(min(1.0, abs(float(a[2]))))), 2),
                    offset_a=round(float(com[:2].norm()) * ap, 2))
    outer = float(s.radius_a) or _outer_radius(v, ap)
    G = max(1, int(s.azimuth_groups))
    n = int(s.azimuths)
    az = np.arange(n) * 360.0 / n
    sector = (np.floor((az % 180.0) / (180.0 / G)).astype(np.int64)).clip(0, G - 1)
    img = side_views(v, az)                                   # (n, b, b): rows z, columns x
    # a little white noise (DITHER x the map's sd per voxel, projected: x sqrt(b); seeded): a map without noise - a
    # model's map, a masked or symmetrised one - has a power spectrum falling by many decades, and in its log the
    # window's side lobes between the layer lines read as lines (synthetic C3 helix: 0 lines found without, 7 with
    # 0.1, the truth first); far below the noise of any map from images
    g = torch.Generator(device="cpu").manual_seed(0)
    sd = DITHER * float(v.std()) * math.sqrt(b)
    img = img + sd * torch.randn(img.shape, generator=g).to(img.device)
    c = (torch.arange(b, device=img.device, dtype=torch.float32) - b // 2) * ap
    bgc = c.abs() > outer
    if int(bgc.sum()) < 4:
        bgc = c.abs() > 0.4 * b * ap
    img = img - img[:, :, bgc].mean((1, 2))[:, None, None]
    img = img * window(b, outer / ap, img.device)
    acc = hs.Accumulator(G + 1, b, hs.PAD, img.device, coherent=True)
    ft = torch.fft.rfft2(img, norm="forward")
    for i in range(0, n, 16):
        sl = slice(i, i + 16)
        acc.add(ft[sl], np.zeros(len(az[sl]), np.int64), np.zeros(len(az[sl])))
        acc.add(ft[sl], 1 + sector[sl], np.zeros(len(az[sl])))
    sums, avg = acc.mean()
    ps_sum = hs.spectra_of_images(avg, b, hs.PAD)
    names = ["all azimuths"] + [f"{k * 180 / G:.0f}–{(k + 1) * 180 / G:.0f}° (+180°)" for k in range(G)]
    res = hs._result("map", sums, ps_sum, avg, acc.n.numpy().astype(np.int64), ap, b, hs.PAD, list(range(G + 1)),
                     [0.0] * (G + 1), source="map", group_names=names, radius_a=round(outer, 1), azimuths=n,
                     axis=axis, seconds=round(time.perf_counter() - t0, 2))
    log(f"[helindex] map: {n} side views on a {b}^3 box ({ap:.2f} A/px, Nyquist {2 * ap:.2f} A), axis {axis['mode']}"
        + (f" (principal axis {axis['tilt_deg']} deg from z)" if "tilt_deg" in axis else "")
        + f", outer radius {outer:.0f} A, {time.perf_counter() - t0:.1f} s")
    return res, v, dict(axis=axis, radius_a=round(outer, 1), box=b, apix=round(ap, 4), box_in=n0,
                        apix_in=round(float(apix), 4), azimuths=n)
```

</details>

[celeris/helindexjob.py lines 508-562 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/helindexjob.py#L508-L562)

The layer lines of one spectrum:

<details><summary><code>celeris.helindex.observed_lines</code> · celeris/helindex.py:157 · 69 lines</summary>

```python
def observed_lines(lg: np.ndarray, dk: float, radius_a: float, z_min: float = 3.5, max_order: int = 30,
                   r_max: float | None = None, bg: bool = True, dense: bool = False) -> list[dict]:
    """The layer lines of a log10 power-spectrum plane (P, P) with the filament axis vertical (rows = Z): dicts
    Z (1/A), spacing_a (1/Z), z (strength in robust sd), r1 (1/A: the first maximum from the meridian), r_peak (the
    highest), meridional, n_max (step 1 of the module docstring), strongest first. dense: the background a running
    20th percentile and the rows' noise from the residuals below their median only (a map's side views: every layer
    line of the repeat is there, a third of the rows are lines; a running median and a two-sided spread count them as
    background and noise - TMV's helical map 033 read 0 lines)."""
    from .helspectra import plane
    a = plane(lg, bg, r_max) if bg else np.asarray(lg, np.float64)
    q = fold(a)                                           # (Z, R) >= 0
    nz, nr = q.shape
    prof = np.full(nz, np.nan)
    for i in range(nz):
        v = q[i, :]
        v = v[np.isfinite(v)]
        if len(v) >= 8:
            k = max(2, len(v) // 10)
            prof[i] = np.mean(np.partition(v, len(v) - k)[-k:])
    ok = np.isfinite(prof)
    if ok.sum() < 20:
        return []
    from scipy.ndimage import median_filter
    pf = np.where(ok, prof, np.nanmedian(prof))
    if dense:                                             # (lines in ~40 % of the rows lift a running median)
        from scipy.ndimage import percentile_filter
        base = percentile_filter(pf, DENSE_PCT, size=21, mode="nearest")
    else:
        base = median_filter(pf, size=21, mode="nearest")
    res = pf - base
    lo = 2                                                # the equator and its neighbour rows are not lines
    rr = res[lo:][ok[lo:]]
    med = np.median(rr)
    if dense and (rr < med).sum() >= 10:
        sd = 1.4826 * np.median(med - rr[rr < med]) or 1e-6
    else:
        sd = 1.4826 * np.median(np.abs(rr - med)) or 1e-6
    z = res / sd
    lines = []
    for i in range(lo + 1, nz - 1):
        if not ok[i] or z[i] < z_min or z[i] < z[i - 1] or z[i] < z[i + 1]:
            continue
        if i + 2 < nz and z[i] < z[i + 2] or z[i] < z[i - 2]:
            continue
        den = z[i - 1] - 2 * z[i] + z[i + 1]
        di = 0.5 * (z[i - 1] - z[i + 1]) / den if den < 0 else 0.0
        Z = (i + float(np.clip(di, -0.5, 0.5))) * dk
        rows = q[max(0, i - 1):i + 2]
        off = np.concatenate([q[max(0, i - 6):max(0, i - 3)], q[i + 4:i + 7]])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            c = np.nanmean(rows, 0) - (np.nanmean(off, 0) if len(off) else 0.0)
        raw = np.nan_to_num(c, nan=0.0)
        c = np.convolve(raw, np.ones(3) / 3, mode="same")
        c[:3] = raw[:3]                                   # (near the meridian unsmoothed: J_1's zero at R = 0)
        cm = float(np.max(c)) if len(c) else 0.0
        if cm <= 0:
            continue
        r_peak = int(np.argmax(c))
        loc = [j for j in range(nr) if c[j] >= 0.5 * cm and (j == 0 or c[j] >= c[j - 1])
               and (j == nr - 1 or c[j] >= c[j + 1])]
        r1 = loc[0] if loc else r_peak
        merid = bool(raw[0] >= raw[1] >= raw[2] and raw[0] >= 0.5 * cm)
        lines.append(dict(Z=Z, spacing_a=round(1.0 / Z, 3), z=round(float(z[i]), 2), r1=r1 * dk, r_peak=r_peak * dk,
                          meridional=bool(merid),
                          **dict(zip(("n_min", "n_max"), (0, 0) if merid else
                                     order_range(r1 * dk, radius_a, dk, max_order)))))
    lines.sort(key=lambda l: -l["z"])
    return lines
```

</details>

[celeris/helindex.py lines 157-225 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/helindex.py#L157-L225)

The lattices scored against the observed lines:

<details><summary><code>celeris.helindex.score_lattices</code> · celeris/helindex.py:233 · 62 lines</summary>

```python
def score_lattices(lines: list[dict], dk: float, rise, twist, cn: int = 1, max_order: int = 30,
                   soft: bool = False) -> dict:
    """Step 2's score of (rise, |twist|) arrays with Ccn: dict(score, explained (weight share of the observed lines
    matched), matched (L, n) bool, orders (L, n): each line's lowest order of the lattice (-1: none within the
    tolerance), predicted (lines of the lattice up to the highest observed one), missing (predicted, not observed)).

    A line is explained when the lattice puts a line there whose LOWEST order (the one that peaks nearest the meridian,
    so the one its first maximum R1 shows) lies in the line's range [n_min, n_max] (order_range); a lattice that puts
    a lower order there predicts the line's first maximum nearer the meridian than it is."""
    r = np.asarray(rise, np.float64).reshape(-1)
    t = np.abs(np.asarray(twist, np.float64).reshape(-1))
    a = t / (360.0 * r)
    b = 1.0 / r
    L = len(lines)
    tol = TOL_PX * dk
    if not L or not len(r):                             # (no lines, or no candidates: nothing to score)
        z = np.zeros(len(r))
        return dict(score=z, explained=z, matched=np.zeros((0, len(r)), bool), orders=np.zeros((0, len(r)), int),
                    predicted=z, missing=z, missing_low=z)
    Zo = np.array([l["Z"] for l in lines])
    w = np.minimum(np.array([l["z"] for l in lines]), W_MAX)
    wm = float(np.median(w))
    n_hi = np.array([min(l["n_max"], max_order) for l in lines])
    n_lo = np.array([min(l.get("n_min", 0), max_order) for l in lines])
    zmax = float(Zo.max()) + 2 * dk
    orders = np.full((L, len(r)), -1, np.int64)
    best = np.full((L, len(r)), np.inf)
    top = int(min(max_order, max(n_hi.max(), LOW_ORDER) + 2))
    for n in range(0, top + 1, cn):                    # lowest order first: the first one landing is the line's
        for sgn in ((1,) if n == 0 else (1, -1)):
            x = Zo[:, None] - sgn * n * a[None, :]
            d = np.abs(x - b[None, :] * np.round(x / b[None, :]))
            new = (d <= tol) & (orders < 0)
            orders[new] = n
            best = np.where(new, d, best)
    inr = (orders >= n_lo[:, None]) & (orders <= n_hi[:, None])
    near = (orders >= 0) & ((orders == n_lo[:, None] - cn) | (orders == n_hi[:, None] + cn))
    if soft:
        h = np.exp(-0.5 * (np.where(orders >= 0, best, np.inf) / (0.5 * tol)) ** 2) * (inr + 0.3 * near)
    else:
        h = inr.astype(np.float64)
    explained = (w[:, None] * h).sum(0) / w.sum()
    # predicted lines up to zmax (|n| up to what any observed line allows); the low orders' ones not observed
    n_vis = int(max(n_hi.max(), LOW_ORDER))
    miss_low = np.zeros(len(r))
    npred = np.zeros(len(r))
    for n in range(0, n_vis + 1, cn):
        for sgn in ((1,) if n == 0 else (1, -1)):
            m_lo = np.ceil((1.5 * dk - sgn * n * a) / b)
            m_hi = np.floor((zmax - sgn * n * a) / b)
            npred += np.clip(m_hi - m_lo + 1, 0, None)
            if n > LOW_ORDER:
                continue
            for mm in range(int(m_lo.min()), int(m_hi.max()) + 1):
                Zp = sgn * n * a + mm * b
                ok = (mm >= m_lo) & (mm <= m_hi)
                seen = (np.abs(Zp[None, :] - Zo[:, None]) <= tol).any(0)
                miss_low += ok & ~seen
    miss = np.clip(npred - (orders >= 0).sum(0), 0, None)
    score = (w[:, None] * h).sum(0) - LOW_PENALTY * wm * miss_low - LINE_PENALTY * wm * miss
    return dict(score=score, explained=explained, matched=inr, orders=orders, predicted=npred, missing=miss,
                missing_low=miss_low)
```

</details>

[celeris/helindex.py lines 233-294 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/helindex.py#L233-L294)

A chosen symmetry filling a refinement's helical settings:

<details><summary><code>celeris.helindexjob.fill_settings</code> · celeris/helindexjob.py:151 · 81 lines</summary>

```python
def fill_settings(project: Project, spec, ref, given: dict) -> tuple[int, dict]:
    """A `helix` input (jobinputs.apply): (the job's id, the helical settings it fills). Settings left at their
    defaults are filled; one given with another value is refused (the twist of either sign: the hand is the user's).
    A consumer whose helical settings are one per class (HeteroRefine) gets one value for every class; a list given
    there passes only when every entry is the held value (or the default)."""
    import dataclasses
    from .jobinputs import parse_ref
    per_class = any(f.name == "helical_rise_a" and isinstance(f.default, tuple)
                    for f in dataclasses.fields(spec.settings))
    if per_class:
        orig, given = dict(given), dict(given)
        for f, _, default in HELIX_FIELDS:
            g = given.get(f)
            if isinstance(g, str) and ("," in g or ";" in g):
                g = [x.strip() for x in g.replace(";", ",").split(",") if x.strip()]
            if isinstance(g, (list, tuple)):
                try:
                    vals = {str(x).strip().upper() if f == "helical_sym" else
                            (abs(float(x)) if f == "helical_twist_deg" else float(x)) for x in g
                            if str(x).strip() not in ("", "0", "0.0") and (f != "helical_sym" or
                                                                         str(x).strip().upper() != "C1")}
                except (TypeError, ValueError):
                    raise ValueError(f"{spec.type}: {f} = {g!r} is not a list of numbers") from None
                if len(vals) > 1:
                    raise ValueError(f"{spec.type}: {f} gives several values ({', '.join(map(str, sorted(vals)))}) "
                                     "but the helix input holds one for every class: clear one or the other")
                given[f] = next(iter(vals)) if vals else None
        signs = [x for x in (orig.get("helical_twist_deg") if isinstance(orig.get("helical_twist_deg"), (list, tuple))
                             else []) if str(x).strip() not in ("", "0", "0.0")]
        jid, out = fill_settings(project, _Scalar(spec), ref, given)
        out = {k: (v,) for k, v in out.items()}
        if len(signs) > 1:                      # a hand per class, typed: kept (the held |twist|)
            out["helical_twist_deg"] = tuple(math.copysign(abs(out["helical_twist_deg"][0]), float(x)) for x in signs)
        return jid, out
    from .jobinputs import parse_ref
    j = project.job(parse_ref(ref)[0])
    if j.type not in HELD_BY:
        raise ValueError(f"{spec.type}: the helix input takes a Helical symmetry job (or a HelicalIndex, HelicalSearch "
                         f"or HelicalScan job), or a helical Refine3D that refined its rise and twist, not {j.name}")
    h = chosen_of(j)
    what = f"{j.type} {j.id:03d}"
    if j.status == "deleted":
        raise ValueError(f"{spec.type}: {what} was deleted: clear the helix input (the helical values stay as typed)")
    if h is None and j.type in REFINED_TYPES:
        raise ValueError(f"{spec.type}: {what} " + ("has not finished" if j.status != "finished" else
                         "did not refine a helical symmetry (helical_search off, or not a helical refinement)") +
                         ": clear the helix input, or choose a refinement that searched the rise and twist")
    if h is None:
        if j.status != "finished":
            raise ValueError(f"{spec.type}: {what} has not finished: once it has, choose a symmetry on its page "
                             "(Choose…), then make this job")
        raise ValueError(f"{spec.type}: choose a symmetry on {what}'s page first (Choose… on a candidate, or the "
                         "rise and twist typed): it holds candidates, none is chosen")
    out = {}
    for f, k, default in HELIX_FIELDS:
        g = given.get(f)
        want = h[k]
        if g in (None, ""):
            out[f] = want
            continue
        if f == "helical_sym":
            gs = str(g).strip().upper()
            if gs in ("", default):
                out[f] = want
            elif gs != str(want).upper():
                raise ValueError(f"{spec.type}: {f} is {gs}, but {what} holds {want} ({helix_text(h)}). Leave it, or "
                                 "clear the helix input to type your own")
            continue
        try:
            gv = float(g)
        except (TypeError, ValueError):
            raise ValueError(f"{spec.type}: {f} = {g!r} is not a number") from None
        if gv == default:
            out[f] = want
        elif f == "helical_rise_a" and abs(gv - want) > 5e-4 * want + 1e-6 or \
                f == "helical_twist_deg" and abs(abs(gv) - abs(want)) > 5e-3:
            raise ValueError(f"{spec.type}: {f} is {gv:g}, but {what} holds {helix_text(h)}. Choose that value on "
                             f"its page (Choose…), or clear the helix input to type your own")
        else:
            out[f] = gv                       # (its own value: the other hand of the twist, a rounding)
    return j.id, out
```

</details>

[celeris/helindexjob.py lines 151-231 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/helindexjob.py#L151-L231)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `rise_min_a`, `rise_max_a` | 1, 30 | The rise window (Å per subunit) the lattices are generated in. |
| `point_group` | search | search: every $C_n$ up to `cn_max`, the best lattice of each listed; or one fixed group (C1 for a C1 refinement, C2, ...): only its lattices are indexed. |
| `cn_max` | 6 | The largest $C_n$ about the axis that the search tries. |
| `radius_a` | 0 | The filament's outer radius (Å), which sets each line's Bessel orders. 0: half the picking's filament width or the class average's edge (segments), the radial profile (map). |
| `consensus` | on | Segments: rank by all segments and the largest classes together; off: all segments only. |
| `coarse_res_a` | 0 | The coarse operators listed are coarser than this (Å). 0: the map's resolution, or the spectra's Nyquist. |
| `res_a` | 0 | Segments: the spectra's Nyquist (Å; computed from the images when the stored ones are coarser; 0: the stored spectra). Map: Fourier crop to it (0: the map's own Nyquist). |
| `axis` | auto | Map: auto (its density's long axis put on z) or z. |
| `azimuths` | 72 | Map: side views about the axis. |
| `azimuth_groups` | 4 | Map: groups of neighbouring views shown apart. |
| `lowpass_a` | 0 | Map: low-pass before projecting (Å). |
| `cls` | 0 | Map: the class of a job with several maps (0: the class with most particles). |

## Reading the results

- **The candidate table**: per candidate its rise, |twist|, point group, pitch, the share of the lines' weight it
  explains, the predicted lines not observed, its coarse operators, and "same lines as #k" for lattices that predict
  the same line positions. With both inputs the summary says whether the best candidates of the segments and of the
  map agree.
- **The spectra**: *Show* draws a candidate's predicted lines at the radius of each Bessel order's first maximum.
  Lines it predicts that are not there, or lines it leaves unexplained, speak against it.
- An index is a short list of candidates to score on a map, not an answer: the first few, both hands, belong in a
  [[HelicalSearch: the helical symmetry of a map|helicalsearch]] or in helical refinements compared on the same particles.

How the true symmetry ranked on public data (2D classifications of the segments; their stored spectra at a Nyquist
of 5.8 Å unless noted):

| Data | Lines | True symmetry | Rank of the truth |
|---|---|---|---|
| TMV (EMPIAR-13339), 13,186 segments in 30 classes | | 1.40 Å / 22.04° | 2nd (first: 1.368 Å / 21.60°, the same 22.8 Å pitch), also on spectra recomputed at 3.65 Å |
| TMV, another classification, 14,078 segments | 1-start pitch 22.84 to 22.88 Å (true 22.87 Å) and the 68.5 Å repeat found | 1.3997 Å / 22.036° | 3rd (after 1.459 Å / 22.98° and 1.371 Å / 21.60°) |
| TMV, the helically refined map (2.33 Å, side views at 1.28 Å per pixel) | 25 | as above | 7th of nine lattices of the same pitch and repeat |
| TMV, the C1 map before helical refinement (3.96 Å at 1.83 Å per pixel, axis 48.7° from z, found) | 13 | as above | not among the first two; the same family |
| MAVS (EMPIAR-10031), 11,711 segments | 3 (40, 18 and 11.4 Å) | 5.06 Å / 101.21° | 1st (5.02 Å / 101.3°); on spectra recomputed at the stack's Nyquist, not among the first ten |

Every source finds the pitch and the repeat; what it cannot always tell is the number of subunits per turn, because
lattices of one pitch differ only in the orders they give the high-order lines. Ranking by the sum over all segments
alone put the TMV truth first on the 5.8 Å spectra but lost the MAVS lattice, which is why the consensus over classes
is the default. Such a family of candidates is what [[HelicalSearch: the helical symmetry of a map|helicalsearch]] (*Search a map with this index*) or helical
refinements of the first few candidates, compared on the same particles, separate.

## Pitfalls

- **Taking the first candidate**: the first is often a lattice of the right pitch with the wrong number of subunits
  per turn. Score the first few on a map ([[HelicalSearch: the helical symmetry of a map|helicalsearch]]) or refine them side by side.
- **The hand**: a power spectrum has none. A chosen twist's sign may be changed by the refinement's map; the `helix`
  input accepts the other sign.
- **A wrong radius**: the Bessel orders, and so the lattices, depend on `radius_a`; give the filament's outer radius
  when the picking's width is not it.
- **A noise-free or masked map**: its window's side lobes can read as lines; the job adds a little noise to the views
  for this reason.

## References

1. Klug A, Crick FHC, Wyckoff HW (1958) Diffraction by helical structures. *Acta Crystallographica* 11:199-213. [doi:10.1107/S0365110X58000517](https://doi.org/10.1107/S0365110X58000517)
2. Diaz R, Rice WJ, Stokes DL (2010) Fourier-Bessel reconstruction of helical assemblies. *Methods in Enzymology* 482:131-165. [doi:10.1016/S0076-6879(10)82005-1](https://doi.org/10.1016/S0076-6879(10)82005-1)
