# ImportPicks: another program's particle locations on this project's micrographs

## In plain words

Perhaps you have already found your particles with another program. This step brings their positions into your
project, so that you do not have to search again.

That sounds simple, but programs do not always agree on how a picture is stored. One may save it upside down, or at a
different size. The positions then land on empty ice, although their number looks right. This step checks whether
there really is something at the positions, also tries them flipped, and refuses them when a flipped version fits
clearly better.

## The problem

*Import particle locations* (ImportPicks) reads particle coordinates written by another program (cryoSPARC, RELION,
crYOLO, EMAN, Topaz or a plain table), finds the project's micrograph each coordinate belongs to, converts the
coordinate to that micrograph's pixels and writes the result as picks, which [[Extract: cutting particle images out of the micrographs|extract]] cuts like those of [[Pick and ManualPick: finding particles on micrographs|pick]].
No particle image is read. It is the inverse of the ExportPicks job: picks exported and imported again come back at
the same coordinates.

The same movies processed by two programs give micrographs that differ in name, sometimes in pixel size (binning,
super-resolution) and sometimes in orientation: RELION reads TIFF movies with the rows in the opposite order to most
other readers, so its micrographs are the top-to-bottom mirror of those written in file row order. A coordinate is
meaningful only together with its micrograph's name, shape and row order. A wrong match, scale or mirror produces
picks on empty ice that look correct in a count but give no particles in 2D classes.

## The idea in simple terms

Laying another program's picks on your micrographs is like laying a transparency of dots over a photograph: the dots
must be scaled to the photograph's size and the transparency must not be upside down. Whether it is upside down can be
seen without knowing anything about the other program: if the dots sit on particles, the places under them are darker
than their surroundings far more often than chance; flipped over, they land on random places. ImportPicks measures
that for every way the transparency could be flipped and refuses a mapping when another fits clearly better.

## The model

A source coordinate $(x_s, y_s)$ is in pixels of the source micrograph, $x$ the column and $y$ the row in file order,
the box centre at integer pixel centres. cryoSPARC stores fractions $f_x, f_y$ of the micrograph shape $(n_y, n_x)$:
$x_s = f_x n_x$, $y_s = f_y n_y$. The project's coordinate is

$$x = s\,(x_s - \delta_x / a_s), \qquad y = s\,(y_s - \delta_y / a_s)$$

with $s$ the scale from source pixels to the project's, $a_s$ the source pixel size and $\delta$ the alignment shift in
Å when re-centring (RELION's origin and cryoSPARC's shift have the same sign: the particle's centre is the coordinate
minus the shift). The scale is the shapes' ratio $s = n_x / n_{x,s}$ when the file gives the source shape (it then holds
the same field of view whatever the stated pixel sizes), else $a_s / a$, else 1 - the same pixel size assumed,
with a warning, and refused when the coordinates' 99.5th percentile then lies beyond the micrograph (the extent never sets a
scale: picks clustered in one part of the micrographs would). A mirror then maps $y \to n_y - 1 - y$ (and $x \to n_x -
1 - x$); a transpose swaps $x$ and $y$ before scaling.

The orientation is tested on the micrographs, not assumed. Each micrograph $m$ is block-binned to about 12 pixels per
particle diameter $d$, its slow background removed, and a contrast map is computed: the mean over a disk of radius
$0.33 d$ less the mean over an annulus from $0.6 d$ to $0.9 d$, in robust standard deviations of the map over the
whole micrograph. For a candidate mapping $T$ and the picks $p$ of the checked micrographs, with $\sigma = -1$ for
particles darker than the background,

$$z_T = \frac{1}{\sqrt{N}} \sum_p \sigma\, \frac{D_m(T(p)) - \mu_m}{s_m}$$

where $D_m$ is the contrast map, $N$ the number of picks scored, and $\mu_m$ and $s_m$ the median and robust spread
of $D_m$ over all positions. Picks on particles give $z$ of several units; the same picks mirrored land at unrelated
positions and give $z$ near 0. The mapping as set is **confirmed** when its $z$ is at least 4. Another mirror image
**wins** when its $z$ is at least 4 and exceeds that of the mapping as set by at least 3, or by a quarter of its own
$z$ if that is more.

## A worked example

Figure 1 checks the true particle positions of the simulated micrograph of the [[Pick and ManualPick: finding particles on micrographs|pick]] page (150 particles of 160 Å,
2 Å per pixel), written as another program would. On the contrast map the picks as written score $z$ = 40.8; mirrored
top to bottom they score 1.7, and the other mirror images 1.1 to 4.3. The transposed images reach about 4 because the
micrograph is crowded: a random position lands on a particle often enough to lift the mean. The margin of the rule
(3, or a quarter of the winner's $z$) is there for such cases; here the mapping as written is confirmed and no other
image comes close.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/importpicks-check.png"><img src="figures/importpicks-check.light.png" alt="Figure 1" width="100%"></picture>

*Figure 1.* Left: the contrast map of a simulated micrograph (one quarter shown; particles dark in the micrograph, bright here) with the true particle positions as written (solid) and mirrored top to bottom (dashed). Right: $z$ of the picks on the contrast map for every mirror image of the mapping; the dotted line is the confirmation level. Computed with `celeris.importpicks.contrast_map`.


## The algorithm

1. Read every coordinate file (format from the extension and the columns) into one table: micrograph name, $x_s$,
   $y_s$, score, source shape and pixel size where given, alignment shift.
2. Match the names to the project's micrographs: identical file names; names without cryoSPARC's numeric prefix and
   the suffixes motion correction, extraction and pickers add; the EPU name; the longest name contained in the other.
   A name fitting two micrographs at a level stops the job; `name_regex` replaces these levels.
3. Map the coordinates (scale, re-centring, transpose, mirrors, offsets) per micrograph.
4. Check: on the micrographs with the most picks (until 2,000 picks, at most 500 micrographs; the dashboard's 1024-pixel
   previews, and at most 30 micrograph files for those without one; the rest are skipped), compute $z_T$ for the mapping
   as set and its mirror images. A mirror image that wins by the rule above stops the job (`check` refuse) and names
   the settings that give it. The mean contrast patch around the picks locates the particles' average centre: an offset of more than a
   fifth of the diameter is reported.
5. Drop picks outside their micrograph, keep the higher-scored of picks closer than `min_distance_a`, and write the
   picks table (positions in Å, score, kept) and one catalog row per micrograph.

## In the code

Name matching, level by level:

<details><summary><code>celeris.importpicks.match_names</code> · celeris/importpicks.py:174 · 37 lines</summary>

```python
def match_names(names: list[str], mics: pd.DataFrame, regex: str = "") -> dict:
    """{matched: {source name: row of mics}, level: {source name: how}, ambiguous: {source name: [rows]},
    unmatched: [source names]}: exact file name, then normalised (norm_name), then the EPU name, then the longest
    stem one name holds whole (>= 8 characters with a digit) - at each level a name whose key two of our micrographs
    share is ambiguous, not matched. regex: only that (its key on both sides)."""
    ours = _our_names(mics)
    matched, level, ambiguous = {}, {}, {}
    left = list(dict.fromkeys(str(n) for n in names))
    if regex:
        rx = re.compile(regex)
        keyfns = [("regex", lambda p: _regex_key(rx, p))]
    else:
        keyfns = [("exact", base_name), ("normalised", norm_name), ("epu", epu_name)]
    for lvl, fn in keyfns:
        index: dict = {}
        for i, ns in enumerate(ours):
            for n in ns:
                k = fn(n)
                if k:
                    index.setdefault(k, set()).add(i)
        nxt = []
        for n in left:
            k = fn(n)
            rows = index.get(k) if k else None
            if rows and len(rows) == 1:
                matched[n], level[n] = next(iter(rows)), lvl
                ambiguous.pop(n, None)
            else:
                if rows and len(rows) > 1:
                    ambiguous[n] = sorted(rows)
                nxt.append(n)
        left = nxt
    if not regex and left:
        left = _stem_match(left, ours, matched, level, ambiguous)
    return dict(matched=matched, level=level, ambiguous={n: ambiguous[n] for n in left if n in ambiguous},
                unmatched=[n for n in left if n not in ambiguous],
                collisions={} if regex else collisions(matched))
```

</details>

[celeris/importpicks.py lines 174-210 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/importpicks.py#L174-L210)

The contrast map and the check:

<details><summary><code>celeris.importpicks.contrast_map</code> · celeris/importpicks.py:667 · 26 lines</summary>

```python
def contrast_map(img: np.ndarray, apix: float, diameter_a: float) -> tuple[np.ndarray, np.ndarray, int]:
    """(D, valid, b): the micrograph block-binned by b (~12 px per diameter), its slow background taken out, and the
    mean over a disk of radius 0.33 diameters less the mean over an annulus from 0.6 to 0.9 diameters, in robust sd
    units; valid: pixels whose annulus lies inside the micrograph."""
    from scipy.ndimage import gaussian_filter
    from scipy.signal import fftconvolve
    b = max(1, int(round(diameter_a / 12.0 / apix)))
    m = _bin(np.asarray(img, np.float32), b).astype(np.float64)
    a = apix * b
    r = diameter_a / a / 2.0
    m = m - gaussian_filter(m, 3.0 * r)
    m /= (1.4826 * np.median(np.abs(m - np.median(m))) + 1e-12)
    R = int(math.ceil(1.8 * r))
    yy, xx = np.mgrid[-R:R + 1, -R:R + 1]
    rr = np.hypot(xx, yy)
    disk = (rr <= 0.66 * r).astype(np.float64)
    ann = ((rr >= 1.2 * r) & (rr <= 1.8 * r)).astype(np.float64)
    D = fftconvolve(m, disk / disk.sum(), mode="same") - fftconvolve(m, ann / ann.sum(), mode="same")
    valid = np.zeros(D.shape, bool)
    if D.shape[0] > 2 * R and D.shape[1] > 2 * R:
        valid[R:-R, R:-R] = True
    else:
        valid[:] = True
    v = D[valid]
    D = (D - np.median(v)) / (1.4826 * np.median(np.abs(v - np.median(v))) + 1e-12)
    return D, valid, b
```

</details>

[celeris/importpicks.py lines 667-692 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/importpicks.py#L667-L692)

<details><summary><code>celeris.importpicks.check_orientation</code> · celeris/importpicks.py:759 · 91 lines</summary>

```python
def check_orientation(project: Project, mics: pd.DataFrame, rows: np.ndarray, qx: np.ndarray, qy: np.ndarray,
                      s: ImportPicksSettings, diameter_a: float, log=print) -> dict:
    """Score every mirror image of the mapping on the micrographs with the most picks (until CHECK_PICKS picks, at most
    check_micrographs or CHECK_MAX micrographs): the contrast map at the picks against every position of the micrograph,
    as a z over all the picks (sign: dark particles score positive). Returns the scores, the one set, the best, a
    verdict and the mean contrast patch around the picks as set (its peak: their offset)."""
    from .maputil import read_micrograph
    counts = pd.Series(rows).value_counts()
    most = int(s.check_micrographs) if s.check_micrographs > 0 else CHECK_MAX[0]
    max_files = min(most, CHECK_MAX[1])
    sq = bool((mics["nx"] == mics["ny"]).all())
    cands = candidates(sq)
    sign = -1.0 if s.dark else 1.0
    vals = {c[0]: [] for c in cands}
    # (candidates act on the coordinates after the transpose as set: their flips replace flip_x / flip_y, their transpose
    # is one more)
    used = next(c[0] for c in cands if (c[1], c[2], c[3]) == (False, bool(s.flip_x), bool(s.flip_y)))
    H = None
    patches, shown, read, files_read, skipped, n = {c[0]: [] for c in cands}, [], 0, 0, 0, 0
    for r, cnt in counts.items():                   # most picks first: previews, files only up to max_files
        if read >= most or n >= CHECK_PICKS:
            break
        mic = mics.iloc[int(r)]
        got = _preview_image(project, mic)
        if got is None:
            if files_read >= max_files:
                skipped += 1
                continue
            files_read += 1
            try:
                got = read_micrograph(project.abs(mic["path"]), np.float32), 1
            except (OSError, ValueError) as e:
                log(f"[import picks] check: {mic['stem']} not read ({e})")
                continue
        img, k = got
        read += 1
        n += int(cnt)
        apix = float(mic["apix"])
        D, valid, b = contrast_map(img, apix * k, diameter_a)
        kb = k * b                                   # our pixels per pixel of D
        sel = rows == r
        nx, ny = int(mic["nx"]), int(mic["ny"])
        if H is None:
            H = max(2, int(math.ceil(diameter_a / (apix * kb))))
        for name, tr, fx, fy in cands:
            x, y = (qy[sel], qx[sel]) if tr else (qx[sel], qy[sel])
            x, y = transform(x, y, nx, ny, fx, fy)
            x, y = x + s.offset_x_a / apix, y + s.offset_y_a / apix
            vals[name].append(sign * _at(D, valid, kb, x, y))
            jj = np.round((x - (kb - 1) / 2.0) / kb).astype(int)       # the mean contrast around the picks: its
            ii = np.round((y - (kb - 1) / 2.0) / kb).astype(int)       # peak is where the particles' centres are
            for i, j in zip(ii, jj):
                if H <= i < D.shape[0] - H and H <= j < D.shape[1] - H:
                    patches[name].append(sign * D[i - H:i + H + 1, j - H:j + H + 1])
        x, y = transform(qx[sel], qy[sel], nx, ny, bool(s.flip_x), bool(s.flip_y))
        x, y = x + s.offset_x_a / apix, y + s.offset_y_a / apix
        if len(shown) < 2:
            f = max(1, int(math.ceil(max(img.shape) / 900)))
            shown.append(dict(row=r, img=_bin(img, f), bin=k * f, x=x, y=y, stem=str(mic["stem"]), apix=apix))
    scores = []
    for name, *_ in cands:
        v = np.concatenate(vals[name]) if vals[name] else np.zeros(0)
        v = v[np.isfinite(v)]
        d = float(v.mean()) if len(v) else 0.0
        scores.append(dict(name=name, n=int(len(v)), effect=round(d, 3), z=round(d * math.sqrt(max(1, len(v))), 2)))
    out = dict(micrographs=read, scores=scores, used=used, files_read=files_read, previews=read - files_read,
               skipped=skipped)
    best = max(scores, key=lambda c: c["z"])
    mine = next(c for c in scores if c["name"] == used)
    out["best"] = best["name"]
    if best["name"] != used and best["z"] >= Z_OK and best["z"] >= mine["z"] + max(Z_MARGIN, 0.25 * best["z"]):
        out["verdict"] = "other"
        tr, fx, fy = next((tr, fx, fy) for n_, tr, fx, fy in cands if n_ == best["name"])
        want = dict(transpose=bool(s.transpose) != tr, flip_x=fx, flip_y=fy)
        out["suggest"] = {k_: v for k_, v in want.items() if v != bool(getattr(s, k_))}
    elif mine["z"] >= Z_OK:
        out["verdict"] = "confirmed"
    elif mine["z"] <= -Z_OK and abs(mine["z"]) >= max(abs(c["z"]) for c in scores) - 1e-9:
        out["verdict"] = "contrast"                  # the picks stand out, with the other sign: dark set wrongly?
    else:
        out["verdict"] = "weak"
    if patches[used]:
        out["patch"] = np.mean(patches[used], 0)
        out["patch_n"] = len(patches[used])
        c = out["patch"].shape[0] // 2
        out["patch_a"] = round(diameter_a / c, 2)    # A per patch pixel (H = the diameter in its pixels)
        out["offset_a"] = [round(v * out["patch_a"], 1) for v in _peak(out["patch"])]
        if best["name"] != used and patches[best["name"]]:
            out["patch_best"] = np.mean(patches[best["name"]], 0)
    out["shown"] = shown
    return out
```

</details>

[celeris/importpicks.py lines 759-849 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/importpicks.py#L759-L849)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `files` | empty | The coordinate files: one file (cryoSPARC .cs / .csg, RELION particles or coordinate .star, crYOLO .cbox / .star, EMAN .box, Topaz .txt, x y text), several separated by commas, a folder or a pattern. |
| `format` | auto | auto (from each file's extension and columns), or cryosparc, relion, cryolo, eman, topaz, text. |
| `project_dir` | empty | The RELION project folder the paths of an autopick.star start from (empty: found above the file). |
| `diameter_a` | 0 | The particle diameter (Å) for Extract's box, the duplicate distance and the check; 0: the project sample's, else 2/3 of the source's particle box (cryoSPARC / RELION particles with images), else the box width of an EMAN / crYOLO box file. |
| `source_apix`, `scale` | 0, 0 | The source pixel size, or the scale itself, when the file gives no micrograph shape; 0: from the file, else 1. |
| `flip_y`, `flip_x`, `transpose` | off, off, off | Mirror or swap the coordinates (`flip_y` for TIFF movies read in the other row order). |
| `offset_x_a`, `offset_y_a` | 0, 0 | Shift every pick after the mapping (Å). |
| `recenter` | off | Move each pick by its alignment shift to the aligned centre. |
| `outside` | drop | Picks whose centre lies outside the micrograph: drop or keep. |
| `min_distance_a` | 0 | Picks closer than this (Å) are one particle, the higher score kept; 0: half the diameter. |
| `name_regex` | empty | A regular expression finding the micrograph's name in both programs' file names; empty: automatic matching. |
| `check` | refuse | The orientation check: refuse (fail, naming the setting, when another orientation fits clearly better), warn, off. |
| `check_micrographs` | 0 | Micrographs the check reads at most (those with the most picks first); 0: 500. |
| `dark` | on | Particles darker than the background (cryo-EM): the sign of the check. |
| `preview` | off | Stop after matching and checking, and wait for *Write the picks*. |

## Reading the results

- `matched_micrographs` of `source_micrographs` names, `matched_by` per level, `unmatched_examples` and
  `ours_without_examples`: names to compare when fewer matched than expected.
- `check.png`: $z$ for each mapping (the one set marked), and the mean contrast around the picks as set and around the
  best mirror image. A compact central blob means the picks are on particles; a flat patch means they are not.
- `overlay.png`: the picks on the two micrographs with the most picks.
- `scale` and `scale_from`: a scale of 1 from the shapes means the same micrographs at the same pixel size.

## Pitfalls

- **RELION and TIFF movies.** RELION's micrographs of TIFF movies are the top-to-bottom mirror of micrographs made in
  file row order (MotionCtf with `flip_y` off). Picks from RELION on such micrographs need `flip_y`; the check says so.
- **Super-resolution sources.** Coordinates on 2x super-resolution micrographs need `scale` 0.5 when the file gives
  neither the micrograph shape nor the pixel size.
- **A weak check** (no mapping reaches $z$ 4) means the picks do not stand out on the micrographs at all: a wrong
  `diameter_a`, the wrong `dark`, or coordinates from another data set.
