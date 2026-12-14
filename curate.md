# Curate: which micrographs go on to picking

## In plain words

Not every micrograph is worth using. Some show broken or empty ice, some are smeared, and in some the ice is so thick
that the protein disappears. Particles from such pictures cost time and can make the final map worse.

This step helps you choose. It puts the measurements made for every micrograph side by side, suggests which ones to
leave out, and lets you look at them and decide. No picture is changed or deleted, so you can change your mind later.
It pays to be strict about pictures that are clearly bad and patient with those that only look unusual.

## The problem

A collection holds good micrographs and bad ones: empty or broken holes, thick ice, carbon, drift that smeared the
high frequencies, a CTF fit that found no rings. Particles picked on a bad micrograph cost classification time and,
if they survive 2D cleaning, resolution. *Curate micrographs* (Curate) decides, micrograph by micrograph, which of a
[[MotionCtf: from movies to micrographs with a fitted CTF|motionctf]] job's micrographs are worth picking. Each micrograph is judged by the numbers motion correction and CTF
fitting measured on it: how far out its Thon rings were fitted, its defocus and astigmatism, the tilt of its
local-defocus plane, its drift and local motion, and its ice. Limits are proposed, you go through the micrographs with
the verdicts shown and keep or reject any by hand, and picking jobs given the Curate job pick only the accepted ones.
Nothing here touches the images. The question is which measurement says "bad" reliably.

## The idea in simple terms

Curation is a checklist with a few hard rules and a few warnings. A hard rule (a **limit**) leaves a micrograph out:
its Thon rings fade before 10 Å, or it was taken so far from focus that its high-resolution signal spreads out of any
reasonable box. A warning (a **flag**) only marks a micrograph for you to look at: unusual astigmatism, a defocus close
to focus, a CTF fit between 8 and 10 Å. Celeris makes a number a hard rule only where leaving such micrographs out was
shown to improve a map; everything else is a flag, because a limit that looks sensible can throw away good particles.

The picture leaves out that the numbers interact: motion that cost resolution already shows as a poor CTF fit, and a
micrograph on tilted ice cannot be fitted as far out as a flat one. The rules below account for both.

## The model

Each micrograph $m$ is a vector of statistics $v_m = (v_{m,1}, \ldots)$, read from the MotionCtf job's catalog:

| Statistic | From |
|---|---|
| CTF fit resolution (Å) | how far out the fitted Thon rings agree with the spectrum ([MotionCtf: from movies to micrographs with a fitted CTF](motionctf)) |
| defocus (Å) | $(\Delta f_U + \Delta f_V) / 2$ |
| astigmatism (Å) | the absolute difference between the two defoci, $\Delta f_U$ and $\Delta f_V$ |
| CTF fit score | the fraction of the spectrum's variance the CTF model explains |
| Thon rings | the number of rings in the CTF fit band |
| CTF fit failed | no ring agrees with the fit, or its defocus is at a bound of the search ([MotionCtf: from movies to micrographs with a fitted CTF](motionctf)) |
| local-defocus tilt (°) | the tilt of the plane fitted to the $3 \times 3$ regions' defocus |
| total drift (Å) | the path length of the whole-frame shifts |
| local motion residual (Å) | rms of the patch shifts about the smooth motion model |
| ice thickness (Å above the thinnest) | $\Lambda \ln (I_{ref} / I)$ from the counts each micrograph recorded |
| water ring (%) | the 3.7 Å ice ring's excess over the spectrum's background |

A limit is a pair $[\ell_c, u_c]$ per statistic $c$ (either side may be absent), and a micrograph is accepted when

$$\ell_c \leq v_{m,c} \leq u_c \quad \mathrm{for\ every}\ c \ \mathrm{where}\ v_{m,c}\ \mathrm{is\ measured}$$

A missing value (no counts for the ice thickness, a job with `ctf` none, a micrograph without patches) never rejects.
Your own verdict on a micrograph, when you gave one, overrides the limits.

**Flags.** Three values are flags by default: an astigmatism over 2,000 Å, a defocus under 3,000 Å, and a CTF fit
worse than 8 Å but within the CTF-fit limit (10 Å). A flagged micrograph is kept, and counted and named in the
summary, the review list, the micrograph panel, the Live session's micrograph gate and the MotionCtf and Extract
summaries. A limit you set at the flag or inside it (`max_astigmatism_a`, `min_defocus_a`, `max_ctf_fit_a`, or a value
on the panel) replaces the flag, and the micrographs beyond it are then left out; a looser limit leaves the band
between the two flagged. The CTF-fit flag applies only below a limit: on negative stain, with no CTF-fit limit, no fit
is flagged.

**The tilt floor.** On tilted ice the defocus changes across the micrograph by $\Delta z$, and the CTF phase
$\pi \lambda \Delta z / d^2$ then varies by $\pi$ at $d = \sqrt{\lambda \Delta z}$: the Thon rings average out there,
whatever the quality of the micrograph. For a micrograph whose local-defocus plane is believable (slope above 5
standard errors, tilt of at least 15°), the CTF-fit limit is therefore at least $1.3 \sqrt{\lambda \Delta z}$. On a
micrograph 4,000 Å across, tilted by 40° at 300 kV, $\Delta z \approx$ 3,360 Å and the floor is 10.6 Å.

**Motion.** Drift and local motion have no physical limit, so they are limited only on request: with
`motion_outliers` the upper limit is the median plus `outlier_mad` robust standard deviations of the job's
micrographs,

$$u = \mathrm{med}(v) + k \cdot 1.4826\, \mathrm{med}\, |v - \mathrm{med}(v)|$$

This is off by default, because motion that cost resolution already lowers the CTF fit resolution, which is limited
anyway; a motion limit alone also rejects micrographs whose fits are good and whose particles are plainly visible.

**Ice.** The ice thickness is relative to the job's brightest micrographs (the 98th percentile of the recorded
exposure), so it shifts a little as micrographs are added, and its scale depends on `ice_mfp_a` ([[MotionCtf: from movies to micrographs with a fitted CTF|motionctf]]).
The thinnest micrographs are often empty or broken holes, the thickest give poor CTF fits: `min_ice_a` and
`max_ice_a` are worth setting once you have seen the histogram, not before.

## A worked example

Figure 1 applies the default limits and flags to the statistics of 400 simulated micrographs: most with CTF fits
around 4.6 Å and defocus between 0.6 and 3.2 µm, a tail of poor fits from 7 to 16 Å, five micrographs beyond 4 µm,
five closer to focus than 0.3 µm and twelve with an astigmatism over 2,000 Å. The fits worse than 10 Å and the
micrographs beyond 4 µm are left out; the fits between 8 and 10 Å, the micrographs close to focus and the astigmatic
ones are flagged and kept. A good limit cuts off a tail; a limit that cuts into the middle of a histogram rejects
ordinary micrographs.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/curate-limits.svg"><img src="figures/curate-limits.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* Curate's defaults on 400 simulated micrographs: histograms of the CTF fit resolution, the defocus and the astigmatism, split into micrographs kept, flagged and kept, and left out (by any limit). Dashed lines: limits; dotted lines: flags. Computed with `celeris.curate.limits`, `judge` and `flagged`.


## Why the defaults are what they are

The evidence comes from public data sets, scored where possible by the map-model FSC against a deposited model.

**Astigmatism is a flag, not a limit.** On EMPIAR-10031 (MAVS filaments, 100 micrographs, CTF fits 3.5 to 6.5 Å) a
2,000 Å limit left out 51 micrographs holding 52 % of the deposited filament segments. A refinement's particles were
reconstructed at fixed poses with and without them and scored against the deposited model (PDB 3J6J):

| Particles | Map-model FSC, 8 to 5 Å | 5 to 4 Å |
|---|---|---|
| Defocus limit applied (8,192) | 0.440 | 0.308 |
| Also without the astigmatic micrographs (3,945) | 0.407 | 0.263 |
| A random 3,945 of the 8,192 (three draws) | 0.393 to 0.432 | 0.253 to 0.290 |
| Only the astigmatic micrographs (4,247) | 0.424 | 0.283 |
| A random 4,247 of the 8,192 | 0.418 | 0.261 |

The astigmatic micrographs' particles were as good as random ones, and leaving them out lost signal. On nine other
public data sets checked (EMPIAR-10025, -10028, -10097, -10216, -10345, -10444, -10671, -13508 and the negative-stain
-11400) no micrograph exceeded 2,000 Å.

**The far-defocus limit stays.** On the same data set the 9 micrographs beyond 40,000 Å (43,300 to 50,050 Å) made a
worse map than a random set of the same size (2,368 particles: map-model FSC 8 to 5 Å 0.149 against 0.375), and the
map without them beat the map with them (5 to 4 Å 0.308 against 0.249). Refitted with the CTF search's bound at 80,000
Å instead of 50,000 Å, each kept its defocus within 30 Å, and their map was unchanged: the bound did not cut the fits
short; the micrographs are simply far from focus.

**Close to focus is a flag.** A 3,000 Å limit left out 3 of 100 micrographs of EMPIAR-10216 (2,855 to 2,896 Å, CTF
fits of 5.9 Å) and no refinement showed that leaving them out helps, while a collection made close to focus on purpose
would lose every micrograph. CTF fits stuck at the lower bound of the defocus search are a different case: they are
failed fits, left out by `drop_failed_ctf` under their own name.

**The CTF-fit limit is 10 Å, with 8 to 10 Å a flag.** EMPIAR-10097 (influenza haemagglutinin on grids tilted by 40°)
has fits of 8.8 to 10.5 Å on the 97 micrographs a refinement used (53,611 particles, C3). Its particles were
reconstructed at fixed poses, split by their micrograph's fit, and scored against PDB 6WXB:

| Particles | CC_mask | Map-model FSC 0.5 |
|---|---|---|
| All 53,611 | 0.630 | 7.75 Å |
| Fits under 10 Å (30,527) | 0.630 | 7.70 Å |
| A random 30,527 | 0.621 | 7.77 Å |
| Fits of 10 Å or worse (23,084) | 0.596 | 7.99 Å |
| A random 23,084 (two draws) | 0.612 to 0.613 | 7.78 to 7.79 Å |

The fit ranks the particles: fits of 10 Å or worse gave worse particles than random ones, and the map without them
was as good as the map with them. But fits between 8.8 and 10 Å are the better half of this collection: an 8 Å limit
would have left out every micrograph. With the 10 Å limit and the tilt floor, 2 of the 100 micrographs are left out
and 1 is flagged.

**Failed CTF fits are left out** (`drop_failed_ctf`): an untrusted CTF is not a judgment call. Fits that failed only
because two halves of the micrograph disagree, at a good fit resolution and an in-range defocus, are kept: no map
showed that leaving them out helps. On negative stain the rule is off, because stain fits often have no rings.

## The algorithm

1. Read every micrograph's statistics of the MotionCtf job into one table (ice thickness from the exposures).
2. Resolve the limits from the settings (0 = no limit); with `motion_outliers`, the automatic drift and local-motion
   limits from that table (at least 10 micrographs).
3. Judge every micrograph; each rejected one carries the list of limits it failed, each flagged one its flags.
4. Mode `review` (the default): the job waits; its page shows every micrograph with its statistics, the limits'
   verdict and yours. You keep or reject micrographs and confirm. Mode `auto`: finish at once. Mode `panel`: the
   limits and the hand decisions of the MotionCtf job's micrograph panel decide, and a change there applies at once to
   every micrograph not yet picked.
5. Finishing writes the table (statistics, verdicts, the reason), the histograms with the limits, and the limits used
   into the summary.
6. Micrographs that arrive later (more movies, a live session) are judged by a picking job against the *stored*
   limits when it reaches them, with your verdicts still winning.

A confirmed review can be reopened while no job that uses it has started.

## In the code

The table of statistics; note the astigmatism as $|\Delta f_U - \Delta f_V|$ and the ice thickness computed here from
the exposures:

<details><summary><code>celeris.curate.micrograph_table</code> · celeris/curate.py:273 · 35 lines</summary>

```python
def micrograph_table(project: Project, mc, movies=None, job_ice: bool = True) -> pd.DataFrame:
    """One row per micrograph of a MotionCtf job (movies: only these movie ids): movie_id, stem and the statistics judged.
    The ice thickness is above the job's thinnest ice (all its micrographs, also with movies given; job_ice False:
    above the thinnest of these movies - not to read every row when no ice limit is asked for). Micrographs made in
    this process whose catalog row is not written yet are included (note_pending). The CTF score 0 of micrographs
    imported with their CTF (given_ctf) is no score (_scores)."""
    mc = project.job(mc)
    mi = _with_pending(project, mc, movies)
    meta = _metas(mi["meta"])

    def g(k):
        return _values(meta, k)
    mfp = mc.params.get("ice_mfp_a", ICE_MFP_A)
    e = g("exposure_e_a2")
    if movies is not None and job_ice:               # the reference from every micrograph of the job
        ref = ice_reference(_values(_metas(_with_pending(project, mc)["meta"]), "exposure_e_a2"))
        ice = np.full(len(e), np.nan)
        ok = np.isfinite(e) & (e > 0)
        if ref is not None and mfp:
            ice[ok] = mfp * np.log(ref / e[ok])
    else:
        ice = relative_thickness(e, mfp)
    du, dv = mi["defocus_u"].to_numpy(float), mi["defocus_v"].to_numpy(float)
    kv = mc.params.get("kv") or 300.0
    return pd.DataFrame(dict(movie_id=mi["movie_id"].to_numpy(int), stem=mi["stem"].to_numpy(),
                             ctf_fit_a=mi["ctf_fit_res"].to_numpy(float), defocus_a=(du + dv) / 2,
                             astigmatism_a=np.abs(du - dv),
                             ctf_score=_scores(g("ctf_score"), mc), ctf_tilt_deg=g("ctf_tilt_deg"),
                             drift_a=g("motion_path_a"),
                             local_rms_a=g("local_rms_a"), ice_a=ice, ice_ring=g("ice_ring"),
                             ctf_rings=_rings(meta, g("ctf_rings")),
                             ctf_failed=_failed_dropped(meta, (du + dv) / 2, mc),
                             ctf_failed_why=[failed_reason(m) for m in meta],
                             ctf_fit_floor_a=[np.nan if (f := tilt_fit_floor(m.get("ctf_patch"), kv)) is None else f
                                              for m in meta])).pipe(_no_ctf, mc, meta)
```

</details>

[celeris/curate.py lines 273-307 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/curate.py#L273-L307)

The limits, with the automatic median and MAD rule for drift and local motion:

<details><summary><code>celeris.curate.limits</code> · celeris/curate.py:439 · 16 lines</summary>

```python
def limits(s: CurateSettings, df: pd.DataFrame) -> dict:
    """Resolved limits {statistic: [low or None, high or None]}; automatic ones from the data in df."""
    out = {}
    for col, (lo, hi) in _LIMITS.items():
        a = getattr(s, lo) if lo else 0.0
        b = getattr(s, hi) if hi else 0.0
        if col in _SWITCHES:
            b = 0.5 if b else 0.0
        if hi in _AUTO and not b and s.motion_outliers:
            v = df[col].to_numpy(float)
            v = v[np.isfinite(v)]
            if len(v) >= 10:
                med = float(np.median(v))
                b = med + s.outlier_mad * max(1.4826 * float(np.median(np.abs(v - med))), 1e-3 * abs(med), 1e-6)
        out[col] = [float(a) if a else None, float(b) if b else None]
    return out
```

</details>

[celeris/curate.py lines 439-454 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/curate.py#L439-L454)

The verdict: a missing value never rejects, each failed limit is named, and a tilted micrograph's CTF-fit limit is at
least its tilt floor.

<details><summary><code>celeris.curate.judge</code> · celeris/curate.py:457 · 20 lines</summary>

```python
def judge(df: pd.DataFrame, lim: dict) -> tuple[np.ndarray, list[str]]:
    """(accepted mask, reason per micrograph: '' or the failed criteria). A missing value never rejects. The CTF-fit
    limit of a tilted micrograph is at least its tilt floor (column ctf_fit_floor_a: tilt_fit_floor)."""
    bad = {}
    for col, (lo, hi) in lim.items():
        if col not in df:                            # a table without that statistic
            continue
        v = df[col].to_numpy(float)
        f = np.zeros(len(v), bool)
        if lo is not None:
            f |= np.isfinite(v) & (v < lo)
        if hi is not None:
            top = np.full(len(v), float(hi))
            if col == "ctf_fit_a" and "ctf_fit_floor_a" in df:
                fl = df["ctf_fit_floor_a"].to_numpy(float)
                top = np.where(np.isfinite(fl), np.maximum(top, fl), top)
            f |= np.isfinite(v) & (v > top)
        bad[col] = f
    reasons = [", ".join(c for c in bad if bad[c][i]) for i in range(len(df))]
    return np.array([not r for r in reasons], bool), reasons
```

</details>

[celeris/curate.py lines 457-476 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/curate.py#L457-L476)

<details><summary><code>celeris.curate.tilt_fit_floor</code> · celeris/curate.py:200 · 9 lines</summary>

```python
def tilt_fit_floor(patch, kv: float) -> float | None:
    """The CTF-fit limit a tilted micrograph is held to at least (A): TILT_FIT_MARGIN x sqrt(lambda dz); None for a
    micrograph without a believable tilt."""
    dz = defocus_spread_a(patch)
    if dz is None:
        return None
    from .engine import Optics
    lam = Optics(float(kv or 300.0), 2.7, 0.1).wavelength
    return round(TILT_FIT_MARGIN * float(np.sqrt(lam * dz)), 2)
```

</details>

[celeris/curate.py lines 200-208 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/curate.py#L200-L208)

Which flags apply under a set of limits:

<details><summary><code>celeris.curate.flag_limits</code> · celeris/curate.py:479 · 14 lines</summary>

```python
def flag_limits(lim: dict, flags: dict | None = None) -> dict:
    """The flags {statistic: [lo, hi]} that apply under these limits: FLAGS on each side where the limit is open or
    looser than the flag (a limit at the flag or inside it replaces the flag: what it leaves out is left out, not
    flagged; a looser one leaves the band between them flagged). FLAG_UNDER_LIMIT statistics are flagged only below a
    limit (the band), never without one."""
    out = {}
    for col, (flo, fhi) in (FLAGS if flags is None else flags).items():
        lo, hi = (list(lim.get(col) or [None, None]) + [None, None])[:2]
        under = col in FLAG_UNDER_LIMIT
        f = [flo if flo is not None and ((lo is None and not under) or (lo is not None and lo < flo)) else None,
             fhi if fhi is not None and ((hi is None and not under) or (hi is not None and hi > fhi)) else None]
        if f != [None, None]:
            out[col] = f
    return out
```

</details>

[celeris/curate.py lines 479-492 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/curate.py#L479-L492)

What a picking job asks for every micrograph, including ones that arrived after the job ran:

<details><summary><code>celeris.curate.accepted</code> · celeris/curate.py:984 · 34 lines</summary>

```python
def accepted(project: Project, job, movie_id: int) -> bool:
    """Is this micrograph accepted by a Curate job (with the limits stored when it ran; also for micrographs that
    were not there then)? A Starred job given as a picking job's curation: is it in its set (starred.accepted)? A Best
    micrographs job: is it in its set (bestmics.accepted)? A Curate job in mode panel: does its MotionCtf job's
    micrograph panel keep it now (miclimits.verdicts; a micrograph without a row yet is not left out)?"""
    if not (isinstance(job, Job) and (job.type in ("Starred", "BestMicrographs") or is_panel(job))):   # (as given: no
        job = project.job(job)                                                            # catalog read per micrograph)
    if is_panel(job):
        from . import miclimits as ml
        return ml.panel_accepted(project, int(job.params["micrographs"]), movie_id)
    if job.type == "Starred":
        from .starred import accepted as starred_accepted
        return starred_accepted(project, job, movie_id)
    if job.type == "BestMicrographs":
        from .bestmics import accepted as best_accepted
        return best_accepted(project, job, movie_id)
    key, stamp = (os.path.realpath(project.root), job.id), _stamp(job)     # job ids repeat across projects
    entry = _cache.get(key)                          # (one read: another thread may empty the cache meanwhile)
    if entry is None or entry[0] != stamp:
        summ = project.summary_of(job)
        if job.status != "finished" or "limits" not in summ:
            raise ValueError(f"{job.name} has not run yet")
        lim = {c: summ["limits"].get(c, [None, None]) for c in _LIMITS}
        if len(_cache) > 8:
            _cache.clear()
        entry = _cache[key] = (stamp, lim, {}, decisions(job))
    _, lim, seen, dec = entry
    if movie_id in dec:                              # the user's verdict wins
        return dec[movie_id]
    if movie_id not in seen:
        df = _table(project, job)
        ok, _ = judge(df, lim)
        seen.update(zip(df["movie_id"].tolist(), ok.tolist()))
    return bool(seen.get(movie_id, True))
```

</details>

[celeris/curate.py lines 984-1017 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/curate.py#L984-L1017)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `mode` | review | review: you go through the micrographs and confirm; auto: the limits decide alone; panel: the MotionCtf job's micrograph panel decides (the limit settings below are not used). |
| `max_ctf_fit_a` | 10 | Reject a CTF fitted only to worse than this (Å); fits between 8 Å and the limit are flagged and kept. The most useful limit: it catches thick ice, drift and carbon at once. 0: no limit (the negative-stain default). |
| `min_defocus_a` | 0 | Reject nearer to focus than this (Å); 0: no limit, and micrographs under 3,000 Å are flagged. |
| `max_defocus_a` | 40,000 | Reject further from focus than this (Å). |
| `max_astigmatism_a` | 0 | Reject a larger difference between the CTF's axes (Å); 0: no limit, and micrographs over 2,000 Å are flagged. |
| `drop_failed_ctf` | on | Reject a micrograph whose CTF fit failed with no Thon ring agreeing or its defocus at a bound of the search. With `ctf` flip such a micrograph is also left out (it is not phase-flipped either), except on negative stain, where it is kept. Each one is listed with the reason its fit failed. Off on negative stain. |
| `min_ctf_rings` | 0 | Fewest Thon rings in the CTF fit band; 2 leaves out the fits MotionCtf warns about (close to focus, the defocus is not constrained). |
| `min_ctf_score` | 0 | Lowest CTF fit score (0: no limit). |
| `max_ctf_tilt_deg` | 0 | Steepest local-defocus plane (°; 0: no limit). |
| `max_drift_a`, `max_local_rms_a` | 0, 0 | Fixed motion limits (Å; 0: none, or automatic with `motion_outliers`). |
| `motion_outliers`, `outlier_mad` | off, 5 | Automatic motion limits at the median plus `outlier_mad` robust standard deviations. |
| `min_ice_a`, `max_ice_a` | 0, 0 | Ice thickness limits in Å above the job's thinnest micrographs (0: none). |
| `max_ice_ring` | 0 | Water-ring limit (%), for micrographs without counts (imported, normalised); 0: none. |

## Reading the results

- The figure shows one histogram per statistic, with the limits as dashed lines and the number each limit rejected,
  as in Figure 1.
- "Only N % of micrographs accepted" (below half) is a warning: usually a limit that does not suit this data set
  (negative stain, a different detector, a collection close to focus), rarely a bad session.
- The summary lists how many micrographs each limit rejected, how many you kept or rejected by hand, and how many were
  flagged and kept.
- Curation by these numbers does not see the particles. When a refinement exists, [[Best micrographs: which micrographs gave the good particles|bestmicrographs]] ranks the
  micrographs by the good particles they actually gave and suggests limits from that, which is the stronger test.

## Pitfalls

- **A strict CTF-fit limit on tilted or thick data** can leave out every micrograph; the tilt floor handles tilted
  ice, not thick ice. Look at the histogram before tightening a limit.
- **Ice limits set before the histogram is seen.** The scale is relative to the job and to `ice_mfp_a`; a value from
  another session means nothing here.
- **Motion limits** reject micrographs whose CTF fit shows the motion did not matter; leave `motion_outliers` off
  unless the CTF fit misses something you can see.
- **A job keeps the limits it was made with.** Curate and Extract jobs from an earlier version of Celeris can hold
  hard limits where the defaults above only flag: an astigmatism of 2,000 Å, a defocus of 3,000 Å, a CTF fit of 8 Å,
  and `drop_failed_ctf` off. Such a job leaves those micrographs out, and an Extract job keeps its micrograph gate's
  limits through *Change settings*. The summary lists the limits a job used; make a new Curate or Extract job to use
  the current defaults.
- **Negative stain** has rings only to about 15 Å: use the stain defaults (no CTF-fit limit, `drop_failed_ctf` off).

## References

1. Rice WJ, Cheng A, Noble AJ, Eng ET, Kim LY, Carragher B, Potter CS (2018) Routine determination of ice thickness for cryo-EM grids. *Journal of Structural Biology* 204:38-44. [doi:10.1016/j.jsb.2018.06.007](https://doi.org/10.1016/j.jsb.2018.06.007)
2. Mindell JA, Grigorieff N (2003) Accurate determination of local defocus and specimen tilt in electron microscopy. *Journal of Structural Biology* 142:334-347. [doi:10.1016/S1047-8477(03)00069-8](https://doi.org/10.1016/S1047-8477(03)00069-8)
