# HelicalSymmetry: candidate helical symmetries from segments, a map, or both

## In plain words

Some proteins assemble into long threads in which every copy sits a little higher and a little further round than the
one before, like the steps of a spiral staircase. Two numbers describe the whole thread: how far up the next copy
sits, the **rise**, and how far round, the **twist**.

With the right two numbers, thousands of copies can be averaged and the map becomes sharp. With wrong ones, different
parts of the protein are averaged on top of each other, and the map can look good and still be wrong. This step
proposes candidates from the pictures, from a first map, or from both. You choose, and the refined map has to confirm
the choice: at high resolution, the protein chain and its side chains must look like a protein.

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/helicalsymmetry.html#demo-helix) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). Find the symmetry of tobacco mosaic virus. Left: a helix with your rise and twist, one subunit in yellow and the next in orange. Middle: its picture from the side. Right: the strength of the waves in such a picture, on the left half for the virus, mirrored, and on the right half for your helix. The lines are called layer lines. The virus is simplified to a few blobs per subunit, without noise, with the published rise of 1.41 Å and twist of 22.03°.


Three things to try:

1. **Change the rise, then the twist.** The height of the lines follows from how far one turn climbs, and both numbers
   change that.
2. **Bring the lines on both sides to the same heights.** Many pairs of rise and twist do this. Only one pair also
   gives the lines the same shape. This is why wrong symmetries can look so convincing.
3. **Show the answer.** Then change the twist by half a degree and see how quickly the match is lost.

The pattern cannot tell a right-handed helix from a left-handed one, because both give the same lines. That has to be
decided from a map.

## The problem

A helical refinement needs the helical symmetry before it starts: the **rise** $p$ (Å per subunit along the axis), the
**twist** $\Delta\phi$ (degrees per subunit about it) and the point group about the axis ($C_n$, or $D_n$ with 2-fold
axes across the filament). When the symmetry is not known, three kinds of evidence can propose it, each from different
data and each with its own blind spots:

- the **layer lines** of the filament's power spectra ([[HelicalIndex: candidate helical symmetries from layer lines|helicalindex]]): available from the first 2D classification,
  but blind to the hand, and lattices of one pitch whose Bessel orders differ by one put lines at the same heights;
- the **class averages** themselves ([[HelicalScan: helical symmetries scanned against the class averages|helicalscan]]): their phases tell such lattices apart, still without the hand;
- a **3D map** of the filament refined without symmetry ([[HelicalSearch: the helical symmetry of a map|helicalsearch]]): it shows the hand and the point group,
  but only rises coarser than its resolution.

**HelicalSymmetry** (*Helical symmetry*) runs whichever of these the inputs allow and lists their candidates side by
side. From filament segments (a 2D classification, a selection of its classes, or their extraction) it indexes the
layer lines of the sum of their power spectra and, for a classification, scans the class averages over the rise and
twist window. From a map it indexes the layer lines of the map's side views and searches the map's cylindrical
autocorrelation; candidates from layer lines (of these segments, of the map, or of an earlier HelicalSymmetry job given
as the `index` input) join that search. The job proposes; the user chooses one candidate on its page, and from then on
the job is the `helix` input of a helical refinement. With a map searched and nothing chosen, the job holds the map
search's best family. Helical work is experimental in Celeris.

The job replaces three earlier job types, one per method: HelicalIndex, HelicalScan and HelicalSearch. Each method
here runs the same code with the same settings as its earlier type, so the numbers on their pages hold for this job.

## The idea in simple terms

Each method is a different witness. The power spectrum says which spacings repeat along the filament; the class
averages say where the density sits within one repeat; the map says how the subunits are arranged in 3D. A candidate
that several witnesses list independently is more credible than the best of one witness alone. The page's table
therefore puts every method's candidates in one list and marks, for each candidate, the other methods that found the
same lattice (with the hand set aside, since only a map shows it).

## The model

All three methods test the same statement: the filament is unchanged by the screw operation that turns it by
$\Delta\phi$ about its axis and moves it by $p$ along it, combined with the point group about the axis. Under that
screw, the Fourier transform of the filament is confined to layer lines at heights

$$Z = \frac{n\,\Delta\phi}{360\,p} + \frac{m}{p},$$

each carrying a Bessel function $J_n$ whose first maximum lies at a radius set by the filament's radius (Klug, Crick
and Wyckoff 1958). The layer-line index reads the heights and the radii of the observed lines and ranks the lattices
$(p, \Delta\phi, C_n)$ that explain them. The scan scores how well each lattice predicts one view of a class average
from the others (DeRosier and Moore 1970; Desfosses et al. 2014). The map search scores the correlation of the map with
its copy moved by $k$ screw steps, $k = 1 \ldots K$ (He and Scheres 2017; Diaz et al. 2010). Their models and scores
are those of [[HelicalIndex: candidate helical symmetries from layer lines|helicalindex]], [[HelicalScan: helical symmetries scanned against the class averages|helicalscan]] and [[HelicalSearch: the helical symmetry of a map|helicalsearch]].

The methods share one window: $p$ from `rise_min_a` to `rise_max_a`, $\Delta\phi$ from `twist_min_deg` to
`twist_max_deg`, and `point_group`. Layer lines and the scan see $|\Delta\phi|$ only: the scan takes the twist's size
over the window (a window $[a, b]$ that contains 0 becomes $[0, \max(-a, b)]$), and both read $D_n$ as $C_n$, because
a $D_n$ filament's projections show the $C_n$ lattice.

## The algorithm

1. **Segments, layer lines**: the sum of the segments' power spectra (the classification's stored spectra, or computed
   from the images on a grid with Nyquist `res_a`), its layer lines indexed and the lattices ranked, by consensus of all
   segments and the largest classes (`consensus`).
2. **Segments, scan** (`scan` automatic: when the segments are a 2D classification or a selection of its classes): the
   class averages, Fourier-cropped to `scan_res_a`, scored over the window; when `res_a` is 0 the scan reads the same
   spectra as step 1.
3. **Map, layer lines** (`map_layer_lines`): the map's axis put on z (`axis`), side views at `azimuths` angles, their
   mean power spectrum indexed as in step 1.
4. **Map search** (`map_search`): the map's axis found and put on z, the cylindrical autocorrelation searched over the
   window, candidates grouped into families (a screw and its multiples) and scored a second time by real-space models
   against random screws (`model_score`); the best `index_candidates` layer-line candidates of step 1 and of the
   `index` input (its chosen symmetry first) join the search, each in both hands. The map's own layer lines (step 3)
   are shown and do not enter the search, so a search of a map alone computes what [[HelicalSearch: the helical symmetry of a map|helicalsearch]] computes on it. With `then_refine`, the helical
   refinement is queued when the search ends.

Each step writes the files of its earlier job type; a method that fails in automatic mode (a scan without class
averages) is reported as a warning and the others stand.

## In the code

<details><summary><code>celeris.helsymjob.run_helical_symmetry</code> · celeris/helsymjob.py:293 · 118 lines</summary>

```python
@logged
def run_helical_symmetry(project: Project, job, log=print) -> dict:
    from .helsearch import map_resolution
    job = project.job(job)
    s = settings_of(job, HelicalSymmetrySettings)
    t0 = time.perf_counter()
    dev = hs._device("auto")
    p = job.params
    sj = project.job(p["segments"]) if _given(p.get("segments")) else None
    mj = project.job(p["map"]) if _given(p.get("map")) else None
    has_map = mj is not None or bool(s.map_path)
    summ = dict(routes=[], warnings=[], candidates=[])
    ix_s = index_settings(s)
    # 1. the segments' layer lines (HelicalIndex's segments route)
    ll = dict(sources=[], warnings=[], candidates=[])
    ixs, seg_spectra = {}, None
    if sj is not None:
        try:
            ll["segments"], ixs["segments"], d = hj.index_segments(project, job, sj, ix_s, dev, log)
        except (ValueError, KeyError, OSError, RuntimeError) as e:
            if not (has_map and s.map_search):   # segments alone: their index is the job
                raise
            # a map search follows: the segments' candidates are a hint to it (as a HelicalSearch's index input was)
            summ["warnings"].append(f"layer lines: the segments were not indexed ({e}); the map search went on "
                                    "without their candidates")
            log(f"[helsym] warning: the segments were not indexed: {e}")
        else:
            ll["sources"].append("segments")
            ll["warnings"] += [f"segments: {w}" for w in ixs["segments"].get("warnings") or []]
            if not float(s.res_a or 0):          # the classification's own grid: the scan reads the same spectra
                seg_spectra = (d, {k: ll["segments"].get(k) for k in ("job", "spectra_of", "classes", "reused",
                                                                       "particles") if k in ll["segments"]})
    # 3. the map's layer lines (HelicalIndex's map route)
    inp = None
    if has_map:
        inp = hse.read_map_input(project, job, search_settings(s))
    if has_map and s.map_layer_lines:
        mi = dict(inp, map=_copy(inp["map"]))    # (the search reads the same map after it)
        res_job = map_resolution(project, mj) if mj is not None else 0.0
        name = mj.name if mj is not None else inp["name"]
        ll["map"], ixs["map"] = hj.index_map(project, job, mi, name, res_job, ix_s, dev, log,
                                             aligned=LAYER_LINES_MAP if s.map_search else "aligned.mrc")
        ll["sources"].append("map")
        ll["warnings"] += [f"map: {w}" for w in ixs["map"].get("warnings") or []]
    if ixs:
        hj.index_results(job, ix_s, ixs, ll)
        ll["rise_range_a"] = [s.rise_min_a, s.rise_max_a]
        summ["layer_lines"] = ll
        summ["routes"].append("layer_lines")
        summ["warnings"] += [f"layer lines: {w}" for w in ll["warnings"]]
    # 2. the scan of the class averages (HelicalScan's run)
    if _scan_wanted(s, sj):
        try:
            sc, cands = hsj.scan_route(project, job, sj, scan_settings(s), dev, log, spectra=seg_spectra,
                                       spectra_file=SCAN_SPECTRA)
            summ["scan"] = sc
            summ["routes"].append("scan")
            summ["warnings"] += [f"scan: {w}" for w in sc["warnings"]]
            hsj.log_scan(cands, [], log)
        except (ValueError, RuntimeError) as e:
            if str(s.scan).lower() == "on":
                raise
            summ["warnings"].append(f"scan: not run ({e})")
            log(f"[helsym] the scan was not run: {e}")
    # 4. the map search (HelicalSearch's run), seeded by the layer lines
    r = None
    if has_map and s.map_search:
        ss = search_settings(s)
        seeds, info, warns = [], None, []
        if int(s.index_candidates or 0) > 0:      # each source a hint on its own: one failing keeps the other's seeds
            if _given(p.get("index")):          # an earlier job's choice and index (HelicalSearch's index input)
                try:
                    seeds, info = hse.index_seeds(project, p["index"], ss, log)
                except (ValueError, KeyError, OSError, RuntimeError) as e:
                    warns.append(f"the index input's candidates were not used: {e}")
            if "segments" in ixs:                # this job's own segments' layer lines (not its map's: seed_tags)
                try:
                    jj = project.job(job.id)
                    own, own_info = hse.index_file_seeds(jj, ss, log, tags=hse.seed_tags(jj))
                    seeds = seeds + own
                    info = info or own_info
                except (ValueError, KeyError, OSError, RuntimeError) as e:
                    warns.append(f"the segments' layer-line candidates were not used: {e}")
            for w in warns:
                log(f"[helsym] warning: {w}")
        ms, r = hse.search_route(project, job, ss, inp, seeds, info, "; ".join(warns) or None, log)
        summ["map_search"] = ms
        summ["routes"].append("map_search")
        summ["warnings"] += [f"map search: {w}" for w in ms["warnings"]]
        summ.update(rise_a=ms["rise_a"], twist_deg=ms["twist_deg"], helical_sym=ms["helical_sym"])
    summ["candidates"] = _merge_rows(summ)[:40]
    if summ["candidates"] and not summ.get("rise_a"):
        summ["warnings"].append(hj.NOTHING_CHOSEN + ": choose a symmetry on this page for a helical refinement (the job "
                                "proposes, the choice is yours; layer lines and class averages do not show the hand)")
    if not summ["candidates"]:
        summ["warnings"].append("no candidate: nothing indexed, scanned or found (more segments, a finer grid, another "
                                "window)")
    summ.update(seconds=round(time.perf_counter() - t0, 1), rise_range_a=[s.rise_min_a, s.rise_max_a],
                twist_range_deg=[s.twist_min_deg, s.twist_max_deg])
    project.set_status(job, "finished", summ)
    if r is not None and str(s.then_refine).lower() != "off" and mj is not None:
        then = None                              # (after finished: the follow-up takes what this job holds)
        try:
            then = hse.queue_then(project, project.job(job.id), s, r["best"], r, log)
        except Exception as e:                   # noqa: BLE001 - the result stands; the page offers it
            summ["warnings"].append(f"map search: the follow-up refinement was not queued: {e}")
            log(f"[helsym] warning: the follow-up refinement was not queued: {e}")
        if then:
            summ["then"] = then
            summ["map_search"]["then"] = then
        jj = project.job(job.id)
        project.write_summary(jj, dict(project.summary_of(jj), warnings=summ["warnings"],
                                       map_search=summ["map_search"], **({"then": then} if then else {})))
    if r is not None:
        hse.log_search(job, r, log)
    for w in summ["warnings"]:
        log(f"[helsym] warning: {w}")
    return summ
```

</details>

[celeris/helsymjob.py lines 293-410 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/helsymjob.py#L293-L410)

<details><summary><code>celeris.helsymjob.scan_twist</code> · celeris/helsymjob.py:128 · 6 lines</summary>

```python
def scan_twist(lo: float, hi: float) -> tuple[float, float]:
    """The signed twist window as the scan's |twist| range (a twist and its negative are one candidate there)."""
    lo, hi = float(lo), float(hi)
    if lo <= 0.0 <= hi:
        return 0.0, max(-lo, hi)
    return (lo, hi) if lo > 0 else (-hi, -lo)
```

</details>

[celeris/helsymjob.py lines 128-133 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/helsymjob.py#L128-L133)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `segments` (input) | | Filament segments: a 2D classification, a selection of its classes, or their extraction. |
| `map` (input), `map_path` | | A map of the filament, or an .mrc file. |
| `index` (input) | | An earlier HelicalSymmetry job whose chosen symmetry and layer-line candidates join the map search. |
| `rise_min_a`, `rise_max_a` | 1, 30 | The rise window (Å), for every method. |
| `twist_min_deg`, `twist_max_deg` | −180, 180 | The twist window (°); layer lines and the scan take its size. |
| `point_group` | search | One known group, or search: $C_n$ up to `cn_max` (and $D_n$ in a map). |
| `cn_max` | 0 | The largest $C_n$; 0: each method's own (6 for layer lines and the scan, 12 for the map search). |
| `radius_a` | 0 | The filament's outer radius (Å); 0: from the picking, the class averages or the map. |
| `scan` | auto | Scan the class averages: auto, on, off. |
| `map_layer_lines`, `map_search` | on, on | Index the map's layer lines; search the map. |
| `index_candidates` | 6 | Layer-line candidates of the segments and of the `index` input that join the map search (each in both hands). |
| `then_refine` | off | Queue the helical refinement after a map search: fine, coarse first, lattice or automatic. |

The other settings are those of the three methods, with the same meaning: `res_a`, `consensus`, `coarse_res_a`,
`azimuths`, `azimuth_groups` ([[HelicalIndex: candidate helical symmetries from layer lines|helicalindex]]); `scan_res_a` (the scan's `res_a`), `max_classes`, `n_keep`,
`max_scored`, `whiten` ([[HelicalScan: helical symmetries scanned against the class averages|helicalscan]]); `cls`, `axis`, `lowpass_a`, `inner_radius_a`, `z_fraction`,
`z_percentage`, `n_candidates`, `maps`, `halves`, `model_score`, `model_null`, `layer_line_candidates`,
`coarse_rise_a`, `coarse_twist_deg`, `coarse_k` ([[HelicalSearch: the helical symmetry of a map|helicalsearch]]).

## Reading the results

- **The held symmetry**: the one chosen on the page, else (with a map searched) the map search's best family; *Use in
  refinement* opens a helical refinement with this job as its *Helical symmetry from* input.
- **All candidates** (the first tab): every method's candidates, each with the method, its rank there, rise, twist (±|twist| for
  layer lines and the scan), pitch, that method's own measure (share of the lines explained; scan score and its error;
  map score, peak coverage and the symmetrised map's correlation) and the other methods that list the same lattice.
  *Choose…* stores a candidate as the job's symmetry; *Lattice start…* opens a helical refinement of the segments from
  a cylinder carrying it.
- **The other tabs**: *Layer lines* (the spectra, their index, the map with its axis on z), *Scan* (the scan's candidates
  with their ambiguities, its landscape), *Map search* (the score landscape, families, model scores, symmetrised maps).

## Pitfalls

- **Agreement is not proof**: the layer lines and the scan read the same segments, so their agreement is weaker
  evidence than agreement with a map. A lattice of the same pitch with Bessel orders shifted by one can top both.
- **The hand**: only the map search gives the sign of the twist, and an ab initio map has an arbitrary hand.
- **Rises below the map's resolution** cannot be found in the map; the layer lines or the scan may still list them.
- **Multiples**: every method can rank a multiple of the true screw high; prefer the generator of a family.

## References

1. Klug A, Crick FHC, Wyckoff HW (1958) Diffraction by helical structures. *Acta Crystallographica* 11:199-213. [doi:10.1107/S0365110X58000517](https://doi.org/10.1107/S0365110X58000517)
2. DeRosier DJ, Moore PB (1970) Reconstruction of three-dimensional images from electron micrographs of structures with helical symmetry. *Journal of Molecular Biology* 52:355-369. [doi:10.1016/0022-2836(70)90036-7](https://doi.org/10.1016/0022-2836(70)90036-7)
3. Desfosses A, Ciuffa R, Gutsche I, Sachse C (2014) SPRING - An image processing package for single-particle based helical reconstruction from electron cryomicrographs. *Journal of Structural Biology* 185:15-26. [doi:10.1016/j.jsb.2013.11.003](https://doi.org/10.1016/j.jsb.2013.11.003)
4. He S, Scheres SHW (2017) Helical reconstruction in RELION. *Journal of Structural Biology* 198:163-176. [doi:10.1016/j.jsb.2017.02.003](https://doi.org/10.1016/j.jsb.2017.02.003)
5. Diaz R, Rice WJ, Stokes DL (2010) Fourier-Bessel reconstruction of helical assemblies. *Methods in Enzymology* 482:131-165. [doi:10.1016/S0076-6879(10)82005-1](https://doi.org/10.1016/S0076-6879(10)82005-1)
