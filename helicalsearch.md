# HelicalSearch: the helical symmetry of a map

## In plain words

In many filaments the same protein repeats like the steps of a spiral staircase. If you know how high each step is and
how far it turns, you can average all the steps, and the map becomes much clearer.

This job takes a first map of a filament and looks for the step that brings the map onto itself. The difficulty is
that several steps can seem right. Taking two stairs at a time also leads up the staircase, but it misses half of
them. The job therefore shows families of related answers. Check the one you choose: a wrong one gives a wrong map,
even if its quality number looks good.

## The problem

Many filaments (virus capsids, cytoskeletal polymers, amyloids, signalling filaments) are helices: identical subunits
related by one screw operation $S$, a turn by the **twist** $\Delta\phi$ (degrees per subunit) about the filament's axis
and a move by the **rise** $\Delta z$ (Å per subunit) along it, sometimes with a point group $C_n$ or $D_n$ about the
axis. A helical refinement imposes that symmetry and needs it as input; impose a wrong one and the map is wrong,
however good its FSC. **HelicalSearch** (*Helical symmetry search*) takes a 3D map of a filament (a C1 refinement, an
ab initio model, a class, a map from the EMDB) and finds its rise, twist and point group from the map alone. It lists
the candidates as *families* (a screw and its multiples), symmetrises the map with the best ones and hands rise and
twist to a helical refinement. Helical work is experimental in Celeris: it is tested on TMV, MAVS and tau filaments.

The difficulty is that a helix has a whole lattice of symmetries. Every power $S^k$ is a symmetry too, and three kinds
of wrong answers fit a map almost as well as the true one:

- a **multiple** $k\,(\Delta z, \Delta\phi)$ of the true screw is a real symmetry, but an incomplete one: it maps
  every $k$-th subunit onto itself. On a blurred C1 map the multiples often correlate better than the generator,
  because the long-pitch helices through every $k$-th subunit are what the map resolves best;
- a **finer lattice** ($g / 2$, half the generator $g$) passes through every true subunit and through the gaps between
  them;
- a screw **along a continuous groove** (a 1-start ridge) passes near every subunit without stepping from one to the
  next.

Two more ambiguities belong to helices in general. Under $C_n$ symmetry the twist is defined only modulo $360° / n$.
And the hand: a map from ab initio has an arbitrary hand (a mirror image gives the same projections, [[Symmetry and the asymmetric unit|symmetry]]), so
the search reports the twist of *this* map, and if the map is mirrored the twist's sign changes. Finally, the axis of a
map from ab initio or a C1 refinement lies at any angle in its box.

## The idea in simple terms

Cut a helical filament along one line and unroll its surface flat: the subunits form a regular two-dimensional
lattice, the **helical net** (Figure 1). Any one subunit can be reached from any other by repeating one step, the
generator: 10 Å up and 65.45° around in the figure. But the lattice also has other rows of points that are easy to
see, such as the steep rows of every fifth subunit or the vertical columns of every eleventh, and on a blurred map
those rows can be clearer than the generator's shallow row. The search slides the map against itself along every
combination of turn and shift, notes where it matches itself, and then asks which single step explains all the
matches at once.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/helical-lattice.svg"><img src="figures/helical-lattice.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* A helix with a rise of 10 Å and a twist of 65.45° (5.5 subunits per turn) on a cylinder of radius 40 Å. a: side view; the 1-start helix through every subunit, with its pitch of 55 Å. b: the helical net, the cylinder's surface unrolled. The generator (arrow) steps along the 1-start helix; five steps give a screw of 50 Å and $-32.7°$ along a steeper row; eleven give a pure translation of 110 Å, the repeat. All are symmetries of the same lattice.


## The model

The map's z axis is the helical axis ([[Symmetry and the asymmetric unit|symmetry]] uses the same frame). In cylindrical coordinates
$(r, \phi, z)$ the screw is a translation: the map is helical when

$$V(r,\, \phi + k\Delta\phi,\, z + k\Delta z) = V(r, \phi, z)$$

for $k = 1, 2, \ldots$. So the correlation of the map with *every* screw-moved copy of itself is one two-dimensional
autocorrelation over $(\phi, z)$, computed with one FFT per radius (the inverse transform of the power spectrum). With
$\tilde V(r,\phi,z)$ the map minus its cylindrical average at each $(r, z)$ (the average would correlate at every lag),
weighted by the area element $r$:

$$C(\Delta\phi, \Delta z) = \frac{\sum_r r \sum_{\phi, z} \tilde V(r, \phi, z)\, \tilde V(r, \phi + \Delta\phi, z + \Delta z)}{\sqrt{E_1(\Delta z)\, E_2(\Delta z)}}$$

$\phi$ is circular; $z$ is zero-padded, and $E_1, E_2$ are the energies of the two overlapping $z$ ranges, so the
correlation at a long lag is not penalised for the shorter overlap. Lags beyond 75 % of the $z$ extent are not used.
The correlation is upsampled four times by zero-padding its spectrum (exact band-limited interpolation) and read
bilinearly between grid points.

**The score.** A candidate screw $(\Delta z, \Delta\phi)$ with $C_n$ about the axis is scored by the mean correlation
at all its steps $k = 1 \ldots K$ within the usable lags and all its point-group copies $m$:

$$s = \frac{1}{nK} \sum_{m=0}^{n-1} \sum_{k=1}^{K} C\left(k\Delta\phi + \frac{360°\, m}{n},\; k\Delta z\right)$$

One step pins the rise, but hardly the twist when it is small (amyloids: $\Delta\phi \approx -1°$); the long lags pin
the twist. The score alone cannot tell the generator from the wrong answers above, so two more numbers enter the
ranking:

- **coverage**: the strong peaks of $C$ (local maxima off the origin, at least half the highest) are the lattice points
  the map shows best. Coverage is the share of them, weighted by $C$, that are steps $k(\Delta\phi, \Delta z)$ of the
  candidate. The generator covers them all; $16 g$ covers only every 16th.
- **peaks**: the share of a candidate's steps where $C$ is higher than half a step either side,
  $C(k) > \frac{1}{2}\left[C(k - \frac{1}{2}) + C(k + \frac{1}{2})\right]$, along its own path. A true helix steps
  from subunit to subunit with gaps in between; a groove screw correlates as well half a step on, and so does $g / 2$.

$$\mathrm{rank} = s \times \mathrm{coverage} \times \mathrm{peaks}$$

**Point group.** $C_n$ about the axis shows as a high $C(360° / m, 0)$: the largest $m$ up to `cn_max` whose rotation,
and every divisor's, correlates above $\max(0.2,\, 0.5 \times$ the strongest lattice peak$)$. A $D_n$ two-fold
perpendicular to the axis at azimuth $\phi_0$ and height $z_0$ maps $(r, \phi, z)$ to $(r, 2\phi_0 - \phi, 2z_0 - z)$:
the same samples *convolved* instead of correlated give the correlation for every such axis at once; a two-fold counts
when it correlates at least $\max(0.3,\, 0.75 \times$ the strongest lattice peak$)$ (a helix of round blobs is nearly
dihedral).

**Layer lines.** A helix's Fourier transform is non-zero only on the layer lines (Klug, Crick and Wyckoff 1958;
Diaz et al. 2010 review their use). With
the repeat $c$ (the shortest length after which the lattice repeats without a turn), layer line $l$ lies at
$Z = l / c$ and carries Bessel functions $J_n$ of the orders $n$ allowed by the selection rule

$$Z = \frac{n\,\Delta\phi}{360°\,\Delta z} + \frac{m}{\Delta z}$$

for integers $n$ and $m$. A Bessel function of order $n$ stays near zero until $2\pi R r \approx |n|$, so a line's
first intensity moves away from the meridian as $|n|$ grows: a low-order line near the meridian marks a shallow
helix, and the meridian at $Z = 1/\Delta z$ ($n = 0$) gives the rise (Figure 2). The job projects the aligned map
across the axis, finds the strongest lines and scores every candidate by how many it explains. One projection cannot
tell a helix from its mirror ($J_n$ and $J_{-n}$ give the same amplitudes), so this ranks $|\Delta\phi|$ only; it is
reported beside each candidate, not used in the ranking. Indexing the layer lines of the segments' own power spectra,
before any map, is the job of [[HelicalIndex: candidate helical symmetries from layer lines|helicalindex]].

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/helical-layerlines.svg"><img src="figures/helical-layerlines.light.svg" alt="Figure 2" width="100%"></picture>

*Figure 2.* The power spectrum of a side view of the helix of Figure 1 (subunits as Gaussian blobs of 3 Å, a projection 2,048 Å long at 2 Å per pixel; logarithmic scale). The intensity lies on layer lines at $Z = l / (110$ Å$)$, in Å⁻¹; on each, the lowest Bessel order $n$ allowed by $l = 2n + 11m$ is given. The meridian at $1 / 10$ Å⁻¹ is the rise; the line at $1 / 55$ Å⁻¹, of order 1, is the 1-start helix's pitch.


**Symmetrisation.** The symmetrised map is built in real space (He and Scheres 2017): each output voxel is the mean of
the map at its screw-equivalent positions that fall in the central `z_percentage` of the box,

$$\bar V(\mathbf{r}) = \frac{\sum_{k,m} w(S_{km}^{-1}\mathbf{r})\, V(S_{km}^{-1}\mathbf{r})}{\sum_{k,m} w(S_{km}^{-1}\mathbf{r})}$$

where $w$ is 1 in the central slab with a 2-pixel cosine edge. The ends of a box cut from a filament hold only
half-covered density, so the whole box is rebuilt from its reliable middle. A screw applied as a Fourier phase ramp
would be a circular shift that wraps the top of the filament onto its bottom, so it is not used. Each copy is exact
along $z$ (the sub-voxel part of $k\Delta z$ as a Fourier phase on the zero-padded slab) and bicubic in the plane.

**The second stage: model scores.** The first stage ranks screws by the map's autocorrelation. The second stage
(`model_score`) asks each candidate a different question: how well does a model of the helix built from that screw
explain the map, compared with screws chosen at random?

- *More candidates*: the map's layer lines are indexed with the selection rule, and the best `layer_line_candidates`
  lattices join the pool in both hands, each refined on $C$.
- *The mock model*: from the map's own subunit (its radial profile split into three bands, its width on the cylinder
  from the lag-0 lobe of $C$, all at 6 Å) and the candidate's lattice, a model of a blob at every lattice point
  $(\phi_0 + k\Delta\phi + 360° j/n,\ z_0 + k\Delta z)$ plus the continuous helices through them. The lattice's phase
  $(\phi_0, z_0)$ is found by an exhaustive search over its unit cell and the amplitudes by least squares; the score
  is the model's correlation with the map's non-cylindrical part. A multiple $kg$ leaves $k - 1$ of every $k$
  subunits empty, a finer lattice puts blobs in the gaps, and a groove screw puts its blobs between subunits. With
  half maps the phase and amplitudes are fitted on one half and scored on the other.
- *Cross-validated symmetrisation*: half map 1 symmetrised with the screw and correlated with half map 2, and the
  reverse. The halves' noise is independent, so a screw gains only by the signal its copies share. A true multiple
  $kg$ is a symmetry too and scores almost as well as $g$: this score separates symmetries from non-symmetries, not a
  generator from its multiples.
- *Nulls and rank*: `model_null` random screws per point group, each refined locally as the candidates are, are scored
  the same way; each candidate's z is its score minus the random screws' mean over their standard deviation. The z
  ranks a candidate against random screws; it is not a p-value. With half maps, the candidates whose cross-validated
  symmetrisation is within one null standard deviation of the best come first, ordered by the mock model's z; without
  half maps the mock model's z alone ranks them. The two scores fail in complementary ways, which is why both are
  used.

Two checks are reported as notes and warnings: the translation control (the best screw's rise without twist), which
symmetrises the halves as well as the best screw when the map changes little along its axis; and screws of one pitch
with different rises that symmetrise the halves equally well, when the helices are resolved but the subunits along
them are not. A C1 helix with close to $n$ subunits per turn and a rise below the map's resolution along the axis can
pass the $C_n$ test; when the point-group search detects $C_n$, the C1 search runs beside it, and a warning follows when
a C1 screw symmetrises the half maps clearly better than every $C_n$ screw.

## A worked example: tobacco mosaic virus

TMV (EMPIAR-13339) has 49 subunits in three turns: a rise of 1.399 Å and a twist of 22.036° (the deposited map EMD-55006:
1.3988 Å / 22.0351°), right-handed, so positive in the sign convention used here (twist > 0 right-handed).

- **A C1 map from ab initio** has an arbitrary hand; this one came out mirrored, so its twist is negative. Searched on
  the map with its axis 48.6° off z, the search returned 1.4025 Å / $-22.038°$. Two wrong answers ranked close: the
  16-fold multiple, $16 \times (1.40\,\mathrm{Å}, -22.04°) = (22.4\,\mathrm{Å}, 7.4°)$, with a one-step correlation of
  0.54 against the generator's 0.25; and the groove screw 1.60 Å / $-25.1°$, with a score of 0.22 against the
  generator's 0.20 but peaks 0.73 against 1.00. Coverage and peaks put the generator first.
- **A helical refinement's map** (right-handed) gave 1.3995 Å / 22.0363°, its own refined values. The nominal 1.408 Å
  differs by the pixel-size calibration: the map's pixel size sets the rise.
- **A C1 map at 7.65 Å** (3.74 Å per pixel) does not resolve the 1.4 Å rise: on ten such maps neither stage found the
  lattice, and the translation control warned on seven. The coarse-to-fine route below handles this case.

## The algorithm

1. **Axis** (`axis` auto): the map is put on z by its principal axis and, separately, taken as it is; with the best
   families of this first pass, the axis is refined by the correlation of the map with its own symmetrised copy (two
   tilts and two offsets, coordinate search from 2° and 1 pixel down to 0.25), in this hand only. The search is run
   again on that axis until it holds; up to three seeds are followed. A best screw with a twist under 15° is nearly a
   translation along the axis, so its symmetry correlation hardly depends on a tilt of the axis and fixes it only to
   about one degree, which is enough to hide a fine lattice. For such a screw the alignment is polished by a simplex
   search, its sub-multiples (rise / k, (twist + 360° j / n) / k) are scored, and the axis is aligned again with up
   to three of them; a sub-multiple that symmetrises the map on its own axis as well as the best screw does (at least
   0.9 of its symmetry correlation, with its steps on correlation peaks) is taken as the helix. If none does, the job
   warns that the best screw may be a multiple of a finer helix. With `axis` z, the map's z axis through the box
   centre is used.
2. **Correlation** $C(\Delta\phi, \Delta z)$ for radii `inner_radius_a` to `outer_radius_a` (outer 0: where the radial
   density profile falls below 10 % of its peak, plus 5 Å), over the central `z_fraction` of the box.
3. **Point group** from $C(360°/m, 0)$, unless `point_group` is given; the twist window is then cut to $\pm 180° / n$.
4. **Candidates**: the local maxima of the one-step score over the window, each refined by a continuation
   $K = 2, 4, 8, \ldots$; and the sub-multiples $(\Delta z / m,\, (\Delta\phi + 360° j / n) / m)$ of the best of those
   and of the strongest correlation peaks, because on a C1 map the one-step score peaks at lattice points, not at the
   generator. With an `index` input, its best `index_candidates` join in both hands.
5. **Rank** by score × coverage × peaks; the best 12 distinct lattice points are refined at their full number of steps
   on an exhaustive local grid.
6. **Families**: a candidate whose screw is $k$ times a better one's joins that family as "$k$ × generator"; a
   generator found after its own multiple takes the family over when it covers as well, scores at least 0.75 of it
   and has peaks of 0.8 or more; a finer lattice stays its own family with a note.
7. **$D_n$**: the best two-fold axis perpendicular to z, and the map turned so that it lies on x at $z = 0$.
8. **Layer lines** of the side view, and each candidate's layer-line score.
9. **Second stage** (`model_score`): the model scores and their nulls, shown beside the families; they never replace
   the first stage's family 1.
10. **Output**: the map with its axis on z (aligned.mrc), symmetrised with the best `maps` families' generators
    (map.mrc = family 1, familyNN_map.mrc), each with its correlation to the input in the central part; the half maps
    symmetrised with the best candidate (`halves`).
11. **Then** (`then_refine`): queue the helical refinement, directly or by the coarse-to-fine route.

**Coarse to fine.** A map at resolution $d$ does not resolve a rise $p < d$, but it does resolve the lattice point
$kg$ for $kp \geq d$, which is a true symmetry whatever $g$ is. With `then_refine` coarse_first, or auto when the best
rise is finer than half the map's resolution or the search was ambiguous, three jobs are queued: a helical refinement
with a coarse operator (the map's strongest correlation peak whose rise lies between the map's resolution and a third
of the refinement's central part; a peak turned by less than 1.5° is a translation along the axis and is never taken);
a search of that map with the coarse operator (`coarse_rise_a`, `coarse_twist_deg`, `coarse_k`), which scores its $k$
fine candidates and keeps the best that covers the strong peaks; and the helical refinement with the chosen candidate.
With an index and a C1 map coarser than 10 Å, auto instead refines the segments from a lattice start with the index's
three leading lattices as trials ([[Refine3D: gold-standard 3D refinement|refine3d]]). On TMV, from a C1 refinement to 7.65 Å, the coarse operator taken
from the map was 22.41 Å / $-7.56°$, $16 g$ within 0.04°; of 253 fine candidates the search chose 1.399 Å / 22.05°,
and the helical refinement ended at 1.3998 Å / 22.036°. MAVS (EMPIAR-10031, 11,711 segments, C1 maps at 14.9 Å, where
the search found nothing helical) went the lattice way: from the index's 5.02 Å / 101.3° the refinement reached
5.04 Å / 101.25° (deposited: 5.06 Å / 101.21°) at 5.2 Å.

## In the code

The correlation for all lags at once: the per-radius `rfft2`, the cylindrical average removed (`Vc - Vc.mean(1)`),
the $\sqrt{r}$ weight (so the product carries $r$), the power summed over radii and the zero-padded inverse that
upsamples it; `flip=True` keeps the convolution for the two-fold axes.

<details><summary><code>celeris.helical.CylindricalCorrelation.__init__</code> · celeris/helical.py:548 · 64 lines</summary>

```python
    def __init__(self, vol, apix: float, r_inner_a: float = 0.0, r_outer_a: float | None = None,
                 z_fraction: float = 0.9, res_a: float | None = None, up: int = 4, dev=None, flip: bool = False):
        dev = dev or (vol.device if torch.is_tensor(vol) else gpu.default())
        v = torch.as_tensor(np.asarray(vol) if not torch.is_tensor(vol) else vol, dtype=torch.float32).to(dev)
        bz, by, bx = v.shape
        if res_a:
            v = _lowpass(v, apix, res_a)
        b = min(by, bx)
        r_out = min(r_outer_a / apix if r_outer_a else 0.45 * b, 0.5 * b - 1.5)
        r_in = max(r_inner_a / apix, 1.0)
        r = torch.arange(r_in, r_out + 1e-6, 1.0, device=dev)
        nphi = _nice(int(math.ceil(2 * math.pi * r_out / 0.7)))
        nzh = int(math.floor(0.5 * z_fraction * bz))
        z = torch.arange(-nzh, nzh + 1, device=dev, dtype=torch.float32)
        phi = torch.arange(nphi, device=dev, dtype=torch.float32) * (2 * math.pi / nphi)
        nz = len(z)
        Lz = _nice(2 * nz)
        gz = ((z + bz // 2 + 0.5) / bz * 2 - 1)[None, None, :].expand(-1, nphi, -1)
        Pw = torch.zeros(nphi, Lz // 2 + 1, device=dev)
        Cv = torch.zeros(nphi, Lz // 2 + 1, device=dev, dtype=torch.complex64) if flip else None
        E = torch.zeros(nz, device=dev)
        cr = max(1, int(4e6 // (nphi * nz)))                    # radii per pass (box 384 at once: 5 GB)
        for i in range(0, len(r), cr):
            rr = r[i:i + cr]
            X, Y = rr[:, None] * phi.cos()[None], rr[:, None] * phi.sin()[None]          # (nr, nphi)
            g = torch.stack([((X + bx // 2 + 0.5) / bx * 2 - 1)[..., None].expand(-1, -1, nz),
                             ((Y + by // 2 + 0.5) / by * 2 - 1)[..., None].expand(-1, -1, nz),
                             gz.expand(len(rr), -1, -1)], -1)
            Vc = F.grid_sample(v[None, None], g[None], mode="bilinear", align_corners=False)[0, 0]   # (nr, nphi, nz)
            Vc = Vc - Vc.mean(1, keepdim=True)                 # the cylindrical average of every (r, z): no lattice
            Vc = Vc * torch.sqrt(rr)[:, None, None]            # area element r dr dphi dz
            Fc = torch.fft.rfft2(Vc, s=(nphi, Lz))
            Pw += (Fc.real ** 2 + Fc.imag ** 2).sum(0)         # (nphi, Lz // 2 + 1)
            if flip:
                Cv += (Fc * Fc).sum(0)                         # convolution: sum V(phi, z) V(P - phi, Z - z)
            E += (Vc ** 2).sum((0, 1))                         # energy per z slice
            del g, Vc, Fc
        # upsampled inverse: zero-padded spectrum
        h = nphi // 2
        kz = Lz // 2                                           # the Nyquist columns / rows are dropped (one-sided)

        def upsampled(S):
            U = torch.zeros(up * nphi, up * Lz // 2 + 1, device=dev, dtype=S.dtype)
            U[:h, :kz] = S[:h, :kz]
            U[-(nphi - h - 1):, :kz] = S[h + 1:, :kz]
            return torch.fft.irfft2(U, s=(up * nphi, up * Lz)) * (up * up)
        corr = upsampled(Pw)
        self.conv = upsampled(Cv) if flip else None
        self.nzh = nzh
        cs = torch.cat([torch.zeros(1, device=dev), torch.cumsum(E, 0)])
        self.corr, self.cs, self.nz, self.up, self.nphi, self.Lz = corr, cs, nz, up, nphi, Lz
        self.apix, self.dev = apix, dev
        self.r_a = (r_in * apix, r_out * apix)
        self.z_extent_a = (nz - 1) * apix
        self.max_lag_a = 0.75 * self.z_extent_a                # lags beyond: overlap < 25 % of the z range
        self.E0 = float(cs[-1])
        # width of the lag-0 peak (A along z, deg along phi), half maximum: sets the steps of the searches
        c0 = self.at(torch.zeros(1, device=dev), torch.zeros(1, device=dev))
        zz = torch.linspace(0, 0.25 * self.z_extent_a, 400, device=dev)
        cz = self.at(torch.zeros_like(zz), zz)
        self.width_z_a = float(zz[int(torch.nonzero(cz < 0.5 * c0).flatten()[0])]) if (cz < 0.5 * c0).any() else apix
        aa = torch.linspace(0, 90, 900, device=dev)
        ca = self.at(aa, torch.zeros_like(aa))
        self.width_phi_deg = float(aa[int(torch.nonzero(ca < 0.5 * c0).flatten()[0])]) if (ca < 0.5 * c0).any() else 1.0
```

</details>

[celeris/helical.py lines 548-611 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/helical.py#L548-L611)

The score of a screw: the mean of $C$ over the steps $k$ and the $C_n$ copies $m$, only at lags within `max_lag_a`.

<details><summary><code>celeris.helical.CylindricalCorrelation.score</code> · celeris/helical.py:660 · 11 lines</summary>

```python
    def score(self, rise_a: torch.Tensor, twist_deg: torch.Tensor, K: int, n: int = 1) -> torch.Tensor:
        """Mean of C(k twist + 360 m / n, k rise) over k = 1..K (only lags within max_lag_a) and m: (N,)."""
        rise_a, twist_deg = rise_a.reshape(-1), twist_deg.reshape(-1)
        k = torch.arange(1, K + 1, device=self.dev, dtype=torch.float32)
        lz = rise_a[:, None] * k[None]
        tot = torch.zeros(len(rise_a), device=self.dev)
        cnt = (lz <= self.max_lag_a).float()
        for m in range(n):
            c = self.at(twist_deg[:, None] * k[None] + 360.0 * m / n, lz)
            tot += (c * cnt).sum(1)
        return tot / (n * cnt.sum(1)).clamp_min(1)
```

</details>

[celeris/helical.py lines 660-670 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/helical.py#L660-L670)

Coverage of the strong peaks, and the share of a candidate's steps that are peaks along its own path:

<details><summary><code>celeris.helsearch.coverage</code> · celeris/helsearch.py:168 · 11 lines</summary>

```python
def coverage(rise, twist, H: dict, n: int, tol_z_a: float, tol_phi_deg: float) -> np.ndarray:
    """Share (weighted by C) of the strong peaks H that are steps k (twist, rise) (+ 360 m / n) of each candidate."""
    rise = np.asarray(rise, np.float64).reshape(-1, 1)
    twist = np.asarray(twist, np.float64).reshape(-1, 1)
    if not len(H["z_a"]):
        return np.ones(len(rise))
    z, p, w = H["z_a"][None], H["phi_deg"][None], H["c"][None]
    k = np.round(z / rise)
    tz = np.minimum(tol_z_a, 0.3 * rise)
    hit = (k >= 1) & (np.abs(k * rise - z) <= tz) & (np.abs(_wrapn(k * twist - p, n)) <= tol_phi_deg)
    return (hit * w).sum(1) / w.sum()
```

</details>

[celeris/helsearch.py lines 168-178 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/helsearch.py#L168-L178)

<details><summary><code>celeris.helsearch.peak_fraction</code> · celeris/helsearch.py:251 · 24 lines</summary>

```python
def peak_fraction(cc, rise, twist, n: int) -> np.ndarray:
    """Share of each candidate's steps k that are peaks along its own path: C(k step) above the mean of C half a step
    either side. The steps of a true helix are subunit positions with the gaps between subunits half a step away
    (TMV's C1 map: 1.00 for the generator); a screw along a continuous groove (the 1-start ridge of TMV's C1 map, any
    rise) correlates about as well half a step on (0.5), and so does a too-fine lattice (g / 2: 0.54) or an even
    multiple (2 g: 0.28)."""
    dev = cc.dev
    r = torch.as_tensor(np.asarray(rise, np.float64), dtype=torch.float32, device=dev).reshape(-1)
    t = torch.as_tensor(np.asarray(twist, np.float64), dtype=torch.float32, device=dev).reshape(-1)
    out = torch.empty(len(r), device=dev)
    if not len(r):
        return np.zeros(0)
    K = cc.k_max(float(r.min()))
    k = torch.arange(1, K + 1, device=dev, dtype=torch.float32)
    ch = max(1, int(1e6 // (K * n)))
    for i in range(0, len(r), ch):
        rr, tt = r[i:i + ch, None], t[i:i + ch, None]
        valid = (rr * (k + 0.5)) <= cc.max_lag_a

        def C(kk):
            return sum(cc.at(tt * kk + 360.0 * m / n, rr * kk) for m in range(n)) / n
        hit = (C(k) > 0.5 * (C(k - 0.5) + C(k + 0.5))) & valid
        out[i:i + ch] = hit.float().sum(1) / valid.float().sum(1).clamp_min(1)
    return out.cpu().numpy().astype(np.float64)
```

</details>

[celeris/helsearch.py lines 251-274 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/helsearch.py#L251-L274)

Grouping into families:

<details><summary><code>celeris.helsearch.families</code> · celeris/helsearch.py:376 · 62 lines</summary>

```python
def families(cands: list[dict], n: int, tol_z: float, tol_phi: float) -> list[dict]:
    """Group candidates (best first) into families: a candidate whose screw is k x a family's generator joins it
    ("k x"); one whose k-th multiple is a family's generator and that covers the strong peaks as well and scores
    within 0.75 of it becomes that family's generator (the generator was found later than a multiple); otherwise it
    starts a family (noted when it is a finer lattice than a better family's). Sets c["family"] (1-based),
    c["multiple"] (1: the generator) and c["note"]; returns [dict(generator, members, rank)] best first."""
    fams = []
    for c in cands:
        c.setdefault("note", "")
        placed = False
        for f in fams:
            g = f["generator"]
            k = _multiple_of(c, g, n, tol_z, tol_phi)
            if k:
                f["members"].append(c)
                c["multiple"] = k
                placed = True
                break
            k = _multiple_of(g, c, n, tol_z, tol_phi)
            if k:
                if (c["coverage"] >= g["coverage"] - 0.02 and c["score"] >= 0.75 * g["score"]
                        and c.get("peaks", 1.0) >= 0.8):
                    f["members"].append(g)
                    g["multiple"] = k
                    f["generator"] = c
                    c["multiple"] = 1
                    placed = True
                    break
                c.setdefault("_finer", (f, k))
        if not placed:
            c["multiple"] = 1
            fams.append(dict(generator=c, members=[]))
    for f in fams:                                              # members re-expressed against the final generator
        g = f["generator"]
        for c in f["members"]:
            c["multiple"] = _multiple_of(c, g, n, tol_z, tol_phi) or c.get("multiple", 0)
        f["members"].sort(key=lambda c: c["multiple"])
        f["rank"] = max([g["rank"]] + [c["rank"] for c in f["members"]])
    fams.sort(key=lambda f: -f["rank"])
    for i, f in enumerate(fams):
        for c in [f["generator"]] + f["members"]:
            c["family"] = i + 1
    for f in fams:
        g = f["generator"]
        if "_finer" in g:
            f2, k = g["_finer"]
            g["note"] = f"a finer lattice than family {fams.index(f2) + 1}: every {_nth(k)} step is its generator"
    if fams:                                                    # other families landing on family 1's lattice
        g1 = fams[0]["generator"]
        for f in fams[1:]:
            g = f["generator"]
            if g["note"]:
                continue
            for q in range(2, 9):
                k = _multiple_of(dict(rise_a=q * g["rise_a"], twist_deg=q * g["twist_deg"]), g1, n, tol_z, tol_phi)
                if k:
                    g["note"] = (f"every {_nth(q)} step lands on family 1's lattice ({q} steps = {k} of family 1's "
                                 f"generator): a near-miss")
                    break
    for c in cands:
        c.pop("_finer", None)
    return fams
```

</details>

[celeris/helsearch.py lines 376-437 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/helsearch.py#L376-L437)

The real-space symmetrisation: the weighted central slab, the sub-voxel $z$ shift as a Fourier phase shared by the
data and the weights, the bicubic in-plane rotation per copy.

<details><summary><code>celeris.helical.symmetrize_helical</code> · celeris/helical.py:315 · 103 lines</summary>

```python
def symmetrize_helical(vol, apix: float, rise_a: float, twist_deg: float, sym: str = "C1", z_percentage: float = 0.3,
                       outer_a: float | None = None, inner_a: float = 0.0, soft_a: float = 5.0, log=None,
                       dihedral_axis=None, edge_px: float | None = None, oversample: int | None = None,
                       rows: tuple | None = None):
    """The map with the helical symmetry imposed in real space (He & Scheres 2017): each voxel the mean of
    the map at its screw-equivalent positions inside the central z_percentage of the box (at least one rise thick,
    soft edges of edge_px, default SLAB_EDGE_PX). Each copy's sub-voxel z shift is a Fourier phase on the zero-padded
    slab, its rotation bicubic on the slab upsampled oversample x in-plane (default SLAB_UP; SLAB_UP_FINAL for a map
    that is reported): without both the map's shells past its data were filled from its in-band signal, identically
    in both half maps (see SLAB_EDGE_PX). sym: point group about the axis (Cn, Dn). outer_a / inner_a:
    a soft cylindrical mask on the result (radii A; RELION's helical_outer_diameter / 2). vol: (bz, b, b) tensor or
    array (numpy in, numpy out); the box need not be cubic along z.
    dihedral_axis (Dn): None - the 2-fold is x at z = 0; (phi0_deg, z0_a) - about that axis; "find" - the 2-fold of
    the screw-symmetrised map nearest x at z = 0 (find_dihedral_axis: a refinement's map drifts in phi and z, and a
    flip about the old axis then averages two misaligned copies); symmetrize_helical.last_dihedral_axis holds it.
    rows: (z0, z1) - only these output rows are needed (symmetry_cc's central slab): screw steps that add nothing to
    them are skipped, the rows' values unchanged, the others incomplete (a rise of 0.5 px in a 144 px box: half the
    steps). Cn only: a Dn map's 2-fold reads row 2 c - z, so rows is ignored for Dn."""
    is_np = not torch.is_tensor(vol)
    dev = gpu.default() if is_np else vol.device
    v = torch.as_tensor(np.asarray(vol) if is_np else vol, dtype=torch.float32).to(dev)
    bz, by, bx = v.shape
    n, dihedral = parse_point_group(sym)
    if dihedral:
        rows = None                                            # (the 2-fold reads the mirrored rows too)
    rise_px = rise_a / apix
    w = SLAB_EDGE_PX if edge_px is None else float(edge_px)   # soft edge of the central slab (px)
    h = max(0.5 * z_percentage * bz, 0.5 * rise_px + w)        # half thickness: every output z gets >= 1 copy
    if 2 * h + w > bz:
        raise ValueError(f"helical rise {rise_a} A does not fit the box ({bz} px of {apix} A)")
    up = SLAB_UP if oversample is None else int(oversample)
    zc = torch.arange(bz, device=dev, dtype=torch.float32) - bz // 2
    slab_w = lambda z: _cosine_edge(z.abs(), h - w / 2, h + w / 2)   # noqa: E731 - weight of a source z (px)
    zlo, zhi = max(0, int(math.floor(bz // 2 - h - w))), min(bz, int(math.ceil(bz // 2 + h + w)) + 1)
    pad = 4
    extra = int((zhi - zlo) % 2 == 0)                          # an odd FFT length: no Nyquist bin to shift
    S = torch.zeros(zhi - zlo + 2 * pad + extra, by, bx, device=dev)
    S[pad:pad + zhi - zlo] = v[zlo:zhi] * slab_w(zc[zlo:zhi])[:, None, None]
    Lp = len(S)
    S = _upsample_xy(S, up)
    FS = torch.fft.rfft(S, dim=0)                              # (real data: half the spectrum, the same shifts)
    del S
    nu = torch.fft.rfftfreq(Lp, device=dev)[:, None, None]
    # the weights shifted as the data are (the same Fourier phase, ringing included): the analytic slab_w(z - s) was up
    # to 0.7 % off the numerator's shifted weights (a constant map came out modulated along z)
    wS = torch.zeros(Lp, device=dev)
    wS[pad:pad + zhi - zlo] = slab_w(zc[zlo:zhi])
    FW = torch.fft.rfft(wS)
    num = torch.zeros_like(v)
    den = torch.zeros(bz, device=dev)
    kmin = int(math.floor((zc[0] - h - w - 1) / rise_px))
    kmax = int(math.ceil((zc[-1] + h + w + 1) / rise_px))
    t0 = time.time()
    n_copies = 0
    steps = []                                                 # (k, sub-voxel shift, output index of slab row 0, rows)
    for k in range(kmin, kmax + 1):
        s = k * rise_px
        i0 = int(math.floor(s))
        o0 = zlo - pad + i0
        ja, jb = max(0, -o0), min(Lp, bz - o0)
        if rows is not None:
            ja, jb = max(ja, int(rows[0]) - o0), min(jb, int(rows[1]) - o0)
        if ja < jb:
            steps.append((k, s - i0, o0, ja, jb))
            ws = torch.fft.irfft(FW * torch.exp(-2j * math.pi * nu[:, 0, 0] * (s - i0)), n=Lp)
            den[o0 + ja:o0 + jb] += n * ws[ja:jb]
    # screw steps in batches: one FFT for their sub-voxel z shifts, one bicubic rotation per point-group copy with the
    # slab's rows as channels (one grid per step). The same map to 1e-6; 1.0x (amyloid, box 384: big kernels already)
    # to 3.2x (TMV, rise 0.8 px, box 180: ~250 small steps) faster
    # C2 / C4 (square in-plane box): the screw copies summed once, then turned by 90 / 180 deg exactly (index moves
    # commute with the screw): n times fewer interpolations, no extra damping
    exact = n in (2, 4) and by == bx
    nm = 1 if exact else n
    nb = max(1, min(16, int(1e8 // (Lp * by * bx * up * up))))
    for i in range(0, len(steps), nb):
        bt = steps[i:i + nb]
        f = torch.tensor([b_[1] for b_ in bt], device=dev, dtype=torch.float32)[:, None, None, None]
        sub = torch.fft.irfft(FS[None] * torch.exp(-2j * math.pi * nu[None] * f), n=Lp, dim=1)  # (B, Lp, up by, up bx)
        for m in range(nm):
            ang = torch.tensor([b_[0] * twist_deg + 360.0 * m / n for b_ in bt], device=dev)
            rot = F.grid_sample(sub, _rotation_grid(by, bx, ang, dev, up), mode="bicubic", padding_mode="zeros",
                                align_corners=False)
            for (_, _, o0, ja, jb), r in zip(bt, rot):
                num[o0 + ja:o0 + jb] += r[ja:jb]
            n_copies += len(bt) * (n if exact else 1)
        del sub
    if exact:
        num = sum(_rot90(num, q * 4 // n) for q in range(n))
    out = num / den.clamp_min(1e-3)[:, None, None]
    symmetrize_helical.last_dihedral_axis = None
    if dihedral:
        ax = dihedral_axis
        if isinstance(ax, str):
            fd = find_dihedral_axis(out, apix, rise_a, twist_deg, n, outer_a)
            ax = (fd["phi0_deg"], fd["z0_a"])
        out = dihedral_average(out, apix, *(ax or (0.0, 0.0)))
        symmetrize_helical.last_dihedral_axis = tuple(float(x) for x in (ax or (0.0, 0.0)))
    if outer_a:
        out = out * cylinder_mask(out.shape, apix, outer_a, inner_a, soft_a, dev)
    if log:
        log(f"[helical] rise {rise_a:.4g} A, twist {twist_deg:.4g} deg, {sym}: {n_copies} copies from the central "
            f"{2 * h * apix:.0f} A, {time.time() - t0:.2f} s")
    return out.cpu().numpy() if is_np else out
```

</details>

[celeris/helical.py lines 315-417 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/helical.py#L315-L417)

The second stage's mock model and cross-validated symmetrisation:

<details><summary><code>celeris.helmodel.MockModel.fit</code> · celeris/helmodel.py:330 · 60 lines</summary>

```python
    def fit(self, rise: float, twist: float, n: int = 1, fit_on: int = 0, score_on: int | None = None,
            max_phases: int = 20000, line: bool = True) -> dict:
        """The mock model of a screw, per band: blobs at the lattice points plus the continuous line through them (n
        helices of the screw's pitch through its points: subunits that touch along the 1-start helix). The lattice's
        phase (phi0 in [0, 360 / n), z0 in [0, rise)) is found on map fit_on with every helix of the screw's pitch
        projected out (_ridge: what any screw of that pitch would fit; the blobs place the lattice on the rest), then
        the two amplitudes (>= 0) are fitted to map fit_on by least squares, and the model's correlation with map
        score_on (default: the same) in the non-cylindrical part is the score, all bands together:
        dict(cc, cc_line (the line alone), phases, amplitudes). A multiple k g has one line of the k its lattice
        leaves out, a finer lattice g / m puts blobs between subunits, a screw along the groove shares the line and
        loses on the blobs."""
        score_on = fit_on if score_on is None else score_on
        ph, z = self._points(rise, twist, n)
        dphi = 360.0 / self.nphi
        num, den, phases, amps = 0.0, 0.0, [], []
        num_r, den_r = 0.0, 0.0
        for b in self.bands:
            Yf, Ysc, wn = b["Ys"][fit_on], b["Ys"][score_on], b["wn"]
            Yres = Yf - self._ridge(Yf, rise, twist) if line else Yf
            Yg = torch.fft.irfft2(torch.fft.rfft2(Yres, s=(self.nphi, self.Lz)) * b["G"],
                                  s=(self.nphi, self.Lz))[:, :self.nz]
            sp = max(dphi, b["s_phi"] * dphi / 2.0)                    # phase steps: half a blob sd (deg, A)
            sz = max(0.25 * self.apix, b["s_z"] * self.apix / 2.0)
            np_, nz_ = max(1, int(math.ceil(360.0 / n / sp))), max(1, int(math.ceil(rise / sz)))
            while np_ * nz_ > max_phases:
                np_, nz_ = max(1, int(np_ * 0.8)), max(1, int(nz_ * 0.8))
            P0 = torch.arange(np_, device=self.dev, dtype=torch.float64) * (360.0 / n / np_)
            Z0 = torch.arange(nz_, device=self.dev, dtype=torch.float64) * (rise / nz_)
            PP, ZZ = (a.reshape(-1) for a in torch.meshgrid(P0, Z0, indexing="ij"))
            S = torch.zeros(len(PP), device=self.dev)
            ch = max(1, int(4e6 // max(1, len(ph))))
            for i in range(0, len(PP), ch):
                S[i:i + ch] = self._lookup(Yg, PP[i:i + ch, None] + ph[None], ZZ[i:i + ch, None] + z[None]).sum(1)
            j = int(torch.argmax(S))
            p0, z0 = float(PP[j]), float(ZZ[j])
            M = self._model(b, ph + p0, z + z0)
            L = self._line(b, rise, twist, n, p0 - (twist / rise) * z0) if line else None
            # least squares (>= 0) for the blobs' and the line's amplitudes (units: density x w(r); wn = sum r w^2)
            mm, ym = wn * float((M * M).sum()), float((M * Yf).sum())
            a, l_ = max(ym, 0.0) / max(mm, 1e-30), 0.0
            if L is not None:
                ll, ml, yl = wn * float((L * L).sum()), wn * float((M * L).sum()), float((L * Yf).sum())
                det = mm * ll - ml * ml
                a2, l2 = ((ll * ym - ml * yl) / det, (mm * yl - ml * ym) / det) if det > 1e-12 * mm * ll else (-1, -1)
                if a2 >= 0 and l2 >= 0:
                    a, l_ = a2, l2
                elif max(yl, 0.0) ** 2 / max(ll, 1e-30) > max(ym, 0.0) ** 2 / max(mm, 1e-30):
                    a, l_ = 0.0, max(yl, 0.0) / max(ll, 1e-30)
                bl = max(yl, 0.0) / max(ll, 1e-30)                       # the line alone
                num_r += bl * float((L * Ysc).sum())
                den_r += bl * bl * ll
            f = a * M + (l_ * L if L is not None else 0.0)
            num += float((f * Ysc).sum())
            den += wn * float((f * f).sum())
            phases.append((round(p0, 2), round(z0, 3)))
            amps.append((float(a), float(l_)))
        nrm = math.sqrt(max(self.E[score_on], 1e-30))
        cc = num / (math.sqrt(den) * nrm) if den > 0 else 0.0
        cc_r = num_r / (math.sqrt(den_r) * nrm) if den_r > 0 else 0.0
        return dict(cc=float(cc), cc_line=float(cc_r), phases=phases, amplitudes=amps)
```

</details>

[celeris/helmodel.py lines 330-389 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/helmodel.py#L330-L389)

<details><summary><code>celeris.helmodel.CVSymmetry.score</code> · celeris/helmodel.py:432 · 9 lines</summary>

```python
    def score(self, rise: float, twist: float, n: int = 1) -> float:
        out = []
        for i in (0, 1):
            try:
                s = hx.symmetrize_helical(self.h[i], self.apix, rise, twist, f"C{n}", self.zp, rows=self.rows)
            except ValueError:                                       # (a rise longer than the box allows)
                return float("nan")
            out.append(float((self._prep(s) * self.ref[1 - i]).sum()))
        return 0.5 * (out[0] + out[1])
```

</details>

[celeris/helmodel.py lines 432-440 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/helmodel.py#L432-L440)

The coarse operator taken from the map, and the choice among its fine candidates:

<details><summary><code>celeris.helsearch.coarse_operator</code> · celeris/helsearch.py:1508 · 40 lines</summary>

```python
def coarse_operator(best: dict, res_a: float, peaks: dict | None, span_a: float, n: int = 1,
                    index_cands: list | None = None, prefer: list | None = None) -> dict | None:
    """The coarse operator a low-resolution map resolves: the strongest of its correlation peaks (lattice points: k
    subunits as one screw, a true symmetry of the helix whatever the generator) whose rise is coarser than res_a and
    that the refinement's central part (span_a) holds at least Z_STEPS_MIN times - k known when the peak is k x the
    best candidate, else 0 (the next search tries every k); without such a peak, k x the best candidate with the
    smallest k coarser than res_a. TMV's 8 A C1 map: 22.41 A / -7.56 deg = 16 x (1.408 A, 22.03 deg), within 0.04
    deg, while the search's best there was 1.856 A / 29.18 deg (the same pitch, a wrong rise). Peaks that are
    translations (is_translation) never count. With the 2D index's candidates (index_cands) only peaks on one of their
    lattices count, and None when there is none (another run on the same particles put the axis by an 11.5 A / 0.63 deg
    pseudo-screw, whose strongest peak 23.39 A / 0.72 deg is on no TMV lattice); prefer (the index's lattices when the
    operator was asked for whatever the index says): peaks on one of them first, any other screw peak else. None also
    when no screw peak is left and the best candidate itself is a translation, or lies on none of the preferred
    lattices (nothing to refine first)."""
    from .jobs import Z_STEPS_MIN
    hi = span_a / Z_STEPS_MIN if span_a > 0 else float("inf")
    if peaks and len(peaks.get("z_a") or []):
        z, p, c = (np.asarray(peaks[k_], np.float64) for k_ in ("z_a", "phi_deg", "c"))
        ok = np.asarray([i for i in np.flatnonzero((z >= res_a) & (z <= hi)) if not is_translation(p[i], n)], np.int64)
        on = lambda L: np.asarray([i for i in ok if index_multiple(dict(rise_a=float(z[i]), twist_deg=float(p[i])),
                                                                   L, n)], np.int64)
        if index_cands:
            ok = on(index_cands)
            if not len(ok):
                return None
        elif prefer and len(on(prefer)):
            ok = on(prefer)
        if len(ok):
            i = ok[np.argmax(c[ok])]
            R, T = float(z[i]), float(hx.wrap_deg(p[i]))
            k = int(round(R / best["rise_a"]))
            exact = k >= 1 and abs(k * best["rise_a"] - R) <= 0.01 * R and \
                abs(_wrapn(k * best["twist_deg"] - T, n)) <= 1.0
            return dict(k=k if exact else 0, rise_a=round(R, 4), twist_deg=round(T, 4), c=round(float(c[i]), 3),
                        source="map peak" + (f" = {k} x the best candidate" if exact else ""))
    if index_cands or is_translation(best["twist_deg"], n) or (prefer and not index_multiple(best, prefer, n)):
        return None                             # (k x a best that is on no index lattice is no lattice point either)
    k = coarse_k_for(best["rise_a"], res_a)
    return dict(k=k, rise_a=round(k * best["rise_a"], 4), twist_deg=round(float(hx.wrap_deg(k * best["twist_deg"])), 4),
                source=f"{k} x the best candidate")
```

</details>

[celeris/helsearch.py lines 1508-1547 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/helsearch.py#L1508-L1547)

<details><summary><code>celeris.helsearch.choose_coarse</code> · celeris/helsearch.py:538 · 17 lines</summary>

```python
def choose_coarse(cands: list[dict], given: list[dict], n: int, cc) -> list[dict]:
    """The coarse operator's fine candidates (score_list'ed), the chosen one first: every one of them is a sub-multiple
    of a lattice point the lower-resolution map showed, so the helix is among them; of those that cover the map's
    strong peaks (coverage >= 0.95 x the best coverage: a coarser candidate misses the peaks between its steps), the
    highest score, a candidate the power-spectrum index also proposed counting 10 % more. Not rank_score: its
    peaks term (steps that are peaks along the path) penalises a fine rise whose half steps the map cannot separate
    (TMV, the map refined with 16 x the generator: the generator 1.399 A / 22.05 deg covers 100 % of the peaks with
    peaks 0.62, the 8-fold 11.19 A / 176.4 deg 56 % with peaks 1.00 and the higher rank_score)."""
    if not cands:
        return cands
    cmax = max(c["coverage"] for c in cands)
    for c in cands:
        c["index_match"] = any(_same_screw(c, g, n, cc.width_z_a, cc.width_phi_deg) for g in given)
    ok = [c for c in cands if c["coverage"] >= 0.95 * cmax]
    ch = max(ok, key=lambda c: c["score"] * (1.1 if c["index_match"] else 1.0))
    ch["chosen"] = True
    return [ch] + [c for c in cands if c is not ch]
```

</details>

[celeris/helsearch.py lines 538-554 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/helsearch.py#L538-L554)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `map_path` | (none) | An .mrc file instead of the map input (absolute, or relative to the project). |
| `cls` | 0 | When the map input has classes: the class (1-based); 0: the class with most particles. |
| `rise_min_a`, `rise_max_a` | 1, 30 | The rise window (Å per subunit). Rises below half a pixel are not searched (resample the map finer); the top is capped at 75 % of the map's usable length. A window that excludes the generator returns a multiple, and the coverage warning says so. |
| `twist_min_deg`, `twist_max_deg` | $-180$, 180 | The twist window (°; > 0 right-handed). Under $C_n$ it is cut to $\pm 180/n$. |
| `point_group` | search | search: $C_n$ (up to `cn_max`) and $D_n$ from the map; or the known one (C1, Cn, Dn). |
| `cn_max` | 12 | The largest $C_n$ tried by the search. |
| `axis` | auto | auto: the axis is found and put on z (ab initio, C1 refinements); z: the map's z axis through the centre (helical refinements, EMDB maps). |
| `inner_radius_a`, `outer_radius_a` | 0, 0 | The radii used (Å); leave out an empty lumen or a decoration. Outer 0: from the radial density profile. |
| `z_fraction` | 0.9 | The central part of the box along the axis that the search uses. |
| `z_percentage` | 0.3 | The central part the symmetrised map is rebuilt from. |
| `lowpass_a` | 0 | Low-pass the map first (Å). A rise finer than the map's resolution cannot be seen (amyloids' 4.75 Å needs better than about 4 Å); a noisy high-resolution map can search better low-passed. |
| `n_candidates` | 10 | Rows of the candidate table. |
| `maps` | 3 | How many families get a symmetrised map to compare. |
| `halves` | on | Also symmetrise the input's half maps with the best candidate. |
| `model_score` | on | The second stage; off: the first stage only. |
| `model_null` | 24 | Random screws per point group in the second stage's null. |
| `layer_line_candidates` | 6 | Lattices indexed from the map's layer lines (both hands) that join the second stage. |
| `index_candidates` | 6 | With an index input (a HelicalIndex job, or a filament Class2D or Extract job): its best candidates, both hands, join the search. 0: the index is not used. |
| `coarse_rise_a`, `coarse_twist_deg`, `coarse_k` | 0, 0, 0 | A coarse operator from a lower-resolution map: its fine candidates are scored, and the chosen one becomes family 1. $k$ 0: every $k$ with a fine rise in the window. |
| `then_refine` | off | off, fine, coarse_first or auto: when the search ends, queue the helical refinement (and, for coarse first, the search on its map). |

## Reading the results

- **The table**: per family its generator and smallest multiples, with rise, twist, point group, hand, subunits per
  turn ($360° / |\Delta\phi|$), pitch (rise × subunits per turn), score, coverage, peaks, rank, the symmetrised map's
  correlation with the input, the layer-line score with its percentile (small is good) and the second stage's z.
  Trust a generator that covers 0.9 or more of the strong peaks with peaks near 1.
- **lags.png** plots $C$ at every step $k$ of the best two generators: a true helix correlates at every step, a
  multiple or a near-miss only at some. **landscape.png** is the one-step score with the families marked;
  **layer_lines.png** the side view's spectrum with the lines the best candidate predicts.
- **Warnings**: "explains only N % of the strongest peaks" (coverage below 0.6): the symmetry is outside the window,
  the map is not helical, or it is too blurred. "family 2 ranks nearly as high" (within 0.9): compare their
  symmetrised maps; the right one shows separate subunits with secondary structure, a wrong one smears or doubles
  them.
- **The hand.** The twist's sign is this map's hand. A refinement continues in the map's hand; if you know the
  biological hand (from a fitted model, [[FitModel: placing an atomic model in a map|fitmodel]]) and the map has the other one, use *Other hand* (the twist's
  sign changed) or flip the map ([[VolumeTools: operations on a map|volumetools]]).
- `halves_fsc_unmasked_a` is the unmasked FSC of the symmetrised half maps: each half is symmetrised alone, so the
  halves stay independent, but the whole box is rebuilt from its central part and no mask is applied. It is an
  indication, not the refinement's resolution.

How often the right screw comes first:

| Maps | Right screw first |
|---|---|
| Simulated helices of Gaussian blobs (rise 22 Å, twist 60°; C1 and C3; with and without a groove; both hands; tilted axis; SNR ∞, 1, 0.3, 0.1; two noise seeds; 80 cases) | 73 (second stage), 67 (first stage). Both failed on every noisy C3 map with a tilted axis (6 cases) and on the tilted C1 map at SNR 0.1. |
| The same over three more lattices (16.5 Å / $-77.5°$; the MAVS lattice, 5.06 Å / $-101.2°$; C2 8.8 Å / 34.6°; 200 cases) | 186 (second stage), 175 (first stage) |
| MAVS helical refinements (EMPIAR-10031; four maps at box 160 and 288) and the deposited EMD-6428, with `axis` z | second stage: the generator first on all five (mock z 9.4 to 12.2 against 6.3 to 9.1 for $2g$) |
| TMV helical refinement (EMPIAR-13339) and the deposited EMD-55006, with `axis` z | second stage: the generator first on both (z 14.6 and 9.9 against 9.8 and 7.2) |
| TMV C1 maps at 7.65 Å (ten) | neither stage (the lattice is not resolved; use coarse to fine) |

## Pitfalls

- **A map too coarse for the rise**: below the rise's resolution the search finds multiples, translations or the
  1-start groove. Use coarse to fine, or index the segments' power spectra ([[HelicalIndex: candidate helical symmetries from layer lines|helicalindex]]).
- **A C1 map refined to the images' Nyquist frequency**: on TMV (3.7 Å at 1.83 Å per pixel) the search found a screw
  along the 1-start groove (23.0 Å / 3.2°) instead of the generator; the helical workflow therefore refines in C1 to
  8 Å only.
- **The wrong hand**: the search is right for this map's hand; check the hand before building a model.
- **A window that excludes the generator**: the search returns a multiple. Read the coverage.

## References

1. Klug A, Crick FHC, Wyckoff HW (1958) Diffraction by helical structures. *Acta Crystallographica* 11:199-213. [doi:10.1107/S0365110X58000517](https://doi.org/10.1107/S0365110X58000517)
2. Diaz R, Rice WJ, Stokes DL (2010) Fourier-Bessel reconstruction of helical assemblies. *Methods in Enzymology* 482:131-165. [doi:10.1016/S0076-6879(10)82005-1](https://doi.org/10.1016/S0076-6879(10)82005-1)
3. He S, Scheres SHW (2017) Helical reconstruction in RELION. *Journal of Structural Biology* 198:163-176. [doi:10.1016/j.jsb.2017.02.003](https://doi.org/10.1016/j.jsb.2017.02.003)
