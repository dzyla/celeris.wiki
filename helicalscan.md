# HelicalScan: helical symmetries scanned against the class averages

## In plain words

In many filaments the same protein repeats like the steps of a spiral staircase. To compute a map you need to know how
high each step is and how far it turns, and there are often several possible answers.

This job tests them one after another. If you walk up a spiral staircase by one step and turn with it, everything
looks the same again. So if a guess is right, one part of the filament predicts how another part must look. The job
hides a part of the data, predicts it from the rest, and ranks the guesses by how well that works. You choose a
candidate from the list and test it in a refinement.

## The problem

The layer lines of a filament's power spectra constrain the helical lattice but often do not determine it: lattices of
one pitch whose Bessel orders differ by one put lines at the same heights, a power spectrum does not show the hand,
and at the resolution of early class averages few lines are seen ([[HelicalIndex: candidate helical symmetries from layer lines|helicalindex]]). The class averages hold more than
their power spectra: the phases, that is, where along the axis and across it the density lies. A candidate symmetry
makes a testable prediction about them, and that prediction can be checked on data the candidate was not fitted to.
**HelicalScan** (*Helical symmetry scan*) lists candidate helical symmetries (the **rise** $p$ in Å per subunit along
the axis, the **twist** $\Delta\phi$ in degrees per subunit about it, and the point group $C_n$ about the axis) over a
range the user gives, ranked by how well each predicts the filament's 2D class averages. Its input is a 2D
classification of filament segments, or a selection of its classes. The job proposes; the user chooses one candidate
on its page, and from then on the job is the `helix` input of a helical refinement, as for [[HelicalIndex: candidate helical symmetries from layer lines|helicalindex]]. Helical
work is experimental in Celeris.

## The idea in simple terms

A class average of a straight helix is one side view of it. Because the helix repeats itself after one screw step, the
same image shifted along the axis by one rise is the side view seen after turning the filament by one twist. A single
class average is therefore a whole set of side views from different directions, at known angles if the symmetry is
right. The scan guesses a symmetry, uses all but one of those views to predict the one left out, and scores how well
the predictions match: a wrong symmetry puts the views at the wrong angles, and they predict each other badly.

## The model

A helix is unchanged by a turn of $\Delta\phi$ about its axis combined with a move of $p$ along it (DeRosier and Moore
1970; the class-average reconstruction of Desfosses et al. 2014). Its projection at azimuth $\alpha + k\Delta\phi$ is
therefore the projection at $\alpha$ moved by $kp$ along the axis. Under a candidate, one class average $I$ (its
segments at one azimuth) is a set of views $V_k(z, x) = I(z + kp, x)$ at azimuths $\psi_k = k\Delta\phi$ (and
$\psi_k + 360° j/n$ under Cn).

Row by row (height $z$) and at radial frequency $k_x$ across the axis, the 1D transform of a view is, by the
projection theorem, the value of the slice's 2D transform on a circle of radius $|k_x|$ at the view's azimuth; the
mirror view at $\psi + 180°$ gives its complex conjugate. On that circle the transform is a sum of Bessel orders,

$$F(k_x, \psi) = \sum_n a_n(k_x)\, e^{i n \psi}$$

with orders bounded by the filament's outer radius $r$ ($J_n(2\pi k_x r)$ is negligible for $n > 2\pi k_x r$) and,
under Cn, multiples of $n$ only. With independent order amplitudes of prior power $w_n(k_x)$ (the area-weighted mean of
$J_n^2$ over the filament's cross-section) the values over azimuth are a Gaussian process with covariance

$$\kappa(\Delta\psi) = \sum_n w_n(k_x)\, e^{i n \Delta\psi}$$

Each view is predicted from the class's other views by the kriging (Gaussian-process regression) mean; leaving out a view and its mirror has a
closed form, $r_B = ([K^{-1}]_{BB})^{-1} [K^{-1} y]_B$. A view never predicts itself: the other views are the same
image at other heights, i.e. other rows. A class's score is, at each radial frequency, the correlation of its views
with their predictions, averaged over the frequencies weighted by the views' power (the same weights for every
candidate); a candidate's score is the mean over the classes, its error the standard error over them.

Before scoring, the equator (the mean along $z$ of every column, the projection of the cylindrical average, the same
for every symmetry) is removed from each class average, and the rows that a circular mask cuts are left out. The
covariance is even in $\Delta\psi$, so twist and $-$twist score alike: the hand is not determined.

## A worked example

On the 2D class averages of the type IVb pilus of EMPIAR-13411 (87,388 segments in 30 classes, 3.09 Å per pixel;
deposited EMD-60902: 8.014 Å / 94.553°, C1), scanned at 8 Å over a rise of 1 to 20 Å, a twist of 40 to 140° and C1 to
C6, the first candidate was 7.97 Å / 94.0° in C1 (score 0.691 ± 0.010); the second was 7.97 Å / 86.0°
(0.675 ± 0.009). The second is the twist reflected about 90° (180° − 94°): a different lattice, whose views lie at the
azimuths of the first's mirror image modulo half turns, so that the class averages separate the two only weakly. Only
C1 lattices and a few $C_2$ to $C_6$ ones explained the observed layer lines. Without the layer-line filter, lattices
with a rise far below the resolution (1.9 and 3.8 Å) scored about as high (0.62 to 0.63): a class average cannot test
a rise it does not resolve, and those lattices explain none of the observed lines. On simulated helices (12 noisy
class averages of 48 pixels at 4 Å) the truth ranked first for a C1 helix of 12 Å / 77.7° and for a C3 helix of
12 Å / 30° (first, or tied with the first), within one grid step.

## The algorithm

1. The class averages (the classification's stored ones, turned so the axis is vertical) are Fourier-cropped to the
   scan's resolution $d$, centred on one common axis, cropped across the axis to the filament, and their equator
   removed.
2. Grid per point group: steps of what a class average of length $L$ can tell apart - a rise error $\delta p$ moves
   the subunit $L/(2p)$ steps from the centre by $L\,\delta p/(2p)$, a twist error turns it by an arc $r L\,
   \delta\phi/(2p)$; both are kept below half the resolution: $\delta p / p = d / L$ (a geometric grid in rise) and
   $\delta\phi = p\, d / (r L)$.
3. Filter: every grid point's lattice is checked against the layer lines observed in the segments' sum of power
   spectra (the rule of [[HelicalIndex: candidate helical symmetries from layer lines|helicalindex]]: a line is explained when the lattice's lowest Bessel order on it lies in the range its
   radial position allows). Only lattices explaining at least 60 % of the best share are scored.
4. The best local maxima of each point group are refined on grids three times finer, and duplicates merged.
5. Ranking and ambiguities: ties with the best (the per-class differences, paired); multiples of a better screw;
   Bessel order shifts of a lattice (the same pitch, $1/p$ differing by an integer over the pitch); lattices of the same
   1-start pitch.

## In the code

<details><summary><code>celeris.helscan.Scorer</code> · celeris/helscan.py:239 · 165 lines</summary>

```python
class Scorer:
    """Scores of candidate symmetries on prepared class averages (prepare).

    Each class average is taken alone. Its views under a candidate (the image moved by k p along the axis, at azimuth
    k phi) are, row by row, projections of one slice of the helix at several azimuths: by the central-slice theorem the
    1D Fourier transform of a row at radius |k| is the slice's 2D transform on the circle of that radius at the view's
    azimuth (and its complex conjugate at azimuth + 180 deg: the mirror view). On that circle the transform is a sum of
    Bessel orders n e^{i n psi}, with orders bounded by the filament's radius (J_n(2 pi k r) is negligible for
    n > 2 pi k r) and, under Cn, multiples of n only. Treating the order amplitudes as independent with the prior power
    order_weights gives a covariance over azimuth kappa_k(psi - psi') = sum_n w_n(k) e^{i n (psi - psi')}, and every view
    is predicted from the others by the kriging (Gaussian-process) mean - leave-one-view-out in closed form,
    r_B = [K^-1]_BB^-1 [K^-1 y]_B for the view and its mirror. Rows a view does not hold (moved past the class
    average's ends) enter with infinite noise. A class's score is the share of its views' power the other views
    predict, 1 - sum |r|^2 / sum |y|^2 over the rows each view holds and the rows' Fourier radii; a candidate's score
    is the mean over the classes, its error their standard error. A view is never predicted from its own pixels."""

    def __init__(self, prep: dict, cn_max: int = 6, dev=None, max_views: int = 24, noise: float = 0.1, log=None):
        self.p = prep
        self.dev = dev or gpu.default()
        self.log = log or (lambda *a: None)
        img = torch.as_tensor(prep["img"], device=self.dev)
        self.w = torch.as_tensor(prep["w"], device=self.dev)
        self.K, self.bz, self.bu = img.shape
        self.apix = float(prep["apix"])
        self.rad_px = float(prep["radius_a"]) / self.apix
        self.k = np.fft.rfftfreq(self.bu)
        self.nk = len(self.k)
        self.noise = float(noise)
        self.max_views = int(max_views)
        c = self.bu // 2                                     # each row's transform about the axis column
        ph = torch.exp(2j * math.pi * torch.as_tensor(self.k, device=gpu.exact_device(self.dev)) * c).to(torch.complex64).to(self.dev)
        self.Y = torch.fft.rfft(img, dim=-1) * ph            # (K, bz, nk)
        # rfft halves: the radii 0 < k < Nyquist stand for two (+k and -k)
        kw = np.full(self.nk, 2.0)
        kw[0] = 1.0
        if self.bu % 2 == 0:
            kw[-1] = 1.0
        self.kw = torch.as_tensor(kw, device=self.dev, dtype=torch.float32)
        self._wn = {}

    def wn(self, cn: int) -> torch.Tensor:
        if cn not in self._wn:
            self._wn[cn] = torch.as_tensor(order_weights(self.rad_px, self.k, cn), device=self.dev,
                                           dtype=torch.float32)
        return self._wn[cn]

    def _views(self, rise, twist):
        """Per candidate the views of one image: azimuth (rad, C x V), shift along the axis (px, C x V) and 1 / 0 for
        padding. k from -K to K (K: the views moved by less than half the averages' length), at most max_views (evenly
        spread k when there are more)."""
        L = 0.5 * float(self.p["length_a"])
        out_a, out_s, out_m = [], [], []
        for r, t in zip(rise, twist):
            kmax = max(1, int(L / r))
            ks = np.arange(-kmax, kmax + 1)
            if len(ks) > self.max_views:
                ks = np.unique(np.round(np.linspace(-kmax, kmax, self.max_views)).astype(np.int64))
            out_a.append(np.radians((ks * t) % 360.0))
            out_s.append(ks * r / self.apix)
            out_m.append(np.ones(len(ks)))
        V = max(len(x) for x in out_a)
        pad = lambda xs, v: np.stack([np.concatenate([x, np.full(V - len(x), v)]) for x in xs])     # noqa: E731
        return pad(out_a, 0.0), pad(out_s, 0.0), pad(out_m, 0.0)

    def batch(self, V: int) -> int:
        """Candidates per batch from free memory: the kriging systems (bz x nk of (2V)^2, real, three copies) and the
        views."""
        per = self.bz * self.nk * (2 * V) ** 2 * 4 * 5 + self.K * V * 2 * self.bz * self.nk * 8 * 3
        if gpu.is_gpu(self.dev):
            from .engine import gpu_free
            free = 0.4 * gpu_free(self.dev)
        else:
            free = 1e9
        return int(max(1, min(512, free // max(per, 1))))

    def _shift(self, s: torch.Tensor, m: torch.Tensor):
        """Every class's rows moved by s (C, V) px along z (Fourier, along z zero-padded twice: nothing wraps) and the
        row weights moved likewise (linear): (K, C, V, bz, nk) complex, (C, V, bz)."""
        bz = self.bz
        Z = torch.fft.fft(torch.cat([self.Y, torch.zeros_like(self.Y)], 1), dim=1)            # (K, 2bz, nk)
        fz = torch.fft.fftfreq(2 * bz, device=self.dev)
        ph = torch.exp(-2j * math.pi * fz[None, None, :] * s[:, :, None]).to(torch.complex64)  # (C, V, 2bz)
        out = torch.fft.ifft(Z[:, None, None] * ph[None, :, :, :, None], dim=3)[:, :, :, :bz]  # (K, C, V, bz, nk)
        z = torch.arange(bz, device=self.dev, dtype=torch.float32)
        zz = z[None, None, :] - s[:, :, None]
        z0 = torch.floor(zz)
        f = zz - z0
        wp = torch.cat([self.w, torch.zeros(1, device=self.dev)])
        wv = 0.0
        for d, wt in ((0, 1 - f), (1, f)):
            iz = (z0 + d).long()
            iz = torch.where((iz >= 0) & (iz < bz), iz, torch.full_like(iz, bz))
            wv = wv + wp[iz] * wt
        return out, wv * m[:, :, None]

    def _score_batch(self, rise, twist, cn: int) -> np.ndarray:
        """(C, K) scores of candidates in Ccn, every class."""
        dev = self.dev
        ang, shifts, m = self._views(rise, twist)
        C, V = ang.shape
        a = torch.as_tensor(ang, device=dev, dtype=torch.float32)
        mm = torch.as_tensor(m, device=dev, dtype=torch.float32)
        Ys, wv = self._shift(torch.as_tensor(shifts, device=dev, dtype=torch.float32), mm)
        a2 = torch.cat([a, a + math.pi], 1)                                   # (C, 2V): the views and their mirrors
        d = a2[:, :, None] - a2[:, None, :]                                    # (C, 2V, 2V)
        wn = self.wn(cn)                                                       # (nk, n)
        n = torch.arange(wn.shape[1], device=dev, dtype=torch.float32)
        cosn = torch.cos(d[..., None] * n)                                     # (C, 2V, 2V, n)
        cosn[..., 1:] *= 2.0
        Kk = torch.einsum("cijn,kn->ckij", cosn, wn)                           # (C, nk, 2V, 2V) kappa_k(psi_i - psi_j)
        del cosn
        k0 = wn[:, 0] + 2 * wn[:, 1:].sum(1)                                   # (nk,) kappa_k(0)
        w2 = torch.cat([wv, wv], 1)                                            # (C, 2V, bz)
        dn = self.noise * k0[None, None, :, None] / w2.clamp_min(1e-4).permute(0, 2, 1)[:, :, None, :]   # (C, bz, nk, 2V)
        A = Kk[:, None] + torch.diag_embed(dn)                                 # (C, bz, nk, 2V, 2V)
        Ai = torch.linalg.inv(A)
        del A
        out = np.zeros((C, self.K), np.float32)
        Vi = torch.arange(V, device=dev)
        q00, q11, q01 = Ai[..., Vi, Vi], Ai[..., Vi + V, Vi + V], Ai[..., Vi, Vi + V]   # (C, bz, nk, V)
        det = (q00 * q11 - q01 * q01)
        sc = (wv >= 0.5).float() * mm[:, :, None]                              # (C, V, bz) rows scored
        others = (wv.sum(1, keepdim=True) - wv)                                # (C, V, bz) the other views there
        sc = sc * (others >= 0.5).float()
        sc = sc.permute(0, 2, 1)[:, :, None, :] * self.kw[None, None, :, None]   # (C, bz, nk, V)
        Aic = Ai.to(torch.complex64)
        del Ai
        for c in range(self.K):
            y = Ys[c].permute(0, 2, 3, 1)                                      # (C, bz, nk, V)
            y2 = torch.cat([y, torch.conj(y)], -1)                             # (C, bz, nk, 2V)
            al = torch.einsum("cznij,cznj->czni", Aic, y2)  # K^-1 y
            # the pair (view, mirror) left out: r = Q^-1 alpha_B, Q = the pair's 2 x 2 block of K^-1
            r = (q11 * al[..., :V] - q01 * al[..., V:]) / det
            yh = y - r                                                         # the prediction from the other views
            # per Fourier radius the correlation of the views with their predictions, then a mean over the radii
            # weighted by the views' own power (the same for every candidate): pooled over radii, a candidate whose
            # predictions vanish where the noise is (wide view spacing) would be scored on the clean radii alone
            num = (sc * (torch.conj(y) * yh).real).sum((1, 3))                  # (C, nk)
            py = (sc * y.abs() ** 2).sum((1, 3))
            den = torch.sqrt(py * (sc * yh.abs() ** 2).sum((1, 3)))
            ck = num / den.clamp_min(1e-12)
            wk = py.mean(0, keepdim=True)
            out[:, c] = ((ck * wk).sum(1) / wk.sum(1).clamp_min(1e-12)).cpu().numpy()
        return out

    def score(self, rise, twist, cn: int, log_every: float = 0.0) -> dict:
        """Scores of candidates (arrays rise_a, |twist| deg) in Ccn: dict(score (C,) the mean over classes,
        se (C,), per_class (C, K))."""
        rise = np.asarray(rise, np.float64).reshape(-1)
        twist = np.asarray(twist, np.float64).reshape(-1)
        C = len(rise)
        out = np.zeros((C, self.K), np.float32)
        Vmax = len(self._views([max(float(rise.min()), 1e-3)], [0.0])[0][0]) if C else 1
        nb = self.batch(Vmax)
        t0 = last = time.perf_counter()
        for i in range(0, C, nb):
            sl = slice(i, min(C, i + nb))
            out[sl] = self._score_batch(rise[sl], twist[sl], cn)
            if log_every and time.perf_counter() - last > log_every:
                last = time.perf_counter()
                self.log(f"[helscan] C{cn}: {min(C, i + nb):,} of {C:,} candidates scored "
                         f"({time.perf_counter() - t0:.0f} s)")
        n = out.shape[1]
        return dict(score=out.mean(1), se=out.std(1, ddof=1) / math.sqrt(n) if n > 1 else np.zeros(C),
                    per_class=out)
```

</details>

[celeris/helscan.py lines 239-403 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/helscan.py#L239-L403)

<details><summary><code>celeris.helscan.order_shift</code> · celeris/helscan.py:484 · 11 lines</summary>

```python
def order_shift(c1: dict, c2: dict) -> int:
    """d != 0 when two lattices of one point group have the same pitch (within 1 %) and 1 / rise differs by d / pitch:
    on every layer line of m != 0 the orders shift by m d and the lines stay where they are (helindex's order_shift_of),
    so their power spectra are the same up to where each line peaks across the axis; else 0."""
    if c1["cn"] != c2["cn"] or not c1.get("pitch_a") or not c2.get("pitch_a"):
        return 0
    p1, p2 = float(c1["pitch_a"]), float(c2["pitch_a"])
    if abs(p1 - p2) > 0.01 * p2:
        return 0
    d = p2 * (1.0 / c1["rise_a"] - 1.0 / c2["rise_a"])
    return int(round(d)) if abs(d - round(d)) < 0.15 and round(d) else 0
```

</details>

[celeris/helscan.py lines 484-494 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/helscan.py#L484-L494)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `segments` (input) | | The filament 2D classification, or a selection of its classes. |
| `rise_min_a`, `rise_max_a` | 1, 20 | The rise range scanned (Å). |
| `twist_min_deg`, `twist_max_deg` | 0, 180 | The twist range scanned (°); a twist and its negative are one candidate. |
| `point_group` | search | One fixed point group, or search: every $C_n$ up to `cn_max`. |
| `cn_max` | 6 | The largest $C_n$ searched. |
| `res_a` | 0 | The scan's resolution (Å): the class averages are Fourier-cropped to it (0: their Nyquist). |
| `radius_a` | 0 | The filament's outer radius (Å), which bounds the Bessel orders (0: from the picking or the class averages). |
| `max_classes` | 16 | The largest classes scored. |
| `n_keep` | 20 | Candidates listed. |
| `max_scored` | 20000 | Grid points scored per point group at most. |
| `whiten` | on | Divide the class averages by the square root of their mean amplitude spectrum. |

## Reading the results

- **The candidate table**: per candidate its rise, |twist|, point group, pitch, score and error, whether it ties with
  the best, the share of the observed layer lines it explains, and its relations to better candidates. A tie is a
  statement that the class averages do not tell the two apart; refinements of both, compared on the same particles,
  do.
- **The landscape**: per point group every scored lattice (rise against |twist|), the listed candidates marked.
- Lattices whose twist is near a rational fraction of a turn (for example 90° or 120°) score lower than their
  neighbours: their views fall on few azimuths, and the predictions have less to go on. Peaks on either side of such a
  twist are common; the twist between them is still possible.

## Pitfalls

- **An unpublished method**: the scoring by prediction of the class averages is Celeris's own, validated only on the
  data above. The established test of a candidate is a helical refinement with it (iterative helical real-space
  reconstruction, Egelman 2000), compared with refinements of the other candidates on the same particles.
- **Ties are answers**: a tie says the class averages cannot tell two lattices apart; refine both.
- **The hand**: twist and $-$twist score alike; the hand must come from a map.
- **Rises below the resolution**: the scan cannot test them; the layer-line filter removes the lattices that explain
  no observed line, not the ones that merely cannot be tested.

## References

1. DeRosier DJ, Moore PB (1970) Reconstruction of three-dimensional images from electron micrographs of structures with helical symmetry. *Journal of Molecular Biology* 52:355-369. [doi:10.1016/0022-2836(70)90036-7](https://doi.org/10.1016/0022-2836(70)90036-7)
2. Desfosses A, Ciuffa R, Gutsche I, Sachse C (2014) SPRING - An image processing package for single-particle based helical reconstruction from electron cryomicrographs. *Journal of Structural Biology* 185:15-26. [doi:10.1016/j.jsb.2013.11.003](https://doi.org/10.1016/j.jsb.2013.11.003)
3. Klug A, Crick FHC, Wyckoff HW (1958) Diffraction by helical structures. *Acta Crystallographica* 11:199-213. [doi:10.1107/S0365110X58000517](https://doi.org/10.1107/S0365110X58000517)
4. Egelman EH (2000) A robust algorithm for the reconstruction of helical filaments using single-particle methods. *Ultramicroscopy* 85:225-234. [doi:10.1016/S0304-3991(00)00062-0](https://doi.org/10.1016/S0304-3991(00)00062-0)
