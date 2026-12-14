# Symmetry and the asymmetric unit

## In plain words

Many proteins are assembled from identical copies arranged in a regular way, like the petals of a flower. If the
arrangement is known, one picture of the whole shows the same building block several times, and all the copies can be
averaged. A protein with four identical parts gives four times as much information from the same number of pictures.

The arrangement, called the **symmetry**, is something you tell the program, and it has to be right. If it is wrong,
the program averages parts that are different, and the map can still look convincing. When in doubt, process without
symmetry first and look whether the copies appear by themselves.

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/symmetry.html#demo-symmetry) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). What a symmetry changes inside a refinement. Beta-galactosidase (PDB 5A1A) has four identical chains, arranged with the symmetry called D2. Computed in your browser from simulated pictures. The globe holds all directions; the hatched part is not searched. The yellow ring marks the direction found, the orange rings its copies, and the picture is inserted as a slice for each of them. The grey views show the real protein from every marked direction, which only a simulation can do. Drag the globe to see its other side.


Five things to try:

1. **Go from "No symmetry" to "C2" and "D2".** Without symmetry the whole globe is searched, 4,392 orientations for
   each picture. With C2 it is half, and with D2 about a quarter. The other directions would show the same views
   again.
2. **Look at the ball and the grey views with D2.** The protein looks the same from all four marked directions, so the
   picture is valid for each of them. One picture becomes four slices, and 200 pictures become 800. The halves agree
   to about 17 Å instead of 23 Å.
3. **Choose "C4 (wrong)".** The program again searches a quarter of the globe and inserts four slices. But the grey
   views differ: the picture was put in places where the protein looks different. The map is wrong, although its
   halves still agree to about 23 Å, as well as without symmetry.
4. **Choose 20 pictures, and compare "No symmetry" with "D2".** With few pictures, the additional slices help most:
   the halves agree to 26 Å instead of 32 Å.
5. **Let one copy have a gap, and choose D2.** The grey views are now almost alike, but not quite. The gap is spread
   over all four copies and cannot be seen any more. This is why a first map without symmetry is worth the time
   ([[Breaking symmetry: relaxation, expansion and localized reconstruction|symmetry-relaxation]]).

## The problem

Many complexes are built from identical subunits arranged by a rotation group: a ring of eight, a tetramer with
two-fold axes, a 60-subunit icosahedral shell. If the map is known to have such a symmetry, every particle image is
worth as many images as the group has rotations, and orientations need only be searched over a fraction of all
rotations. Imposed wrongly, the same symmetry averages different things into a map that looks convincing. This page
explains the point groups Celeris knows and their axis conventions, the asymmetric unit, how symmetry enters
reconstruction, how to treat parts that break the symmetry, and the hand of a map, which no projection can tell.

## The idea in simple terms

Photograph a four-bladed propeller from above and turn the camera by 90°: the picture is the same. Every photograph
of the propeller therefore stands for four camera positions at once, and when the camera position of a new
photograph is to be found, only a quarter of all positions has to be tried. Averaging all four readings of each
photograph also makes the blades four times less noisy. Both gains rest on the propeller really being symmetric: if
one blade carries a sticker, four-fold averaging smears the sticker over all four blades at a quarter of its strength.

The picture leaves out the mirror: the photograph of a propeller and that of its mirror image, taken from mirrored
positions, are identical too, so a reconstruction from projections can come out with either hand.

## Point groups

A point group $G$ is a finite set of rotations $S$ about the map's centre with $V(S r) = V(r)$ for every $S$ in $G$,
where $V$ is the map and $r$ a position in it. For a biological complex the group holds rotations only (no mirrors:
molecules are chiral), and the possibilities are:

| Group | Order $\vert G \vert$ | Rotations | Frame (as RELION's) |
|---|---|---|---|
| $C_n$ | $n$ | one $n$-fold axis | the axis on $z$ |
| $D_n$ | $2n$ | an $n$-fold axis and $n$ two-folds perpendicular to it | $n$-fold on $z$, a two-fold on $x$ |
| T | 12 | tetrahedral: four 3-folds, three 2-folds | a 3-fold on $z$, a 2-fold in the $y$-$z$ plane |
| O | 24 | octahedral: three 4-folds, four 3-folds, six 2-folds | a 4-fold on $z$, a 3-fold on $(1, 1, 1)$ |
| I (= I2) | 60 | icosahedral: six 5-folds, ten 3-folds, fifteen 2-folds | 2-folds on $x$, $y$ and $z$; a 5-fold in the $x$-$z$ plane, 31.7° from $z$ |
| I1 | 60 | icosahedral | 2-folds on $x$, $y$ and $z$; the 5-folds nearest $z$ in the $y$-$z$ plane, 31.7° from $z$ (cryoSPARC's I) |
| I3 | 60 | icosahedral | a 5-fold on $z$; a 2-fold in the $x$-$z$ plane, 31.7° from $z$ towards $-x$ |
| I4 | 60 | icosahedral | a 5-fold on $z$; a 2-fold in the $x$-$z$ plane, 31.7° from $z$ towards $+x$ |

$C_n$ is built as rotations by $360° \cdot i/n$ about $z$; $D_n$ adds those times the two-fold
$\mathrm{diag}(1, -1, -1)$ about $x$. T, O and I are built from two generators each and closed into the whole group
by multiplying until nothing new appears, checked against the group's order. Every group's operators are the ones
`relion_refine --sym G --print_symmetry_ops` prints (RELION 5.0). cryoSPARC's frames differ in two places: its $D_n$
puts a two-fold on $y$ (the same group as Celeris's for even $n$, turned by 90° about $z$ for odd $n$), and its I is I1 here.

The frame matters: a map whose 8-fold axis is not on $z$ is not C8 in this sense, and imposing C8 on it averages it
with turned copies of itself into nonsense. Maps that came from a Celeris (or RELION) refinement in a group are in
its frame already. For a map from elsewhere, or a C1 map you want to symmetrise, a $C_n$ or $D_n$ frame can be found
by searching axes (Refine3D does this when `align_symmetry` is on and the group differs from the start map's); for
T, O and I the map must already be in this frame. The axes must also pass through the box centre. A class map of a
C1 classification is often a few pixels off centre, and no rotation about the centre then finds its $n$-fold: on
T20S picks, three of six such maps were framed about a wrong axis and refined in D7 to 3.9 - 4.5 Å instead of 2.7 Å.
With `symmetry_check` (on) Refine3D first moves the map's symmetry centre to the box centre (the centroid of its
low-passed density, then the shift at which the $n$-fold correlates best; for $D_n$ also the point along the axis
where a perpendicular 2-fold correlates best) and the poses with it. When the $n$-fold about the axis found still
does not beat its control (the same axis turned by 5/12 of the angle: not a turn a particle with a 2$n$-fold has, so
a correct subgroup such as C4 of a C8 map passes) by a quarter of the control's shortfall from 1, or for $D_n$ the
2-fold found does not beat the median perpendicular direction by the same rule, the job refines two iterations
without symmetry, frames that map, and refines without symmetry, with a warning, if it still finds no such axes. On
the T20S picks the three failed refinements then reached 2.69 - 2.76 Å (map-model FSC 0.5 at 2.79 - 2.85 Å, as the
good ones); on 13 maps known to be good (D2, D7, C4, C8, C3), each also turned and moved off centre three times, the
check never fired (52 trials; 44 more on 11 maps of other benchmark projects).

**The symmetry is always your choice.** No Celeris job detects a point group and imposes it: a wrong group makes a
map that looks symmetric whatever the particles say. Refine in C1 first when in doubt; compare the C1 map with its
symmetrised version; check that the symmetric map's local resolution is even around the axis. Helical symmetry, a
screw rather than a point group, is found by [[HelicalSearch: the helical symmetry of a map|helicalsearch]].

## The asymmetric unit

For a symmetric map the projections at orientations $A$ and $A S$ are identical for every $S$ in $G$. With
image = $A$ applied to the volume ([[Projections and the central slice|projection]]),

$$p_{AS}(x, y) = \int V(S^T A^T r)\, dz = \int V(A^T r)\, dz = p_A(x, y)$$

since $V(S^T u) = V(u)$. The $|G|$ orientations $\{A S\}$ are indistinguishable, and a search needs to cover only one
of them per set: a fundamental domain holding $1/|G|$ of all rotations, the **asymmetric unit** of orientation space.
The same word names the part of the map, one subunit's worth, that the symmetry copies to make the rest.

Celeris thins a near-uniform grid of rotations to one representative per set: $A$ is kept when the identity
maximises $\mathrm{tr}(A S M)$ over the group, for a fixed generic rotation $M$. Every set has exactly one such
member, so the kept points are a near-uniform grid of the asymmetric unit with $1/|G|$ of the points; a small margin
closes the seams between neighbouring domains. Figure 1 shows the same construction for view directions.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/symmetry-groups.svg"><img src="figures/symmetry-groups.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* Three point groups on the sphere of view directions, with the rotation axes of `celeris.abinitio.symmetry_ops` (ellipse: 2-fold, triangle: 3-fold, square: 4-fold). The sphere is cut into $\vert G \vert$ regions that the group's rotations map onto each other: each direction belongs to the region of the copy nearest a fixed generic direction. Any one region (blue) holds one copy of every view and is an asymmetric unit of view directions; the in-plane angle adds the third dimension of the orientation space.


A global search over the asymmetric unit buys a finer step for the same number of orientations. The step of a
global search ($\Delta\theta$, in radians) is the coarser of the resolution's step $d / D$ ($d$ the resolution, $D$ the
particle's diameter) and the step that keeps the number of orientations $8\pi^2 / \Delta\theta^3$ of the whole
rotation space, divided by $|G|$, below $2 \times 10^5$, and at least 2°:

$$\Delta\theta = \max\left(2°,\ \frac{d}{D},\ \left(\frac{8 \pi^2}{2 \times 10^5\, \vert G \vert}\right)^{1/3}\right)$$

With $|G|$ times fewer orientations per step³, the step can be $|G|^{1/3}$ times finer: 2.0 times for D4, 3.9 times
for I.

## Symmetry in reconstruction

Each image measures a central slice $A^T k$ of the map's spectrum ([[Projections and the central slice|projection]]); by symmetry it also measures the
slices $S^T A^T k$ of every copy. Inserting every image $|G|$ times would cost $|G|$ times the back-projection, which
dominates an iteration at high symmetry. Celeris inserts each image once and then resamples the finished
accumulators: the numerator and the weight at every grid point $p$ become the sum of their trilinear samples at
$S p$ over the operators (a point with negative $k_x$ is read as the complex conjugate of its Friedel mate). This
equals inserting every image at every $A S$, up to interpolation. Refine3D, Reconstruct, Class3D, Modes3D and ModeMaps
all reconstruct this way.

Two consequences for reading results: the half maps are symmetric, so the directional FSC of a symmetric refinement
describes the map after symmetry has filled in directions the raw views may have missed ([[Resolution: the Fourier shell correlation|fsc]]); and the view
statistics (the view coverage and the SCF) count every particle at all its symmetry-related directions, so a C8 data
set of top and side views covers the sphere as its symmetric map does.

## Breaking the symmetry: expansion and relaxation

A complex can be nearly symmetric: a ligand bound to one subunit, a subunit in a different state. Imposing the group
averages the odd subunit away; refining in C1 from a symmetric start leaves it where the start put it, because the
symmetric copies of each pose fit equally well. Celeris has four tools ([[Breaking symmetry: relaxation, expansion and localized reconstruction|symmetry-relaxation]] compares them and
says which to use when):

- **Symmetry expansion** ([[SymExpand: one pose per symmetry copy|symexpand]]): every particle becomes $|G|$ rows, copy $k$ at pose $A_i S_k$, each copy
  showing a different subunit in the position of the first. A focused classification or local refinement of one
  subunit (with a mask around it, often after [[Subtract: particle images of one region|subtract]]) then treats every subunit of every particle as a
  particle of its own. The copies are the same image: they are loaded once, and **all copies of a particle stay in
  that particle's half set**, or the FSC would compare a particle with itself. Symmetry expansion with focused
  classification and refinement follows Scheres (2016); localised reconstruction of sub-particles is described by
  Ilca et al. (2015).
- **Classification over the copies**: Class3D with `sym_expand` classifies every copy of every particle inside a
  mask, in C1, without a SymExpand job first. The class table has one row per copy, so a particle whose odd subunit
  sits at any copy shows it in one of its rows ([[Class3D and HeteroRefine: sorting particles into 3D classes|class3d]]). This is the tool for a pseudo-symmetric particle whose
  C1 refinement may have put the odd subunit at the wrong copy.
- **Relaxation in a refinement**: Refine3D with `sym` set to the group the particle nearly has and `sym_relax`
  on first refines with the group imposed, then runs `relax_iters` (6) more iterations that reconstruct without it
  (or with the subgroup `relax_to`, e.g. C2 of D2) while each particle's local search also covers every copy
  $A S$ of its pose, one per coset of the kept subgroup. A particle whose images show the odd subunit in another
  copy than its pose says moves to that copy; iterating, the odd feature grows in the map and the choice sharpens.
  This is RELION's `--relax_sym` and cryoSPARC's symmetry relaxation (maximization) in one job.
- **Relaxation in ab initio**: the interactive session's ab initio (the Python `Session` and its form, not the
  InitialModel job) has `relax_from`: a C1 run solves the model in the group you name, then refines it in C1, and for
  the first `relax_iters` (4) iterations searches every symmetry-related copy of each pose. The InitialModel job
  type has no such setting; for a $C_n$ run whose first, unsymmetrised stage shows no sign of the group,
  `sgd_sym_fallback` (on) repeats that stage with the group imposed.

Each half set breaks the symmetry on its own, and the copy it settles in is arbitrary: halves in different copies
would average two placements of the odd feature. After every relaxed iteration half 2 is therefore turned into half
1's frame by the copy under which the two agree best, compared only on the shells coarser than the resolution the
halves' common start was low-passed to (`res_start`), which both halves shared before they were refined apart; the
FSC at finer shells stays a comparison of independent halves. The summary's `sym_relax` record gives the halves'
agreement on what breaks the symmetry: each half minus its average over the copies, correlated between the halves
(near 0 when the asymmetry is noise, positive when both halves placed the same feature in the same copy).

On a simulated pseudo-C4 particle (four copies of a subunit and a small protein bound to one; 2,400 particles, 3 Å
per pixel, the start poses each turned by a random C4 copy as a C4 refinement leaves them), the share of poses within
10° of the truth up to one common rotation was 0.26 after the C4 refinement alone, 0.63 with 3 relaxed iterations,
0.84 - 1.00 with 6 (five runs; the GPU's order of sums decides the rest) and 1.00 with 10
(tests/test_symrelax.py).
On particles simulated from HCN1 (PDB 5U6O, C4, docked) with the C-terminal domain deleted from one subunit (16,000
particles, 2.08 Å per pixel), relaxing from C4 put 100 % of the poses in the right copy, and the density left at the
deleted domain's place fell from 1.00 (C4: the same at every copy) to 0.13 of that at the other subunits; RELION 4
(`--sym C1 --relax_sym C4`, the same particles and start) reached the same copies and 0.13, at a lower resolution, in
7.4 times the time on twice the GPUs (RTX A5000: 706 s on two against 95 s on one). Relaxing a particle that is symmetric gives its C1 map: on beta-galactosidase (EMPIAR-10204, D2, 4,452
particles) map-model FSC against PDB 6CVM 0.295 against 0.283 for a plain C1 refinement from the same poses and 0.528 in D2, and the
halves' asymmetric parts correlated 0.001 (the job then warns). The relaxed iterations cost about $|G|$ times a
symmetric iteration's search: 2.2 - 2.7 times the job's time with C4 (the HCN1 simulation; HCN1, EMPIAR-10081),
5 times with D7 (T20S, EMPIAR-10025).

<details><summary><code>celeris.symexpand.expand_poses</code> · celeris/symexpand.py:36 · 7 lines</summary>

```python
def expand_poses(A: torch.Tensor, sym: str):
    """Orientations A (n, 3, 3) expanded by the operators S_k of a point group: (n S, 3, 3) poses A_i S_k, row i S + k
    (a particle's copies next to each other, by copy number), the copy number k and the particle i of each row."""
    from .abinitio import symmetry_ops
    ops = symmetry_ops(sym).to(A.dtype)
    n, S = len(A), len(ops)
    return (A[:, None] @ ops[None]).reshape(-1, 3, 3), np.tile(np.arange(S), n), np.repeat(np.arange(n), S)
```

</details>

[celeris/symexpand.py lines 36-42 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/symexpand.py#L36-L42)

## The hand

The projections of a map and of its mirror image are the same images. Mirror the map through the $x$-$y$ plane,
$V^{\prime}(r) = V(M r)$ with $M = \mathrm{diag}(1, 1, -1)$, and take the pose $M A M$ (a proper rotation): then

$$p^{\prime}_{MAM}(x, y) = \int V(M\, M A^T M\, (x, y, z)^T)\, dz = \int V(A^T (x, y, -z)^T)\, dz = p_A(x, y)$$

Every image is explained equally well by the map at $A$ and by its mirror at $M A M$. A reconstruction from
projections therefore comes out with either hand, decided by the start: ab initio picks one arbitrarily. The FSC, the
resolution and the look of the map are the same; only a comparison with something chiral tells:

- **an atomic model**: [[FitModel: placing an atomic model in a map|fitmodel]] fits in both hands and writes `map_fitted_into.mrc`, the map the model sits in,
  mirrored when the mirrored map wins, with a warning. A model of the right hand correlates far better with the map
  of the right hand than with its mirror.
- **α-helices** at better than about 4.5 Å: they must be right-handed. At higher resolution the twist of β-sheets
  and the helices of nucleic acids also tell.
- **a deposited map** of the same complex: [[VolumeTools: operations on a map|volumetools]] operation `align` tries both hands.

[[VolumeTools: operations on a map|volumetools]]'s `flip_hand` mirrors a map along $z$ about the centre voxel $n/2$. A plain array flip would move an
even-sized map by one voxel (the centre of an even box is not the array's middle), so the flip is followed by a roll.
A flipped map needs flipped poses ($M A M$) for any further refinement against it: flip the final map, or start the
refinement again from the flipped map with a global search.

## In the code

The group's matrices, and the closure that builds T, O and I from two generators:

<details><summary><code>celeris.abinitio.symmetry_ops</code> · celeris/abinitio.py:378 · 17 lines</summary>

```python
def symmetry_ops(sym: str) -> torch.Tensor:
    """Rotation matrices (S, 3, 3) of point group Cn / Dn / T / O / I (RELION axis conventions: Cn about z, the D
    2-fold about x; T, O, I (I2), I1, I3 and I4 as in _POLY)."""
    sym = sym.upper().strip()
    if sym in _POLY:
        gens, order = _POLY[sym]
        if sym not in _OPS_CACHE:
            _OPS_CACHE[sym] = _close_group([_axis_rot(a, d) for a, d in gens], order)
        return _OPS_CACHE[sym].clone()
    kind, n = sym[0], int(sym[1:] or 1) if sym[1:].isdigit() or not sym[1:] else -1
    if kind not in "CD" or n < 1:
        raise ValueError(f"symmetry {sym!r} not supported (Cn, Dn, T, O, I, I1 - I4)")
    ops = [rotz(torch.tensor([360.0 * i / n]))[0] for i in range(n)]
    if kind == "D":
        flip = torch.diag(torch.tensor([1.0, -1.0, -1.0]))  # 2-fold about x
        ops += [o @ flip for o in ops]
    return torch.stack(ops)
```

</details>

[celeris/abinitio.py lines 378-394 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L378-L394)

<details><summary><code>celeris.abinitio._close_group</code> · celeris/abinitio.py:347 · 15 lines</summary>

```python
def _close_group(gens: list, order: int) -> torch.Tensor:
    """Every product of the generators (the group they generate), identity first; checked against its order."""
    ops = [torch.eye(3, dtype=torch.float64)]
    i = 0
    while i < len(ops):
        for g in gens:
            m = g @ ops[i]
            if not any(torch.allclose(m, o, atol=1e-6) for o in ops):
                ops.append(m)
        i += 1
        if len(ops) > order:
            break
    if len(ops) != order:
        raise RuntimeError(f"point group closure gave {len(ops)} operators, expected {order}")
    return torch.stack(ops).float()
```

</details>

[celeris/abinitio.py lines 347-361 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L347-L361)

The asymmetric unit of a rotation grid, by the trace rule above:

<details><summary><code>celeris.abinitio.asymmetric_unit</code> · celeris/abinitio.py:3816 · 19 lines</summary>

```python
def asymmetric_unit(Ah: torch.Tensor, ops: torch.Tensor | None, margin_deg: float = 0.0) -> torch.Tensor:
    """The orientations of a grid Ah (H, 3, 3) inside one fundamental domain of the point group (A ~ A g for g in
    ops: the same projection of a symmetric map): A is kept when g = 1 maximises trace(A g M) over the group for a
    fixed generic rotation M (every orbit {A g} has exactly one such member), so a near-uniform grid of SO(3) becomes
    a near-uniform grid of SO(3) / G with 1 / |G| of its points. margin_deg: also the points within about this angle
    outside the domain (a seam between the domain and a mate's leaves no hole wider than the grid's own; T at 9 deg:
    largest gap 8.6 deg without, 6.8 with a quarter step - the full grid 7.0 - for 6-20 % more points). ops None or
    C1: Ah unchanged."""
    if ops is None or len(ops) < 2:
        return Ah
    M = euler_to_matrix(torch.tensor([17.3]), torch.tensor([41.9]), torch.tensor([73.1]))[0].to(Ah)
    gM = ops.to(Ah) @ M                                                           # (S, 3, 3)
    # trace(A g M) = 1 + 2 cos(angle(A g M)): a turn of A by a moves it by at most 2 sin(angle) a <= 2 a
    eps = 2 * math.radians(margin_deg)
    keep = torch.zeros(len(Ah), dtype=torch.bool, device=Ah.device)
    for c in range(0, len(Ah), 200000):
        tr = torch.einsum("hij,gji->hg", Ah[c:c + 200000], gM)
        keep[c:c + 200000] = tr[:, 0] >= tr.amax(1) - eps                          # ops[0] is the identity
    return Ah[keep]
```

</details>

[celeris/abinitio.py lines 3816-3834 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L3816-L3834)

The symmetrisation of the accumulated sums, once per reconstruction:

<details><summary><code>celeris.abinitio.Volume.symmetrize</code> · celeris/abinitio.py:938 · 91 lines</summary>

```python
    def symmetrize(self, ops: torch.Tensor):
        """Symmetrise the accumulators by the point-group operators ops (|S|, 3, 3), in place: each grid point p of
        the half spectrum gets the sum over the operators S (identity included) of the accumulators (numerator and
        weight) at S p - what inserting every image once per operator would give, to interpolation accuracy.

        The x = 0 plane is completed first (_finish). A rotated point with kx < 0 is read at its Friedel mate -S p with
        the numerator conjugated (weight as is); off-grid points are read by trilinear interpolation of the 8 grid
        neighbours, and a neighbour outside the grid (or past the half spectrum's last column) adds nothing. The group
        is closed, so S p and S^T p run over the same points.

        Cost: only grid points within the radius of the accumulators' non-zero entries (+ 2, the reach of a trilinear
        read) are computed - |S p| = |p|, so a point further out reads zeros only; the identity is added as it is. The
        results are kept compactly (the values of the points computed; each slab's indices are found again at
        write-back) and written back at the end, in slabs of z: at most one more copy of the accumulator's values, when
        the data fill the grid."""
        if self.acc is None:
            return
        self._finish()
        ops = ops.to(self.dev, torch.float32).reshape(-1, 3, 3)
        if len(ops) == 0:
            return
        G, H, dev = self.G, self.G // 2, self.dev
        src = self.acc                                    # read only until every slab is done
        eye = torch.eye(3, device=dev)
        rot = [S for S in ops if not bool((S == eye).all())]
        n_id = len(ops) - len(rot)
        cy = torch.arange(G, device=dev, dtype=torch.float32) - G // 2            # z, y: index i -> frequency i - G/2
        cx = torch.arange(H, device=dev, dtype=torch.float32)                      # x: index j -> kx = j
        half = torch.tensor([0.0, G // 2, G // 2], device=dev)
        nz = max(1, int(4_000_000 // (G * H)))
        a4 = src.view(G, G, H, 3)
        r2y = cy[None, :, None] ** 2 + cx[None, None, :] ** 2                    # (1, G, H)
        r2max = -1.0
        for z0 in range(0, G, nz):                                                  # radius of the non-zero entries
            nzr = (a4[z0:z0 + nz] != 0).any(-1)
            if bool(nzr.any()):
                r2max = max(r2max, float((cy[z0:z0 + nz, None, None] ** 2 + r2y)[nzr].max()))
        if r2max < 0:
            return                                                                  # all zero: nothing to do
        reach2 = (math.sqrt(r2max) + 2.0) ** 2

        def slab(z0):                                                               # the slab's points within reach
            inside = (cy[z0:min(G, z0 + nz), None, None] ** 2 + r2y) <= reach2     # (nz, G, H)
            return torch.nonzero(inside.reshape(-1)).reshape(-1)                    # flat, from the slab's start

        done = []                                                                   # values per slab (None: no point)
        for z0 in range(0, G, nz):
            flat = slab(z0)
            if len(flat) == 0:
                done.append(None)
                continue
            iz, rem = flat // (G * H), flat % (G * H)
            pts = torch.stack([cx[rem % H], cy[rem // H], cy[z0 + iz]], 1)          # (m, 3) as (x, y, z)
            flat = flat + z0 * G * H
            tot = src[flat] * float(n_id)
            for S in rot:
                # S p, row-wise, in float32 as given: no snapping to grid lines (a point a rounding error past the
                # grid's low edge, z or y index -1e-7, keeps only the in-grid neighbour's share - the behaviour
                # record tests/data/cleanroom/volume_symmetrize.npz holds)
                q = pts @ S.T
                neg = q[:, 0] < 0
                q = torch.where(neg[:, None], -q, q) + half
                i0 = torch.floor(q)
                f = q - i0
                i0 = i0.long()
                part = torch.zeros_like(tot)
                for dz in (0, 1):
                    jz = i0[:, 2] + dz
                    wz = f[:, 2] if dz else 1 - f[:, 2]
                    okz = (jz >= 0) & (jz < G)
                    for dy in (0, 1):
                        jy = i0[:, 1] + dy
                        wzy = wz * (f[:, 1] if dy else 1 - f[:, 1])
                        okzy = okz & (jy >= 0) & (jy < G)
                        for dx in (0, 1):
                            jx = i0[:, 0] + dx
                            ok = okzy & (jx >= 0) & (jx < H)
                            w = wzy * (f[:, 0] if dx else 1 - f[:, 0])
                            v = src[torch.where(ok, (jz * G + jy) * H + jx, 0)]
                            # (a masked read: an out-of-grid neighbour adds exactly 0, also when entry 0 is not finite)
                            part += torch.where(ok[:, None], v * w[:, None], 0.0)
                part[:, 1] = torch.where(neg, -part[:, 1], part[:, 1])             # read at -S p: conjugate
                tot += part
                del q, neg, i0, f, part
            done.append(tot)
            del pts, flat
        self.acc.zero_()
        for z0, tot in zip(range(0, G, nz), done):
            if tot is not None:
                self.acc[slab(z0) + z0 * G * H] = tot
        del done
```

</details>

[celeris/abinitio.py lines 938-1028 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/abinitio.py#L938-L1028)

The hand flip about the centre voxel:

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

## Settings

Symmetry has no job of its own; these settings of other job types use it:

| Setting | Default | What it changes |
|---|---|---|
| `sym` (Refine3D, Reconstruct, Class3D, HeteroRefine, InitialModel, ...) | C1 | The point group imposed on the maps and used to restrict searches. |
| `align_symmetry` (Refine3D) | on | When `sym` differs from the start map's group, first rotate the map and the poses so the group's axes ($n$-fold on $z$, 2-fold on $x$) lie on the map's. |
| `symmetry_check` (Refine3D) | on | With `align_symmetry`: move the start map's symmetry centre to the box centre first, and when no $n$-fold is found, refine two iterations without symmetry and frame that map (still none: refined without symmetry, with a warning). |
| `sym_relax`, `relax_iters`, `relax_to` (Refine3D) | off, 6, C1 | Relax `sym` after the symmetric refinement in the same job: copies of every pose searched, maps with `relax_to` only. |
| `sym` (SymExpand) | (none) | The group the poses are expanded by; required. |
| `sym_expand` (Class3D) | (none) | Classify every symmetry copy of every particle in C1, one table row per copy. |
| `sgd_sym_fallback` (InitialModel) | on | A $C_n$ run whose unsymmetrised first stage gives a map without the group repeats that stage with the group imposed. |

## Pitfalls

- **$D_n$ in the wrong frame**: the D two-fold must lie on $x$. A $D_n$ map refined elsewhere with its two-fold on $y$
  is a $D_n$ map in another frame; align it first.
- **Pseudo-symmetry**: a hetero-oligomer of similar subunits refined in the higher symmetry averages different
  subunits. Check in C1 that the subunits really are the same at your resolution.
- **Symmetry and resolution**: imposing $|G|$-fold symmetry multiplies the data by $|G|$ only for the symmetric part;
  flexible or asymmetric parts are averaged out, not resolved.
- **The hand**: a correct map can be mirrored. Check it against a model or the handedness of α-helices before
  building or depositing.

## References

1. Scheres SHW (2016) Processing of Structurally Heterogeneous Cryo-EM Data in RELION. *Methods in Enzymology* 579:125-157. [doi:10.1016/bs.mie.2016.04.012](https://doi.org/10.1016/bs.mie.2016.04.012)
2. Ilca SL, Kotecha A, Sun X, Poranen MM, Stuart DI, Huiskonen JT (2015) Localized reconstruction of subunits from electron cryomicroscopy images of macromolecular complexes. *Nature Communications* 6:8843. [doi:10.1038/ncomms9843](https://doi.org/10.1038/ncomms9843)
