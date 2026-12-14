# Suggest symmetry: which point group a map supports

## In plain words

Many proteins are built from several identical parts, for example in a ring of seven. If the program knows this, it
can average the parts and the map becomes clearer. If it is told something wrong, the map gets blurred.

This step helps you find out. It turns your map and checks whether it looks the same afterwards. A round blob looks
the same after any turn, so the match is also compared with turns that should not fit. You get a ranked list with the
evidence. It gives a suggestion the user may confirm; symmetry is never applied unless the user states it, and no other step uses the
suggestion by itself.

## The problem

*Suggest symmetry* ranks the point groups a map may have (Cn for n up to 20, Dn for the most likely n, the tetrahedral group T, the
octahedral group O and the icosahedral group I) by how well the map matches its own copy turned by each rotation of
the group, and shows that evidence. It only suggests: the symmetry used in a refinement is the user's statement
([[Symmetry and the asymmetric unit|symmetry]]), and no job takes a group from this one.

Imposing a point group in a refinement averages the copies of the asymmetric unit, which raises the resolution when
the particle has that symmetry and blurs the map when it does not. The group is usually known from the biochemistry,
but not always: a new complex can be a dimer or a tetramer, a ring can hold seven or eight subunits, and a map
refined without symmetry shows the answer only to an eye that looks along the right axis. The question is which
groups the density of a C1 map supports, and how strongly.

## The idea in simple terms

Turn the map about an axis and lay the turned copy over the original. If the map has an n-fold axis there, the copy
matches the original after a turn by 360°/n, and after every multiple of it. A blob that is nearly round about the
axis matches itself after any turn, so a high match alone proves little. The comparison is therefore made twice: at
the group's angles, and at a control angle that belongs to no group. A symmetric map matches much better at the
group's angles than at the control; a map without the symmetry matches about equally at both.

This picture leaves out the search: the axes are not known, so all directions are tried first, and the groups with
several axes (Dn, T, O, I) are built from the best axes found.

## The model

For a map $V$ (low-passed and centred on its density) inside a soft sphere, the correlation with its copy under a
rotation $R$ is

$$c(R) = \frac{\sum_{\mathbf{r}} \tilde V(\mathbf{r})\, \tilde V(R\, \mathbf{r})}{\sqrt{\sum \tilde V^2} \sqrt{\sum \tilde V_R^2}}$$

with $\tilde V$ the map minus its mean inside the sphere. About an axis $\mathbf{a}$, write $V$ in cylinder coordinates
$(\rho, \phi, z)$ and expand it in azimuthal orders $m$; with $w_m$ the power of order $m$ (summed over $\rho$ and $z$,
weighted by $\rho$), the correlation after a turn by $t$ is

$$C_{\mathbf{a}}(t) = \frac{\sum_m w_m \cos(m t)}{\sum_m w_m}$$

so one Fourier transform per axis gives every angle at once. An n-fold axis has power only at multiples of $n$, and
$C(2 \pi k / n) = 1$ for every $k$. The control of an axis of order $n$ is the turn by $\frac{5}{12} \cdot 2\pi / n$,
which is not a multiple of $2\pi / n$ nor of $2\pi / 2n$, $2\pi / 3n$, $2\pi / 4n$ or $2\pi / 6n$, so a true higher
symmetry about the same axis does not lift it. For each axis of a group, with $\bar c$ the mean correlation of its
rotations and $c_0$ its control,

$$\mathrm{margin} = \frac{\bar c - c_0}{1 - c_0}$$

is 1 for an exact symmetry and 0 when the rotations match no better than the control. The margin of a group is the
smallest over its axes, so a Cn map with a nearly symmetric perpendicular axis is not taken for Dn on the strength of
its n-fold. A group holds when its margin is at least 0.5 and the margin of each single rotation is at least 0.25.
A group that holds implies its subgroups, which are then listed as holding (*implied*) even when their own test
fails: a subgroup's control angle can be a rotation of the larger group (the 2-fold's control, 75°, is one of C24's).

A helix matches itself after a turn by $t$ combined with a shift $\Delta z$ along its axis, for any $t$. The helical
check compares, about the long axis of the density and the most cylindrical axes, the best correlation over shifts
with the unshifted one: when the median over $t$ of the former is at least 0.5 and above the latter by 0.2 or more,
the map is reported as helical and no point group is suggested. At low resolution a helix looks like a continuous
helical ribbon, which has 2-fold axes perpendicular to the helix axis; those may hold and are listed, but a helical
map gets no suggestion.

## A worked example

Sixteen EMDB maps at the default 8 Å, each as deposited and after three random turns with shifts of up to 4 voxels
(64 trials, all right). Every map with a point group had it ranked first and suggested in all four trials, with
margins of 0.89 to 1.00: β-galactosidase EMD-2984 (D2), the T20S proteasome EMD-5623 (D7), HCN1 EMD-8511 and TRPV1
EMD-5778 (C4), the glycine receptor EMD-6344 (C5), the INX-6 hemichannel EMD-9570 (C8), the INX-6 channel EMD-9571
(D8) and the adeno-associated virus 2 capsid EMD-8099 (I); their subgroups held too. Apoferritin refined without
symmetry from tomograms (EMD-43286, a C1 reconstruction of an O particle) was suggested O at margins 0.78 to 0.80.
Maps without symmetry got no suggestion: the *Plasmodium falciparum* 80S ribosome EMD-2660 (largest margin 0.17),
PRC2 EMD-7335 (0.39), a DNA polymerase complex EMD-4141 (0.24), and three pseudo-symmetric heteropentameric
receptors refined without symmetry, the α4β2 nicotinic receptor EMD-7535 (0.33, C2), the α1β3γ2 GABA-A receptor
EMD-4411 (0.18, C5) and the α1β1γ2 GABA-A receptor EMD-8922 (0.11). The tobacco mosaic virus helix EMD-2842 was
reported helical in all four trials (median screw correlation 0.57 to 0.71 against 0.16 to 0.18 without the shift;
the other maps differ by 0.04 at most), with no point group held (largest margin 0.28).

## The algorithm

1. Read the map (a box larger than 128 voxels is first averaged in blocks on the CPU), bin it to 64³ voxels,
   low-pass it with a Gaussian at `res_a`, and centre it on the centroid of its positive density.
2. Scan 2,000 axis directions over a hemisphere: sample the map on a cylinder grid about each, transform along the
   azimuth, and compute $S_n$, the mean of $C(2\pi k/n)$ over $k = 1 \dots n-1$, for $n = 2 \dots$ `n_max`.
3. For each n, refine the best axes in real space. Dn is built only for the n whose Cn holds and for the two Cn
   with the largest margins, held or not; for these, find the best 2-fold perpendicular to the n-fold. For T,
   O and I, find a second 3-, 4- or 5-fold axis at the group's angle to the best one and place the group's rotations
   on the two axes.
4. For every candidate group, correlate the map with its copy under each rotation and each axis's control, and
   compute the margins.
5. Rank: the groups that hold, the largest order first, then the rest by margin. The suggestion is the first.
6. Run the helical check and write the table, the figure and the summary.

## In the code

The correlation after a turn about each axis, from the azimuthal power:

<details><summary><code>celeris.symhint.rotation_curve</code> · celeris/symhint.py:108 · 9 lines</summary>

```python
def rotation_curve(w: torch.Tensor, t: torch.Tensor) -> torch.Tensor:
    """C(t) (k, len(t)) from the azimuthal power w (k, M): the correlation with the copy turned by t (rad)."""
    M = w.shape[1]
    m = torch.arange(M, device=w.device, dtype=torch.float32)
    mult = torch.full((M,), 2.0, device=w.device)
    mult[0] = 1.0
    mult[-1] = 1.0                                    # (the Nyquist order counted once)
    ww = w * mult
    return (ww[:, :, None] * torch.cos(m[None, :, None] * t[None, None, :])).sum(1) / ww.sum(1, keepdim=True)
```

</details>

[celeris/symhint.py lines 108-116 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/symhint.py#L108-L116)

The evidence for one group: each rotation's correlation, each axis's control, the margins.

<details><summary><code>celeris.symhint.group_evidence</code> · celeris/symhint.py:212 · 35 lines</summary>

```python
def group_evidence(v: torch.Tensor, mask: torch.Tensor, ops: np.ndarray) -> dict:
    """The correlation of the map with its copy under each non-identity operator, the control per axis (the axis
    turned by CONTROL_FRAC of 360 / n), the margin and the per-operator margins."""
    from .symalign import CONTROL_FRAC, _rotmat as rm, _scores
    dev = v.device
    Rs = torch.as_tensor(ops, dtype=torch.float32, device=dev)
    classes = _axis_classes(ops)
    cc = _scores(v, mask, Rs).cpu().numpy()
    axes = torch.as_tensor(np.array([a for a, _, _ in classes]), dtype=torch.float32, device=dev)
    ctrl_rot = torch.stack([rm(axes[i:i + 1], CONTROL_FRAC * 2 * math.pi / n)[0] for i, (_, n, _) in enumerate(classes)])
    ctrl = _scores(v, mask, ctrl_rot).cpu().numpy()
    ctrl_of = np.full(len(ops), np.nan)
    order_of = np.zeros(len(ops), int)
    for k, (_, n, idx) in enumerate(classes):
        ctrl_of[idx] = ctrl[k]
        order_of[idx] = n
    keep = ~np.isnan(ctrl_of)
    c_mean = float(np.mean(ctrl_of[keep]))
    s_mean = float(np.mean(cc[keep]))
    # the group's margin: that of its weakest axis (a Cn map with a perpendicular pseudo 2-fold must not pass as Dn on
    # the strength of its n-fold's operators)
    ax_margin = [float((np.mean(cc[idx]) - ctrl[k]) / max(1e-6, 1 - ctrl[k])) for k, (_, n, idx) in enumerate(classes)]
    margin = min(ax_margin)
    op_margin = (cc[keep] - ctrl_of[keep]) / np.maximum(1e-6, 1 - ctrl_of[keep])
    rows = []
    for i in np.flatnonzero(keep):
        ax, ang = _axis_angle(ops[i])
        rows.append(dict(axis=[round(float(a), 4) for a in ax], angle_deg=round(ang, 2), order=int(order_of[i]),
                         cc=round(float(cc[i]), 4), control=round(float(ctrl_of[i]), 4)))
    return dict(cc_mean=s_mean, control_mean=c_mean, margin=float(margin), min_op_margin=float(op_margin.min()),

                min_cc=float(cc[keep].min()), operators=rows,
                axes=[dict(axis=[round(float(a), 4) for a in ax], order=int(n), control=round(float(ctrl[k]), 4),
                           cc=round(float(np.mean(cc[idx])), 4), margin=round(ax_margin[k], 4))
                      for k, (ax, n, idx) in enumerate(classes)])
```

</details>

[celeris/symhint.py lines 212-246 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/symhint.py#L212-L246)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `res_a` | 8 | The resolution (Å) the map is compared at. Finer values separate subunits of small particles; coarser values ignore noise and anisotropy. The binned map (64³) limits it to 2 × box / 64 Å (its Nyquist resolution). |
| `n_max` | 20 | Cn is tried for n = 2 up to this value, Dn only for the n named in step 3; T, O and I are always tried, whatever its value. |
| `cls` | 0 | For a map input with classes: the class (1-based); 0 takes the class with most particles. |

## Reading the results

- **symmetry.png**: left, the margin of the best-ranked groups (filled bars hold; the dashed line is 0.5); right, the
  correlation of the map with its copy turned about the main axis of the suggested group, the group's angles dotted.
  A true n-fold gives peaks of nearly 1 at every multiple of 360°/n.
- **symmetry_candidates.csv**: every group tried, with its rank, margin, smallest rotation margin, mean correlation,
  mean control and the axes found (direction, correlation, control).
- The summary names the suggestion, the groups that hold, and whether the map was found helical.

## Pitfalls

- **A map made with symmetry.** A map refined or reconstructed with a group imposed has that group exactly; the
  suggestion then only repeats it. Judge a C1 map.
- **Pseudo-symmetry.** A complex of similar but different subunits can hold a group at a margin between 0.5 and 0.8
  ("moderate"); refining with it averages the differences away. Compare a refinement with and without it.
- **Low resolution.** At 20 Å or coarser, a ring of subunits looks round and every n about its axis scores alike; the
  margins of the wrong n and the right one come close. Use the finest `res_a` the map supports.
- **Off-centre maps.** The map is centred on its density before the comparison; a map whose density holds strong
  detergent or a membrane belt can be centred off the protein's axes. Mask such a map first.
