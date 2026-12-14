# Pick by hand in tomograms: particles on geometric models

## In plain words

Many proteins in cells sit on something with a simple shape, such as a round compartment, a membrane or a thread.
Clicking on every single protein would take days.

Here you mark only the shape. Click a few points on the edge of a round compartment, and the program finds the sphere
and spreads particles evenly over it, all pointing outwards. Along a thread you draw a line. Not every particle placed
this way is a real protein, and the empty ones are sorted out later. You can also go through what an automatic search
found, and accept or reject it piece by piece.

## The problem

*Pick by hand in tomograms* (TomoHandPick) turns clicks on the slices of a tomogram into particles with orientations.
The user describes where particles sit by a geometric model, in the manner of Dynamo's model catalogue (Castaño-Díez et
al. 2017): a point (with an optional second click for a direction), a sphere or an ellipsoid from points on its rim, a
filament from a path, or a surface from contours drawn in several slices. Each model is fitted when it is saved and
sampled into particles when the job is confirmed. The job can also go through the candidates of an automatic pick
([[Pick in tomograms: template matching, spheres, filaments and a learned picker|tomopick]]) and accept or reject them. Its output is a picks table of the same form as TomoPick's, so every job that
reads 3D picks takes it. The job is marked experimental in the dashboard.

Many particles in tomograms sit on structures whose shape is easy to see and tedious to click particle by particle:
proteins on the membrane of a vesicle, on a flattened membrane sheet, or along a filament. Clicking only the structure
gives the positions, and the structure also gives each particle's direction (the membrane normal, the filament axis),
which a subtomogram refinement uses as a prior on its orientation search ([[Subtomogram reconstruction and refinement on tilt stacks|tomorefine]]). Two errors must be avoided:
particles sampled from one structure must not be split between the two half sets (they share background and, on a
membrane, density), and the particles of a sphere clicked by hand should be those an automatic sphere pick would give
for the same sphere, so that the two routes can be compared.

## The idea in simple terms

Instead of marking every protein on a vesicle, the user marks five points on its rim; the program fits the sphere
through them and spreads particles evenly over its surface, each pointing outwards. A filament is drawn as a path and cut
into segments that point along it. Because a whole vesicle or filament is one object, all its particles go into the same
half set. The fit, not the clicks, sets the geometry, so a few imprecise clicks still give a good sphere.

## The model

**Positions** are in Å in the tilt series' alignment frame, as in [[Pick in tomograms: template matching, spheres, filaments and a learned picker|tomopick]]: a voxel $(i_z, i_y, i_x)$ of size $a$
lies at $((i_x - \lfloor n_x/2 \rfloor)a,\ (i_y - \lfloor n_y/2 \rfloor)a,\ (i_z - \lfloor n_z/2 \rfloor)a + z_0)$,
with $z_0$ the reconstruction's $z$ offset.

**Sphere.** From rim points $p_i$, the algebraic fit solves the linear least-squares problem

$$2\,c \cdot p_i + d = |p_i|^2 \qquad r^2 = d + |c|^2$$

for the centre $c$ and the radius $r$, then refines both by Gauss-Newton steps on the geometric residuals
$|p_i - c| - r$. When every point lies in one plane, a circle is fitted in that plane and defines the sphere.

**Ellipsoid.** The quadric $x^T M x + 2 g \cdot x = 1$ is fitted by least squares to the rim points (six parameters for
an ellipsoid aligned with the tomogram's axes, nine for a turned one). The centre is $-M^{-1} g$, the axes are the
eigenvectors of $M$, and the radii $\sqrt{s / w_k}$, with $s = 1 + g^T M^{-1} g$ and $w_k$ the eigenvalues of $M$, all of
which must be positive. Points closer than 1 Å count as one, and the fit is refused with fewer than six distinct points
or when the design matrix is nearly singular: points in only two parallel slices lie on a whole family of quadrics.

**Sampling.** A sphere of radius $r$ at spacing $s$ gets the number of particles of RELION 5's sphere sampler (Burt et
al. 2024), $n = 1 / (A u^2) - B / A$ with $u = s / r$, $A$ = 0.0773 and $B$ = 0.0266, on a Fibonacci lattice: the
particles of [[Pick in tomograms: template matching, spheres, filaments and a learned picker|tomopick]]'s spheres mode. An ellipsoid or a surface is a triangle mesh; points are drawn on it in
proportion to the triangles' areas and thinned in random order so that no two are closer than $0.84\,s$, about one point
per $s^2$. A filament is a centripetal Catmull-Rom spline through the clicks, with a segment every $s$ of arc length.

**Poses.** Each particle has a unit direction $z$: the outward normal of a sphere or ellipsoid, the normal of a surface
turned towards the side clicked, the tangent of a filament, or a point's direction click. Its subtomogram frame is
$O\,R_z(\alpha)\,R_y(90°)$, with $O$ having $z$ as its third column, and its angles are (0, 90, 0), so that the priors are
tilt 90° and psi 0° about that direction. The in-plane angle $\alpha$ is random, fixed, or for filaments
$\alpha_k = \alpha_0 + k\,\tau$ in a rotation-minimising frame along the curve (double reflection, Wang et al. 2008),
so that the frame does not twist with the curve. A point without a direction has no pose.

**Half sets.** Every model is one object, except that each point of a point model and each reviewed candidate is an
object of its own. Objects whose picks lie within the particle diameter of each other are joined into a group, and each
group goes into one half set, the larger groups first, each into the half with fewer particles so far.

## A worked example

A vesicle of radius 300 Å, sampled at the default spacing of 60 Å: $u$ = 0.2, $n = 1/(0.0773 \cdot 0.04) - 0.0266/0.0773$
= 323 - 0.34, so 323 particles, about one per $(4 \pi \cdot 300^2) / 323$ = 3,500 Å², that is one per (59 Å)².

On the RELION 5 tutorial data (EMPIAR-10164, five tomograms at 10 Å, 47 annotated virus-like particles), spheres fitted
from five rim clicks in two slices at ±0.3 $r$ from the centre, each click moved by 10 Å at random, lay 15.2 Å from the
annotated centres (median; 90th percentile 26 Å), with radii within 0.5 % (90th percentile 1.4 %). Sampled at the
tutorial's spacing, they gave the same number of particles as [[Pick in tomograms: template matching, spheres, filaments and a learned picker|tomopick]]'s annotations mode on every one of the 47
spheres (36,048 in all, 1,759 of them outside the tomograms).

## The algorithm

1. When a model is saved, check its kind, series and points, fit it, and keep it in the job's state with its fitted
   parameters. A model that cannot be fitted leaves the state unchanged.
2. On confirm (which needs a particle diameter), read the candidates, if any, with the review's decisions: a candidate
   accepted by hand is kept, one rejected by hand is written with keep false and `review` -1, the others follow the
   score threshold of their tomogram (or of all tomograms, or the candidates job's own picks).
3. Sample every model in the order of its id. Samples outside the tomogram are counted but kept, as in [[Pick in tomograms: template matching, spheres, filaments and a learned picker|tomopick]]'s
   spheres mode ([[Extract tilt stacks: particles as stacks of 2D images|tomoextract]] decides which it can cut); with `min_distance_a`, samples closer than that to an
   earlier model's in the same tomogram are left out.
4. Assign the half sets per tomogram over the kept rows, and write the picks table, the tilt series and a RELION 5
   particles.star of the kept picks.

Rejected candidates can be used as `negatives` of a learned [[Pick in tomograms: template matching, spheres, filaments and a learned picker|tomopick]] job (certain background in training), and the
job's surface, sphere and ellipsoid models as the `surfaces` of TomoPick's membrane mode, which samples them with the
surface normal as direction.

## In the code

The sphere fit:

<details><summary><code>celeris.tomogeom.fit_sphere</code> · celeris/tomogeom.py:45 · 41 lines</summary>

```python
def fit_sphere(P) -> dict:
    P = _points(P)
    few = "a sphere needs at least 4 rim points in different places"
    if len(P) < 4:
        raise GeometryError(few)
    Q = _merge(P)
    mean0 = Q.mean(axis=0)
    s = np.linalg.svd(Q - mean0, compute_uv=False)
    if s[0] < MIN_SEP_A:
        raise GeometryError("the rim points are all in the same place")
    if len(Q) < 4:
        raise GeometryError(few)
    if s[1] < PLANAR_FRAC * s[0]:
        raise GeometryError("the rim points lie on a line: add points around the rim")
    Q = Q - mean0
    if s[2] < PLANAR_FRAC * s[0]:
        _, _, vt = np.linalg.svd(Q)
        xy = Q @ vt[:2].T
        A = np.c_[2 * xy, np.ones(len(xy))]
        sol = np.linalg.lstsq(A, (xy ** 2).sum(1), rcond=None)[0]
        a, b, c = sol
        r = float(np.sqrt(max(c + a * a + b * b, 0.0)))
        centre = mean0 + a * vt[0] + b * vt[1]
        d = np.linalg.norm(xy - [a, b], axis=1) - r
        return {"centre": centre, "radius": r,
                "rms_a": float(np.sqrt(np.mean(d ** 2))), "planar": True}
    A = np.c_[2 * Q, np.ones(len(Q))]
    sol = np.linalg.lstsq(A, (Q ** 2).sum(1), rcond=None)[0]
    c = sol[:3]
    r = float(np.sqrt(max(sol[3] + c @ c, 0.0)))
    for _ in range(10):
        v = Q - c
        d = np.linalg.norm(v, axis=1)
        d = np.maximum(d, 1e-12)
        J = np.c_[-v / d[:, None], -np.ones(len(Q))]
        step = np.linalg.lstsq(J, -(d - r), rcond=None)[0]
        c = c + step[:3]
        r = r + step[3]
    res = np.linalg.norm(Q - c, axis=1) - r
    return {"centre": c + mean0, "radius": float(r),
            "rms_a": float(np.sqrt(np.mean(res ** 2))), "planar": False}
```

</details>

[celeris/tomogeom.py lines 45-85 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomogeom.py#L45-L85)

The mesh sampler of ellipsoids and surfaces:

<details><summary><code>celeris.tomogeom.sample_mesh</code> · celeris/tomogeom.py:409 · 26 lines</summary>

```python
def sample_mesh(V, T, N, spacing_a: float, rng):
    """Poisson-disc points on a mesh, about one per spacing^2: (positions, unit normals)."""
    from scipy.spatial import cKDTree
    V, T, N = np.asarray(V, float), np.asarray(T), np.asarray(N, float)
    area = np.linalg.norm(np.cross(V[T[:, 1]] - V[T[:, 0]], V[T[:, 2]] - V[T[:, 0]]), axis=1) / 2
    n = int(np.ceil(CANDIDATES_PER_AREA * area.sum() / spacing_a ** 2))
    f = rng.choice(len(T), size=n, p=area / area.sum())
    u, v = rng.random(n), rng.random(n)
    su = np.sqrt(u)
    w = np.c_[1 - su, su * (1 - v), su * v]
    X = np.einsum("nk,nkd->nd", w, V[T[f]])
    Nn = np.einsum("nk,nkd->nd", w, N[T[f]])
    Nn /= np.maximum(np.linalg.norm(Nn, axis=1, keepdims=True), 1e-12)
    order = rng.permutation(n)
    X, Nn = X[order], Nn[order]
    tree = cKDTree(X)
    r = POISSON_FRAC * spacing_a
    gone = np.zeros(n, bool)
    keep = []
    for i in range(n):
        if gone[i]:
            continue
        keep.append(i)
        gone[tree.query_ball_point(X[i], r)] = True
    keep = np.array(keep)
    return X[keep], Nn[keep]
```

</details>

[celeris/tomogeom.py lines 409-434 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomogeom.py#L409-L434)

One model's particles:

<details><summary><code>celeris.tomohandpick.sample_model</code> · celeris/tomohandpick.py:346 · 59 lines</summary>

```python
def sample_model(model: dict, tomo_info: dict, seed: int) -> dict:
    """Particles of a fitted model: X (n, 3) Å, normals (n, 3) (each particle's direction; zeros: none), angles (n, 3)
    (RELION subtomogram angles), part (n, 3) particle angles, prior (n, 2) (tilt, psi). Samples outside the tomogram
    are kept and counted (outside), as TomoPick's spheres / annotations modes keep them at margin_a 0: Extract tilt
    stacks' own edge rule decides which it can cut (dropping them here left out particles it could cut).
    tomo_info: the series' (tomo_info()[name]), or the whole dict."""
    from . import tomogeom as tg
    from .tomo_pick import fibonacci_sphere, n_on_sphere
    info = tomo_info if "origin_a" in tomo_info else tomo_info[model["ts"]]
    rng = np.random.default_rng([int(seed), int(model.get("id", 0))])
    k, sp = model["kind"], float(model["spacing_a"])
    p = model.get("params") or {}

    def angles(z, ref=None):
        a = tg.inplane_angles(len(z), model.get("inplane", "random"), rng, model.get("angle_deg", 0.0),
                              model.get("twist_deg", 0.0))
        return tg.oriented_poses(z, a, ref)

    if k == "point":
        X = np.asarray(model["clicks"], float).reshape(-1, 3)
        N = np.zeros_like(X)
        for i, d in enumerate(model.get("dir") or [None] * len(X)):
            if d is not None:
                v = np.asarray(d, float) - X[i]
                if np.linalg.norm(v) > 1e-6:
                    N[i] = v / np.linalg.norm(v)
        has = np.linalg.norm(N, axis=1) > 0
        sub = np.zeros((len(X), 3), np.float32)
        if has.any():
            sub[has] = angles(N[has])
        part = np.where(has[:, None], [0.0, 90.0, 0.0], 0.0)
        prior = np.where(has[:, None], [90.0, 0.0], 0.0)
    else:
        if k == "sphere":
            n = n_on_sphere(float(p["radius"]), sp)
            N = fibonacci_sphere(n)
            X = N * float(p["radius"]) + np.asarray(p["centre"], float)
            sub = angles(N)
        elif k == "ellipsoid":
            V, T, Nv = tg.ellipsoid_mesh(dict(centre=p["centre"], radii=p["radii"], axes=p["axes"]))
            X, N = tg.sample_mesh(V, T, Nv, sp, rng)
            sub = angles(N)
        elif k == "surface":
            V, T = tg.contour_mesh(model["contours"])
            Nv = tg.orient_normals(V, T, model.get("side"))
            X, N = tg.sample_mesh(V, T, Nv, sp, rng)
            sub = angles(N)
        elif k == "filament":
            g = tg.segments3d(model["clicks"], sp)
            X, N = g["X"], g["z_dirs"]
            ref = tg.rmf(X, N) if model.get("inplane") in ("fixed", "helical") else None
            sub = angles(N, ref)
        else:
            raise ValueError(f"model kind {k!r} has no samples")
        part = np.tile([0.0, 90.0, 0.0], (len(X), 1))
        prior = np.tile([90.0, 0.0], (len(X), 1))
    ok = inside(info, X)
    return dict(X=np.asarray(X, float), normals=np.asarray(N, float), angles=np.asarray(sub, np.float32),
                part=np.asarray(part, float), prior=np.asarray(prior, float), outside=int((~ok).sum()))
```

</details>

[celeris/tomohandpick.py lines 346-404 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/tomohandpick.py#L346-L404)

## Settings

| Setting | Default | What it changes |
|---|---|---|
| `diameter_a` | 0 | The particle's diameter (Å): objects whose picks come this close share a half set. Required to confirm. |
| `spacing_a` | 60 | Distance between the particles placed on a model (Å); each model can have its own. |
| `inplane` | random | The angle about each particle's direction: random, fixed, or helical (filaments). |
| `twist_deg` | 0 | Helical in-plane angle: the step from one filament segment to the next (°). |
| `seed` | 0 | Seed of the random in-plane angles and of the surface sampler. |
| `min_distance_a` | 0 | A later model's particles closer than this to an earlier model's are left out (0: none). |
| `threshold` | (empty) | Candidates: the score threshold to start from (empty: the candidates job's picks). |

The subtomogram-averaging guide (docs/guide-sta.md) describes the page's tools and keys.

## Reading the results

- The key numbers: picks kept, models by kind, samples outside the tomograms and, for a review, the candidates kept and
  rejected by hand.
- The picks table holds, besides [[Pick in tomograms: template matching, spheres, filaments and a learned picker|tomopick]]'s columns, `model` (the model's id, -1 for a candidate), `model_kind`
  (0 candidate, 1 point, 2 sphere, 3 ellipsoid, 4 filament, 5 surface) and `review` (1 accepted by hand or placed on a
  model, 0 left to the threshold, -1 rejected by hand). Rejected rows stay in the table with keep false. The `sphere`
  column holds each row's object and `subset` its half set.

## Pitfalls

- **Clicks in one slice.** Points in a single slice fix a circle, not an ellipsoid; click the rim in at least two
  slices, and for an ellipsoid in three or more.
- **Too few rejected candidates to learn from.** On EMPIAR-10988 (ribosomes in TS_026 and TS_027), reviewing a learned
  pick's 300 best candidates rejected 9 to 16 of them; retraining with these as negatives changed F1 by -0.04 to +0.16
  across directions and seeds, and the best F1 over thresholds fell in one direction. Negatives are therefore off in
  TomoPick unless given.
- **No diameter.** Without `diameter_a` the half sets cannot be grouped, and the job refuses to confirm.

## References

1. Castaño-Díez D, Kudryashev M, Stahlberg H (2017) Dynamo Catalogue: geometrical tools and data management for particle picking in subtomogram averaging of cryo-electron tomograms. *Journal of Structural Biology* 197:135-144. [doi:10.1016/j.jsb.2016.06.005](https://doi.org/10.1016/j.jsb.2016.06.005)
2. Burt A, Toader B, Warshamanage R, von Kügelgen A, Pyle E, Zivanov J, Kimanius D, Bharat TAM, Scheres SHW (2024) An image processing pipeline for electron cryo-tomography in RELION-5. *FEBS Open Bio* 14:1788-1804. [doi:10.1002/2211-5463.13873](https://doi.org/10.1002/2211-5463.13873)
3. Wang W, Juttler B, Zheng D, Liu Y (2008) Computation of rotation minimizing frames. *ACM Transactions on Graphics* 27:1-18. [doi:10.1145/1330511.1330513](https://doi.org/10.1145/1330511.1330513)
