# ModelFromSequence: an atomic model from sequences and a map

## In plain words

A protein is a long chain of building blocks, and their order is its **sequence**. Programs such as AlphaFold can
predict from the sequence how the chain folds. The single parts are often right, while the way the parts are arranged
is often wrong.

This step cuts a prediction into the parts that can be trusted, finds the place of each part in your map, and joins
them again. It is like a jigsaw puzzle: the piece that fits in only one place is laid first, and then the others
become easier. The result is a first atomic model to improve further, with a list of the parts that found no clear
place.

## The problem

A new map of a complex comes with the sequences of its components but no model. Structure prediction (AlphaFold;
Jumper et al. 2021) gives a model for each sequence that is usually right within a domain and often wrong between
domains: the arrangement of domains, and of subunits in a complex, depends on contacts the prediction of one chain does
not see. Fitting each whole prediction as one rigid body ([[FitModel: placing an atomic model in a map|fitmodel]]) places some domains well and leaves others out
of their density. *Model from sequence* cuts every prediction into the parts that the prediction itself considers rigid,
places each part in the map where the density says it belongs, and joins the placed parts into chains along the
sequence. It returns a starting model, every placement with a measure of how far it stands above the alternatives, and
the parts it could not place, and it can hand the model to [[RefineModel: real-space refinement of an atomic model|refinemodel]]. Where no prediction matches the density,
[[Structor: an atomic model built from the map|structor]] builds the model from the map itself; [[From a map to a protein model: how Structor is built|map-to-model]] describes how.

## The idea in simple terms

Imagine assembling a jigsaw puzzle whose pieces came from a slightly different picture. Each piece is right in itself,
but you cannot trust how the pieces were joined. So you separate them at their seams, try every piece everywhere, and
lay down first the piece that fits one place far better than any other place. That piece covers part of the picture,
which makes the remaining choices easier. Small pieces, which fit almost anywhere, are placed only next to the neighbour
they were joined to.

The picture leaves out two things: how the seams are found (from the prediction's own error estimate) and how "far
better" is measured (against the noise of the search). The next section adds both.

## The model

**Sequence to structure.** Each component's sequence is looked up in this order, and every hit found is kept as a
candidate:

1. a model of the identical sequence in the AlphaFold Protein Structure Database (AlphaFold DB; Varadi et al. 2022,
   2024), found by the MD5 checksum of the sequence;
2. the AlphaFold DB model of the UniProt accession the component names (The UniProt Consortium 2025);
3. similar sequences among the computed models the RCSB PDB holds (its MMseqs2 sequence search; Steinegger and Söding
   2017, Rose et al. 2021, Burley et al. 2023);
4. with an e-mail address (`email`), BLAST against the whole AlphaFold DB at the EMBL-EBI (Madeira et al. 2024).

Each hit is aligned to the sequence with BLOSUM62 (Henikoff and Henikoff 1992), gap open 11 and extension 1, by Gotoh's
affine-gap recursion (Gotoh 1982) with free end gaps. Its identity is identical residues over aligned residues, its
coverage aligned residues over the sequence's length, and hits are ranked by identity times coverage. An identical
sequence is often predicted for several species and UniProt entries, so ties are broken in favour of the accession the
component names, then the component's organism (from its FASTA header), then a reviewed-style accession. The chosen
model is put on the sequence: unaligned residues are removed, residues are numbered by their position in the sequence,
and a residue of another type is mutated to the sequence's (backbone kept, the ideal side chain superposed on N, CA, C,
CB).

**Confident residues.** AlphaFold reports per residue a predicted lDDT (pLDDT, 0 - 100). Residues below `plddt_min`
(70, AlphaFold's "confident" level) are removed, and confident runs shorter than 6 residues with them. The pLDDT also
gives each atom a B-factor, as phenix.process_predicted_model converts it (Oeffner et al. 2022): with $p$ = pLDDT / 100,

$$\mathrm{rmsd} = 1.5\,e^{4(0.7 - p)}\ \mathrm{Å} \qquad B = \frac{8\pi^2\,\mathrm{rmsd}^2}{3}$$

at most 300 Å². pLDDT 90 gives 12 Å², pLDDT 70 gives 59 Å².

**Rigid domains from the predicted aligned error** (Oeffner et al. 2022). The predicted aligned error (PAE) $e_{ij}$ is
the expected position error (Å) of residue $j$ when the prediction and the true structure are superposed on residue
$i$. A pair with a low error in both directions moves together. The confident residues form a graph with an edge for
every pair with $\max(e_{ij}, e_{ji}) < c$ (`pae_cutoff`, 5 Å), of weight $w_{ij} = 1/\max(e_{ij}, e_{ji})$. Domains
are the groups (communities) of residues that maximise the modularity (Newman and Girvan 2004)

$$Q = \sum_c \left[ \frac{L_c}{m} - \gamma \left( \frac{d_c}{2m} \right)^2 \right]$$

with $L_c$ the edge weight inside community $c$, $d_c$ the sum of its residues' weighted degrees, $m$ the total edge
weight and $\gamma$ = 0.5 the resolution (below 1: fewer, larger domains). $Q$ compares the weight inside each domain
with what a random graph with the same degrees would put there. The maximum is found by greedy agglomeration (Clauset,
Newman and Moore 2004) of blocks of 4 consecutive residues; boundary residues are then moved one at a time when that
raises $Q$ (the move gain of Blondel et al. 2008), and pieces shorter than 8 residues inside another domain's stretch
join the domain they are linked to most. Without a PAE (a deposited structure, a file without one) the model's own
structural domains are used (spectral clustering of its C-alpha contact graph, as [[ModelMorph: an atomic model along a motion|modelmorph]] finds bodies). Domains
of fewer than `min_residues` (25) residues are left out.

Figure 1 shows the rule on a simulated prediction of 240 residues: three domains of confident residues joined by a
flexible linker, with a disordered tail. Within each domain the PAE is 2 - 3 Å; between the first domain and the
others it is about 20 Å, so the first domain may lie anywhere relative to them. The second and third domains pack
loosely, with errors near 10 Å between them, above the 5 Å cutoff: they are two domains, placed in the map
separately. The linker and the tail fall below pLDDT 70 and are removed; the five confident hinge residues between the
second and third domains join the third.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/modelfromsequence-pae.png"><img src="figures/modelfromsequence-pae.light.png" alt="Figure 1" width="100%"></picture>

*Figure 1.* Rigid domains of a simulated prediction. Left: the predicted aligned error of every residue pair, with the three domains found by the modularity rule (`pae_cutoff` 5 Å) outlined. Right: the pLDDT per residue, the `plddt_min` cut, and the confident residues coloured by domain. The prediction is made up (fixed seed); the domains are computed with `celeris.fragments.pae_domains`.


**A placement's significance.** Each domain (a *fragment*) is searched as [[FitModel: placing an atomic model in a map|fitmodel]] searches a model: every rotation
of a super-Fibonacci grid, every translation by FFT (local correlation in the fragment's envelope; Roseman 2000, Alexa
2022), the best peaks refined by correlation about the mean. The noise is the spread of the per-rotation search scores
(median $m$, $\sigma = 1.4826\,\mathrm{MAD}$), and a candidate with refined correlation $s$ has

$$z = \frac{s - m}{\sigma}$$

and a gap $g = z - z_r$ above its best rival $r$, the best candidate of the same fragment that overlaps it nowhere
(C-alphas within 3.5 Å, a share over 10 %). A fragment with $k$ copies still to place compares with its $k$-th rival,
since the first $k - 1$ may be the other copies. In a map with a point group (the map job's symmetry, used when the map
holds it about the box centre), candidates on a symmetry copy of the best one are further copies, not rivals. A
placement is accepted at $z \geq$ `z_min` (5) and $g \geq$ `gap_min` (1), and only in density: at least 40 % of its
envelope points must lie above the map's mean plus one standard deviation at the search resolution. That test is
needed because the noise comes from unrefined per-rotation scores, so a fragment refined onto noise can still reach a
high $z$.

The searches run at 1.5 times the map's resolution, between 5 and 8 Å (the map's own resolution when that is coarser).
A coarser search loses small or helical domains that have no distinct shape at that resolution: in the 3.4 Å map of
γ-secretase (EMD-3061), the seven-helix subunit APH-1A had no search peak at its place at 8 Å and scored $z$ = 34.7
(the next placement 5.3) at 5 Å.

**Placement as matching pursuit** (Mallat and Zhang 1993). Each round, the single best acceptable candidate of any
fragment is placed, and the density its atoms explain is set to the solvent level. Every other fragment's candidates are
then checked again: removed when they overlap the new placement, re-scored in the masked map when they lie within 6 Å
of it, searched for again in the masked map when none is left. The rounds end when no candidate passes. Placing the most
significant candidate first matters because each placement takes density away from the others.

**Links along the sequence.** Two domains of one chain are linked where one ends and the next begins. With $g$ the
difference of the two end residues' numbers ($g = n + 1$ for $n$ residues missing between them), the two ends can be
at most

$$r(g) = 3.8\,\mathrm{Å} \cdot \max(1, g) + 4\,\mathrm{Å}$$

apart (3.8 Å per residue step of a fully extended chain, plus the ends' own placement error). Placed copies of linked
domains are paired into chains by the Hungarian assignment (Kuhn 1955) on these distances. Fragments under 50 residues
fit too many places to be searched freely: they are placed only where a link lets them lie, by a search inside a sphere
of radius $r(g)$ about the placed neighbour's end, accepted at $z \geq$ `z_link` (3) and the gap. Finally all placements
are refined together at the map's resolution, maximising the correlation weighted by each fragment's residues, with the
links as springs beyond their reach and clashes of C-alphas between placements penalised.

**The hand.** The three largest fragments are searched in the map and in its mirror image, and the hand with the larger
sum of best $z$ is used for every fragment ([[FitModel: placing an atomic model in a map|fitmodel]] explains why a map can have the wrong hand).

**Order assign (experimental).** A shape search cannot tell apart two subunits of the same fold; their sequences differ.
Order assign adds to each candidate's $z$ a registration score: whether the side-chain density at each residue follows
the residue's size (both first corrected for the residue's burial), measured against the same candidate with the
residue sizes shuffled within burial quartiles (maps at 4.6 Å or finer, fragments of at least 20 residues). It then
chooses one set of placements for all fragments by an integer programme: no overlaps, at most the component's copies
per fragment, consecutive placed fragments of one chain within reach of each other. On the public benchmarks it placed
no more fragments correctly than order joint, which is the default.

## A worked example

The TFIIH core complex (EMD-0452, 3.7 Å; deposited model PDB 6NMI) has 8 protein components. Their AlphaFold DB models,
cut at pLDDT 70 and by their PAE, give 23 fragments; counting the copies, the deposited model contains 21 fragment
copies to place. The searches run at
$1.5 \times 3.7 = 5.55$ Å. Placed largest-first in a fixed order (`order` sequential), 14 of these 21 land
within 3 Å C-alpha RMSD of the deposited chains; placed most-significant-first (pursuit), 17; with the link searches and
the joint refinement (joint, the default), 18, with 2 wrong (both next to their places, at 3.01 and 3.86 Å RMSD). On
*E. coli* RNA polymerase (EMD-8586, 4.4 Å; PDB 6ALH) the three orders place 10, 11 and 12 of 12, none wrong. Where every
chain is a single rigid domain (β-galactosidase, EMD-5995, PDB 3J7H), the three orders place the same fragments and the
whole prediction fitted rigidly is as good. The full tables, with the map-model numbers after the morph and after
refinement, are in docs/model-from-sequence.md.

ModelFromSequence is experimental. On 19 public EMDB entries of seven kinds (single-particle maps at 2.58 - 3.64 Å
released May - August 2026, scored against their deposited models), 89 of the 100 fragments it placed were correct
(precision 0.89), and 89 of the 115 fragment copies the deposited models hold were found (recall 0.77); on 5 of the 19 entries it
placed nothing. Check every placed fragment against the map.

Two numbers of the link rule: two domains with 10 unmodelled residues between them ($g$ = 11) may have their ends up
to $3.8 \times 11 + 4 = 45.8$ Å apart; two domains that follow each other directly ($g$ = 1), up to 7.8 Å.

## The algorithm

1. The components: the sample's (Project > Sample, *Add FASTA…*; `components` chooses among them), or the job's
   `fasta`; protein components with a sequence.
2. A structure per component: `structures`, else the one chosen in the sample (*Find structures*), else (`find`) the
   best hit of a lookup when the job starts. AlphaFold DB models come with their PAE matrix; both are cached with the project's models.
3. Fragments: each model on its sequence, its confident residues, its PAE domains.
4. The hand, from the three largest fragments.
5. Every fragment of at least 50 residues searched once; then placements by `order`: joint (pursuit, links,
   link-restricted searches, joint refinement; the default), assign (experimental), pursuit, or sequential (largest
   fragment first, never revisited).
6. The placed domains assembled into chains numbered as the sequence, morphed into the map (`morph`), and written with
   the fragment table, the model-vs-map report ([[ModelValidate: how well an atomic model explains a map|modelvalidate]]) and, with `refine`, a [[RefineModel: real-space refinement of an atomic model|refinemodel]] job queued on
   the model.

## In the code

The sequence alignment that ranks the hits:

<details><summary><code>celeris.seqfind.align</code> · celeris/seqfind.py:147 · 67 lines</summary>

```python
def align(query: str, target: str, gap_open: float = GAP_OPEN, gap_extend: float = GAP_EXTEND) -> dict:
    """Overlap alignment of two protein sequences (BLOSUM62; a gap of length L costs open + (L - 1) extend; gaps at
    either end are free, so a fragment of one aligns into the other): {qi, ti (0-based aligned pairs), identity
    (identical / aligned pairs), coverage (aligned pairs / query length), aligned, identical, score}. Row by row in
    numpy (Gotoh's recursion; the horizontal gap from a running maximum, exact for open >= extend)."""
    q, t = sm.clean_sequence(query), sm.clean_sequence(target)
    n, m = len(q), len(t)
    if not n or not m:
        return dict(qi=np.zeros(0, int), ti=np.zeros(0, int), identity=0.0, coverage=0.0, aligned=0, identical=0,
                    score=0.0)
    o, e = float(gap_open), float(gap_extend)
    S = BLOSUM62[_codes(q)][:, _codes(t)]                  # (n, m)
    NEG = -1e9
    Hp = np.zeros(m + 1, np.float32)                      # H of the row before (free leading gaps: 0)
    Fp = np.full(m + 1, NEG, np.float32)
    ptr = np.zeros((n + 1, m + 1), np.int8)               # 0 diagonal, 1 F (q residue against a gap), 2 E (t residue)
    extF = np.zeros((n + 1, m + 1), bool)
    extE = np.zeros((n + 1, m + 1), bool)
    jj = np.arange(m + 1, dtype=np.float32)
    last_col = np.zeros(n + 1, np.float32)
    for i in range(1, n + 1):
        F = np.maximum(Hp - o, Fp - e)
        extF[i] = (Fp - e) >= (Hp - o)
        D = np.full(m + 1, NEG, np.float32)
        D[1:] = Hp[:-1] + S[i - 1]
        G = np.maximum(D, F)
        G[0] = 0.0                                        # free leading gap in t
        # E[j] = max_{k<j} G[k] - o - e (j - 1 - k)
        acc = np.maximum.accumulate(G + e * jj)
        E = np.full(m + 1, NEG, np.float32)
        E[1:] = acc[:-1] - o - e * (jj[1:] - 1)
        H = np.maximum(G, E)
        H[0] = 0.0
        p = np.where(D >= F, 0, 1).astype(np.int8)
        p = np.where(E > np.maximum(D, F), 2, p)
        p[0] = 0
        ptr[i] = p
        extE[i, 1:] = (E[:-1] - e) >= (H[:-1] - o)
        Hp, Fp = H, F
        last_col[i] = H[m]
    # the best end: the last row or the last column (free trailing gaps)
    jr = int(np.argmax(Hp))
    ic = int(np.argmax(last_col))
    i, j = (n, jr) if Hp[jr] >= last_col[ic] else (ic, m)
    score = float(max(Hp[jr], last_col[ic]))
    qi, ti, state = [], [], "H"
    while i > 0 and j > 0:
        if state == "H":
            k = ptr[i, j]
            if k == 0:
                qi.append(i - 1)
                ti.append(j - 1)
                i, j = i - 1, j - 1
                continue
            state = "F" if k == 1 else "E"
        if state == "F":
            ext = extF[i, j]
            i -= 1
            state = "F" if ext else "H"
        else:
            ext = extE[i, j]
            j -= 1
            state = "E" if ext else "H"
    qi, ti = np.array(qi[::-1], int), np.array(ti[::-1], int)
    same = int(sum(q[a] == t[b] for a, b in zip(qi, ti)))
    return dict(qi=qi, ti=ti, identity=round(same / len(qi), 4) if len(qi) else 0.0,
                coverage=round(len(qi) / n, 4), aligned=int(len(qi)), identical=same, score=score)
```

</details>

[celeris/seqfind.py lines 147-213 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/seqfind.py#L147-L213)

The confident residues and the domains from the PAE (the graph, the greedy modularity and the boundary moves):

<details><summary><code>celeris.fragments.confident</code> · celeris/fragments.py:194 · 17 lines</summary>

```python
def confident(plddt, plddt_min: float = 70.0, min_run: int = MIN_RUN) -> np.ndarray:
    """Which residues stay: pLDDT >= plddt_min, in runs of at least min_run consecutive residues (bool per residue)."""
    p = np.asarray(plddt, np.float64)
    ok = p >= plddt_min
    out = ok.copy()
    i = 0
    while i < len(ok):
        if ok[i]:
            j = i
            while j < len(ok) and ok[j]:
                j += 1
            if j - i < min_run:
                out[i:j] = False
            i = j
        else:
            i += 1
    return out
```

</details>

[celeris/fragments.py lines 194-210 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/fragments.py#L194-L210)

<details><summary><code>celeris.fragments.pae_domains</code> · celeris/fragments.py:325 · 26 lines</summary>

```python
def pae_domains(pae: np.ndarray, keep, cutoff: float = 5.0, power: float = 1.0, resolution: float | None = None) -> np.ndarray:
    """Domains of the kept residues (index array or bool mask into the PAE matrix's rows) from the PAE (module
    docstring): a label per kept residue, 0-based, ordered by their first residue."""
    keep = np.flatnonzero(keep) if np.asarray(keep).dtype == bool else np.asarray(keep, int)
    if len(keep) == 0:
        return np.zeros(0, int)
    P = np.asarray(pae, np.float64)[np.ix_(keep, keep)]
    P = np.maximum(P, P.T)
    W = np.where(P < cutoff, 1.0 / np.maximum(P, 0.1) ** power, 0.0)
    np.fill_diagonal(W, 0.0)
    # starting blocks: BLOCK consecutive kept residues of one contiguous run
    blk, b, prev, cnt = np.zeros(len(keep), int), -1, None, 0
    for t, r in enumerate(keep):
        if prev is None or r != prev + 1 or cnt >= BLOCK:
            b += 1
            cnt = 0
        blk[t] = b
        cnt += 1
        prev = r
    res = RESOLUTION if resolution is None else resolution
    lab = greedy_modularity(W, res, blk)
    lab = _boundaries(lab, keep, W, res)
    lab = _smooth_runs(lab, keep, W)
    u, first = np.unique(lab, return_index=True)              # labels by first residue (some may have emptied)
    rank = dict(zip(u.tolist(), np.argsort(np.argsort(first)).tolist()))
    return np.array([rank[x] for x in lab.tolist()], int)
```

</details>

[celeris/fragments.py lines 325-350 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/fragments.py#L325-L350)

<details><summary><code>celeris.fragments.greedy_modularity</code> · celeris/fragments.py:213 · 40 lines</summary>

```python
def greedy_modularity(W: np.ndarray, resolution: float = 1.0, groups=None) -> np.ndarray:
    """Communities of a weighted graph (symmetric W, zero diagonal) by greedy agglomeration of the pair whose merge
    raises the modularity most (Clauset, Newman & Moore 2004), until no merge raises it; groups: a starting partition
    (labels). Returns 0-based labels."""
    W = np.asarray(W, np.float64)
    n = len(W)
    if n == 0:
        return np.zeros(0, int)
    lab = np.arange(n) if groups is None else np.unique(np.asarray(groups), return_inverse=True)[1]
    c = int(lab.max()) + 1
    A = np.zeros((n, c))
    A[np.arange(n), lab] = 1.0
    two_m = W.sum()
    if two_m <= 0:
        return lab
    e = A.T @ W @ A / two_m                          # (c, c): weight fractions between communities, each edge twice
    a = e.sum(1)
    members = [[k] for k in range(c)]
    while len(e) > 1:
        dq = 2.0 * (e - resolution * np.outer(a, a))
        np.fill_diagonal(dq, -np.inf)
        dq[e <= 0] = -np.inf                         # only connected communities merge
        k = int(np.argmax(dq))
        i, j = divmod(k, len(e))
        if not dq[i, j] > 1e-12:
            break
        if j < i:
            i, j = j, i
        e[i] += e[j]
        e[:, i] += e[:, j]
        a[i] += a[j]
        members[i] += members[j]
        e = np.delete(np.delete(e, j, 0), j, 1)
        a = np.delete(a, j)
        del members[j]
    out = np.zeros(n, int)
    for k, mem in enumerate(members):
        for g in mem:
            out[lab == g] = k
    return out
```

</details>

[celeris/fragments.py lines 213-252 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/fragments.py#L213-L252)

One fragment's search, its resolution, and the link reach:

<details><summary><code>celeris.fragfit.search</code> · celeris/fragfit.py:230 · 21 lines</summary>

```python
def search(tg: Target, f, fl, region=None, keep: int = 0, source: str = "search", log=_quiet) -> dict:
    """One fragment searched in the current (masked) map of hand fl: {med, sig, cands (refined, distinct, best
    first)}."""
    keep = keep or max(12, 2 * f["copies"] + 6)
    V = tg.cur[fl]
    reg = region if region is not None else tg.region_of(fl)
    g = mf.global_search(V, tg.apix, f["model"], tg.res_g, 0.0, reg, log=log)
    tg.searches += 1
    med, sig = mf._sigma(g["score"])
    pk = mf.peaks(g, keep)
    if not pk:
        return dict(med=med, sig=sig, cands=[], seconds=g["seconds"])
    L = tg.level(f, fl, masked=True)
    R, T, cc, _ = mf.refine(L, np.stack([p[1] for p in pk]), np.stack([p[2] for p in pk]), steps=60)
    cands = []
    for k in np.argsort(-cc):
        c = _cand(f, R[k], T[k], cc[k], med, sig, fl, source)
        if any(mf.chamfer(c["ca"], d["ca"]) < tg.thr for d in cands):
            continue
        cands.append(c)
    return dict(med=med, sig=sig, cands=cands, seconds=g["seconds"])
```

</details>

[celeris/fragfit.py lines 230-250 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/fragfit.py#L230-L250)

<details><summary><code>celeris.fragfit.search_resolution</code> · celeris/fragfit.py:73 · 5 lines</summary>

```python
def search_resolution(res_a: float) -> float:
    """The searches' resolution: 1.5 x the map's, within SEARCH_RES_A (5 - 8 A; never finer than the map). FitModel's 8 A
    loses helical membrane subunits: APH-1A (204 residues, 7 helices) in gamma-secretase's 3.4 A map (EMD-3061) had
    no peak at its place at 8 A (z ~0 everywhere), z 34.7 at 5 A with the next placement at 5.3."""
    return float(min(max(1.5 * float(res_a), SEARCH_RES_A[0]), max(SEARCH_RES_A[1], float(res_a))))
```

</details>

[celeris/fragfit.py lines 73-77 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/fragfit.py#L73-L77)

<details><summary><code>celeris.fragfit.reach</code> · celeris/fragfit.py:146 · 2 lines</summary>

```python
def reach(gap: int) -> float:
    return LINK_A * max(1, int(gap)) + LINK_SLACK_A
```

</details>

[celeris/fragfit.py lines 146-147 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/fragfit.py#L146-L147)

The hand from the largest fragments:

<details><summary><code>celeris.fragfit.choose_hand</code> · celeris/fragfit.py:371 · 14 lines</summary>

```python
def choose_hand(tg: Target, frs: list, n: int = HAND_FRAGMENTS, log=_quiet, note=None, keep: int = 0) -> tuple:
    """Searches of the largest n fragments in both hands: (hand, {hand: sum of best z}, the searches of the hand)."""
    big = _hand_fragments(frs, n)
    found = {False: {}, True: {}}
    zs = {False: 0.0, True: 0.0}
    for fl in (False, True):
        for f in big:
            s = search(tg, f, fl, keep=keep, log=log)
            if note is not None:
                note(f, fl, s)
            found[fl][f["idx"]] = s
            zs[fl] += s["cands"][0]["z"] if s["cands"] else 0.0
    fl = zs[True] > zs[False]
    return fl, zs, found[fl]
```

</details>

[celeris/fragfit.py lines 371-384 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/fragfit.py#L371-L384)

## Settings

The map comes from the map input (any job with a map), or from `map_path`.

| Setting | Default | What it changes |
|---|---|---|
| `components` | (empty: all) | The sample's components to build (names); empty: every protein component with a sequence. |
| `fasta` | (empty) | A FASTA text or file instead of the sample's components: one component per entry, copies from `copies=N` in a header (else 1). |
| `structures` | (empty) | A structure per component over the sample's choice: `name=AF-P00722-F1` (an AlphaFold DB id), `name=PDB 1ABC.H` (a deposited chain) or a model file (a PAE JSON beside it with the same name and the ending `_pae.json` is read too). |
| `find` | on | Components without a chosen structure: look one up when the job starts (AlphaFold DB, RCSB; a network call). |
| `email` | (empty) | An e-mail address: also BLAST the whole AlphaFold DB at the EBI (its terms of use ask for one); with an address the search runs for every component looked up, whatever the other lookups found. |
| `cls` | 0 | For a map input with classes: the class (1-based); 0: the class with most particles. |
| `map_path` | (empty) | An .mrc file instead of the map input. |
| `resolution_a` | 0 | The map's resolution. 0: the map job's, else 4 Å. |
| `plddt_min` | 70 | Residues below this pLDDT are left out (loops, termini, disorder). |
| `pae_cutoff` | 5 Å | Residue pairs with a PAE below this are linked in the domain graph. Larger: fewer, larger domains. |
| `min_residues` | 25 | Domains smaller than this are left out: too small to place alone. |
| `order` | joint | joint (default), assign (experimental), pursuit, sequential (above). |
| `z_min` | 5 | A placement is accepted at this z above the search's noise ... |
| `gap_min` | 1 | ... and this many σ above the fragment's best rival site. |
| `z_link` | 3 | The z a fragment needs where its placed sequence neighbour lets it lie (joint, assign). |
| `search_res_a` | 0 | The searches' resolution. 0: 1.5 times the map's, within 5 - 8 Å, never finer than the map. |
| `check_hand` | on | Search the mirrored map too (the largest fragments decide the hand). |
| `region` | (empty) | Place fragments inside this mask only (a Create mask job or an .mrc file). |
| `morph` | morph | morph: the assembled model's rigid bodies and a smooth shift field pulled into the map, the geometry relaxed ([RefineModel: real-space refinement of an atomic model](refinemodel)'s morph); off: the placed domains as they are. |
| `morph_resolution_a` | 0 | The morph's resolution. 0: the larger of 8 Å and twice the map's resolution. |
| `refine` | on | Queue a Refine model in map job on the assembled model. |
| `validate` / `q_scores` | on / on | The model-vs-map report ([ModelValidate: how well an atomic model explains a map](modelvalidate)), with Q-scores. |

## Reading the results

- **The fragment table** (the page's *Fragments* tab, fragments.csv): every fragment placed, partly placed (some
  copies) or not placed, with the reason: its best remaining z under `z_min`, a gap under `gap_min`, or small and
  without a placed neighbour. Unplaced fragments are never forced in.
- **z and gap** say how far a placement stands out. A large z with a small gap means two places fit about equally
  well: check it. Placements found by a link search are marked as such.
- **B-factors** of the model are its fragments' confidence (from the pLDDT): *Colour by confidence* colours the model
  by them.
- **The hand.** When the mirrored map fits better, the model is placed in the mirrored map (map_fitted_into.mrc) and
  the job warns; flip the map's hand ([[VolumeTools: operations on a map|volumetools]]).
- **Pieces in one chain that the links do not join** are named in the warnings: one of them is in the wrong place.
- AlphaFold DB models are released under CC-BY 4.0; the model files the job writes say so in their headers.

## Pitfalls

- **Small domains without a placed neighbour** (under 50 residues) are never searched on their own. A component that is
  mostly disordered in the sample yields fragments with no density; they are listed as not placed.
- **Predictions whose rigid parts are not rigid in the complex.** A domain-swapped oligomer or a subunit that changes
  shape on binding is placed only as well as its predicted shape fits: in TRPV1 (EMD-5778, PDB 3J5P) a 203-residue
  fragment fits each of the four copies at z 18 but 5.4 Å C-alpha RMSD from the deposited chains. Check such
  placements and refine.
- **Similar subunits.** Helix bundles of similar shape in a large complex can take each other's places with a high z
  and a gap above 1: the z and gap tests compare shapes, not sequences. A placement whose sequence neighbours lie far
  away is suspect.
- **Regions of low local resolution** have no fragment that stands out; they stay unplaced.
- **Components without a model** in the AlphaFold DB, the RCSB computed models or (with `email`) BLAST are listed as
  not built.

## References

1. Jumper J, Evans R, Pritzel A, Green T, Figurnov M, Ronneberger O, Tunyasuvunakool K, Bates R, Žídek A, Potapenko A, et al. (2021) Highly accurate protein structure prediction with AlphaFold. *Nature* 596:583-589. [doi:10.1038/s41586-021-03819-2](https://doi.org/10.1038/s41586-021-03819-2)
2. Varadi M, Anyango S, Deshpande M, Nair S, Natassia C, Yordanova G, Yuan D, Stroe O, Wood G, Laydon A, et al. (2022) AlphaFold Protein Structure Database: massively expanding the structural coverage of protein-sequence space with high-accuracy models. *Nucleic Acids Research* 50:D439-D444. [doi:10.1093/nar/gkab1061](https://doi.org/10.1093/nar/gkab1061)
3. Varadi M, Bertoni D, Magana P, Paramval U, Pidruchna I, Radhakrishnan M, Tsenkov M, Nair S, Mirdita M, Yeo J, et al. (2024) AlphaFold Protein Structure Database in 2024: providing structure coverage for over 214 million protein sequences. *Nucleic Acids Research* 52:D368-D375. [doi:10.1093/nar/gkad1011](https://doi.org/10.1093/nar/gkad1011)
4. The UniProt Consortium, Bateman A, Martin MJ, Orchard S, Magrane M, Adesina A, Ahmad S, Bowler-Barnett EH, Bye-A-Jee H, Carpentier D, et al. (2025) UniProt: the Universal Protein Knowledgebase in 2025. *Nucleic Acids Research* 53:D609-D617. [doi:10.1093/nar/gkae1010](https://doi.org/10.1093/nar/gkae1010)
5. Steinegger M, Söding J (2017) MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. *Nature Biotechnology* 35:1026-1028. [doi:10.1038/nbt.3988](https://doi.org/10.1038/nbt.3988)
6. Rose Y, Duarte JM, Lowe R, Segura J, Bi C, Bhikadiya C, Chen L, Rose AS, Bittrich S, Burley SK, et al. (2021) RCSB Protein Data Bank: Architectural Advances Towards Integrated Searching and Efficient Access to Macromolecular Structure Data from the PDB Archive. *Journal of Molecular Biology* 433:166704. [doi:10.1016/j.jmb.2020.11.003](https://doi.org/10.1016/j.jmb.2020.11.003)
7. Burley SK, Bhikadiya C, Bi C, Bittrich S, Chao H, Chen L, Craig PA, Crichlow GV, Dalenberg K, Duarte JM, et al. (2023) RCSB Protein Data Bank (RCSB.org): delivery of experimentally-determined PDB structures alongside one million computed structure models of proteins from artificial intelligence/machine learning. *Nucleic Acids Research* 51:D488-D508. [doi:10.1093/nar/gkac1077](https://doi.org/10.1093/nar/gkac1077)
8. Madeira F, Madhusoodanan N, Lee J, Eusebi A, Niewielska A, Tivey ARN, Lopez R, Butcher S (2024) The EMBL-EBI Job Dispatcher sequence analysis tools framework in 2024. *Nucleic Acids Research* 52:W521-W525. [doi:10.1093/nar/gkae241](https://doi.org/10.1093/nar/gkae241)
9. Henikoff S, Henikoff JG (1992) Amino acid substitution matrices from protein blocks. *Proceedings of the National Academy of Sciences of the USA* 89:10915-10919. [doi:10.1073/pnas.89.22.10915](https://doi.org/10.1073/pnas.89.22.10915)
10. Gotoh O (1982) An improved algorithm for matching biological sequences. *Journal of Molecular Biology* 162:705-708. [doi:10.1016/0022-2836(82)90398-9](https://doi.org/10.1016/0022-2836(82)90398-9)
11. Oeffner RD, Croll TI, Millán C, Poon BK, Schlicksup CJ, Read RJ, Terwilliger TC (2022) Putting AlphaFold models to work with phenix.process_predicted_model and ISOLDE. *Acta Crystallographica Section D* 78:1303-1314. [doi:10.1107/S2059798322010026](https://doi.org/10.1107/S2059798322010026)
12. Newman MEJ, Girvan M (2004) Finding and evaluating community structure in networks. *Physical Review E* 69:026113. [doi:10.1103/PhysRevE.69.026113](https://doi.org/10.1103/PhysRevE.69.026113)
13. Clauset A, Newman MEJ, Moore C (2004) Finding community structure in very large networks. *Physical Review E* 70:066111. [doi:10.1103/PhysRevE.70.066111](https://doi.org/10.1103/PhysRevE.70.066111)
14. Blondel VD, Guillaume JL, Lambiotte R, Lefebvre E (2008) Fast unfolding of communities in large networks. *Journal of Statistical Mechanics: Theory and Experiment* 2008:P10008. [doi:10.1088/1742-5468/2008/10/P10008](https://doi.org/10.1088/1742-5468/2008/10/P10008)
15. Roseman AM (2000) Docking structures of domains into maps from cryo-electron microscopy using local correlation. *Acta Crystallographica Section D* 56:1332-1340. [doi:10.1107/S0907444900010908](https://doi.org/10.1107/S0907444900010908)
16. Alexa M (2022) Super-Fibonacci Spirals: Fast, Low-Discrepancy Sampling of SO(3). *2022 IEEE/CVF Conference on Computer Vision and Pattern Recognition (CVPR)*, 8281-8290. [doi:10.1109/CVPR52688.2022.00811](https://doi.org/10.1109/CVPR52688.2022.00811)
17. Mallat SG, Zhang Z (1993) Matching pursuits with time-frequency dictionaries. *IEEE Transactions on Signal Processing* 41:3397-3415. [doi:10.1109/78.258082](https://doi.org/10.1109/78.258082)
18. Kuhn HW (1955) The Hungarian method for the assignment problem. *Naval Research Logistics Quarterly* 2:83-97. [doi:10.1002/nav.3800020109](https://doi.org/10.1002/nav.3800020109)
