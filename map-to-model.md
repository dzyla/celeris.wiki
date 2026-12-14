# From a map to a protein model: how Structor is built

## In plain words

A cryo-EM map shows a protein as a cloud of density. An atomic model says which atom sits where, and which amino acid
each part of the chain is. Going from the first to the second by hand takes days to weeks for a large complex.

Structor splits that work into steps that can each be checked. A neural network looks at the map and marks every place
where the chain's central carbon atom probably sits, with the directions to its neighbours along the chain and a guess
of the amino acid. A second network looks at the marks together with the density around them: it decides which marks
are residues, moves them into place and decides which marks follow each other. The joined marks are compared with the
protein's sequence to find where each piece belongs. Pieces that are too short to place and that carry no sequence
are set aside, the rest is built into a full backbone with side chains and polished against the map.

Each step leaves its own result, so a doubtful residue can be traced back to the step that made it. The networks were
trained on public maps and their deposited models, and every number on this page was measured on public maps the
networks never saw in training. The result is a first model that must be checked residue by residue, not a finished
structure.

## The problem

Map-to-model building turns a density map and, if known, the sequences of the proteins in it into an atomic model.
Three things make it hard. The density of one residue is a blob a few Å across, so the chain's path is clear only where
the local resolution is better than about 4 Å; below that, neighbouring residues merge and the chain breaks into
pieces. The amino-acid type shows only in the side chain, the part of a residue that is least well resolved. And a map
of a complex holds several copies of each protein, so a piece of chain must be placed in the right sequence, the right
position and the right copy.

[[Structor: an atomic model built from the map|structor]] is the job that runs the method described here; [[ModelFromSequence: an atomic model from sequences and a map|modelfromsequence]] and [[FitModel: placing an atomic model in a map|fitmodel]] solve a different
problem (a structure that is already known or predicted, docked into the map); [[ModelValidate: how well an atomic model explains a map|modelvalidate]] scores any model
against the map.

## The idea in simple terms

Structor is a chain of five steps, each with an output that can be looked at and scored on its own:

1. **Detect.** A three-dimensional convolutional network reads the map and gives, for every C-alpha it finds, a
   position, a score, the directions to the residue's N and C atoms and to the previous and next C-alpha, and the
   probabilities of the 20 amino acids.
2. **Keep, move and link.** A graph network over the candidates reads the detector's outputs and the density around
   each candidate and along the line to each of its 16 nearest neighbours. It gives each candidate the probability that
   it is a residue, moves it by up to 2 Å, and gives the probability that a neighbour is the next residue. The
   candidates above a cut are joined by a matching that allows each one successor and one predecessor, or none: the
   chains (fragments).
3. **Register.** Each fragment is aligned to each sequence in both directions by a profile hidden Markov model, the
   way a short sequence read is aligned to a genome; the alignment allows residues the detector missed or added.
4. **Prune.** Fragments that hold no residue placed in a sequence and are shorter than three residues are set aside.
5. **Build and refine.** A backbone is built from ideal peptide geometry through the C-alphas, the model is refined in
   the map, side chains are built, and the model is refined again. The copies of each sequence are then assembled again
   by spatial continuity ([[Structor: an atomic model built from the map|structor]], "Copies by continuity").

The split has three reasons. First, each step fails in its own way and can be measured on its own on the 25 public
validation maps, which shows where an improvement has to come from. Second, the discrete steps - matching and alignment - are exact optimisations with
interpretable costs and margins, so a placement that is barely better than the next one is reported as such. Third,
the last step reuses [[RefineModel: real-space refinement of an atomic model|refinemodel]]'s real-space refinement and the side-chain builder, which are validated on their
own. The cost of the split is that losses add up: a residue the detector misses cannot be linked, and a fragment that
is never linked cannot be placed. The map's hand is decided before any of this ([[Structor: an atomic model built from the map|structor]], "The map's hand"): a map
of the mirrored hand is built in its mirror image.

## The detector

**Architecture.** A residual three-dimensional U-Net (Ronneberger et al. 2015) with four levels of 24, 48, 96 and 192
channels and 1, 1, 2 and 2 residual blocks per level. A block is two $3^3$ convolutions, each followed by group
normalisation and the SiLU activation, plus a $1^3$ convolution on the skip path when the channel count changes. Each
level down halves the grid with a $2^3$ convolution of stride 2; each level up doubles it with a transposed $2^3$
convolution and joins the encoder's tensor of the same level. Two heads read the last 24-channel decoder tensor: a
geometry head (one block, then a $1^3$ convolution to 17 channels) and a type head (one block of 48 channels, then a
$1^3$ convolution to 21 channels). The detector has 5,944,670 parameters, 4,505,760 of them in the encoder.

| Output channel | Meaning |
|---|---|
| 0 | logit of the C-alpha heat map $p_{CA}$ |
| 1 | logit of the nucleic-acid phosphorus heat map (read out, not used in building) |
| 2 - 4 | offset from the voxel to the C-alpha (Å) |
| 5 - 16 | offsets to the residue's N and C atoms and to the previous and next C-alpha |
| 17 - 37 | logits of the 20 amino acids and one unknown class |

**Input.** The map is resampled to a 1 Å grid by an exact Fourier crop or pad and normalised to

$$x = \frac{\rho - \mathrm{median}(\rho)}{P_{99.99}(\rho) - \mathrm{median}(\rho)}$$

where $P_{99.99}$ is the 99.99th percentile of the whole map. Among the percentiles tried during development this one
gave the smallest spread of the density at C-alphas across 200 training maps. The network reads the map in tiles of
$96^3$ voxels that overlap by 24 voxels on each side; only each tile's central $48^3$ voxels are kept, so every output
voxel saw at least 24 Å of context. Tiles whose maximum is below 0.05 are skipped.

**Candidates.** Every voxel $v$ that is a local maximum of $p_{CA}$ over its $3^3$ neighbourhood and has
$p_{CA}(v) > 0.05$ gives a candidate at $\hat{x} = v + \Delta_{CA}(v)$ with score $s = p_{CA}(v)$; candidates closer
than 1.5 Å are merged, the stronger one kept.

**Training.** The targets of a C-alpha at distance $d$ from voxel $v$ are a heat map $h(v) = \exp(-d^2 / 2\sigma^2)$
with $\sigma$ = 1 voxel (1 at the nearest voxel), the five vectors at the voxels within 1.5 voxels of the C-alpha, and
the residue type. The loss is

$$L = L_{CA} + 0.5\,L_{P} + L_{vec} + 0.5\,L_{type}$$

with the CenterNet focal loss on each heat map,

$$L_{CA} = -\frac{1}{N_{+}} \left[ \sum_{h(v)=1} (1-p_v)^2 \log p_v + \sum_{h(v)<1} (1-h(v))^4\, p_v^2 \log (1-p_v) \right]$$

where density that the deposited model does not explain is left out of the negatives (the second sum), a smooth
L1 loss on the vectors and cross entropy on the type. Crops of $64^3$ voxels are turned by one of the 24 proper
rotations of the cube (never mirrored: the hand stays the model's), blurred or sharpened by a random B factor, scaled
and given Gaussian noise.

**Data.** EMDB maps between 2.0 and 4.5 Å with one fitted PDB model each, split by release date: 650 training maps
released before 2024, chosen across five resolution bins with at most one entry per 30 % sequence-identity cluster; 25
validation maps released in 2024 and 40 test maps released from June 2025 on, neither sharing a 30 % sequence-identity
cluster (RCSB entity clusters) with any training entry. The validation maps chose checkpoints, thresholds and every
setting of the later steps; every number below is measured on them unless it says otherwise.

**Weak density.** A base model trained for 60,000 updates (batch 12) was fine-tuned in four arms of 10,000 updates
each: a control (no change); *local* (smooth random fields of extra B factor and noise level across 70 % of the crops,
so that one crop holds both strong and weak density); *weak* (half of the C-alpha-centred crops drawn toward weak
density and high deposited B, and 10 % of crops taken from the map outside the model's box as negatives); and *both*
(local and weak together). At matched whole-map precision, recall within 3 Å changed as follows (25 validation maps,
residues grouped by the local resolution measured from the half maps):

| Arm, precision 0.7 | < 3 Å | 3 - 3.5 Å | 3.5 - 4 Å | 4 - 5 Å | > 5 Å |
|---|---|---|---|---|---|
| control | 0.984 | 0.907 | 0.762 | 0.497 | 0.286 |
| both | 0.989 | 0.928 | 0.830 | 0.693 | 0.539 |

At precision 0.8, *both* gained 0.075 in recall within 3 Å over the control, on all 25 maps; *local* alone gained
0.047, and *weak* alone lost at every precision. The gain is in the weak bands, and it has a price: among candidates
within 5 Å of the deposited protein, the precision of *both* is lower (0.865 vs 0.914 at precision 0.7), so its extra
candidates near the protein are more often wrong. The shipped detector is the *both* model. With the local resolution
measured again after the half maps were put on the full map's grid first, the same detector reads 0.989 / 0.927 /
0.827 / 0.683 / 0.477 in these bands (13 of the 25 maps' half maps moved).

<details><summary><code>celeris.structor_nets.UNet3D</code> · celeris/structor_nets.py:67 · 41 lines</summary>

```python
class UNet3D(nn.Module):
    def __init__(self, widths=(16, 32, 64, 128), blocks=(1, 1, 2, 2)):
        super().__init__()
        self.widths = tuple(widths)
        self.blocks = tuple(blocks)
        self.stem = Block(1, widths[0])
        self.enc = nn.ModuleList()
        self.down = nn.ModuleList()
        for i, w in enumerate(widths):
            cin = widths[0] if i == 0 else widths[i - 1]
            if i > 0:
                self.down.append(nn.Conv3d(cin, cin, 2, stride=2))
            self.enc.append(nn.Sequential(*[Block(cin if k == 0 else w, w) for k in range(blocks[i])]))
        self.up = nn.ModuleList()
        self.dec = nn.ModuleList()
        for i in range(len(widths) - 1, 0, -1):
            self.up.append(nn.ConvTranspose3d(widths[i], widths[i - 1], 2, stride=2))
            self.dec.append(Block(2 * widths[i - 1], widths[i - 1]))
        w0 = widths[0]
        self.geo = nn.Sequential(Block(w0, w0), nn.Conv3d(w0, 2 + 15, 1))
        self.aa = nn.Sequential(Block(w0, 2 * w0), nn.Conv3d(2 * w0, N_AA, 1))

    def features(self, x):
        """The heads' outputs and the last decoder tensor (the heads' input)."""
        x = self.stem(x)
        skips = []
        for i, enc in enumerate(self.enc):
            if i > 0:
                x = self.down[i - 1](x)
            x = enc(x)
            skips.append(x)
        for j, (up, dec) in enumerate(zip(self.up, self.dec)):
            x = up(x)
            x = dec(torch.cat([x, skips[-2 - j]], 1))
        return torch.cat([self.geo(x), self.aa(x)], 1), x

    def forward(self, x):
        return self.features(x)[0]

    def config(self):
        return dict(widths=self.widths, blocks=self.blocks)
```

</details>

[celeris/structor_nets.py lines 67-107 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/structor_nets.py#L67-L107)

<details><summary><code>celeris.structor_nets.candidates</code> · celeris/structor_nets.py:315 · 4 lines</summary>

```python
def candidates(vol, sp, model, thr, dev, halo, on_tile=None, keep=None, stats=None):
    """Merged candidates (A, x y z, voxel 0 of the map at 0): ca, n, c, nxt, prv (N, 3), score, aa_prob (N, 21),
    feat, vox. keep / stats: dense's (tiles to run)."""
    return as_candidates(dense(vol, model, thr, dev, halo, on_tile=on_tile, keep=keep, stats=stats), sp, model)
```

</details>

[celeris/structor_nets.py lines 315-318 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/structor_nets.py#L315-L318)

## The second stage: keep, move and link

**Graph.** Every detector candidate with $s \geq$ 0.05 is a node. Its backbone frame $R_i$ is built from its predicted
N, C-alpha and C: $e_1$ along C-alpha to C, $e_2$ the part of C-alpha to N perpendicular to $e_1$,
$e_3 = e_1 \times e_2$. Every geometric quantity is expressed in a node's own frame, so the network is invariant to
rotations and translations of the map. The edges are the union of each node's 16 nearest candidates within 12 Å, so
every edge exists in both directions.

- **Node inputs:** the score $s$, the 21 type probabilities, the lengths of the predicted vectors to the next and
  previous C-alpha, N and C (divided by 4 Å, clipped at 12 Å), a flag for a degenerate frame; the detector's last
  decoder tensor at the candidate (24 channels, mean over $3^3$ voxels); and a $9^3$ patch of the normalised map at 1 Å
  in the node's frame, encoded by two 3D convolutions into 32 channels.
- **Edge inputs (54):** the neighbour's C-alpha, predicted next and previous C-alpha, N and C in frame $R_i$ (15
  values, divided by 4 Å); six distances between the two candidates' predicted end points and C-alphas, both ways; the
  relative rotation $R_i^T R_j$ (9 values); 16 radial basis functions of the C-alpha distance (centres 2 - 12 Å, width
  0.75 Å); and the map at 8 evenly spaced points on the segment between the two C-alphas.

**Blocks.** Node and edge inputs are embedded to 96 and 32 channels. Each of 3 blocks does sparse attention over the
node's edges with 4 heads. The attention logit of head $h$ for the edge $i \to j$ adds an edge bias and the invariant
point attention term of AlphaFold's structure module (Jumper et al. 2021): two query points $q^p_{ih}$ and key points
$k^p_{jh}$ per head, learned in each node's frame and placed in the map by the node's frame $T_i$,

$$a_{ijh} = \mathrm{softmax}_j \frac{1}{\sqrt{2}} \left( \frac{q_{ih} \cdot k_{jh}}{\sqrt{d_h}} + b_h(e_{ij}) - \frac{w_h}{2} \sum_p \Vert T_i q^p_{ih} - T_j k^p_{jh} \Vert^2 \right)$$

The values are the neighbour's state plus a term of the edge state, and value points read back in the receiving
node's frame (the point terms are left out where either frame is degenerate). A feed-forward block of 384 channels and
an edge update $e_{ij} \leftarrow e_{ij} + \mathrm{MLP}([\mathrm{LN}(e_{ij}), h_i, h_j])$ follow.

**Heads and passes.** A node head gives keep (the candidate is a residue), the 21-way type, a C-alpha shift of at most
2 Å and a frame rotation of at most 0.5 rad, both in the node's frame, and the open-end classes "end" and "unavailable"
(a neighbour that is not among the node's edges) for each side; an edge head gives the successor and predecessor logits
over the node's edges. The network runs in 2 passes with shared weights: after the first, the candidates move, and the
graph, the edge inputs and the patches are made again; the second pass also reads the first pass's node state. The
second stage has 459,506 parameters.

**Training.** The detector's candidates on 2,315 further EMDB entries released before 2024 (none sharing a 30 %
sequence-identity cluster with the validation or test entries; on the deposited model's box plus 10 Å) and on 331 of
them as whole maps, so that the network also sees false candidates far from the protein. Each deposited C-alpha is
matched one to one to a candidate within 3 Å. The loss of each pass is

$$L = L_{xyz} + 0.5\,L_{frame} + L_{succ} + L_{pred} + 0.5\,L_{keep} + 0.3\,L_{type}$$

with Huber losses on the moved C-alpha and on the N and C atoms through the moved frame, cross entropy of successor
and predecessor over the node's edges plus "end" and "unavailable", binary cross entropy of keep (unmatched
candidates in density the deposited model does not explain as protein left out) and cross entropy of the type; the
first pass counts half. 40,000 steps of AdamW; the checkpoint with the lowest loss on the 25 validation maps was kept
(step 35,000). The training code and the hyperparameters are in `training/structor/` (README.md there).

**Which inputs.** Four networks were trained, each adding one input: *geo* (geometry only, 408,046 parameters), *dens*
(+ density patch and decoder features, 428,782), *edens* (+ edge density, 429,038) and *ipa* (+ invariant point
attention, 459,506). The rule set before training: a network is kept if, against the first-stage linker (below), the
recall within 1.5 Å pooled over the weak local-resolution bands (3.5 - 4, 4 - 5, > 5 Å) gains at least 3 points, or
the link recall at the linker's link precision gains at least 5 points, with at most 1 point lost in the < 3 Å band.
On the 25 validation maps:

| At node precision 0.8 | weak-band recall 1.5 Å | < 3 Å recall 1.5 Å | link recall | weak-band chained |
|---|---|---|---|---|
| detector + linker | 0.356 | 0.964 | 0.726 | 0.176 |
| geo | 0.383 | 0.968 | 0.746 | 0.223 |
| dens | 0.384 | 0.969 | 0.753 | 0.232 |
| edens | 0.386 | 0.970 | 0.757 | 0.238 |
| ipa | 0.389 | 0.969 | 0.760 | 0.244 |

Only *ipa* passes the rule (+3.3 points in the weak bands); it is the second stage in the weight file. Most of the
gain comes from the geometry-only network; density and invariant point attention add about a point each.

**Decoding.** The final pass's moved candidates are merged when closer than 1.5 Å (the one with the higher keep
kept), and the candidates with keep at least `cut` = 0.04 are linked. The cut gives a node precision of 0.8 on the
validation maps. The cost of the link $i \to j$ is

$$c_{ij} = -\log p^{succ}_{i}(j) - \log p^{pred}_{j}(i)$$

and an open end costs $u^{out}_i = -\log \left( p^{succ}_{i}(\mathrm{end}) + p^{succ}_{i}(\mathrm{unavailable}) \right) + u$
(successor side) or the same with the predecessor's probabilities (predecessor side), with the end bias $u$ = 0.75,
chosen on the validation maps to give the link precision that the first-stage linker (below) has at $u$ = 2. The probability on edges to candidates left out (below the cut,
merged) goes to the open side. The links minimise

$$\sum_{i \to j} c_{ij} + \sum_{i\ \mathrm{open\ out}} u^{out}_i + \sum_{j\ \mathrm{open\ in}} u^{in}_j$$

with at most one successor and one predecessor per node. This is a minimum-weight perfect matching (Kuhn 1955) on a
bipartite graph of $2n$ by $2n$ nodes: candidates as sources and as targets, each with a dummy partner that stands for
its open end. A link is never taken when it costs more than leaving both ends open. Cycles, which the matching allows,
are cut at the link whose removal costs least. Following the successors gives the fragments; the register reads the
second stage's type probabilities.

<details><summary><code>celeris.structor_stage2.infer</code> · celeris/structor_stage2.py:427 · 28 lines</summary>

```python
def infer(model, c, dev, vol=None, sp=None) -> dict:
    """The network on candidates c (A, voxel 0 of the map at 0) above its training floor; vol = the detector's input
    (normalised, spacing sp z y x) when the network reads the map. Returns the final pass's moved candidates: pos, n,
    c, keep, aa (21), edges src / dst with ls / lp, open-end lns / lnp, order (kept after merging duplicates)."""
    import torch
    from .structor_nets import nms_merge
    keep = np.flatnonzero(c["score"] >= model.floor)
    c = {k: c[k][keep] for k in ("ca", "n", "c", "nxt", "prv", "score", "aa_prob", "feat")}
    if not len(keep):
        z3 = np.zeros((0, 3), np.float32)
        return dict(pos=z3, n=z3, c=z3, keep=np.zeros(0, np.float32), aa=np.zeros((0, 21), np.float32),
                    order=np.zeros(0, int))
    ts = to_state(c, np.arange(len(keep)), dev)
    vt = off = None
    if needs_map(model):
        if vol is None:
            raise ValueError("Structor stage 2 reads the map: no map given")
        vt = torch.as_tensor(np.asarray(vol, np.float32), device=dev)
        off = torch.zeros(3, device=dev)
    with torch.no_grad():
        o = model(ts, vt, sp, off)[-1]
    nx = o["next"]
    g = lambda x: x.float().cpu().numpy()                                     # noqa: E731
    r = dict(pos=g(nx["ca"]), n=g(nx["n"]), c=g(nx["c"]), keep=g(torch.sigmoid(o["keep"])), aa=g(o["aa"].softmax(1)),
             src=o["src"].cpu().numpy(), dst=o["dst"].cpu().numpy(), ls=g(o["ls"]), lp=g(o["lp"]), lns=g(o["lns"]),
             lnp=g(o["lnp"]))
    r["order"] = nms_merge(r["pos"], r["keep"], DEDUP_A) if len(r["pos"]) else np.zeros(0, int)
    return r
```

</details>

[celeris/structor_stage2.py lines 427-454 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/structor_stage2.py#L427-L454)

<details><summary><code>celeris.structor_stage2.links</code> · celeris/structor_stage2.py:457 · 21 lines</summary>

```python
def links(r, idx, u):
    """Successor over nodes idx (indices into r) from stage 2's heads; probability on edges to nodes left out (below
    the cut, merged) goes to the open side."""
    from . import structor_trace as tr
    n = len(idx)
    if n < 2:
        return -np.ones(n, int)
    loc = -np.ones(len(r["pos"]), int)
    loc[idx] = np.arange(n)
    N = len(r["pos"])
    key = r["src"].astype(np.int64) * N + r["dst"]
    rev = np.searchsorted(key, r["dst"].astype(np.int64) * N + r["src"])
    ok = (loc[r["src"]] >= 0) & (loc[r["dst"]] >= 0)
    cost = -(r["ls"] + r["lp"][rev])
    e = np.stack([loc[r["src"][ok]], loc[r["dst"][ok]]], 1)
    drop = (loc[r["src"]] >= 0) & (loc[r["dst"]] < 0)
    ps = np.exp(r["lns"][idx].astype(np.float64))
    pp = np.exp(r["lnp"][idx].astype(np.float64))
    np.add.at(ps, loc[r["src"][drop]], np.exp(r["ls"][drop].astype(np.float64)))
    np.add.at(pp, loc[r["src"][drop]], np.exp(r["lp"][drop].astype(np.float64)))
    return tr.link(n, e, cost[ok], -np.log(np.clip(ps, 1e-30, None)) + u, -np.log(np.clip(pp, 1e-30, None)) + u)
```

</details>

[celeris/structor_stage2.py lines 457-477 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/structor_stage2.py#L457-L477)

<details><summary><code>celeris.structor_trace.link</code> · celeris/structor_trace.py:44 · 44 lines</summary>

```python
def link(n, e, cost, u, u_in=None):
    """One successor / one predecessor per node, minimum total cost; an unlinked out-end of i costs u[i], an unlinked
    in-end of j u_in[j]. Returns succ (n,), -1 for none, cycles cut at their cheapest-to-open edge."""
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import min_weight_full_bipartite_matching
    succ = -np.ones(n, int)
    u = np.broadcast_to(np.asarray(u, float), (n,))
    u_in = u if u_in is None else np.broadcast_to(np.asarray(u_in, float), (n,))
    if not len(e):
        return succ
    keep = cost < u[e[:, 0]] + u_in[e[:, 1]]
    e, cost = e[keep], cost[keep]
    if not len(e):
        return succ
    r = np.concatenate([e[:, 0], np.arange(n), n + np.arange(n), n + e[:, 1]])
    k = np.concatenate([e[:, 1], n + np.arange(n), np.arange(n), n + e[:, 0]])
    w = np.concatenate([np.asarray(cost, np.float64), u, u_in, np.zeros(len(e))])
    w = w - w.min() + 1.0                          # every stored weight >= 1 (a zero would vanish from the matrix)
    g = csr_matrix((w, (r, k)), shape=(2 * n, 2 * n))
    rows, cols = min_weight_full_bipartite_matching(g)
    m = (rows < n) & (cols < n)
    succ[rows[m]] = cols[m]
    cmap = {(int(a), int(b)): float(u[a] + u_in[b] - x) for (a, b), x in zip(e, cost)}
    has_pred = np.zeros(n, bool)
    has_pred[succ[succ >= 0]] = True
    seen = np.zeros(n, bool)
    for s in np.flatnonzero(~has_pred):
        x = s
        while x >= 0 and not seen[x]:
            seen[x] = True
            x = succ[x]
    for s in range(n):
        if seen[s]:
            continue
        cyc = [s]
        seen[s] = True
        x = succ[s]
        while x != s:
            cyc.append(int(x))
            seen[x] = True
            x = succ[x]
        worst = min(cyc, key=lambda a: cmap[(a, int(succ[a]))])
        succ[worst] = -1
    return succ
```

</details>

[celeris/structor_trace.py lines 44-87 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/structor_trace.py#L44-L87)

## The first-stage linker and the map's hand

The weight file also holds the first-stage linker, a smaller graph network that reads only the detector's outputs.
It is not used to build: the hand check ([[Structor: an atomic model built from the map|structor]], "The map's hand") traces the helices of both hands of the map
with it, on the candidates with $s \geq$ 0.125 and with the end bias $u$ = 2, the values the check was measured with.

**Graph and layers.** Each node's neighbours are its 16 nearest candidates within 12 Å. Node features (24): the score,
the 21 type probabilities and the lengths of the predicted vectors to the next and previous C-alpha; edge features
(44): the neighbour's C-alpha, predicted next and previous C-alpha, N and C in frame $R_i$ (15 values), four
distances (from $i$'s predicted next C-alpha to $j$, from $j$'s predicted previous C-alpha to $i$, and between C and N
both ways), the relative rotation (9 values) and the 16 radial basis functions. Node and edge features are embedded to 128 and 64 channels. Each of 4 layers does
sparse attention over the node's neighbours with 4 heads, where the edge state adds a bias to the attention and a term
to the values,

$$a_{ijh} = \mathrm{softmax}_j \left( \frac{q_{ih} \cdot k_{jh}}{\sqrt{d_h}} + b_h(e_{ij}) \right), \qquad h_i \leftarrow h_i + W_o \sum_j a_{ijh} \left( v_{jh} + W_e e_{ij} \right)$$

then a feed-forward block of 512 channels and an edge update. Four heads read the result: successor of $i$ among its
neighbours or none (a softmax over $K + 1$ classes), predecessor likewise, whether the node is a real residue, and its
type. The linker has 961,770 parameters; it was trained on detector candidates of the 650 training maps with the loss
$\mathrm{CE}_{succ} + \mathrm{CE}_{pred} + 0.5\,\mathrm{BCE}_{real} + 0.3\,\mathrm{CE}_{type}$. Its links are chosen
by the matching above, with $-\log p^{pred}_{j}(i) = 20$ when $i$ is not among $j$'s neighbours and an open end
costing $-\log p(\emptyset) + u$.

**Why weak residues lose their links here.** For the 2,516 deposited links that touch a residue only the fine-tuned
detector found (25 validation maps, precision 0.7), the detector's predicted next and previous C-alpha missed the true
neighbour by a median 3.6 and 3.5 Å, and the linker made 22 % of these links; for the 27,622 links among residues that
both the fine-tuned and the base detector found, the misses were 1.0 Å and 80 % of the links were made. A weak residue
is found, but its direction vectors are too poor to tell which neighbour comes next from them alone. This is why the
second stage reads the density around each candidate and along each edge, and moves the candidates.

<details><summary><code>celeris.structor_nets.graph</code> · celeris/structor_nets.py:338 · 32 lines</summary>

```python
def graph(c, sel):
    """Neighbour lists (N, K) (-1 = none) and float32 node / edge features for candidates `sel`."""
    from scipy.spatial import cKDTree
    ca, n_, c_, nx, pv = (c[k][sel].astype(np.float64) for k in ("ca", "n", "c", "nxt", "prv"))
    N = len(ca)
    if N > 1:
        d, j = cKDTree(ca).query(ca, k=min(K_NBR + 1, N), distance_upper_bound=R_NBR)
        d, j = d[:, 1:], j[:, 1:]                           # drop self
        nbr = np.where(np.isfinite(d), j, -1)
    else:
        nbr = -np.ones((N, 0), int)
    if nbr.shape[1] < K_NBR:
        nbr = np.concatenate([nbr, -np.ones((N, K_NBR - nbr.shape[1]), int)], 1)
    R = frames(ca, n_, c_)
    jj = np.maximum(nbr, 0)
    loc = lambda p: np.einsum("nka,nab->nkb", p - ca[:, None], R)          # noqa: E731
    rel = [loc(ca[jj]), loc(nx[jj]), loc(pv[jj]), loc(n_[jj]), loc(c_[jj])]
    dca = np.linalg.norm(ca[jj] - ca[:, None], axis=2)
    dn = np.linalg.norm(nx[:, None] - ca[jj], axis=2)
    dp = np.linalg.norm(pv[jj] - ca[:, None], axis=2)
    dcn = np.linalg.norm(c_[:, None] - n_[jj], axis=2)
    dnc = np.linalg.norm(c_[jj] - n_[:, None], axis=2)
    rot = np.einsum("nab,nkac->nkbc", R, R[jj]).reshape(N, nbr.shape[1], 9)
    mu = np.linspace(2.0, R_NBR, N_RBF)
    rbf = np.exp(-((dca[..., None] - mu) / 0.75) ** 2)
    sc = lambda x: np.clip(x, 0, 12)[..., None] / 4.0                       # noqa: E731
    ef = np.concatenate([r / 4.0 for r in rel] + [sc(dn), sc(dp), sc(dcn), sc(dnc), rot, rbf], 2)
    ef[nbr < 0] = 0
    aa = c["aa_prob"][sel].astype(np.float64)
    nf = np.concatenate([c["score"][sel][:, None], aa / np.maximum(aa.sum(1, keepdims=True), 1e-9),
                         sc(np.linalg.norm(nx - ca, axis=1)), sc(np.linalg.norm(pv - ca, axis=1))], 1)
    return nbr, nf.astype(np.float32), ef.astype(np.float32)
```

</details>

[celeris/structor_nets.py lines 338-369 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/structor_nets.py#L338-L369)

<details><summary><code>celeris.structor_nets.Layer</code> · celeris/structor_nets.py:372 · 27 lines</summary>

```python
class Layer(nn.Module):
    def __init__(self, d, de, heads):
        super().__init__()
        self.h, self.dh = heads, d // heads
        self.q, self.k, self.v = nn.Linear(d, d), nn.Linear(d, d), nn.Linear(d, d)
        self.eb = nn.Linear(de, heads)
        self.ev = nn.Linear(de, d)
        self.o = nn.Linear(d, d)
        self.n1, self.n2 = nn.LayerNorm(d), nn.LayerNorm(d)
        self.ff = nn.Sequential(nn.Linear(d, 4 * d), nn.GELU(), nn.Linear(4 * d, d))
        self.eu = nn.Sequential(nn.Linear(2 * d + de, de), nn.GELU(), nn.Linear(de, de))
        self.ne = nn.LayerNorm(de)

    def forward(self, h, e, nbr, valid):
        N, K = nbr.shape
        x = self.n1(h)
        q = self.q(x).view(N, 1, self.h, self.dh)
        kv = x[nbr.clamp(min=0)]
        k = self.k(kv).view(N, K, self.h, self.dh)
        v = (self.v(kv) + self.ev(e)).view(N, K, self.h, self.dh)
        a = (q * k).sum(-1) / math.sqrt(self.dh) + self.eb(e)            # (N, K, H)
        a = a.masked_fill(~valid[..., None], -1e4).softmax(1)
        a = a.masked_fill(~valid[..., None], 0.0)    # a node without neighbours gets no message
        h = h + self.o((a[..., None] * v).sum(1).reshape(N, self.h * self.dh))
        h = h + self.ff(self.n2(h))
        e = e + self.eu(torch.cat([self.ne(e), h[:, None].expand(-1, K, -1), h[nbr.clamp(min=0)]], -1))
        return h, e
```

</details>

[celeris/structor_nets.py lines 372-398 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/structor_nets.py#L372-L398)

<details><summary><code>celeris.structor_nets.edge_costs</code> · celeris/structor_nets.py:464 · 14 lines</summary>

```python
def edge_costs(nbr, ls, lp):
    """Edges (i, j), their costs -log p_succ(i -> j) - log p_pred(j <- i) (p_pred read at i's slot in j's list; -20
    when i is not in j's list), and the end costs -log p_none (out, in)."""
    N, K = nbr.shape
    ii = np.repeat(np.arange(N), K)
    jj = nbr.reshape(-1)
    ks = np.tile(np.arange(K), N)
    ok = jj >= 0
    ii, jj, ks = ii[ok], jj[ok], ks[ok]
    hit = nbr[jj] == ii[:, None]
    has = hit.any(1)
    lpj = np.where(has, lp[jj, hit.argmax(1)], -20.0)
    cost = -ls[ii, ks] - lpj
    return np.stack([ii, jj], 1), cost, -ls[:, K], -lp[:, K]
```

</details>

[celeris/structor_nets.py lines 464-477 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/structor_nets.py#L464-L477)

## The sequence register

**Emissions.** For fragment residue $k$ with type probabilities $q_k(a)$ (the unknown class spread over the 20 types by
the UniProtKB/Swiss-Prot composition $b$), the emission of amino acid $a$ is the log odds

$$e_k(a) = \log \left( \tilde{q}_k(a) + f \right) - \log \left( b_a + f \right), \qquad \tilde{q}_k(a) \propto q_k(a)^{1/T}$$

with temperature $T$ = 1 and floor $f$ = 0.001. A residue the detector cannot type has $\tilde{q} \approx b$ and an
emission near 0 for every amino acid: it neither helps nor hurts any position.

**States and gaps.** The fragment (length $L$, C-alphas $x_k$) is aligned to a sequence $s_1 \ldots s_M$ by a Viterbi
pass over match, insertion and deletion states, an affine-gap alignment (Gotoh 1982):

$$V_k(m) = e_k(s_m) + \max_{\delta, \kappa} \left[ V_{k-\delta}(m - 1 - \kappa) - c_{ins} (\delta - 1) - [\kappa > 0] \left( c_{open} + c_{del}\,\kappa \right) \right]$$

where $\delta - 1 \leq 2$ fragment residues are inserted (detected but not in the sequence, cost $c_{ins}$ = 3 each) and
$\kappa \leq 6$ sequence positions are skipped (missed by the detector, cost $c_{open}$ = 2 once and $c_{del}$ = 1
each). Geometry limits the skips: two matched residues $n = 1 + \kappa$ positions apart must have C-alphas within
$3.8\,n + 1$ Å, so a fragment cannot skip fewer residues than its C-alpha gap needs. Leading and trailing fragment
residues may be left out at $c_{ins}$ each.

**Both directions.** The detector's direction can be wrong, so every fragment is also aligned read backwards, at the
cost $c_{rev}$ = 2. The fragment's score $S$ is the best over sequences, directions and end positions.

**Margins and gates.** The margin $\Delta$ is $S$ minus the best other placement: another sequence, the other
direction, or the same sequence and direction ending more than $\max(L/2, 2)$ positions away. A fragment is placed
when $S \geq t_{min}$ = 5 and $\Delta \geq m_{min}$ = 2; fragments shorter than 3 residues are not aligned. Placement
is greedy by score into copies of the sequence: a fragment joins an existing copy when its sequence range overlaps no
fragment placed there and the copy's neighbouring fragments are within reach ($3.8 \times$ gap $+ 1$ Å), else it starts
a new copy. Copies of identical sequences are therefore told apart only by where their fragments lie. Figure 1 shows
one alignment.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/map-to-model-register.svg"><img src="figures/map-to-model-register.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* The register of one simulated fragment: 12 residues whose detector gives the right amino acid a probability of 0.3 (the rest spread at random), aligned by structor_trace.viterbi to a random 150-residue sequence. The best end position, the score and the margin are those align() reports; the dotted line is the placement gate t_min.


**Without a sequence.** The fragments are not aligned. Each residue is named by the second stage's most likely type and
marked as a network guess, or named ALA; the chains are numbered in trace order. A guessed name says what the density
looks like, not what the protein is.

<details><summary><code>celeris.structor_trace.viterbi</code> · celeris/structor_trace.py:143 · 40 lines</summary>

```python
def viterbi(lo, ca, seq_idx, P: RegisterParams, em=None):
    """Best score per end position of fragment rows lo (L, 20) aligned to seq_idx (M,), and a traceback."""
    L, M = len(lo), len(seq_idx)
    if em is None:
        em = np.where(seq_idx[None, :] >= 0, lo[:, np.maximum(seq_idx, 0)], 0.0)
    V = np.full((L, M), NEG)
    bp = np.full((L, M), -1, np.int64)
    V[0] = em[0]
    ar = np.arange(M)
    for k in range(1, L):
        cand = np.full(M, -P.ins * k)
        arg = np.full(M, -1, np.int64)
        for dk in range(1, min(MAX_INS + 1, k) + 1):
            prev = V[k - dk] - P.ins * (dk - 1)
            dd = float(np.linalg.norm(ca[k] - ca[k - dk]))
            smin = max(0, int(np.ceil((dd - 1.0) / 3.8)) - 1)
            for sk in range(smin, P.max_skip + 1):
                if 1 + sk >= M:
                    break
                sh = np.full(M, NEG)
                sh[1 + sk:] = prev[: M - 1 - sk] - (0.0 if sk == 0 else P.dele_open + P.dele * sk)
                bt = sh > cand
                cand = np.where(bt, sh, cand)
                arg = np.where(bt, (k - dk) * M + ar - 1 - sk, arg)
        V[k] = cand + em[k]
        bp[k] = arg
    tail = P.ins * (L - 1 - np.arange(L))[:, None]
    W = V - tail
    endk = W.argmax(0)
    endv = W[endk, ar]

    def trace(j):
        path = -np.ones(L, np.int64)
        cur = int(endk[j]) * M + j
        while cur >= 0:
            kk, jj = divmod(int(cur), M)
            path[kk] = jj
            cur = int(bp[kk, jj])
        return path
    return endv, trace
```

</details>

[celeris/structor_trace.py lines 143-182 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/structor_trace.py#L143-L182)

<details><summary><code>celeris.structor_trace.align</code> · celeris/structor_trace.py:208 · 20 lines</summary>

```python
def align(lo, ca, seqs_idx, P: RegisterParams, fwd_prior=True, ems=None):
    """Best placement of one fragment: dict(score, ent, rev, path (sequence 0-based positions, -1 inserted), margin)."""
    L = len(lo)
    alts = _alts(lo, ca, seqs_idx, P, fwd_prior, ems)
    if not alts:
        return None
    sc, ent, rev, j0, tr, _ = alts[0]
    second = -np.inf
    same = _same_seq(seqs_idx, ent)
    for s2, e2, r2, j2, _, ev in alts:
        if e2 in same and r2 == rev:
            far = np.abs(np.arange(len(ev)) - j0) > max(L // 2, 2)
            if far.any():
                second = max(second, float(ev[far].max()))
        else:
            second = max(second, s2)
    path = tr(j0)
    if rev:
        path = path[::-1]
    return dict(score=sc, ent=ent, rev=rev, path=path, margin=sc - second if np.isfinite(second) else 99.0)
```

</details>

[celeris/structor_trace.py lines 208-227 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/structor_trace.py#L208-L227)

## Pruning, backbone and refinement

**Pruning.** A fragment is kept when any of its residues is placed in a sequence, or when it has at least `min_len`
residues with a mean score (the second stage's keep probability) of at least `min_score`. The rule in the weight file
(`min_len` 3, `min_score` 0) was chosen on the 25 validation maps among lengths 0 to 30 and mean scores 0 to 0.6. It
removes only pieces of one or two residues that are placed in no sequence, so the residues placed in the sequence do
not change; it trades recall of such pieces for precision. Most of what is removed is density the deposited model does
not explain - detergent, lipids, ligands, unmodelled tails - but not all of it: on a map at 3.72 Å more than a
quarter of the pruned residues lie within 3 Å of a deposited C-alpha (Figure 3, left).

**Backbone.** For each link between consecutive residues of a chain whose C-alphas are 2.8 - 4.5 Å apart, the
peptide's C, N and O atoms are placed from ideal trans geometry (Engh & Huber bond lengths and angles) in a plane
through both C-alphas, turned about the C-alpha to C-alpha axis in 5° steps to the angle $\theta$ that minimises
$\Vert C(\theta) - \hat{C} \Vert^2 + \Vert N(\theta) - \hat{N} \Vert^2$, the distance to the second stage's moved C and N.
Chain ends keep the predicted atoms; each residue gets a C-beta by the standard tetrahedral construction. The C-alphas
stay where the trace put them.

**Refinement.** The built model is refined with [[RefineModel: real-space refinement of an atomic model|refinemodel]]'s real-space refinement (no rotamer search, no B
factors), side chains are built from a rotamer library where a held-out half-map test supports them (others stay
truncated), and the model is refined again with rotamers and one B factor per residue.

<details><summary><code>celeris.structor_trace.prune</code> · celeris/structor_trace.py:343 · 12 lines</summary>

```python
def prune(frags, lab, score, min_len: int, min_score: float):
    """(kept, dropped) fragments: kept = any residue placed in a sequence, or at least min_len residues with a mean
    score of at least min_score."""
    kept, dropped = [], []
    lab, score = np.asarray(lab), np.asarray(score)
    for f in frags:
        f = list(f)
        if (lab[f] > 0).any() or (len(f) >= min_len and float(np.mean(score[f])) >= min_score):
            kept.append(f)
        else:
            dropped.append(f)
    return kept, dropped
```

</details>

[celeris/structor_trace.py lines 343-354 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/structor_trace.py#L343-L354)

<details><summary><code>celeris.structor_trace.peptide</code> · celeris/structor_trace.py:575 · 20 lines</summary>

```python
def peptide(ca_i, ca_j, c_pred, n_pred):
    """Ideal C_i, N_j, O_i for the peptide CA_i -> CA_j, turned about the CA - CA axis to fit the predicted C / N."""
    x = _unit(ca_j - ca_i)
    ref = c_pred - ca_i
    ref = ref - (ref @ x) * x
    if np.linalg.norm(ref) < 1e-3:
        ref = np.cross(x, [0.0, 0.0, 1.0]) if abs(x[2]) < 0.9 else np.cross(x, [0.0, 1.0, 0.0])
    y0 = _unit(ref)
    z0 = np.cross(x, y0)
    best = None
    for th in np.radians(np.arange(0, 360, 5)):
        y = np.cos(th) * y0 + np.sin(th) * z0
        cc = ca_i + C_LOC[0] * x + C_LOC[1] * y
        nn = ca_j + (N_LOC[0] - D_IDEAL) * x + N_LOC[1] * y
        e = np.sum((cc - c_pred) ** 2) + np.sum((nn - n_pred) ** 2)
        if best is None or e < best[0]:
            best = (e, cc, nn)
    _, cc, nn = best
    o = cc - B_C_O * _unit(_unit(ca_i - cc) + _unit(nn - cc))
    return cc, nn, o
```

</details>

[celeris/structor_trace.py lines 575-594 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/structor_trace.py#L575-L594)

<details><summary><code>celeris.structor.finish</code> · celeris/structor.py:748 · 40 lines</summary>

```python
def finish(m, vol, apix: float, res: float, half1=None, half2=None, origin=(0.0, 0.0, 0.0), side_chains: bool = True,
           iters: int = 100, on_level=None, log=print, extra=None, extra2="same", refine_kw=None, dev=None) -> dict:
    """refine_model (no rotamers, no B) -> side chains (sidechains.build_side_chains) -> refine_model (rotamers, B);
    on_level(label, model, xyz) after every blur level. extra: refine_model's
    extra restraints in the first refinement and, with extra2 "same", in the second too (else extra2 there; None:
    none); refine_kw: further refine_model arguments for both (a start model: structor_start.finish_options); dev: the
    device of all three (None: each one's default, the GPU when there is one)."""
    from . import modelrefine as mr
    from . import progress
    from . import sidechains as sc
    out = dict(stages={})
    hook = (lambda tag: (lambda info, mm, x: on_level(f"{tag} · level {info['level'] + 1} of {info['of']} "
                                                      f"({info['res']:.1f} Å)", mm, x))) if on_level else (lambda tag: None)
    progress.stage("refine")
    ex = {} if extra is None else dict(extra=extra)
    kw = dict(refine_kw or {})
    if dev is not None:
        kw["device"] = dev
    e2 = extra if isinstance(extra2, str) and extra2 == "same" else extra2
    ex2 = {} if e2 is None else dict(extra=e2)
    r1 = mr.refine_model(m, vol, apix, res, origin_a=origin, rotamers=False, adp=False, iters=iters, log=log,
                         on_level=hook("refinement 1"), **ex, **kw)
    m1 = r1["model"]
    out["stages"]["refine1"] = r1["summary"]
    if side_chains:
        progress.stage("side_chains")
        on = {} if dev is None else dict(device=dev, work_device=os.environ.get("CELERIS_SC_DEVICE") or dev)
        s = sc.build_side_chains(m1, vol, apix, origin, res, half1, half2, log=log, **on)   # (CELERIS_SC_DEVICE still wins)
        m1 = s["model"]
        out["stages"]["side_chains"] = s["summary"]
        out["side_chains_model"] = m1
        if on_level is not None:
            on_level("side chains placed", m1, None)
        progress.stage("refine2")
        r2 = mr.refine_model(m1, vol, apix, res, origin_a=origin, rotamers=True, adp=True, iters=iters, log=log,
                             on_level=hook("refinement 2"), **ex2, **kw)
        m1 = r2["model"]
        out["stages"]["refine2"] = r2["summary"]
    out["model"] = m1
    return out
```

</details>

[celeris/structor.py lines 748-787 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/structor.py#L748-L787)

## A worked example on two public maps

Both maps were built by Structor with the shipped weights and their sequences given (one protein entity each), with
their half maps, on one RTX 4500 Ada GPU: EMD-36723 at 2.45 Å (box 256 at 1.064 Å, PDB 8JY8, 312 residues
per copy) and EMD-42797 at 3.72 Å (box 384 at 0.85 Å, PDB 8UYA, 904 residues per copy). Neither map was used in
training; both are validation maps. Scores against the deposited model: recall = deposited C-alphas with a built
C-alpha within 3 Å (one to one), precision = built C-alphas within 3 Å of a deposited one, chained = deposited residues
in runs of at least three built residues joined by right links, sequence coverage = deposited residues placed at the
right sequence position (any copy; strict: also the right copy). CC_mask, mean Q-score, Ramachandran statistics and
clashscore are those of Celeris's own validation ([[ModelValidate: how well an atomic model explains a map|modelvalidate]]).

| | EMD-36723 (2.45 Å) | EMD-42797 (3.72 Å) |
|---|---|---|
| C-alpha candidates / used by the second stage | 1538 / 1137 | 3051 / 1933 |
| fragments kept / pruned (residues pruned) | 22 / 82 (84) | 28 / 198 (198) |
| residues in the model, chains | 1053, 17 | 1735, 21 |
| residues placed in the sequence, copies found | 972, 6 | 1688, 3 |
| recall within 3 Å / precision within 3 Å | 0.992 / 0.912 | 0.958 / 0.992 |
| chained | 0.992 | 0.937 |
| sequence coverage, any copy / strict | 0.992 / 0.744 | 0.913 / 0.868 |
| side chains built (others kept truncated) | 647 (91) | 862 (572) |
| CC_mask / mean Q-score of the refined model | 0.799 / 0.621 | 0.866 / 0.493 |
| Ramachandran favoured / outliers, clashscore | 98.2 % / 0.2 %, 1.8 | 97.2 % / 0.2 %, 4.2 |
| time: detector / second stage and register / refinement and side chains | 5.5 s / 0.9 s / 67 s (75 s in all) | 10.0 s / 1.5 s / 79 s (93 s in all) |

The job writes one model per step: structor_trace.cif (C-alphas, B = 100 x the keep score), structor_pruned.cif (the
pruned fragments, chain Z), structor_built.cif (backbone and C-beta, not refined) and fitted.cif (refined). Figure 2
shows the model of both maps in a slab. On EMD-36723 the residues that are traced but placed in no sequence (poly-Ala)
and most pruned fragments lie in a ring of density around the protein that the deposited model does not cover: of its
84 pruned residues, 2 lie within 3 Å of a deposited C-alpha. On EMD-42797, 56 of 198 pruned residues do (the runs of
Figures 2 and 3). At 3.72 Å, 1688 of the 1735 built residues are placed in the sequence; of the 1681 placed residues within 3 Å of a deposited C-alpha, 1640 (97.6 %) are at the right sequence position in some copy and 1559 (92.7 %) also in the right copy. Figure 3 shows what the keep
score means and how the refined model's Q-score runs along a chain. Almost all of the time is the refinement; the
networks and the discrete steps take seconds.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/map-to-model-trace.png"><img src="figures/map-to-model-trace.light.png" alt="Figure 2" width="100%"></picture>

*Figure 2.* A 24 Å slab of each map (maximum along z) with the deposited C-alphas (grey), the refined Structor model's C-alphas placed in the sequence (blue) or left as poly-Ala (green), and the pruned fragments (crosses). EMD-36723 at 2.45 Å and EMD-42797 at 3.72 Å, sequences given, shipped weights.


<picture><source media="(prefers-color-scheme: dark)" srcset="figures/map-to-model-residues.svg"><img src="figures/map-to-model-residues.light.svg" alt="Figure 3" width="100%"></picture>

*Figure 3.* Left: the share of C-alphas within 3 Å of a deposited C-alpha by keep score (the second stage's keep probability), for the kept trace (filled) and the pruned fragments (open), score bins with at least 5 residues. Right: the Q-score of each refined residue along chain A. Same maps and runs as Figure 2.


## Half maps and validation

**FSC_work and FSC_free.** A model built and refined against half map 1 alone and scored against half map 2 shows
overfitting as a work FSC above the free one ([[ModelValidate: how well an atomic model explains a map|modelvalidate]]'s `work_half`). The comparison of Structor's and
ModelAngelo's models on the held-out test maps is in the record
records/benchmarks/structor-sealed-test.md.

**Half-map agreement as a node score (not used).** The detector was run on each half map (given the full map's radial
amplitude spectrum), and each full-map candidate was scored by the weaker of its two half-map agreements (the score of
the nearest half-map candidate within 1.5 Å). As a node score this was worse than the full map's own score: at
whole-map precision 0.7, recall within 3 Å fell from 0.909 to 0.779 (25 validation maps). Half maps are used only for
side chains and for the report.

## Buildability of a map

The mean detector score of a map's trace is a cheap measure that needs no model. Whether it orders different versions
of the same data as a deposited model does was measured on 24 validation and training-side entries with half maps, each
in five versions: the deposited map, half map 1, the FSC-weighted average of the halves, its density-modified map
([[DensityModify: half-map density modification|densitymodify]]), and the deposited map low-passed to 1.5 times its resolution. For every pair of versions of one
entry, the trace's mean score and the deposited model's map-model FSC 0.5 put the pair in the same order in 85.5 % of
200 pairs; against the deposited model's mean Q-score 75.4 % of 240 pairs, against its CC_mask 62.5 % of 240 pairs
(median Spearman correlation over entries 0.82 with the map-model FSC). The detector was trained on deposited, mostly
sharpened maps, so a half map or an unsharpened average lies outside its training distribution, and a lower score there
mixes missing information with that shift. This is a measurement of agreement, not a judgement of any one map.

## Comparison with ModelAngelo

Structor and ModelAngelo 1.0.13 (Jamali et al. 2024) are compared on the 40 held-out test maps (EMDB entries released
from June 2025 on, sharing no 30 % sequence-identity cluster with the training entries), with the map, its half maps
and the sequences given to both, and ModelAngelo's models scored as written and after the same refinement as
Structor's. The protocol, fixed before the run, and the results are in the record
records/benchmarks/structor-sealed-test.md.

## Register prior from a sequence-design network (inactive in this version)

Nothing in this section affects a build in this version. The weight file's settings name the builder (`stage2`); a later model would come as a
new weight file with its own builder, so a model is always built with the networks and settings it was evaluated with.

**ProteinMPNN as a register prior.** ProteinMPNN (Dauparas et al. 2022, MIT licence, frozen, no sequence given) reads a
decoded fragment's backbone and gives per-position amino-acid probabilities; the register's emission becomes
$e_k(a) + w_m (\log p_{MPNN,k}(a) - \log b_a)$. On fragments matched to the deposited chains (25 validation maps), with
a gate per resolution band chosen for register accuracy of at least 0.90 in that band, the C-alpha-only model at
$w_m$ = 0.75 raised the share of residues placed right in the 3.5 - 4.5 Å band from 0.267 to 0.382 (> 4.5 Å: 0.129
to 0.181; < 3 Å: 0.977 to 0.980), and the sequence-free type accuracy from 0.432 to 0.496. The full-backbone model
did better on these fragments (0.446 in the 3.5 - 4.5 Å band) but needs N, C and O positions that decoded fragments
below 3.5 Å do not have reliably.

The same network was then measured on whole decoded traces, with the published C-alpha weights as a reference that
does not ship with Celeris: its log-odds entered the register's emission with $w_m$ = 0.5 and the sequence-free names
(the most likely type under the map evidence times the profile). On the 25 validation maps, at the register's own
gates, the share of matched residues placed with the right type rose from 0.670 to 0.677 (paired bootstrap over maps,
95 % interval +0.003 to +0.013) with the accuracy of the placed residues unchanged at 0.976; in the 3.5 - 4.5 Å band it
rose from 0.171 to 0.188 while that band's accuracy fell from 0.878 to 0.860, and the sequence-free type accuracy rose
from 0.434 to 0.466. The gains on decoded traces are smaller than on the matched fragments above, whose chains are
longer and unbroken. Structor's setting `mpnn` runs this architecture (`structor_mpnn`, in blocks: 0.01 - 0.7 s and 0.2 -
3.3 GiB on a GPU for 870 - 30,302 traced residues) with weights trained for Celeris; no such weight file ships with this version, and without one the setting has no
effect.

## Prior art

- **Terwilliger et al. 2018** (phenix.map_to_model): automatic map interpretation of 476 maps at 4.5 Å or better; the
  median fraction of deposited residues reproduced was 71 % at 3 Å or better and 47 % at worse resolution.
- **DeepTracer** (Pfab et al. 2021): a deep network predicts atom positions and amino-acid types on the map's voxels,
  and chains are traced from them; on the same 476 maps, residue coverage rose by over 30 % over the method above.
- **EMBuild** (He et al. 2022): builds complexes from 4 - 8 Å maps by fitting predicted chain structures (AlphaFold) on a
  main-chain probability map from a convolutional network, with semi-flexible refinement and graph-based assembly.
- **EMReady** (He et al. 2023): a map post-processing network; automatic model building is used to compare processed
  versions of the same map, the idea behind the buildability measurement above.
- **ModelAngelo** (Jamali et al. 2024): a graph network over residues that combines the map, the sequence and structure,
  with an HMM sequence search; for proteins its models are of similar quality to those built by experts. Its protein
  completeness is reported by local resolution; the share of correctly built sequence that falls from about 80 % to
  about 20 % between the best and the worst map regions refers to nucleotides, not to protein.
- **Cryo2Struct** (Giri and Cheng 2024): a 3D transformer on the voxels for atoms and amino-acid types, then a hidden
  Markov model that connects the predicted atoms and aligns the sequence.
- **EMSequenceFinder** (Mondal et al. 2025): assigns the sequence to traced backbone fragments with a density network
  and a secondary-structure prior; the correct sequence ranks first for 77.8 % of 58,044 helix and strand fragments.
- **CryoAtom** (Su et al. 2026): a trunk adapted from AlphaFold2's architecture, with local attention and a 3D rotary position embedding,
  reported to build more complete models than ModelAngelo at lower resolution requirements.

Structor shares the overall plan with these methods - a voxel network for C-alphas and types, a graph over residues,
an HMM against the sequence - and differs in keeping each step separate, measured and visible, and in the size of its
networks (7.4 million parameters: detector 5.9 million, second stage 0.46 million, the linker of the hand check 0.96
million).

## Settings stored with the weights

| Setting | Value | What it changes |
|---|---|---|
| `builder` | `stage2` | The tracing step: the second-stage graph network of the weight file. |
| `thr` | 0.05 | Lowest heat-map value of a candidate (also the second stage's training floor). |
| `cut` | 0.04 | Lowest keep probability of a candidate that is linked (node precision 0.8 on the validation maps). |
| `u` | 0.75 | End bias: a larger value makes open ends dearer and fragments longer. |
| `halo` | 24 | Context voxels on each side of a detector tile. |
| `prune` | `min_len` 3, `min_score` 0 | Unplaced fragments shorter than this are set aside. |
| register | `ins` 3, `dele` 1, `dele_open` 2, `max_skip` 6, `rev` 2, `t_min` 5, `m_min` 2 | Gap costs, direction cost and placement gates. |
| `regroup` | on | The copies of each sequence assembled again by spatial continuity on the finished model (names only). |

The hand check uses the first-stage linker held in the same file with its own values, fixed in the code
(`structor.HAND_LINKER`): candidates with a detector score of at least 0.125 and the end bias $u$ = 2. Every value was
chosen on the 25 validation maps.

## Reading the results

- **The stage models.** The trace shows what the detector and the second stage kept and linked; the pruned fragments
  show what was set aside. A residue present in the trace but missing from the refined model was not removed by
  refinement: compare the files.
- **Per residue** (structor_residues.csv): the score (column `detector_score`: the second stage's keep probability),
  the probability of the residue's named type, and how it was named (sequence, network guess, poly-Ala). Figure 3 (left) shows how the score relates to being near a deposited
  residue on two maps; the relation depends on the map.
- **Q-score and CC_mask** come from [[ModelValidate: how well an atomic model explains a map|modelvalidate]]; a placed residue whose named type has a probability near zero is
  a register to check.

## Pitfalls

- **Wrong registers where the local resolution is worse than 3.5 Å.** On EMD-42797, 41 of the 1681 placed residues
  within 3 Å of a deposited C-alpha (2.4 %) sit at a wrong sequence position, and where the local resolution is
  4 - 5 Å, 13 of 26 do; the margin gate does not catch every such case.
- **Pruning removes real residues on weaker maps** and keeps junk on maps with strong unmodelled density (Figure 3).
- **Below 4 Å** chains break into pieces of a few residues, and few can be placed.
- **Nucleic acids, glycans and ligands** are not built; the detector's phosphorus channel is not used.

## References

1. Ronneberger O, Fischer P, Brox T (2015) U-Net: Convolutional Networks for Biomedical Image Segmentation. *Medical Image Computing and Computer-Assisted Intervention - MICCAI 2015, Lecture Notes in Computer Science*, 234-241. [doi:10.1007/978-3-319-24574-4_28](https://doi.org/10.1007/978-3-319-24574-4_28)
2. Kuhn HW (1955) The Hungarian method for the assignment problem. *Naval Research Logistics Quarterly* 2:83-97. [doi:10.1002/nav.3800020109](https://doi.org/10.1002/nav.3800020109)
3. Gotoh O (1982) An improved algorithm for matching biological sequences. *Journal of Molecular Biology* 162:705-708. [doi:10.1016/0022-2836(82)90398-9](https://doi.org/10.1016/0022-2836(82)90398-9)
4. Engh RA, Huber R (2006) Structure quality and target parameters. *International Tables for Crystallography* F:382-392. [doi:10.1107/97809553602060000695](https://doi.org/10.1107/97809553602060000695)
5. Afonine PV, Poon BK, Read RJ, Sobolev OV, Terwilliger TC, Urzhumtsev A, Adams PD (2018) Real-space refinement in PHENIX for cryo-EM and crystallography. *Acta Crystallographica Section D* 74:531-544. [doi:10.1107/S2059798318006551](https://doi.org/10.1107/S2059798318006551)
6. Pintilie G, Zhang K, Su Z, Li S, Schmid MF, Chiu W (2020) Measurement of atom resolvability in cryo-EM maps with Q-scores. *Nature Methods* 17:328-334. [doi:10.1038/s41592-020-0731-1](https://doi.org/10.1038/s41592-020-0731-1)
7. Jumper J, Evans R, Pritzel A, Green T, Figurnov M, Ronneberger O, Tunyasuvunakool K, Bates R, Žídek A, Potapenko A, et al. (2021) Highly accurate protein structure prediction with AlphaFold. *Nature* 596:583-589. [doi:10.1038/s41586-021-03819-2](https://doi.org/10.1038/s41586-021-03819-2)
8. Dauparas J, Anishchenko I, Bennett N, Bai H, Ragotte RJ, Milles LF, Wicky BIM, Courbet A, de Haas RJ, Bethel N, et al. (2022) Robust deep learning-based protein sequence design using ProteinMPNN. *Science* 378:49-56. [doi:10.1126/science.add2187](https://doi.org/10.1126/science.add2187)
9. Terwilliger TC, Adams PD, Afonine PV, Sobolev OV (2018) A fully automatic method yielding initial models from high-resolution cryo-electron microscopy maps. *Nature Methods* 15:905-908. [doi:10.1038/s41592-018-0173-1](https://doi.org/10.1038/s41592-018-0173-1)
10. Pfab J, Phan NM, Si D (2021) DeepTracer for fast de novo cryo-EM protein structure modeling and special studies on CoV-related complexes. *Proceedings of the National Academy of Sciences* 118:e2017525118. [doi:10.1073/pnas.2017525118](https://doi.org/10.1073/pnas.2017525118)
11. He J, Lin P, Chen J, Cao H, Huang SY (2022) Model building of protein complexes from intermediate-resolution cryo-EM maps with deep learning-guided automatic assembly. *Nature Communications* 13:4066. [doi:10.1038/s41467-022-31748-9](https://doi.org/10.1038/s41467-022-31748-9)
12. He J, Li T, Huang SY (2023) Improvement of cryo-EM maps by simultaneous local and non-local deep learning. *Nature Communications* 14:3217. [doi:10.1038/s41467-023-39031-1](https://doi.org/10.1038/s41467-023-39031-1)
13. Jamali K, Käll L, Zhang R, Brown A, Kimanius D, Scheres SHW (2024) Automated model building and protein identification in cryo-EM maps. *Nature* 628:450-457. [doi:10.1038/s41586-024-07215-4](https://doi.org/10.1038/s41586-024-07215-4)
14. Giri N, Cheng J (2024) De novo atomic protein structure modeling for cryoEM density maps using 3D transformer and HMM. *Nature Communications* 15:5511. [doi:10.1038/s41467-024-49647-6](https://doi.org/10.1038/s41467-024-49647-6)
15. Mondal D, Kumar V, Satler T, Ramachandran R, Saltzberg D, Chemmama I, Pilla KB, Echeverria I, Webb BM, Gupta M, et al. (2025) Recognizing amino acid sidechains in a medium-resolution cryo-electron density map. *Protein Science* 34:e70217. [doi:10.1002/pro.70217](https://doi.org/10.1002/pro.70217)
16. Su B, Huang K, Peng Z, Amunts A, Yang J (2026) CryoAtom improves model building for cryo-EM. *Nature Structural & Molecular Biology* 33:351-361. [doi:10.1038/s41594-025-01713-3](https://doi.org/10.1038/s41594-025-01713-3)
