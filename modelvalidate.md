# ModelValidate: how well an atomic model explains a map

## In plain words

An atomic model is a claim about where every atom of a protein is. Before you believe it or publish it, the claim
should be checked.

This step asks two questions. Does the model fit the map, as a whole and in every small part? And does it make sense
as chemistry, with bonds of the right length and no atoms inside each other? You need both. A model can fit well
because it was pressed into the noise, and it can have perfect chemistry while sitting in the wrong place. The report
shows you which parts to look at again.

## The problem

An atomic model built into a cryo-EM map is a hypothesis: a list of atoms that should, together, account for the
density. Two questions decide whether to trust it. Does the model agree with the map, at which resolution, in which
residues, and is it fitted to the map's noise? And is the model chemically sensible on its own: bond lengths and
angles, backbone conformations, side-chain conformations, atoms that do not overlap? A map and a model are different
kinds of object, a grid of densities and a list of atoms, so the first question needs the model turned into a map on
the same grid. *Map vs model validation* (job type ModelValidate) answers both questions for a model (a PDB entry, a
file, or the model of a Fit model or Refine model job) and a map with, when the map job has them, its half maps. Most
metrics follow published definitions; where a reference program defines a metric, the page says how closely Celeris
reproduces it. The scores of models built from the map alone, and the half-map test of their overfitting, are on
[[From a map to a protein model: how Structor is built|map-to-model]].

## The idea in simple terms

Think of the model as a tracing laid over a photograph. To judge the tracing, one draws from it the photograph it
predicts and compares the two: over the whole picture and detail by detail (the Fourier shell correlation), region by
region (real-space correlations), and point by point, asking whether each traced atom sits on a sharp, atom-shaped
blob (the Q-score). Separately one checks that the tracing obeys the rules of drawing: chemistry says which bond
lengths, angles and backbone shapes occur in real proteins, and a model that breaks them has probably been forced into
density that belongs to something else.

The picture leaves out that both comparisons can be fooled. A model refined against a map also fits that map's
noise, so a good agreement is not proof of a correct model; and a model held by restraints to ideal geometry passes
the geometry checks whatever its placement. The sections below give the measures that detect each case: the half-map
work / free test for the first, density-based measures (Q-score, EMRinger) and independent backbone checks (CaBLAM,
Rama-Z) for the second.

## The model

**The model map.** Each atom contributes the five-Gaussian approximation of its electron scattering factor (Peng et
al. 1996), $f(s) = \sum_i a_i \exp(-b_i s^2)$, with $s = \sin\theta / \lambda$ in Å⁻¹. With the atom's B-factor $B$
(Å²), its occupancy $q$ and a small uniform blur $b_{add} = 10\,\mathrm{apix}^2$ that keeps the narrowest Gaussians
sampled on a grid of pixel size apix (Å), the density at distance $r$ (Å) from the atom is

$$\rho(r) = q \sum_{i=1}^{5} a_i \left(\frac{4\pi}{b_i + B'}\right)^{3/2} \exp\left(-\frac{4\pi^2 r^2}{b_i + B'}\right), \qquad B' = B + b_{add}$$

A uniform blur multiplies every Fourier shell by one factor, so it does not change an FSC. Celeris carries the
coefficients of 23 elements; any other element is drawn as carbon, and the job warns that the map near such atoms is
wrong in scale. The model is placed on the map's grid by voxel $= (x - \mathrm{origin}) / \mathrm{apix}$, with the
origin from the map file's header. [[ModelMap: a map computed from an atomic model|modelmap]] writes the same model map as a job of its own.

**The map-model FSC.** The Fourier shell correlation ([[Resolution: the Fourier shell correlation|fsc]]) of the map and the model map says up to which
resolution the model's features are present in the data. It is computed without a mask and inside a soft **model
mask**: with $D$ the distance of a voxel to the nearest atom, $R$ = `mask_radius_a` and an edge of $w$ = 3 Å,

$$M = \frac{1}{2} + \frac{1}{2}\cos\left(\pi\,\frac{\min(\max(D - R, 0), w)}{w}\right)$$

which is 1 within $R$ of an atom and 0 beyond $R + w$. Before masking, each map's solvent level (the median of its
voxels where $M = 0$) is subtracted: a constant left in the map would add the transform of the mask itself, which
correlates with the model map's envelope at low resolution. The report reads the crossings at 0.5, the usual
threshold for a map against a model, and at 0.143, with the shell rule of the FSC page. If the model were perfect,
the FSC it could reach is set by the map's noise. From the half-map FSC $F_h$ in the same mask, the expected curve is
the full map's correlation with the truth (Rosenthal and Henderson 2003):

$$\mathrm{FSC}_{expected} = \sqrt{\frac{2 F_h}{1 + F_h}}$$

A map-model FSC well below this curve at some resolution means that the model lacks something the map holds there.

**Work and free.** A model refined against one half map alone fits that half's noise. Its FSC against that half
($\mathrm{FSC}_{work}$) then stays above its FSC against the other half ($\mathrm{FSC}_{free}$), which it has never
seen. The report gives the mean of $\mathrm{FSC}_{work} - \mathrm{FSC}_{free}$ from the first shell up to the half
maps' masked 0.143 crossing. A model refined against the full map fits the noise of both halves alike, so for it the
difference says nothing: the test runs only when `work_half` is given or the model comes from a Refine model job with
`use_half` and the map's half maps are the ones that job refined against (another refinement's half maps are another
split of the particles: the model has seen neither alone), and otherwise the curves are shown as half 1 and half 2 against the model and the summary says "not
tested".

**Real-space correlations** (Afonine et al. 2018). For a set $S$ of voxels, the correlation of the map $\rho$ with the
model map $m$ is the Pearson coefficient

$$\mathrm{CC}_S = \frac{\sum_{v \in S} (\rho_v - \bar{\rho})(m_v - \bar{m})}{\sqrt{\sum_{v \in S} (\rho_v - \bar{\rho})^2} \; \sqrt{\sum_{v \in S} (m_v - \bar{m})^2}}$$

with the means taken over $S$. The model map here is the model's own structure factors cut sharply at the map's
resolution $d$: the five-Gaussian map with its blur $b_{add}$ divided out and every Fourier coefficient beyond $1/d$
set to zero. Four sets of voxels give four numbers:

- **CC_mask**: the model's molecular mask (Jiang and Brünger 1994), the voxels within the van der Waals radius plus
  1.1 Å of an atom centre, shrunk by removing every voxel within 0.9 Å of a voxel outside. It asks how well the
  density where the model has atoms matches.
- **CC_volume**: the $N$ voxels where the model map is highest, $N$ being the molecular mask's voxel count. It asks
  the same question in the model's own strongest region.
- **CC_peaks**: the union of the $N$ highest voxels of the map and the $N$ highest of the model map. It also counts
  strong density the model does not explain.
- **CC_box**: every voxel of the model's bounding box widened by 5 Å.

CC_volume, CC_peaks and CC_box are taken in that box, as phenix.map_model_cc boxes the map around the model first. Per
residue and per chain, the correlation is taken over the voxels within an atom radius $r_a$ of their own atoms: the
larger of $d$ and the first minimum of a carbon atom's image at resolution $d$ and the model's mean B, kept within
3 to 10 Å. The same region over the whole model is reported as `cc_mask_atom_radius`. A further number,
`cc_model_mask`, is the correlation inside the soft model mask with the unfiltered model map. On 150 deposited EMDB /
PDB pairs at 1.5 to 7 Å, CC_mask differed from phenix.map_model_cc 1.21.2 by $-0.001 \pm 0.002$ (benchmark record
docs/validation-agreement.md).

**Q-score** (Pintilie et al. 2020). The Q-score asks, atom by atom, whether the density around the atom has the shape
of an atom. For atom $j$ the map $u$ is read at its centre and on shells of radius $r = 0.1, 0.2, \ldots, 2.0$ Å, 32
directions each, leaving out points closer than $0.9\,r$ to another atom. The values are correlated, about their
weighted means, with a Gaussian of width $\sigma = 0.4$ Å at the same radii:

$$Q_j = \frac{\sum_p w_p (u_p - \bar{u})(g_p - \bar{g})}{\sqrt{\sum_p w_p (u_p - \bar{u})^2} \; \sqrt{\sum_p w_p (g_p - \bar{g})^2}}, \qquad g_p = \exp\left(-\frac{r_p^2}{2\sigma^2}\right)$$

The centre point has weight 8, and the valid points of each shell share a weight of at most 8, so a partly blocked
shell keeps its valid points with less weight. An atom with fewer than 6 valid points gets no score. A Q of 1 means a
perfect Gaussian peak at the atom, 0 no relation between the density and an atom there. Hydrogens are neither scored
nor used to block points, and waters are left out of the model's mean. A residue's Q is the mean of its atoms'. The
sampling differs from that of the MapQ program (which grows a spiral of points per shell until 8 are valid), and on
the 150 pairs above the mean Q was $0.007 \pm 0.003$ above the MapQ values of the wwPDB validation reports.

The Q-score expected of a well-fitted model at resolution $d$ (Å) is the curve that MapQ uses for $\sigma$ = 0.4 Å:

$$Q_{expected}(d) = -0.0016\, d^3 + 0.0434\, d^2 - 0.3956\, d + 1.3366 + 0.024$$

It reads 0.52 at 3 Å and 0.31 at 4.5 Å. The line Pintilie et al. (2020) published, $Q = 1.119 - 0.178\,d$, is for
$\sigma$ = 0.6 Å and reads higher at high resolution; Q-scores at different widths are not interchangeable. The curve
was fitted to maps of 1.5 to 5 Å; past 5 Å it flattens and past 13.6 Å turns negative, so the report grades the mean
Q, and flags residues more than 0.3 below the expected value as "low Q", only for maps of 1.5 to 5 Å.

**Atom inclusion.** The share of heavy atoms, waters left out, whose interpolated map value is at or above a contour
level: `contour` when given, the EMDB's recommended level for an imported EMDB map, otherwise the level at which the
map, within 8 Å of the model, encloses the model's volume at 1.23 Å³ per dalton. The local volume gives one subunit
in a map of many its own level.

**EMRinger** (Barad et al. 2015) tests whether the map shows side chains where the backbone says they should be,
without using the modelled side chains. For every residue with a gamma atom that is neither gamma-branched nor Pro
($L$ residues), the gamma atom is turned about the CA-CB bond through $\chi_1 = 0, 5, \ldots, 355°$ at the model's
bond length and angle, and the map is read there. The angle of the highest value is the residue's peak. Real side
chains prefer the staggered rotamers ($\chi_1$ near 60°, 180° and 300°), so in a map that resolves them the peaks
crowd there. Over 20 cutoffs $c_i$ between the mean of the scanned values and their maximum, with $n_i$ peaks above
$c_i$ of which $k_i$ are rotameric,

$$Z_i = \frac{k_i - p\,n_i}{\sqrt{p(1 - p)\,n_i}}, \qquad \mathrm{EMRinger} = \max_i \frac{10\,Z_i}{\sqrt{L}}, \qquad p = \frac{39}{72}$$

($p$ is the share of the 72 angles within 30° of a rotamer). The headline score counts a peak as rotameric with the
windows of the published scores and of phenix.emringer ($\chi_1$ in 35 to 90°, 155 to 210° or 275 to 330°), so that it
can be compared with them: on TRPV1 (PDB 3J5P in EMD-5778) it reads 0.564, published 0.56. The score with symmetric
windows of ±30° is reported beside it (`emringer_score_symmetric`).

**Backbone conformation: Ramachandran.** The backbone of residue $i$ has two free torsion angles, $\phi$ and $\psi$.
Steric clashes forbid most of the $(\phi, \psi)$ plane, and well-determined structures crowd into a few regions (helix,
strand, left-handed helix for Gly). Each residue's pair is looked up on the Top8000 percentile tables of the
Richardson laboratory (Williams et al. 2018) for its class (general, Ile / Val, Gly, residue before a Pro, trans-Pro,
cis-Pro): **favoured** at a percentile of at least 2 %, **allowed** down to 0.05 % (general) or 0.2 % (the other
classes), an **outlier** below, the cut-offs of Lovell et al. (2003) that MolProbity uses.

**Side-chain conformation: rotamers and C-beta.** Side chains, too, prefer a few combinations of their $\chi$ torsion
angles, the rotamers. Each side chain is looked up on the Top8000 rotamer tables (Hintze et al. 2016); below the
0.3rd percentile it is a **rotamer outlier**. The **C-beta deviation** is the distance of the modelled CB from the
position the backbone N, CA and C imply (built from the restraint library's CA-CB distance and N-CA-CB / C-CA-CB angles); 0.25 Å or more is an outlier
(Lovell et al. 2003), and 1 Å or more suggests an inverted CA.

**Bonds and angles.** Backbone and C-beta bonds and angles are compared with the targets of Engh and Huber (2006);
one more than 4 standard deviations off is an outlier. Also listed: cis peptides ($|\omega| < 30°$; cis-Pro apart),
twisted peptides, missing atoms, chain breaks, and RNA sugar puckers that disagree with the distance of the 3'
phosphate from the glycosidic bond (Chen et al. 2010; pucker ranges of Richardson et al. 2008).

**Clashes.** Two atoms that are not bonded cannot overlap much. The **clashscore** follows MolProbity's
definition (Word et al. 1999a, 1999b): hydrogens are placed as the Reduce program places them, contacts are scored by
the Probe program's rules, a pair overlapping by 0.4 Å or more counts as a clash (hydrogen bonds excepted), and the
score is clashes per 1000 atoms, hydrogens included. On 1,050 released cryo-EM models it differed from
phenix.molprobity 2.1 by $+0.004 \pm 0.125$; on 26 deposited entries (0.48 to 4.2 Å, X-ray and cryo-EM, every
conformer counted) it reads the wwPDB validation reports' clashscore with a correlation of 0.992, a median difference of
0.00 and a median absolute difference of 0.06, 23 of the 26 within 1.0 (`scripts/clashscore_vs_wwpdb.py`). Against
phenix.clashscore (Phenix 2.1-6048, which runs Reduce 4.16 and Probe 2.26) on 160 further cryo-EM entries (1.5 to 4.5 Å,
with nucleic acids, glycans, metals, waters and ligands among them) the two numbers, each at 2 decimals, differ by at
most 0.01 for 115 entries and by at most 0.1 for 155; the largest difference, 0.54, is a glycan residue whose chemical
component entry differs from the one in Reduce's dictionary. The clash pairs themselves agree: of 44,414 pairs, 78 are
found only here and 44 only by Probe on Reduce's hydrogens. The remaining differences come from the orientation chosen
for a hydroxyl or NH3+ group, or the tautomer chosen for a His, where Reduce's search differs from the one here
in its details (`scripts/hydrogen_check.py`). The summary's
score counts every conformer of a model with alternate conformers, as MolProbity does; the residue table counts the
conformer validated. This is the only number called a clashscore: the summary, the residue table, the problems list and
the editor's live numbers hold it. With `all_atom` off (a quick report) no hydrogens are placed and there is no
clashscore; the report then gives **heavy-atom contacts** under that name: heavy-atom pairs overlapping by 0.4 Å or
more with Probe's radii (O 1.40 Å, a carbonyl C 1.65 Å), pairs within three bonds left out (bonds from covalent radii,
Cordero et al. 2008), N / O pairs only below 2.2 Å, per 1000 heavy atoms. Most clashes involve a hydrogen, so this
count finds a part of them and is not compared with a clashscore. (A heavy-atom count with Bondi radii is not
used as a clash score: it counts the backbone O(i) to C(i+1) contact of tight turns, which MolProbity does not, and
its rank correlation with the wwPDB clashscore of the same 26 entries was 0.65.)

**Rama-Z** (Sobolev et al. 2020). A model can have few Ramachandran outliers and still an unlikely distribution as a
whole: too many residues in sparse regions, or too many exactly at the most populated points, as a model held there by
Ramachandran restraints has. Rama-Z measures how far the whole distribution is from that of very well-determined
structures. With $p_i$ the Top8000 percentile of residue $i$, in secondary structure $s$ (helix, strand or the rest,
from C-alpha distances; runs shorter than 4 residues count as loop):

$$t_i = \frac{p_i - \mu_s}{\sigma_s}, \qquad Z = \frac{\bar{t} - M}{\Sigma}$$

$\mu_s, \sigma_s$ are the mean and standard deviation of $p$ over the reference residues of that secondary structure,
$M, \Sigma$ those of a chain's mean $\bar{t}$ over the reference chains; the score is given for the whole model and
for its helix, strand and loop residues apart, with a jackknife uncertainty. The reference is Celeris's own: 697 X-ray
chains at 1.6 Å or better with R-free at most 0.21, one per 30 % sequence-identity cluster. $|Z| < 2$ is usual, 2 to
3 suspicious, above 3 unlikely. On 149 deposited models the whole-model Z correlated with phenix.rama_z at r = 0.969,
with a slope of 1.31: the two scales are related but not interchangeable.

**CaBLAM** (Williams et al. 2018; Prisant et al. 2020). At 3 to 4 Å the C-alpha trace is better determined than the
individual peptide orientations, and a peptide with its carbonyl turned the wrong way can still sit at a favoured
Ramachandran point. CaBLAM judges each carbonyl against the trace. For residue $i$, with residues $i-2$ to $i+2$
bonded in one chain, it takes two virtual C-alpha dihedrals and the carbonyl dihedral

$$\mu_{in} = \angle(C^\alpha_{i-2}, C^\alpha_{i-1}, C^\alpha_{i}, C^\alpha_{i+1}), \quad \mu_{out} = \angle(C^\alpha_{i-1}, C^\alpha_{i}, C^\alpha_{i+1}, C^\alpha_{i+2}), \quad \nu = \angle(O_{i-1}, X_{i-1}, X_{i}, O_{i})$$

($X_{i-1}$ is the point of the line $C^\alpha_{i-1} C^\alpha_{i}$ nearest $O_{i-1}$, $X_i$ that of
$C^\alpha_{i} C^\alpha_{i+1}$ nearest $O_i$) and the virtual angle $\theta$ at $C^\alpha_i$. A residue's CaBLAM level
is the share of reference residues of its class (Gly, Pro, the others) whose density in $(\mu_{in}, \mu_{out}, \nu)$
is lower than its own; its C-alpha level the same in $(\mu_{in}, \mu_{out}, \theta)$. Outlier below 1 %, disfavoured
below 5 %, C-alpha geometry outlier below 0.5 %, the published cut-offs. The reference densities are Celeris's own,
from 11,160 X-ray chains at 1.8 Å or better; on 150 deposited models the outlier share agreed with
phenix.cablam_validate within 0.5 percentage points for 91 %.

**Low-density stretches.** Per protein residue the report measures the backbone density relative to the model's
typical residue,

$$d_{rel} = \frac{\bar{\rho}_{bb} - \rho_{solv}}{\mathrm{median}(\bar{\rho}_{bb}) - \rho_{solv}}$$

with $\bar{\rho}_{bb}$ the mean map value at the residue's N, CA, C and O, $\rho_{solv}$ the median map value farther
than 6 Å from every atom, and the median over the model's protein residues. A run of at least five consecutive
residues with $d_{rel} < 0.2$ is a **low-density stretch**; a chain of at least 50 residues with a quarter or more of
them in stretches is flagged as possibly misplaced. Nothing is removed. A stretch can be a disordered loop, a part
absent from the sample, or a part of the model outside its density; a part placed into the wrong density reads as
supported and is not flagged.

**Disulfides.** Cysteine pairs recorded in the model file (mmCIF struct_conn, PDB SSBOND), and unrecorded pairs whose
SG atoms are close, are listed with their SG-SG distance (ideal 2.03 Å), both CB-SG-SG angles (ideal 104°), the
CB-SG-SG-CB torsion and the map at both SG atoms and between them.

## A worked example

The map-model FSC is easiest to understand on a case where the truth is known. The example below takes a public model
of bovine pancreatic trypsin inhibitor (BPTI, PDB 5PTI, 58 residues, 454 heavy atoms), simulates a map from it, and
compares the model with that map as the report does.

The simulated reconstruction is the model map of 5PTI at 0.7 Å per voxel in a 56 Å box, blurred by a further B-factor
of 40 Å², plus independent white noise in two half maps. Without a mask the half maps' FSC crosses 0.143 at 3.11 Å,
and the map-model FSC crosses 0.5 at the same 3.11 Å, as the relation $C = \sqrt{2F_h/(1+F_h)}$ predicts: a half-map
FSC of 0.143 corresponds to a correlation of 0.5 between the full map and the truth. In the model mask, which keeps
10 % of the box, most of the solvent noise is gone: the corrected half-map FSC crosses 0.143 at 2.33 Å, and the
map-model FSC of the correct model crosses 0.5 at 2.33 Å, on the expected curve (Figure 1).

The same map compared with the same model after every atom was moved at random by 0.6 Å (root mean square) shows what
coordinate errors do: the curve falls below the expected one from about 10 Å on and crosses 0.5 at 2.80 Å. Errors
of a fraction of an ångström are invisible at low resolution and dominate at high resolution, because a shift
$\delta$ multiplies a Fourier component of frequency $s$ by about $\exp(-2\pi^2 \delta^2 s^2 / 3)$ on average (the
same form as a B-factor, $B = 8\pi^2 \delta^2 / 3$).

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/model-map-fsc.svg"><img src="figures/model-map-fsc.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* Map-model FSC in the model mask of a simulated BPTI map (PDB 5PTI, 0.7 Å per voxel, half maps with independent noise). Blue: the model the map was made from. Orange: the same model with every atom moved at random by 0.6 Å rms. Dashed: the curve the half maps predict for a perfect model, $\sqrt{2F_h/(1+F_h)}$. Computed with `celeris.modelval.validate`.


## The algorithm

1. Read the model's first model and, in each residue with alternate conformers, the conformer of the highest mean
   occupancy (ties: the first label) with the atoms all conformers share. Read the map, its half maps, local
   resolution map and recommended contour from the map job (the class `cls`; the sharpened map with
   `use_sharpened`). If the model came from a fit into the mirrored map, mirror the map and its half maps too.
2. A structure prediction (recognised by a ModelCIF pLDDT record or an AlphaFold header, every B between 0 and 100)
   holds pLDDT in its B column. It is turned into B-factors as Oeffner et al. (2022) do, from the error estimate of
   Hiranuma et al. (2021): $\mathrm{rmsd} = 1.5\, e^{4(0.7 - \mathrm{pLDDT}/100)}$ Å and $B = 8\pi^2 \mathrm{rmsd}^2 / 3$,
   at most 300 Å² (pLDDT 90 gives 12 Å², 50 gives 294 Å²). Read as B, raw pLDDT would blur the most confident
   residues most.
3. Draw the model map and the soft model mask on the map's grid; compute the FSC of map and model (unmasked and
   masked), of each half map against the model, of the two half maps, and the expected curve.
4. Compute the Q-score of every atom.
5. Fix the map's resolution: `resolution_a`, else the map job's own, else the corrected FSC 0.143 of the half maps
   in the model mask. Without any of them nothing is graded against a resolution, and the correlations are computed
   at the masked map-model 0.5 crossing (that crossing measures the model's own fit and is never used as the map's
   resolution).
6. Low-pass the model map to that resolution and compute CC_mask, CC_volume, CC_peaks, CC_box, per chain and per
   residue.
7. Atom inclusion at the contour; B-factors against the local resolution (Spearman correlation per residue, when the
   map job has a local-resolution map).
8. Geometry (with `geometry`): Ramachandran, rotamers, C-beta, bonds and angles, clashes, Rama-Z, disulfides,
   low-density stretches, the all-atom clashscore. EMRinger and CaBLAM run always.
9. List the worst residues, first those with something wrong, then by Q. Check each chain against the project's
   sample sequences; with a `compare` input, set both reports side by side and give, per residue matched by chain,
   number and name, the change in Q and CC and what got worse.

## In the code

The model map: each atom's five Gaussians added into the voxels around it, out to where the widest term falls to
1/1000 of its peak.

<details><summary><code>celeris.modelval.model_map</code> · celeris/modelval.py:1669 · 39 lines</summary>

```python
def model_map(m: Model, n: int, apix: float, origin_a=(0.0, 0.0, 0.0), b_add: float | None = None,
              hydrogens: bool = True, dev=None) -> torch.Tensor:
    """The model's electron scattering density on an n^3 grid at apix (arrays z, y, x; voxel = (x - origin) / apix).
    b_add: uniform blur (A^2; None: 10 apix^2 so the narrowest Gaussians are sampled)."""
    dev = dev or _dev()
    keep = np.ones(len(m), bool) if hydrogens else ~np.isin(m.element, ("H", "D"))
    xyz = torch.as_tensor((m.xyz[keep] - np.asarray(origin_a)[None]) / apix, dtype=torch.float32, device=dev)
    a, bb = _coeffs(m.element[keep])
    b_add = 10.0 * apix * apix if b_add is None else b_add
    B = torch.as_tensor(np.clip(m.b[keep], 0, None)[:, None] + bb + b_add, dtype=torch.float32, device=dev)  # (n, 5)
    A = torch.as_tensor(a * m.occ[keep][:, None], dtype=torch.float32, device=dev) * (4 * math.pi / B) ** 1.5
    K = 4 * math.pi ** 2 / B                                                # exp(-K r^2), r in A
    vol = torch.zeros(n ** 3, device=dev)
    if not len(K):
        return vol.reshape(n, n, n)
    # each atom's neighbourhood: where its widest term falls to 1e-3 of its peak; atoms grouped by that radius in
    # voxels, so one atom at B 500 does not widen every other atom's cube (20k atoms at B 30 + one at 500 on the CPU:
    # 4.2 s with one radius for all, 0.4 s grouped)
    hs = torch.ceil(torch.sqrt(math.log(1e3) / K.min(1).values) / apix).long().clamp_(min=1)
    for h in torch.unique(hs).tolist():
        sel = torch.nonzero(hs == h).flatten()
        o = torch.arange(-h, h + 1, device=dev)
        L = len(o)
        sph = ((o[:, None, None] ** 2 + o[None, :, None] ** 2 + o[None, None, :] ** 2) <= (h + 1) ** 2)    # (z, y, x)
        per = max(1, int(5e6 // int(sph.sum())))                       # (~100 MB of temporaries per chunk)
        for i in range(0, len(sel), per):
            j = sel[i:i + per]
            p = xyz[j]
            base = torch.round(p).long()
            ia = base[:, None, :] + o[None, :, None]                    # (m, L, 3) voxel per axis
            d2 = ((o.float()[None, :, None] + (base.float() - p)[:, None, :]) * apix) ** 2   # (m, L, 3) A^2 per axis
            # exp(-K r^2) = the product of its three axes' factors: per atom and term 3 L exponentials, not L^3
            e = torch.exp(-K[j][:, :, None, None] * d2[:, None])         # (m, 5, L, 3)
            val = torch.einsum("mtz,mty,mtx->mzyx", e[..., 2] * A[j][:, :, None], e[..., 1], e[..., 0])
            ib = (ia >= 0) & (ia < n)
            ok = sph[None] & ib[:, :, None, None, 2] & ib[:, None, :, None, 1] & ib[:, None, None, :, 0]
            lin = (ia[:, :, None, None, 2] * n + ia[:, None, :, None, 1]) * n + ia[:, None, None, :, 0]
            vol.index_add_(0, lin[ok], val[ok])
    return vol.reshape(n, n, n)
```

</details>

[celeris/modelval.py lines 1669-1707 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelval.py#L1669-L1707)

The Q-scores. The variable `own` keeps the points with no other atom within $0.9\,r$, `w` holds the weights (the
centre `n_pts` times, each shell at most `n_pts`), and the weighted correlation is at the end.

<details><summary><code>celeris.modelval.q_scores</code> · celeris/modelval.py:1775 · 92 lines</summary>

```python
def q_scores(vol: torch.Tensor, m: Model, apix: float, origin_a=(0.0, 0.0, 0.0), sigma_a: float = 0.4,
             r_max: float = 2.0, n_r: int = 21, n_pts: int = 8, n_dir: int = 32, interp: str = "linear") -> np.ndarray:
    """Q-score per atom (Pintilie et al. 2020): correlation about the mean of the map on shells 0, 0.1 .. r_max A
    about the atom with a Gaussian of sigma_a (the atom's own value n_pts times for the centre); sphere points with
    another atom within 0.9 r are left out, as MapQ does. The sampling is NOT MapQ's: here every shell has
    the same n_dir Fibonacci directions, and the valid ones of a partly blocked shell are kept, weighted to at most n_pts
    in all (fewer than 6 points over all shells: NaN). MapQ (qscores.py Qscore) takes a Saff-Kuijlaars spiral of n_pts,
    n_pts + 2, ... up to n_pts + 98 points per shell until at least n_pts are valid, keeps all the valid ones of that
    spiral, and drops a shell where 50 tries never reach n_pts. Means agree within 0.01, per atom r ~0.9
    (per residue against the wwPDB reports: module docstring). sigma 0.4 A as the
    wwPDB runs MapQ. All on vol's device: a point at radius r from its atom can only be closer to another atom less
    than 2 r away, so each atom's points are tested against its neighbours within 2 r_max (scipy's query_pairs) instead
    of a nearest-atom query per point; the correlations are masked sums over the points (no loop over atoms). Same
    scores as the per-atom loop to 1e-5 (5A1A in EMD-2984, 34k atoms: 0.14 vs 2.35 s).
    interp: how the map is read on the shells - "linear" (trilinear, as MapQ: Chimera's interpolated_values) or
    "cubic" (Catmull-Rom tricubic: per-atom Q 25-50 % steadier under sub-voxel shifts of the model, every Q ~0.02
    higher than MapQ's).
    Hydrogens (H, D) are neither scored (NaN) nor in the exclusion set, as MapQ: with riding H the heavy atoms' shells
    lost points near their H and every H's own Q pulled q_mean down (-0.052 on a test model)."""
    from scipy.spatial import cKDTree
    import torch.nn.functional as F
    el = np.char.upper(np.char.strip(np.asarray(m.element).astype(str)))
    heavy = ~np.isin(el, ("H", "D"))
    if not heavy.all():
        out = np.full(len(el), np.nan, np.float32)
        if heavy.any():
            out[heavy] = q_scores(vol, subset(m, heavy), apix, origin_a, sigma_a, r_max, n_r, n_pts, n_dir, interp)
        return out
    dev = vol.device
    _require_cube(vol, "q_scores")
    n = vol.shape[0]
    xyz = np.asarray(m.xyz, np.float64) - np.asarray(origin_a)[None]
    rs = np.linspace(0, r_max, n_r)
    i = np.arange(n_dir) + 0.5                                             # Fibonacci sphere directions
    z = 1 - 2 * i / n_dir
    rr = np.sqrt(1 - z * z)
    ph = np.pi * (1 + 5 ** 0.5) * i
    dirs = np.stack([rr * np.cos(ph), rr * np.sin(ph), z], 1)
    off = np.concatenate([np.zeros((1, 3))] + [r * dirs for r in rs[1:]])  # (P, 3): the centre, then the shells
    rad = np.concatenate([[0.0]] + [np.full(n_dir, r) for r in rs[1:]])
    na, P = len(xyz), len(off)
    if na == 0:
        return np.zeros(0, np.float32)
    # neighbours within 2 r_max, per atom (padded with the atom itself, which never counts: its distance is the radius)
    pairs = cKDTree(xyz).query_pairs(2 * r_max, output_type="ndarray").astype(np.int64).reshape(-1, 2)
    src = np.concatenate([pairs[:, 0], pairs[:, 1]])
    dst = np.concatenate([pairs[:, 1], pairs[:, 0]])
    o = np.argsort(src, kind="stable")
    src, dst = src[o], dst[o]
    cnt = np.bincount(src, minlength=na)
    nn = max(1, int(cnt.max()) if len(cnt) else 1)
    slot = np.arange(len(src)) - np.repeat(np.cumsum(cnt) - cnt, cnt)
    nbr = np.repeat(np.arange(na)[:, None], nn, 1)
    nbr[src, slot] = dst
    wd = gpu.wide(dev)                                                     # (float32 on MPS)
    X = torch.as_tensor(xyz, dtype=wd, device=dev)
    nbr_t = torch.as_tensor(nbr, device=dev)
    off_t = torch.as_tensor(off, dtype=wd, device=dev)          # (P, 3)
    r2 = (off_t * off_t).sum(1)                                            # (P,) squared distance to the own atom
    off32, lim32 = off_t.float(), (-0.19 * r2).float()
    centre = torch.as_tensor(rad == 0, device=dev)
    ref = torch.exp(-torch.as_tensor(rad, dtype=wd, device=dev) ** 2 / (2 * sigma_a ** 2))   # (P,)
    out = torch.full((na,), float("nan"), dtype=wd, device=dev)
    per = max(1, min(int(4e6 // P), int(2e7 // (P * nn))))
    v5 = vol[None, None].float()
    for a0 in range(0, na, per):
        a = torch.arange(a0, min(na, a0 + per), device=dev)
        # (k, P): no other atom within 0.9 r (MapQ): |p - y|^2 = r^2 + (|rel|^2 - 2 off.rel) >= 0.81 r^2, in float32 (the
        # largest array here, k x P x nn; float64 took 3/4 of the time on a CPU: 4.8 -> s at 4 threads, 33k atoms). A padding
        # slot (the atom itself, rel 0) gives 0 >= -0.19 r^2: never blocks, as before
        rel = (X[nbr_t[a]] - X[a][:, None]).float()                        # (k, nn, 3) neighbours from the atom
        e = torch.baddbmm((rel * rel).sum(-1)[:, None], off32.expand(len(a), -1, -1), rel.transpose(1, 2), alpha=-2)
        own = (e.amin(-1) >= lim32[None]) | centre[None]
        del rel, e
        p = X[a][:, None] + off_t[None]                                    # (k, P, 3) A
        g = ((p / apix + 0.5) / n * 2 - 1).float().reshape(1, 1, 1, -1, 3)   # voxel centres at index + 0.5
        if interp == "cubic":
            u = _cubic(vol.float(), p / apix).to(wd)
        else:
            u = F.grid_sample(v5, g, align_corners=False).reshape(len(a), P).to(wd)
        o = own.to(wd)
        sh = o[:, 1:].reshape(len(a), n_r - 1, n_dir)
        cs = sh.sum(2, keepdim=True)
        w = torch.cat([torch.full((len(a), 1), float(n_pts), dtype=wd, device=dev),
                       (sh * (cs.clamp(max=n_pts) / cs.clamp_min(1))).reshape(len(a), -1)], 1)
        c = w.sum(1)
        x = u - (u * w).sum(1, keepdim=True) / c.clamp_min(1e-12)[:, None]
        y = ref[None] - (ref[None] * w).sum(1, keepdim=True) / c.clamp_min(1e-12)[:, None]
        den = torch.sqrt((w * x * x).sum(1)) * torch.sqrt((w * y * y).sum(1))
        q = (w * x * y).sum(1) / den.clamp_min(1e-300)
        out[a] = torch.where((o.sum(1) >= 6) & (den > 0), q, float("nan"))
    return out.float().cpu().numpy()
```

</details>

[celeris/modelval.py lines 1775-1866 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelval.py#L1775-L1866)

The correlations: the sharply cut model map, the molecular mask and the four voxel sets.

<details><summary><code>celeris.modelval.cc_model_map</code> · celeris/modelval.py:2200 · 10 lines</summary>

```python
def cc_model_map(mm: torch.Tensor, apix: float, res_a: float, b_add: float | None = None) -> torch.Tensor:
    """The model map the CCs compare with the map: model_map's (blurred by b_add, None = model_map's default) with the
    blur taken out and every structure factor beyond 1 / res_a set to zero - the model's own structure factors cut
    sharply at the resolution (Afonine et al. 2018)."""
    from .maputil import kgrid3
    n = mm.shape[0]
    b0 = 10.0 * apix * apix if b_add is None else b_add
    k = kgrid3(n, mm.device) / (n * apix)                         # 1/A
    w = torch.where(k < 1.0 / res_a, torch.exp(b0 * k * k / 4), torch.zeros_like(k))
    return torch.fft.irfftn(torch.fft.rfftn(mm) * w, s=mm.shape)
```

</details>

[celeris/modelval.py lines 2200-2209 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelval.py#L2200-L2209)

<details><summary><code>celeris.modelval.molecular_mask</code> · celeris/modelval.py:2147 · 38 lines</summary>

```python
def molecular_mask(xyz_vox: torch.Tensor, element, n: int, apix: float, solvent_a: float = MASK_SOLVENT_A,
                   shrink_a: float = MASK_SHRINK_A) -> torch.Tensor:
    """The molecular (bulk-solvent) mask of a model on an n^3 grid as the overall CC_mask uses it (Jiang & Brunger
    1994; Afonine et al. 2018): voxels within r_vdW + solvent_a of an atom's centre, then shrunk - a voxel stays when
    no voxel outside lies within shrink_a of it. Linear indices (x fastest), on xyz_vox's device."""
    dev = xyz_vox.device
    if not len(xyz_vox):
        return torch.zeros(0, dtype=torch.long, device=dev)
    el = np.char.upper(np.asarray(element).astype(str))
    rad = np.array([MASK_VDW.get(e, 1.8) for e in el]) + solvent_a
    marg = int(math.ceil((rad.max() + shrink_a) / apix)) + 2
    lo = torch.clamp(torch.floor(xyz_vox.min(0).values).long() - marg, 0, n - 1)
    hi = torch.clamp(torch.ceil(xyz_vox.max(0).values).long() + marg + 1, 1, n)
    sub = (hi - lo).tolist()                                     # x, y, z
    nb = int(max(sub))
    p = xyz_vox - lo[None].float()
    ex = torch.zeros(sub[2], sub[1], sub[0], dtype=torch.bool, device=dev)
    for r in np.unique(rad):
        sel = torch.as_tensor(np.flatnonzero(rad == r), device=dev)
        lin = _near_atoms(p[sel], nb, float(r) / apix)           # (indices into an nb^3 cube)
        z, rem = lin // (nb * nb), lin % (nb * nb)
        y, x = rem // nb, rem % nb
        ok = (x < sub[0]) & (y < sub[1]) & (z < sub[2])
        ex[z[ok], y[ok], x[ok]] = True
    # shrink: a voxel with an outside voxel at offset o, |o| apix <= shrink_a, goes (the array's own edge is not outside)
    h = int(math.floor(shrink_a / apix))
    out = ~ex
    near_out = torch.zeros_like(ex)
    for dz in range(-h, h + 1):
        for dy in range(-h, h + 1):
            for dx in range(-h, h + 1):
                if (dx * dx + dy * dy + dz * dz) * apix * apix > shrink_a * shrink_a or (dx, dy, dz) == (0, 0, 0):
                    continue
                src = out[max(dz, 0):sub[2] + min(dz, 0), max(dy, 0):sub[1] + min(dy, 0), max(dx, 0):sub[0] + min(dx, 0)]
                near_out[max(-dz, 0):sub[2] + min(-dz, 0), max(-dy, 0):sub[1] + min(-dy, 0),
                         max(-dx, 0):sub[0] + min(-dx, 0)] |= src
    z, y, x = torch.nonzero(ex & ~near_out, as_tuple=True)
    return ((z + lo[2]) * n + (y + lo[1])) * n + (x + lo[0])
```

</details>

[celeris/modelval.py lines 2147-2184 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelval.py#L2147-L2184)

<details><summary><code>celeris.modelval.map_model_cc</code> · celeris/modelval.py:2212 · 39 lines</summary>

```python
def map_model_cc(v: torch.Tensor, mm: torch.Tensor, xyz_vox: torch.Tensor, apix: float, res_a: float, b_mean: float,
                 res_of_atom: np.ndarray, chain_of_atom: np.ndarray, n_res: int, n_chain: int,
                 element=None) -> dict:
    """The map-model correlations of Afonine et al. 2018 (phenix.map_model_cc), mm = the model map at the map's
    resolution (cc_model_map). With element (one per atom): CC_mask in the model's molecular mask (molecular_mask:
    van der Waals radii + 1.1 A, shrunk by 0.9 A), CC_volume (the N voxels where the model map is highest, N = the
    mask's count), CC_peaks (the union of the N highest voxels of each map) and CC_box (every voxel) in the model's box
    with a 5 A cushion (model_box). cc_mask_atom_radius: the CC in the voxels within the atom radius (atom_radius,
    3 - 10 A) of an atom - the region per residue and per chain (residue_cc, chain_cc) and, without element, of
    CC_mask itself, with CC_volume / CC_peaks / CC_box over the whole grid."""
    n = v.shape[0]
    r = atom_radius(res_a, b_mean)
    rv = r / apix
    vf, mf = v.reshape(-1), mm.reshape(-1)
    near = _near_atoms(xyz_vox, n, rv)
    out = dict(atom_radius_a=round(r, 2), cc_mask_atom_radius=_pearson(vf[near], mf[near]))
    if element is not None:
        inside = molecular_mask(xyz_vox, element, n, apix)
        region = model_box(xyz_vox, n, apix)
        out["mask_voxels"] = int(len(inside))
        out["cc_mask"] = _pearson(vf[inside], mf[inside])
    else:
        inside, region = near, None
        out["cc_mask"] = out["cc_mask_atom_radius"]
    vb, mb = (vf, mf) if region is None else (vf[region], mf[region])
    N = int(min(len(inside), len(vb)))
    if N > 3:
        top_m = torch.topk(mb, N).indices
        out["cc_volume"] = _pearson(vb[top_m], mb[top_m])
        top_v = torch.topk(vb, N).indices
        u = torch.unique(torch.cat([top_m, top_v]))
        out["cc_peaks"] = _pearson(vb[u], mb[u])
    out["cc_box"] = _pearson(vb, mb)
    dev = v.device
    gr, vox = _near_atoms(xyz_vox, n, rv, torch.as_tensor(res_of_atom, device=dev))
    out["residue_cc"] = _group_cc(gr, vf[vox], mf[vox], n_res)
    gc, voxc = _near_atoms(xyz_vox, n, rv, torch.as_tensor(chain_of_atom, device=dev))
    out["chain_cc"] = _group_cc(gc, vf[voxc], mf[voxc], n_chain)
    return out
```

</details>

[celeris/modelval.py lines 2212-2250 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelval.py#L2212-L2250)

The expected Q-score and the range it is graded over:

<details><summary><code>celeris.modelval.expected_q</code> · celeris/modelval.py:2007 · 9 lines</summary>

```python
def expected_q(res_a: float) -> float:
    """Q-score expected of a well-fitted model at this resolution, at the sigma q_scores uses (0.4 A, as the wwPDB
    reports): MapQ's ExpectedQScore "Q_peak" for sigma 0.4 (qscores.py, Pintilie et al.; -0.0016 res^3 + 0.0434 res^2
    - 0.3956 res + 1.3366 + 0.024). Pintilie 2020's sigma-0.6 line (1.1192 - 0.1775 res) lies 0.02 - 0.06 above
    this at 2.5 - 3.5 A and would grade a model at the EMDB peak as below expectation. One line for every residue kind (MapQ
    writes Q_peak per chain whatever its kind). The resolution is clamped to EXPECTED_Q_RANGE (1.5 - 5 A: 0.268 at
    5 A and coarser); grade with it only inside that range (q_expected_graded)."""
    x = min(max(float(res_a), EXPECTED_Q_RANGE[0]), EXPECTED_Q_RANGE[1])
    return round(-0.0016 * x ** 3 + 0.0434 * x ** 2 - 0.3956 * x + 1.3366 + 0.024, 3)
```

</details>

[celeris/modelval.py lines 2007-2015 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelval.py#L2007-L2015)

EMRinger's score from the peaks above each cutoff:

<details><summary><code>celeris.emringer.cutoff_scan</code> · celeris/emringer.py:121 · 18 lines</summary>

```python
def cutoff_scan(peak_value: np.ndarray, rotameric: np.ndarray, mean_value: float, length: int | None = None,
                n_cutoffs: int = N_CUTOFFS) -> dict:
    """The paper's statistic at n_cutoffs cutoffs from mean_value to the largest peak: per cutoff the peaks above it,
    the rotameric ones (rotameric: bool per peak), Z (normal approximation to the binomial, p = 39/72) and the score
    10 Z / sqrt(length)."""
    pv = np.asarray(peak_value, np.float64)
    rot = np.asarray(rotameric, bool)
    length = len(pv) if length is None else int(length)
    top = float(pv.max()) if len(pv) else mean_value
    cut = mean_value + np.arange(n_cutoffs) * (top - mean_value) / n_cutoffs
    above = pv[None] > cut[:, None]
    n_above = above.sum(1)
    n_rot = (above & rot[None]).sum(1)
    p = P_ROTAMERIC
    with np.errstate(invalid="ignore", divide="ignore"):
        z = np.where(n_above > 0, (n_rot - p * n_above) / np.sqrt(p * (1 - p) * np.maximum(n_above, 1)), np.nan)
    sc = 10.0 * z / math.sqrt(max(length, 1))
    return dict(cutoffs=cut, n_above=n_above, n_rotameric=n_rot, z=z, scores=sc)
```

</details>

[celeris/emringer.py lines 121-138 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/emringer.py#L121-L138)

CaBLAM's three measures per residue:

<details><summary><code>celeris.cablam.measures</code> · celeris/cablam.py:57 · 45 lines</summary>

```python
def measures(m, rr: dict | None = None) -> dict:
    """mu_in, mu_out, nu, theta (deg, NaN where undefined) per residue of modelgeom.residues(m), the class, and the
    index of each used atom (ca: C-alpha of i-2 .. i+2, o: O of i-1, i; -1 where missing) so callers can filter by B."""
    from .modelgeom import _angle, _atoms, dihedral, residues
    rr = rr if rr is not None else residues(m)
    A = _atoms(m, rr, ("N", "CA", "C", "O"))
    n = len(rr["start"])
    X = np.asarray(m.xyz, np.float64)
    ca, o = A["CA"], A["O"]
    prot = (rr["kind"] == "protein") & (ca >= 0)
    # bonded to the next residue: same chain, both protein, C-alphas within CA_BOND_MAX (C - N < 2 A when both there)
    nxt = np.zeros(n, bool)
    if n > 1:
        same = (rr["chain"][1:] == rr["chain"][:-1]) & prot[1:] & prot[:-1]
        i = np.flatnonzero(same)
        d = np.linalg.norm(X[ca[i]] - X[ca[i + 1]], axis=1)
        ok = d <= CA_BOND_MAX
        cn = (A["C"][i] >= 0) & (A["N"][i + 1] >= 0)
        if cn.any():
            j = i[cn]
            ok[cn] &= np.linalg.norm(X[A["C"][j]] - X[A["N"][j + 1]], axis=1) < 2.0
        nxt[i[ok]] = True
    span = np.zeros(n, bool)                      # i-2 .. i+2 bonded
    if n >= 5:
        span[2:-2] = nxt[:-4] & nxt[1:-3] & nxt[2:-2] & nxt[3:-1]
    idx = np.flatnonzero(span)
    out = dict(mu_in=np.full(n, np.nan), mu_out=np.full(n, np.nan), nu=np.full(n, np.nan), theta=np.full(n, np.nan),
               cls=residue_class(rr["name"]), ca=np.full((n, 5), -1, int), o=np.full((n, 2), -1, int))
    if len(idx) == 0:
        return out
    c = [X[ca[idx + k]] for k in (-2, -1, 0, 1, 2)]
    out["mu_in"][idx] = dihedral(c[0], c[1], c[2], c[3])
    out["mu_out"][idx] = dihedral(c[1], c[2], c[3], c[4])
    out["theta"][idx] = _angle(c[1], c[2], c[3])
    out["ca"][idx] = np.stack([ca[idx + k] for k in (-2, -1, 0, 1, 2)], 1)
    oo = np.stack([o[idx - 1], o[idx]], 1)
    out["o"][idx] = oo
    h = (oo >= 0).all(1)
    if h.any():
        j = idx[h]
        o1, o2 = X[o[j - 1]], X[o[j]]
        x1 = _closest_on_line(X[ca[j - 1]], X[ca[j]], o1)
        x2 = _closest_on_line(X[ca[j]], X[ca[j + 1]], o2)
        out["nu"][j] = dihedral(o1, x1, x2, o2)
    return out
```

</details>

[celeris/cablam.py lines 57-101 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/cablam.py#L57-L101)

## Settings

Inputs: **map**, the job whose map (and half maps, local resolution, contour) the model is compared with; **model
job** (optional), a Fit model, Model from sequence, Refine model or Import map job that holds the model, or the
`model` setting instead; **compare** (optional), an earlier validation or model job of the same structure, shown side
by side.

| Setting | Default | What it changes |
|---|---|---|
| `model` | empty | The model: a PDB ID (downloaded) or a .pdb / .cif file. Empty: the model of the model job input. |
| `assembly` | empty | For a PDB ID: a biological assembly (1, 2, ...) instead of the deposited coordinates. |
| `cls` | 0 | For a map job with classes: the class (1-based); 0 takes the class with the most particles. |
| `use_sharpened` | off | Compare with the map job's sharpened map. The FSC barely changes (sharpening is a factor per shell); Q-scores and CCs do. |
| `work_half` | 0 | The half map (1 or 2) the model was refined against alone, for the work / free test. 0: a Refine model input's `use_half` when this map's half maps are the ones it refined against, else not tested. |
| `mask_radius_a` | 3 Å | Radius of the model mask for the masked FSC, plus a 3 Å cosine edge. Larger lets more solvent in and lowers the curve. |
| `q_scores` | on | Q-scores per atom and residue. |
| `q_interp` | linear | How the map is read for Q-scores: linear (trilinear, as MapQ, comparable with published values) or cubic (steadier per atom under sub-voxel shifts, about 0.02 higher). |
| `resolution_a` | 0 | The map's resolution for the CCs and the expected Q. 0: the map job's, else the half maps' corrected FSC 0.143 in the model mask; none of them: not graded. |
| `contour` | 0 | The level for atom inclusion. 0: the EMDB's recommended level for an imported EMDB map, else the level that encloses the model's volume. |
| `geometry` | on | The model's own geometry, clashes, Rama-Z, disulfides and low-density stretches. |
| `origin_a` | empty | The map origin (x, y, z, Å) when the model is not in the frame the map file's header gives. |
| `sequence_components` | empty | The sample's components the chains are checked against; empty: every component with a sequence, each chain against the best match. |

## Reading the results

- **Map-model FSC** (model_fsc.png). The masked 0.5 crossing is the headline number. It depends on the mask, so
  compare crossings only between reports made with the same `mask_radius_a`. The curve should follow the expected
  curve from the half maps; where it drops below, the model misses or misplaces something. Compare the masked
  map-model crossing with the half maps' FSC in the same model mask, not with the map's reported resolution, which is
  measured in another mask: in the worked example above, a correct model that was never refined reads 2.33 Å in the
  model mask against 3.11 Å without a mask. A curve that runs above the expected one suggests that the model was
  fitted to this map's noise.
- **Work and free.** With a half-map refinement, $\mathrm{FSC}_{work}$ above $\mathrm{FSC}_{free}$ by more than 0.05
  on average is flagged as overfitting.
- **CC_mask** of 0.8 to 0.9 is usual for a good model at 2 to 3 Å. When the correlation within the atom radius is
  below 0.3, the job warns that the model may not be in this map's frame (origin, hand, pixel size); more than 1 % of
  the atoms outside the box gives the same kind of warning.
- **Q-scores.** Compare the mean with the expected value printed beside it. The per-residue plot finds misplaced
  parts. Q depends on the map's sharpening and on `q_interp`; compare Q-scores only between reports made the same
  way.
- **EMRinger** (emringer.png). The histogram of peak $\chi_1$ angles should rise in the three shaded rotameric
  windows. The score is about 1 for a model in a 3.2 to 3.5 Å map, above 2 for very good models at high resolution,
  and near 0 when the side chains are not resolved (maps coarser than about 4.5 Å) or the model is shifted. Peaks
  bunched near 0 to 20° or 120° read backbone density.
- **CaBLAM** outliers above 1 to 2 % of the residues, or C-alpha geometry outliers above 0.5 %, point at carbonyls
  turned against the trace: a peptide to flip, or a stretch built as helix or strand that is neither.
- **B against local resolution.** A positive Spearman correlation means the B-factors are high where the map is
  locally poor, as they should be.
- **Geometry.** More than 2 % Ramachandran outliers or an all-atom clashscore above 20 are warned about
  (well-refined models: below 0.5 % and below 10). The problems list names a clashscore above 10, at every resolution.
  The limit was set against the clashscore of the wwPDB validation reports of 37,344 deposited cryo-EM models
  (`scripts/clashscore_wwpdb_percentiles.py`): their median and 75th percentile are 4.6 and 6.9 at 2.0 to 2.5 Å, 5.9
  and 8.6 at 2.5 to 3.0 Å, 6.8 and 9.9 at 3.0 to 3.5 Å, 7.9 and 12.1 at 3.5 to 4.0 Å and 8.9 and 14.8 at 4.0 to
  5.0 Å; 10 % of the models at 2.0 to 2.5 Å, 17 % at 2.5 to 3.0 Å, 24 % at 3.0 to 3.5 Å and 35 % at 3.5 to 4.0 Å read
  10 or more, and 1 %, 2 %, 4 % and 7 % read 20 or more. Deposited models are worse at low resolution, but clashes
  are removed by restraints at any resolution, so the limit does not rise with it; the entry and the warning state
  instead the share of the cryo-EM models deposited at a similar resolution that have a lower clashscore. The page colours a number against a rule of thumb only where the
  number is measured the way the rule was set: heavy-atom contacts and the inclusion at the model's own volume
  are not coloured, the mean Q only for maps of 1.5 to 5 Å.
- **Compare.** The per-residue change in Q shows where a round of rebuilding or refinement helped or hurt, and the
  geometry column lists what got worse.

## Pitfalls

- **A model refined in Celeris obeys the tables it is scored on.** Refine model, Model morph and Fit model with a
  morph restrain to the same Top8000 Ramachandran and rotamer tables these checks read. Their Ramachandran, rotamer
  and Rama-Z numbers then show that the model obeys its restraints, not that it is right; the report says so
  (`restrained_with_same_reference`). Judge such a model by the map (FSC, CC, Q, EMRinger) and by an independent
  validator.
- **Wrong frame.** A model offset from the map (origin, hand, pixel size) gives low CCs and a map-model FSC that
  never reaches 0.5. Place the model with [[FitModel: placing an atomic model in a map|fitmodel]] first, or set `origin_a`.
- **Comparing with other programs.** The clashscore is MolProbity's and comparable with it; Rama-Z, heavy-atom
  contacts and the Q-score at another width are on other scales than the numbers of other programs; the definitions
  above say which numbers are comparable.
- **Alternate conformers.** Only one conformer per residue is validated; with every conformer kept, the conformers
  would clash with each other and take each other's Q-score points.

## References

1. Peng LM, Ren G, Dudarev SL, Whelan MJ (1996) Robust Parameterization of Elastic and Absorptive Electron Atomic Scattering Factors. *Acta Crystallographica Section A* 52:257-276. [doi:10.1107/S0108767395014371](https://doi.org/10.1107/S0108767395014371)
2. Rosenthal PB, Henderson R (2003) Optimal Determination of Particle Orientation, Absolute Hand, and Contrast Loss in Single-particle Electron Cryomicroscopy. *Journal of Molecular Biology* 333:721-745. [doi:10.1016/j.jmb.2003.07.013](https://doi.org/10.1016/j.jmb.2003.07.013)
3. Afonine PV, Klaholz BP, Moriarty NW, Poon BK, Sobolev OV, Terwilliger TC, Adams PD, Urzhumtsev A (2018) New tools for the analysis and validation of cryo-EM maps and atomic models. *Acta Crystallographica Section D* 74:814-840. [doi:10.1107/S2059798318009324](https://doi.org/10.1107/S2059798318009324)
4. Jiang JS, Brünger AT (1994) Protein hydration observed by X-ray diffraction. Solvation properties of penicillopepsin and neuraminidase crystal structures. *Journal of Molecular Biology* 243:100-115. [doi:10.1006/jmbi.1994.1633](https://doi.org/10.1006/jmbi.1994.1633)
5. Pintilie G, Zhang K, Su Z, Li S, Schmid MF, Chiu W (2020) Measurement of atom resolvability in cryo-EM maps with Q-scores. *Nature Methods* 17:328-334. [doi:10.1038/s41592-020-0731-1](https://doi.org/10.1038/s41592-020-0731-1)
6. Barad BA, Echols N, Wang RYR, Cheng Y, DiMaio F, Adams PD, Fraser JS (2015) EMRinger: side chain-directed model and map validation for 3D cryo-electron microscopy. *Nature Methods* 12:943-946. [doi:10.1038/nmeth.3541](https://doi.org/10.1038/nmeth.3541)
7. Williams CJ, Headd JJ, Moriarty NW, Prisant MG, Videau LL, Deis LN, Verma V, Keedy DA, Hintze BJ, Chen VB, et al. (2018) MolProbity: More and better reference data for improved all-atom structure validation. *Protein Science* 27:293-315. [doi:10.1002/pro.3330](https://doi.org/10.1002/pro.3330)
8. Chen VB, Arendall WB, Headd JJ, Keedy DA, Immormino RM, Kapral GJ, Murray LW, Richardson JS, Richardson DC (2010) MolProbity: all-atom structure validation for macromolecular crystallography. *Acta Crystallographica Section D* 66:12-21. [doi:10.1107/S0907444909042073](https://doi.org/10.1107/S0907444909042073)
9. Hintze BJ, Lewis SM, Richardson JS, Richardson DC (2016) Molprobity's ultimate rotamer-library distributions for model validation. *Proteins* 84:1177-1189. [doi:10.1002/prot.25039](https://doi.org/10.1002/prot.25039)
10. Lovell SC, Davis IW, Arendall WB, de Bakker PIW, Word JM, Prisant MG, Richardson JS, Richardson DC (2003) Structure validation by Calpha geometry: phi, psi and Cbeta deviation. *Proteins* 50:437-450. [doi:10.1002/prot.10286](https://doi.org/10.1002/prot.10286)
11. Engh RA, Huber R (2006) Structure quality and target parameters. *International Tables for Crystallography* F:382-392. [doi:10.1107/97809553602060000695](https://doi.org/10.1107/97809553602060000695)
12. Richardson JS, Schneider B, Murray LW, Kapral GJ, Immormino RM, Headd JJ, Richardson DC, Ham D, et al. (2008) RNA backbone: consensus all-angle conformers and modular string nomenclature (an RNA Ontology Consortium contribution). *RNA* 14:465-481. [doi:10.1261/rna.657708](https://doi.org/10.1261/rna.657708)
13. Word JM, Lovell SC, LaBean TH, Taylor HC, Zalis ME, Presley BK, Richardson JS, Richardson DC (1999) Visualizing and quantifying molecular goodness-of-fit: small-probe contact dots with explicit hydrogen atoms. *Journal of Molecular Biology* 285:1711-1733. [doi:10.1006/jmbi.1998.2400](https://doi.org/10.1006/jmbi.1998.2400)
14. Word JM, Lovell SC, Richardson JS, Richardson DC (1999) Asparagine and glutamine: using hydrogen atom contacts in the choice of side-chain amide orientation. *Journal of Molecular Biology* 285:1735-1747. [doi:10.1006/jmbi.1998.2401](https://doi.org/10.1006/jmbi.1998.2401)
15. Bondi A (1964) van der Waals Volumes and Radii. *The Journal of Physical Chemistry* 68:441-451. [doi:10.1021/j100785a001](https://doi.org/10.1021/j100785a001)
16. Cordero B, Gomez V, Platero-Prats AE, Reves M, Echeverria J, Cremades E, Barragan F, Alvarez S (2008) Covalent radii revisited. *Dalton Transactions*, 2832-2838. [doi:10.1039/b801115j](https://doi.org/10.1039/b801115j)
17. Sobolev OV, Afonine PV, Moriarty NW, Hekkelman ML, Joosten RP, Perrakis A, Adams PD (2020) A global Ramachandran score identifies protein structures with unlikely stereochemistry. *Structure* 28:1249-1258. [doi:10.1016/j.str.2020.08.005](https://doi.org/10.1016/j.str.2020.08.005)
18. Prisant MG, Williams CJ, Chen VB, Richardson JS, Richardson DC (2020) New tools in MolProbity validation: CaBLAM for CryoEM backbone, UnDowser to rethink "waters," and NGL Viewer to recapture online 3D graphics. *Protein Science* 29:315-329. [doi:10.1002/pro.3786](https://doi.org/10.1002/pro.3786)
19. Oeffner RD, Croll TI, Millán C, Poon BK, Schlicksup CJ, Read RJ, Terwilliger TC (2022) Putting AlphaFold models to work with phenix.process_predicted_model and ISOLDE. *Acta Crystallographica Section D* 78:1303-1314. [doi:10.1107/S2059798322010026](https://doi.org/10.1107/S2059798322010026)
20. Hiranuma N, Park H, Baek M, Anishchenko I, Dauparas J, Baker D (2021) Improved protein structure refinement guided by deep learning based accuracy estimation. *Nature Communications* 12:1340. [doi:10.1038/s41467-021-21511-x](https://doi.org/10.1038/s41467-021-21511-x)
