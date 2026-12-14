# RefineModel: real-space refinement of an atomic model

## In plain words

A map shows where there is matter, but not which atom is where. An **atomic model** does: it is a list of all atoms
with their positions. A first model, placed by a program or by hand, usually has the right course but many small
errors.

This step improves it by moving all atoms a little at a time. Two forces act on them. The map pulls each atom towards
strong density. The chemistry holds the atoms together, because the lengths and angles of chemical bonds are known
very well. The result is a balance of the two. If the map pulls too hard, the atoms follow the noise and the chemistry
breaks; if it pulls too weakly, the model ignores the map.

> **Interactive figure**: [open it on the project site](https://dzyla.github.io/celeris/wiki/refinemodel.html#demo-model) (or in the Celeris dashboard, at /docs/wiki; GitHub's wiki runs no scripts). A model with one bead for each building block of a protein chain, in a simulated map with noise. The bonds between beads are 3.8 Å long. Arrows show the pull of the map; what is left of it at the end is held by the bonds. A bond turns red when it is stretched or squeezed. The job works with all atoms in 3D and knows much more chemistry, but the balance is the same, and so are the three steps from a blurred to a sharp map.


Four things to try:

1. **Press "Refine".** The beads first feel a blurred map, whose wide hills pull from far away, and then sharper ones
   that place them exactly.
2. **Bend the model, untick "Start on a blurred map" and refine again.** On the sharp map a bead feels only the
   nearest hill, and that may be its neighbour's.
3. **Drag a bead away and let go.** The chain follows, and then slides back or gets caught in a wrong place.
   Correcting a model by hand works in the same way.
4. **Turn the weight up to the maximum, then down to the minimum.** First the bonds turn red. Then the chemistry is
   perfect and the fit to the map is lost.

## The problem

A model placed in a map, by [[FitModel: placing an atomic model in a map|fitmodel]], by [[ModelFromSequence: an atomic model from sequences and a map|modelfromsequence]], by hand or from a structure prediction, is right
in its fold but wrong in detail: loops a little off, side chains in the wrong rotamer, a peptide turned the wrong way,
a domain shifted. Moving atoms into the density alone would follow the noise and break the chemistry; keeping the
chemistry alone would ignore the map. *Refine model in map* (job type RefineModel) moves every atom so that the model
fits the map better while its bond lengths, angles, planarity, chirality, Ramachandran and rotamer preferences and
non-bonded contacts stay chemically plausible. It returns the refined coordinates, one B-factor per residue, and the
full [[ModelValidate: how well an atomic model explains a map|modelvalidate]] report of the refined model beside the same report of the model it started from. The method is
real-space refinement in the sense of Afonine et al. (2018); refinement against the map's Fourier coefficients
(Yamashita et al. 2021) and interactive refinement (Croll 2018) are the other established routes.

## The idea in simple terms

Think of the model as a chain of beads connected by springs. The springs are the chemistry: each bond has a preferred
length and each angle a preferred opening, and pulling a spring away from its rest length costs energy. The map is a
landscape of hills, and every bead wants to sit on a hill top. Refinement lets the beads slide until the springs and the
hills balance. Two difficulties make this more than a simple minimisation:

- **How strongly the map pulls.** A strong pull fits the model to noise and strains the springs; a weak pull leaves
  the model where it was. The weight between the two is chosen by trial for each map (below).
- **How far the beads can see.** On a sharp map each hill is narrow: a bead 2 Å from its hill feels no slope at all.
  Refinement therefore starts on a blurred copy of the map, whose wide hills pull distant atoms in, and sharpens the
  map in steps. Atoms that are much farther off (a whole domain 10 Å away) are beyond even the widest hill; for
  them a separate stage moves whole domains first.

The picture leaves out side chains that sit in the wrong rotamer: there a smooth slide cannot help, because a barrier
lies between the wrong and the right conformation. A discrete search tries the alternatives instead.

## The model

The coordinates $x$ of the model minimise

$$E(x) = E_{geom}(x) - w \sum_i \tilde{z}_i\, \hat{\rho}(x_i)$$

with $w$ the map weight, $\hat{\rho}$ the prepared map and $\tilde{z}_i = q_i Z_i / \bar{Z}$ the atom's occupancy
$q_i$ times its atomic number $Z_i$ over the model's mean atomic number (a sulphur pulls harder than a carbon, as it
scatters more).

**The map term** (the atom-centred target of Afonine et al. 2018). The map is cut to a box 14 Å larger than the model
on each side, resampled to voxels of about 0.65 Å when its own are larger than 0.7 Å (coarser when the box would
exceed 512 voxels on a side or the GPU's free memory), blurred by a Gaussian of standard deviation
$\sigma = 0.225\,d_\ell$ for the current level's resolution $d_\ell$, and z-scored: the median of the box is subtracted
and the result divided by the standard deviation of the map at the atoms. The value at each atom is read by trilinear
interpolation, so the term is continuous in the atom positions; its gradient is piecewise smooth and jumps at voxel
boundaries, which the blur keeps small. The levels are a **blur cascade** $d_\ell = 2d,\ 1.4d,\ d$ for the map's
resolution $d$; at the last level the blur is $0.15\,d$ (`final_blur`). Figure 1 shows the target for one residue of a
simulated 3 Å map: read along the residue, the map follows the model's own density closely. Moved away from its
position, the residue loses 1 z unit of map value within 1.1 Å at the last level and within 2.1 Å at $2d$; 4 Å away,
the coarsest level still gives it half of its peak value, the last level a quarter. The coarse levels
let atoms that are 1 - 2 Å off feel their density; the last level places them.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/refinemodel-target.svg"><img src="figures/refinemodel-target.light.svg" alt="Figure 1" width="100%"></picture>

*Figure 1.* The map term on a simulated 3 Å map of BPTI (PDB 5PTI; 0.7 Å per voxel, half maps with independent noise). Left: Arg 39 over the map at the last level, blurred and z-scored, in the plane of its side chain. Top right: the map (blue) and the model's own density (dashed) along a path through the atoms N, CA, CB, CG, CD, NE, CZ and NH1. Bottom right: the map term of all 11 atoms of the residue against a rigid move of the residue, averaged over 64 directions, at the three blur levels. Computed with `celeris.modelrefine.MapLevel`.


The sum of the map at the atom centres is one term of a least-squares fit of the map by the model's density. The
other term, the model's density with itself, is left out. Consequently an atom also climbs its bonded neighbours'
density: part of the map's force on the atoms points along their bonds and compresses them slightly. The geometry
term holds the bonds against it.

**The geometry term.** The restraints of the 20 amino acids, selenomethionine, phosphoserine and pseudouridine, of
the peptide and phosphodiester links and of the sugar puckers are Celeris's own: atoms, bonds, chiral centres and planes
from the PDB Chemical Component Dictionary (Westbrook et al. 2015), every target measured in X-ray structures of the
PDB (proteins at 1.0 Å or finer, one entry per 30 % sequence-identity cluster; 1602 entries in all,
scripts/make_monomer_restraints.py; the peptide's ω at 180° or 0°). Each bond, angle and plane standard deviation is the spread
measured there (with a floor). At 1.5 times the spread, side-chain angles drifted by 1–1.5° from their targets during
refinement against a cryo-EM map; at the measured spread a model at the same MolProbity angle deviation took a higher map
weight and fitted the half map left out of refinement better on the development maps. Against Engh and Huber's tables the measured backbone bonds and angles differ
by at most 0.005 Å and 0.5°. The RNA nucleotides, PSU, 2MG, AMP, ADP and BCL are measured the same way, in RNA
structures at 1.5 Å or finer and in entries holding each residue; the RNA nucleotides' standard deviations are the
measured spread itself as well (at 1.5 times it RNA moved away from the deposited models in two held-out cryo-EM
refinements) (BCL, at 2.5 Å or finer, varies widely in deposited
structures, and its standard deviations are correspondingly wide). Other modified residues, DNA nucleotides, sugars
and ligands take the geostd library's entries (Moriarty et al. 2009, 2026); glycosidic links follow the rules in glycans.py. Ramachandran and rotamer statistics
are the Top8000 reference data of MolProbity (Williams et al. 2018; Hintze et al. 2016). Each term is a sum of squared deviations over their standard
deviations (Engh and Huber 2006):

$$E_{bond} = \sum \left(\frac{d - d_0}{\sigma_d}\right)^2$$

$$E_{angle} = \sum \left(\frac{\theta - \theta_0}{\sigma_\theta}\right)^2$$

$$E_{chiral} = \sum \left(\frac{V - V_0}{0.2\,\mathrm{Å}^3}\right)^2$$

for bond lengths $d$, bond angles $\theta$ and the chiral volume $V$ at each chiral centre. Torsions add the same form
with the difference wrapped to the torsion's period; planar groups add the smallest eigenvalue of their atoms' scatter
matrix over $\sigma^2$ (the squared distances of the atoms from their best plane); C-beta atoms add
$(\Delta / 0.1\,\mathrm{Å})^2$ for their deviation from the position the backbone implies; waters and ions are tethered
to their input positions by $(\Delta / 0.3\,\mathrm{Å})^2$. A **contact term** keeps non-bonded atoms apart:

$$E_{nb} = \sum \left(\frac{\max(0,\ r_0 - 0.15\,\mathrm{Å} - d)}{0.05\,\mathrm{Å}}\right)^2$$

over all pairs closer than their contact distance $r_0$, the sum of the atoms' van der Waals radii less 0.6 Å for a
polar hydrogen and an acceptor (a hydrogen bond) and 0.3 Å between two N or O atoms. Unlike a bond, the contact term
only pushes: it is zero beyond $r_0 - 0.15$ Å. The contacts include **riding hydrogens**, never read from the model but
placed from their heavy atoms by the residue's connectivity at every step, so that the contacts see the atoms MolProbity
would add (Word et al. 1999). They are not written out.

**Conformation-dependent targets.** The ideal N-CA-C angle of a residue in a helix is not that of a residue in a
strand. With `cdl` on, the backbone angles and bonds of each standard amino acid take their target and standard
deviation from the conformation-dependent library (CDL v1.2; Berkholz et al. 2009, Moriarty et al. 2014), in eight
residue classes on a 10° grid of $\phi$ and $\psi$. The bin of each residue is updated from its current $\phi, \psi$
once per minimisation, so that one minimisation sees one function. Residues next to a cis peptide keep the library's values.

**Ramachandran.** For each residue class (general, Ile / Val, Gly, pre-Pro, trans-Pro, cis-Pro) the energy is

$$E_{rama} = -K \ln P(\phi, \psi)$$

on the Top8000 validation percentile grid $P$ of that class (2° cells, smoothed by one cell), with $K = 1.2$ and the
term weighted 4. It pulls toward the most populated regions everywhere, so a residue in the beta basin stays there.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/refinemodel-restraints.svg"><img src="figures/refinemodel-restraints.light.svg" alt="Figure 2" width="100%"></picture>

*Figure 2.* Three geometry terms as energies, with the targets the restraint library gives BPTI (PDB 5PTI). Left: the peptide bond C-N. Middle: the N-CA-C angle with the library's fixed target and with the conformation-dependent library's targets for a helical ($\phi, \psi$ = -60°, -40°) and a strand residue (-120°, 130°). Right: the Ramachandran energy of the general class, $-1.2 \ln P$, with the model's general-class residues. Computed with `celeris.restraints`.


Figure 2 shows how stiff these terms are. A peptide bond 0.03 Å longer than its target costs as much energy as an
N-CA-C angle 6° off its fixed target, and the CDL target of a strand residue lies 2.4° below that of a helix residue
with standard deviations a third to a half of the fixed target's. The Ramachandran surface is shallow inside the favoured regions and steep at
their edges.

**Rotamers.** Each side chain's $\chi$ angles are scored against a mixture of the Top8000 rotamers $r$, with frequency
$f_r$, centres $\mu_r$, widths $s_r$ and period $p$ (2 for a symmetric last $\chi$, else 1):

$$E_{rot} = -\ln\left(e^{-9} + \sum_r f_r \exp\left(\sum_{\chi} \frac{\cos(p(\chi - \mu_r)) - 1}{p^2 s_r^2}\right)\right)$$

The $e^{-9}$ floor makes the term flat far from every rotamer, so that it never drags a side chain through a barrier.
The discrete rotamer search (below) moves those.

**Other chemistry.** A residue with no library entry (a ligand) is restrained to its own input geometry (bond lengths,
1-3 distances, the hand of each pyramidal centre, planes of flat centres and rings) and listed in the summary as
self-restrained, unless `ligand_restraints` gives a dictionary for it. Sugars are linked to their parent residue
(Asn ND2, Ser OG, Thr OG1 or another sugar's hydroxyl) when the anomeric carbon lies within 2.4 Å of it, with the
bond, the angle at the parent atom, the anomeric chirality and the exo-anomeric torsion restrained. Disulfides are
restrained as bonds (SG-SG 2.050 Å, both CB-SG-SG angles 103.5°, the CB-SG-SG-CB torsion two-fold at −85° and +95°; measured in
219 disulfides of protein crystal structures at 1.0 Å or finer) for the pairs `disulfides` selects.

**Choosing the weight.** At the first blur level, $w$ is tried on the grid 3, 10, 20, 30, 45 and 60; at later levels
at 0.5, 0.7, 1, 1.4 and 2 times the previous level's weight. Each trial is a short refinement (25 L-BFGS iterations)
of the whole model, scored by a violation: how far the rms bond and angle deviations exceed `target_bonds_a` and
`target_angles_deg` (or 1.1 and 1.05 times what the smallest weight's trial reached, when that is larger), and how
much the Ramachandran-favoured share, the Ramachandran and rotamer outliers and the restraints' contact count worsen against the
smallest weight's trial. The job takes the weight with the smallest violation and, among equal ones, the trial that
fits the map best: in practice the largest weight the geometry allows. If the full refinement at that weight then
exceeds the limits, the weight is lowered to 0.7 and 0.49 times and the result that fits the map best within the
limits is kept.

**B-factors.** One B per residue is fitted after the coordinates, by L-BFGS, to maximise the correlation of the model's
density (five Gaussians per atom, Peng et al. 1996) with the map within 2.5 Å of the atoms, both low-passed at $d$.
The B of each residue is kept between 5 Å² and `b_max` by a smooth logistic in $\log B$ that starts at 60 Å², and a
penalty of 0.05 times the mean of $(\log B_k - \log B_{k'})^2$ over covalently linked residues $k, k'$ keeps them
similar. One isotropic B per residue is a
simplification: other programs refine a B per atom or groups of anisotropic displacements, which fit high-resolution
maps a little better.

## A worked example: the rotamer search

A side chain built into the wrong rotamer sits in a local minimum of $E$: turning it toward the right one first
raises the energy. At the last blur level every residue with a library rotamer is therefore tested against all its
library rotamers. Each candidate is built by turning the side chain about its $\chi$ bonds to the rotamer's centres
and scored by the weighted map value at its atoms beyond C-beta, less 3 times the summed squared overlaps (the sum of
radii less 0.75 Å) with the 160 nearest atoms of other residues. The rotamer's frequency plays no part in this score.
A residue is considered when its best candidate scores more than 0.25 (in the map's z units) above its present
conformation, or when it is a rotamer outlier. The two best candidates are then relaxed (8 L-BFGS iterations, the
side chain free inside a fixed shell of 7 Å) and compared with the present conformation by the full energy $E$: a
candidate is taken when it lowers $E$ and its map value is higher by more than 0.25 (for an outlier: not lower).

Figure 3 puts Arg 39 of the simulated BPTI map into the wrong rotamer, ttt180, the most frequent arginine rotamer whose
$\chi_1$ differs from the deposited one. Of the 60 library rotamers, many fit the map better than the start, but
several of these overlap neighbouring residues and are ranked down. The best candidate is mtt180, the library rotamer
closest to the deposited side chain. The search moved the side chain there: the rms distance of the side-chain atoms from the deposited model fell
from 5.1 Å to 0.42 Å.

<picture><source media="(prefers-color-scheme: dark)" srcset="figures/refinemodel-rotamer.svg"><img src="figures/refinemodel-rotamer.light.svg" alt="Figure 3" width="100%"></picture>

*Figure 3.* The rotamer search on a misbuilt side chain. Left: Arg 39 of the simulated BPTI map (PDB 5PTI, 3 Å) in its start rotamer (orange), the result of the search (blue) and the ten next-best candidates (grey), over the map in the side chain's plane. Right: every library rotamer's map value at the side-chain atoms against its frequency in the library; open circles overlap neighbouring residues and are ranked down. Computed with `celeris.modelrefine.rotamer_search`.


A **peptide-flip search** follows the rotamer search at the last level for maps of 4 Å or better. Every trans peptide
next to a residue outside the Ramachandran-favoured region (residue $i$ or $i + 1$ below the 2 % percentile), except
one before a proline, is turned by 180° about the CA($i$)-CA($i+1$) axis. The unchanged and the turned peptide are
relaxed alike (30 iterations, residues $i$ and $i + 1$ free, their surroundings fixed), and the turn is kept when it
lowers $E$ and raises the two residues' mean map value by at least 0.02. The density test keeps the Ramachandran term
alone from turning peptides in flat density.

## The algorithm

1. **Read and prepare the model.** Build the topology: restraints, links, disulfides, riding hydrogens and the pairs
   excluded from the contact term. Hydrogens in the input are dropped. A structure prediction (recognised from an
   AlphaFold or ColabFold header or a ModelCIF pLDDT, with every B between 0 and 100) carries pLDDT in its B column;
   it is converted to a B-factor, rmsd = 1.5 exp(4 (0.7 - pLDDT/100)) Å and B = 8π² rmsd² / 3, at most 300 Å²
   (Oeffner et al. 2022; Hiranuma et al. 2021), so that pLDDT 90 becomes 12 Å² and pLDDT 50 becomes 294 Å².
2. **Geometry first.** 50 L-BFGS iterations of $E_{geom}$ alone, so that weight trials from a strained start differ by
   the weight and not by how far they relaxed.
3. **Large moves, if asked for** (next section): the global stage (`global_fit`), the prediction prior (`prior`) and
   the morph (`morph`), in this order.
4. **For each blur level** $2d$, $1.4d$, $d$: prepare the map level; at the last level run the rotamer search and the
   peptide-flip search; choose the weight (unless `map_weight` is set); run 100 L-BFGS iterations at that weight, with
   the list of contacts refreshed every 25.
5. **At the last level,** search the rotamers of the side chains that are still outliers, and refine 50 more
   iterations if any moved.
6. **B-factors** (`adp`).
7. **Side chains** (`build_side_chains`) and **truncation** (`truncate`), below.
8. **Write** fitted.cif and fitted.pdb (the input's atoms in order, without hydrogens), refinement.json (per level:
   the weight, the trials and the geometry), and the model report of the refined and of the input model.

## Large moves before the refinement

The widest blur level moves atoms by about 1 - 2 Å. A model of another functional state or a prediction can have
domains 5 - 30 Å from their density, beyond that radius of convergence (Terwilliger et al. 2012). Three optional
stages move such parts first. All three measure fit with a **local correlation**: with $\hat{\rho}$ the blurred,
z-scored map and $L_1 = \hat{\rho} * K$, $L_2 = \hat{\rho}^2 * K$ its local moments ($K$ a Gaussian of standard
deviation $\max(2.5\,\mathrm{Å}, d_m/2)$), and $\langle \cdot \rangle$ the $\tilde{z}$-weighted mean over a group $G$
of atoms,

$$C_G = \frac{\langle \hat{\rho} \rangle - \langle L_1 \rangle}{\sqrt{\langle L_2 \rangle - \langle L_1 \rangle^2}}$$

the density at the atoms against the density around them, in units of its local spread. Unlike the mean density at
the atoms, this does not reward a surface group for sinking into the density beside it.

**The morph** (`morph`, auto by default) works at the resolution $d_m = \max(8\,\mathrm{Å}, 2d)$
(`morph_resolution_a`). First, rigid bodies, coarse to fine: the model's structural domains at 2, 4 and 8 bodies (spectral
clustering of the residue contact graph, as in [[ModelMorph: an atomic model along a motion|modelmorph]]), then each chain, with chains of more than 300 residues
cut into domains of about 150 (`morph_domains`). Each body gets a translation search on a 2 Å grid within 16 Å and an
L-BFGS refinement of its rotation and shift, with the covalent bonds between bodies as soft springs. A move is kept
only when $C$ of the body rises by at least 0.02 at $d_m$ and does not fall at $1.4d$. Second, a smooth **shift
field** after Terwilliger et al. (2012): for each residue $i$, the trial shift $t$ on a 1 Å grid within $0.75\,d_\ell$
that maximises its windowed local correlation (Gaussian window $\sigma_w = 0.6\,d_\ell$ over neighbouring residues)
less a penalty $0.002\,|t|^2$,

$$t_i = \arg\max_t \left[ C_i(t) - 0.002\,|t|^2 \right]$$

is smoothed over neighbouring residues with weights that favour confident shifts. The C-alphas are pulled toward the
smoothed shifts by springs while the geometry term holds the rest, in up to 4 cycles at $d_m$ and then at
$\max(1.4d, d_m/1.5)$. The whole morph is undone if $C$ of the model fell at both resolutions. In auto mode one pass of
the field is computed first, without moving anything, and the morph runs only when at least 1 % of the residues (and
at least 10) would move more than 2 Å. Deposited models in their own maps, such as PDB 6CVM in EMD-7770 and PDB 6KFH in
EMD-9973, give no residue over 0.25 Å, so auto leaves them alone.

**A prediction as a prior** (`prior`, off by default) uses the error estimates of a structure prediction, the pLDDT
per residue and the predicted aligned error (PAE) between residues (Fadini et al. 2026; Raghu et al. 2025). The
prediction is cut into domains by its PAE (as in [[ModelFromSequence: an atomic model from sequences and a map|modelfromsequence]]); the domains move as rigid bodies like the
morph's; then each pair of confident residues whose C-alphas lie within 12 Å in the prediction is restrained to its
predicted distance $d^0_{ij}$ by a robust term (Geman-McClure; as in Nicholls et al. 2014 and Croll and Read 2021):

$$E_{prior} = s_\ell \sum_{ij} w_{ij} \frac{r_{ij}^2}{1 + r_{ij}^2/4}, \qquad r_{ij} = \frac{d_{ij} - d^0_{ij}}{\max(\mathrm{PAE}_{ij}, 0.5\,\mathrm{Å})}$$

Pairs with a PAE above 6 Å, and residues with pLDDT under 50, get no restraint; $w_{ij}$ grows with the lower pLDDT of
the pair, and the scale $s_\ell$ is 1, 0.5 and 0.25 at the three blur levels, so that the prior is strongest where the
map says least. A pair the map pulls far from the prediction costs a bounded amount. The job writes
prior_residues.csv: per residue its pLDDT, domain, distance moved from the prediction and change in Q-score. On public
EMDB maps at 4 - 8 Å the prior moved whole domains closer to the deposited models but made the map-model FSC worse by
more than one Fourier shell on several maps; it is therefore off by default.

**A global first stage** (`global_fit`, off by default) is for a model of another state whose domains are turned by
10 - 20° and displaced by 5 - 15 Å, where a domain may lie over another domain's density. The model (one point per
residue) and the map's densest region (a cloud of points weighted by density) are compared as two distributions of
mass by unbalanced entropic optimal transport (Cuturi 2013; Chizat et al. 2018), debiased as a Sinkhorn divergence
(Feydy et al. 2019), at 12, 8 and 6 Å. Each residue is asked to move toward the density it is sent to; each domain
takes the rigid motion that best follows its residues, with the hinges between domains held together. The model as
given and `global_starts` - 1 randomly perturbed starts run through the same schedule; the result is kept only when it
correlates better with the map than the model as given, and the job then also refines the model as given and keeps the
refined model whose atoms have the higher local correlation. On the ten public maps of Raghu et al. (2025) it lowered
the C-alpha RMSD to the deposited models on 6 maps and raised it on 3 by at most 0.03 Å, at three times the run time.
On one map the masked map-model FSC 0.5 became worse by more than one Fourier shell (4.96 to 5.81 Å) with the RMSD
unchanged. It is off by default.

## After the refinement: side chains and truncation

**Building missing side chains** (`build_side_chains`, on). Residues truncated at C-beta or C-alpha, and UNK or
poly-Ala stretches named by a sequence (`side_chain_sequence`), get their side chain from ideal geometry, placed by the
rotamer search and refined locally. A residue needs its backbone N, CA and C for this: a C-alpha trace (from
`truncate` ca, for example) cannot be rebuilt. Each built side chain must then pass four tests. When the map job has
half maps, the side chains are built against half map 1 and tested on half map 2, which they have not seen. With
`use_half`, they are built and tested on the refinement's half alone, so that the other half stays free for the
report's FSC; without half maps they are built and tested on the full map. These two tests are in-sample and less
strict. With $Q_S$ the mean Q-score of the side-chain atoms ([[ModelValidate: how well an atomic model explains a map|modelvalidate]]),
$Q_B$ that of the backbone, $Q_{exp}(d_{loc})$ the Q-score expected at the local resolution, $\hat{\rho}$ the test map
z-scored at the atoms and $\sigma_s$ its standard deviation in the solvent,

$$Q_S - Q_{exp}(d_{loc}) \geq -0.35$$

$$Q_S - Q_B \geq -0.30$$

$$\langle \hat{\rho} \rangle_{side} / \langle \hat{\rho} \rangle_{N, CA, C} \geq 0.35$$

$$\langle \hat{\rho} \rangle_{side} / \sigma_s \geq 2$$

A side chain that fails any test is removed again. No side chain is built where the local resolution is coarser than
`side_chain_max_res_a`: in blurred density many wrong side chains pass. The thresholds and their calibration on public
maps with deposited models at 2.5 - 4.7 Å are described in the [side-chain building benchmark](https://github.com/dzyla/celeris/blob/main/docs/sidechain-build.md).

**Truncation** (`truncate` cb or ca, `truncate_res_a`) removes side chains past C-beta, or everything but C-alpha (a
C-alpha trace for maps of about 8 Å and coarser), optionally only where the local resolution is coarser than
`truncate_res_a`. The report counts such residues as truncated, not as missing atoms.

**Low-density stretches.** The report lists runs of residues the map does not support and chains that may be placed
outside their density; [[ModelValidate: how well an atomic model explains a map|modelvalidate]] describes the measure. Nothing is removed.

## In the code

The map level: crop, resample, blur, z-score; and the map term at the atoms.

<details><summary><code>celeris.modelrefine.MapLevel</code> · celeris/modelrefine.py:92 · 83 lines</summary>

```python
class MapLevel:
    """The map (optionally low-passed), on <= 0.7 A voxels, in a box around the model, z-scored at the atoms."""

    def __init__(self, v, apix, origin, res, x_ref, dev, pad_a=14.0, max_voxel=0.7, max_box=512, blur=None):
        self.res = res
        self.blur = BLUR if blur is None else float(blur)
        self.sigma = self.blur * res if res > 0 else 0.0
        self.self_term = None          # MapSelf: the model's own density at its atoms (refine_model sets it)
        t = torch.as_tensor(np.asarray(v), device=dev, dtype=torch.float32)
        o = torch.as_tensor(np.asarray(origin, np.float32), device=dev)
        lo = torch.floor((x_ref.min(0).values - pad_a - o) / apix).long().clamp_min(0)
        nz, ny, nx = t.shape
        hi = torch.ceil((x_ref.max(0).values + pad_a - o) / apix).long()
        hi = torch.min(hi, torch.tensor([nx, ny, nz], device=dev))
        c = t[int(lo[2]):int(hi[2]), int(lo[1]):int(hi[1]), int(lo[0]):int(hi[0])]
        self.o = o + lo.to(o.dtype) * apix
        shp = c.shape
        f = torch.fft.rfftn(c)
        kz, ky = torch.fft.fftfreq(shp[0], apix, device=dev), torch.fft.fftfreq(shp[1], apix, device=dev)
        kx = torch.fft.rfftfreq(shp[2], apix, device=dev)
        if res > 0:
            k2 = kz[:, None, None] ** 2 + ky[None, :, None] ** 2 + kx[None, None, :] ** 2
            f = f * torch.exp(-2 * math.pi ** 2 * self.sigma ** 2 * k2)     # an atom's blob at that resolution
            del k2
        ap2 = apix
        out = shp
        if apix > max_voxel:
            s = apix / 0.65
            out = tuple(min(max_box, int(math.ceil(n * s / 2) * 2)) for n in shp)
            need = 3 * 4 * np.prod(out) * 2
            if gpu.is_gpu(dev):
                from .engine import gpu_free
                while need > gpu_free(dev) and s > 1.05:
                    s *= 0.9
                    out = tuple(min(max_box, int(math.ceil(n * s / 2) * 2)) for n in shp)
                    need = 3 * 4 * np.prod(out) * 2
            # Axis-wise real resampling preserves voxel zero, odd end bins and
            # splits/merges even Nyquist components. Crops need not be cubic.
            t2 = fourier_resize(torch.fft.irfftn(f, s=shp), out)
            ap2 = apix * shp[2] / out[2]
            self.ap = torch.as_tensor([apix * shp[2] / out[2], apix * shp[1] / out[1], apix * shp[0] / out[0]], device=dev, dtype=torch.float32)
        else:
            t2 = torch.fft.irfftn(f, s=shp)
            self.ap = torch.as_tensor([apix, apix, apix], device=dev, dtype=torch.float32)
        del f, c
        self.size = torch.tensor([out[2], out[1], out[0]], device=dev, dtype=torch.float32)
        V = t2[None, None]
        vals = self._sample(V, x_ref)
        bg = float(t2.flatten()[::7].median())
        sd = float((vals - bg).std()) + 1e-6
        self.V = (V - bg) / sd
        self.apix2 = float(ap2)

    def _sample(self, V, x):
        g = ((x - self.o) / self.ap / (self.size - 1) * 2 - 1).reshape(1, 1, 1, -1, 3)
        return F.grid_sample(V, g, align_corners=True, padding_mode="border").reshape(-1)

    def rho(self, x):
        if TRILINEAR_CPU and x.device.type == "cpu" and V_CPU_OK(self.V):
            return _Trilinear.apply(x.reshape(-1, 3), self.V, self.o, self.ap, self.size)
        return self._sample(self.V, x)

    def local(self, lo, hi, dev):
        """The level cut to the box lo .. hi (A, (3,) xyz) on device dev: the same trilinear samples inside the box (the
        voxels of the cut are the level's own), the border value outside. score_rotamer_candidates relaxes one side
        chain in it on the CPU, where its few hundred atoms do not wait on GPU kernel launches."""
        out = MapLevel.__new__(MapLevel)
        lo = torch.as_tensor(np.asarray(lo, np.float32), device=self.o.device)
        hi = torch.as_tensor(np.asarray(hi, np.float32), device=self.o.device)
        # at least 2 voxels per axis inside the level: a box partly or wholly outside it (atoms moved past the level's
        # padding, e.g. by a morph) is cut to the level's edge slab, which gives the border values the whole level gives
        n = self.size.long()
        i1 = torch.ceil((hi - self.o) / self.ap).long() + 2
        i1 = torch.maximum(torch.minimum(i1, n), torch.full_like(n, 2))
        i0 = torch.floor((lo - self.o) / self.ap).long().clamp_min(0)
        i0 = torch.minimum(i0, i1 - 2)
        (x0, y0, z0), (x1, y1, z1) = i0.tolist(), i1.tolist()
        out.res, out.apix2, out.blur, out.sigma, out.self_term = self.res, self.apix2, self.blur, self.sigma, None
        out.V = self.V[:, :, z0:z1, y0:y1, x0:x1].to(dev).contiguous()
        out.o = (self.o + i0.to(self.o.dtype) * self.ap).to(dev)
        out.ap = self.ap.to(dev)
        out.size = torch.tensor([x1 - x0, y1 - y0, z1 - z0], device=dev, dtype=torch.float32)
        return out
```

</details>

[celeris/modelrefine.py lines 92-174 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelrefine.py#L92-L174)

<details><summary><code>celeris.modelrefine.map_objective</code> · celeris/modelrefine.py:372 · 6 lines</summary>

```python
def map_objective(level, zs, x):
    """The map part of the refinement target (to be maximised): sum z_i rho(x_i), less the model's own density when
    the level has a MapSelf."""
    t = (zs * level.rho(x)).sum()
    st = getattr(level, "self_term", None)
    return t - st.energy(x) if st is not None else t
```

</details>

[celeris/modelrefine.py lines 372-377 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelrefine.py#L372-L377)

Every geometry term (bond, angle, torsion, chiral, plane, Ramachandran, rotamer, C-beta, tether, contacts):

<details><summary><code>celeris.modelrefine.Energy.terms</code> · celeris/modelrefine.py:505 · 82 lines</summary>

```python
    def terms(self, x: torch.Tensor, groups=None) -> dict:
        """Each term's energy at x. groups (g, G): g a long group index per heavy atom (-1: none), G groups - each term
        is then a (G,) tensor, every restraint and contact counted in the group of its atoms (the largest index among
        them; groups that share no term: rotamer_search_batched's residues, each its own)."""
        from .restraints import dihedral, ride
        xh = ride(self.tt, x)
        if self.check_contacts or self.contact_xh is None:
            self.ensure_contacts(x, xh)
        t, w = self.tt, self.w
        if groups is None:
            def S(v, idx):
                return v.sum()
        else:
            gh, G = _group_index(t, groups[0]), int(groups[1])

            def S(v, idx):                                     # idx (items, k) atoms or (items,) group indices given
                g = idx if idx.dim() == 1 else gh[idx].amax(1)
                return v.new_zeros(G).index_add(0, g.clamp_min(0), v * (g >= 0))
        e = {}
        xb = take(x, t.bonds)
        d = norm3(xb[:, 0] - xb[:, 1])
        e["bond"] = S(((d - t.bond_d) / t.bond_s) ** 2, t.bonds) * w["bond"]
        if len(t.ang):
            xa = take(x, t.ang)
            u, v = xa[:, 0] - xa[:, 1], xa[:, 2] - xa[:, 1]
            a = torch.atan2(norm3(cross3(u, v)) + 1e-6, dot3(u, v)) * 180 / math.pi
            e["angle"] = S(((a - t.ang_v) / t.ang_s) ** 2, t.ang) * w["angle"]
        if len(t.tor):
            th = dihedral(take(x, t.tor)) * 180 / math.pi
            span = 360.0 / t.tor_p.clamp_min(1.0)
            dl = (th - t.tor_v + span / 2) % span - span / 2
            e["torsion"] = S((dl / t.tor_s) ** 2, t.tor) * w["torsion"]
        if len(t.chir):
            xc = take(x, t.chir)
            c = xc[:, 0]
            vol = dot3(xc[:, 1] - c, cross3(xc[:, 2] - c, xc[:, 3] - c))
            vol = torch.where(t.chir_abs, vol.abs(), vol)
            e["chiral"] = S(((vol - t.chir_v) / 0.2) ** 2, t.chir) * w["chiral"]
        if groups is None:
            e["plane"] = plane_energy(t, x) * w["plane"]
        elif t.plane_idx is not None:
            e["plane"] = S(plane_energy(t, x, per=True),
                           torch.where(t.plane_mask > 0, gh[t.plane_idx], torch.full_like(t.plane_idx, -1)).amax(1)) * w["plane"]
        if len(t.phi):
            ph, ps = dihedral(take(x, t.phi)), dihedral(take(x, t.psi))
            g = torch.stack([(ph / math.pi + 1) * 90 - 0.5, (ps / math.pi + 1) * 90 - 0.5], 1)
            g0 = g.floor()
            f = g - g0
            i0 = g0.long() % 180
            i1 = (i0 + 1) % 180
            # indexed by (class, cell): t.rama_e[t.rama_cls] made a (residues, 180, 180) copy every evaluation (4x 5VY5,
            # 41,888 atoms: 88 -> 1.7 ms per evaluation and gradient of this term on the CPU, the same energy)
            R, c = t.rama_e, t.rama_cls
            er = (R[c, i0[:, 0], i0[:, 1]] * (1 - f[:, 0]) * (1 - f[:, 1]) + R[c, i1[:, 0], i0[:, 1]] * f[:, 0] * (1 - f[:, 1])
                  + R[c, i0[:, 0], i1[:, 1]] * (1 - f[:, 0]) * f[:, 1] + R[c, i1[:, 0], i1[:, 1]] * f[:, 0] * f[:, 1])
            e["rama"] = S(er, torch.cat([t.phi, t.psi], 1)) * w["rama"]
        if groups is None:
            e["rotamer"] = (rotamer_energy(t, x) if w["rotamer"] > 0 else x.new_zeros(())) * w["rotamer"]
        elif w["rotamer"] > 0 and getattr(t, "rot_n", 0):
            gr = torch.full((t.rot_n,), -1, dtype=torch.long, device=x.device).scatter_reduce(
                0, t.rot_slot // 4, gh[t.rot_atoms].amax(1), "amax")
            e["rotamer"] = S(rotamer_energy(t, x, per=True), gr) * w["rotamer"]
        if len(t.cbeta):
            from .restraints import cbeta_deviation
            e["cbeta"] = S((cbeta_deviation(t, x) / CBETA_SIGMA) ** 2, t.cbeta) * w["cbeta"]
        if self.x_tether is not None:
            e["tether"] = S((((x[t.tether] - self.x_tether) / TETHER_SIGMA) ** 2).sum(1), gh[t.tether] if groups is not None else t.tether) * w["tether"]
        if self.pairs is not None and len(self.pairs):
            if groups is None:
                e["nonbonded"] = self._nonbonded(xh)
            else:
                p = self.pairs
                dd = norm3(xh[p[:, 0]] - xh[p[:, 1]]).clamp_min(1e-2)
                e["nonbonded"] = S((F.relu(self.r0m - dd) / NB_SIGMA) ** 2, p) * self.w["nonbonded"]
        if self.ref is not None:
            a, b, d0 = self.ref
            e["reference"] = self.w_ref * S(((x[a] - x[b]).norm(dim=1) - d0) ** 2, torch.stack([a, b], 1))
        if self.extra is not None:              # w r^2 / (1 + r^2 / alpha^2), r = (d - d0) / sigma; alpha 0: harmonic
            i, j, d0, s, wx, al = self.extra
            r2 = (((x[i] - x[j]).norm(dim=1) - d0) / s) ** 2
            e["restraints"] = S(wx * torch.where(al > 0, r2 / (1 + r2 / (al * al).clamp_min(1e-12)), r2), torch.stack([i, j], 1))
        return e
```

</details>

[celeris/modelrefine.py lines 505-586 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelrefine.py#L505-L586)

<details><summary><code>celeris.modelrefine.rotamer_energy</code> · celeris/modelrefine.py:647 · 14 lines</summary>

```python
def rotamer_energy(t, x: torch.Tensor, per: bool = False) -> torch.Tensor:
    """- sum over residues of log (sum over library rotamers f_j prod_chi exp(kappa / per^2 (cos(per (chi - mu)) - 1))
    + e^-9): the Top8000 rotamer mixture, the floor so that far from every rotamer nothing pulls through the barriers
    (the rotamer search moves those). Every residue type in one batch (restraints.Tensors._flat_rotamers)."""
    from .restraints import dihedral
    if not getattr(t, "rot_n", 0):
        return x.new_zeros(())
    chi = x.new_zeros(t.rot_n * 4).index_put((t.rot_slot,), dihedral(take(x, t.rot_atoms))).reshape(t.rot_n, 4)
    lp = (t.rot_kappa * (torch.cos(t.rot_per * (chi[t.rot_res] - t.rot_mu)) - 1)).sum(-1) + t.rot_logf      # (pairs,)
    with torch.no_grad():
        mx = torch.full((t.rot_n,), -9.0, device=x.device, dtype=x.dtype).scatter_reduce(0, t.rot_res, lp, "amax")
    s = x.new_zeros(t.rot_n).index_add(0, t.rot_res, torch.exp(lp - mx[t.rot_res])) + torch.exp(-9.0 - mx)
    v = -(mx + torch.log(s))
    return v if per else v.sum()
```

</details>

[celeris/modelrefine.py lines 647-660 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelrefine.py#L647-L660)

The weight trials and their violation score:

<details><summary><code>celeris.modelrefine._pick_weight</code> · celeris/modelrefine.py:1562 · 29 lines</summary>

```python
def _pick_weight(energy, x, level, grid, targets, iters, start, log):
    """Best trial map fit meeting geometry targets relative to the smallest
    weight's relaxed result; if none is feasible, choose the least violation.
    Keep its coordinates and actual optimizer diagnostics as a checkpoint.
    """
    best, best_v, best_rho, trace, base = grid[0], 1e18, -math.inf, [], None
    tb, ta = targets["bond"], targets["angle"]
    for w in sorted(grid):
        y = lbfgs(energy, x, level, w, iters)
        g = validate_geostd(energy.tt, y) if TRIAL_GEOSTD else validate_fast(energy.tt, y)
        with torch.no_grad():
            rho = float(map_objective(level, energy.zs, y)) / max(1, len(y))
            free = getattr(level, "free", None)     # cross-validated: rank by the map the refinement does not see
            if free is not None:
                rho = float((energy.zs * free.rho(y)).sum()) / max(1, len(y))
        base = base or g
        # a target that even the smallest weight misses after these few iterations is not the weight's doing
        v = (max(0.0, g["bond_rmsd"] - max(tb, base["bond_rmsd"] * 1.1)) / tb + max(0.0, g["angle_rmsd"] - max(ta, base["angle_rmsd"] * 1.05)) / ta
             + max(0.0, base["rama_favoured_pct"] - g["rama_favoured_pct"] - targets["rama_loss"]) / 1.0
             + max(0.0, g["rama_outliers_pct"] - base["rama_outliers_pct"] - 0.2) / 0.5
             + max(0.0, g["contact_score_riding"] - base["contact_score_riding"] - 2.0) / 5.0
             + max(0.0, g["rotamer_outliers_pct"] - base["rotamer_outliers_pct"] - 1.0) / 3.0)
        trace.append(dict(w=w, map=round(rho, 3), bond=round(g["bond_rmsd"], 4), angle=round(g["angle_rmsd"], 2), rama_fav=round(g["rama_favoured_pct"], 1),
                          rama_out=round(g["rama_outliers_pct"], 2), rot_out=round(g["rotamer_outliers_pct"], 2),
                          clash=round(g["contact_score_riding"], 1), violation=round(v, 3)))
        if v < best_v - 1e-9 or (abs(v - best_v) <= 1e-9 and rho > best_rho):
            best, best_v, best_rho = w, v, rho
            energy.weight_checkpoint = (y.clone(), w, g, dict(energy.last_optimization))
    return best, trace
```

</details>

[celeris/modelrefine.py lines 1562-1590 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelrefine.py#L1562-L1590)

The shift field of the morph, the prior's restraints and the transport of the global stage:

<details><summary><code>celeris.morphfit.shift_field</code> · celeris/morphfit.py:256 · 73 lines</summary>

```python
def shift_field(mom: Moments, x: torch.Tensor, zs: torch.Tensor, atom_res: torch.Tensor, pts: np.ndarray, res_a: float,
                search_a: float | None = None, step: float = SHIFT_STEP_A, planes: int = 0, log=print) -> dict:
    """One pass of the shift field at a level of resolution res_a: per residue the smoothed shift u (n, 3), the raw
    best shift t, the window's gain g and confidence c (module docstring).
    The scores are made a chunk of z-planes of the shift grid at a time (planes; 0: sized from free memory,
    _field_planes; halved when a chunk runs out of GPU memory): every (residue, shift) score of the whole grid at once
    was 3 floats x residues x shifts (32,000 residues x 31^3 shifts at 20 A: 10.7 GiB, twice). Kept per residue: the
    best penalised score so far, its shift and the scores at its 6 grid neighbours (a +z neighbour on the next chunk's
    first plane is read there); the result is the one-pass argmax."""
    dev = x.device
    nres = len(pts)
    search = search_a if search_a is not None else max(2.0 * step, SEARCH_FRAC * res_a)
    shifts, m = shift_grid(search, step, dev)
    n = 2 * m + 1
    plane = n * n
    cnt = torch.zeros(nres, device=dev).index_add_(0, atom_res, zs)
    sw = WINDOW_FRAC * res_a
    W = _gaussian_matrix(pts, sw, 2 * sw, dev)
    den = torch.sparse.mm(W, cnt[:, None]).clamp_min(1e-6)[:, :, None]
    prior = LAMBDA * (shifts ** 2).sum(1)
    zero = (len(shifts) - 1) // 2
    rows = torch.arange(nres, device=dev)
    best = torch.zeros(nres, dtype=torch.long, device=dev)
    best_v = torch.full((nres,), -math.inf, device=dev)
    nb = torch.zeros(nres, 7, device=dev)          # S at the best shift, at -x, +x, -y, +y, -z, +z of it
    s0 = torch.zeros(nres, device=dev)
    last = [None]                                  # the previous chunk's last plane of S

    def scores(z0, k):                             # S on planes z0 .. z0 + k - 1: (nres, k plane)
        s = score_table(mom, x, zs, atom_res, nres, shifts[z0 * plane:(z0 + k) * plane])
        S = torch.sparse.mm(W, s.reshape(nres, -1)).view(nres, -1, 3)
        del s
        return contrast(S.div_(den))

    def keep(z0, k, S):
        k0, w = z0 * plane, S.shape[1]
        if z0:                                     # a best on the plane before: its +z neighbour is this chunk's first plane
            on = torch.nonzero(best // plane == z0 - 1).flatten()
            nb[on, 6] = S[on, best[on] % plane]
        i = (S - prior[k0:k0 + w][None]).argmax(1)
        v = S[rows, i] - prior[k0 + i]
        r = torch.nonzero(v > best_v).flatten()    # (strictly: the first maximum along the grid, as one argmax)
        if len(r):
            li = i[r]
            best[r], best_v[r] = k0 + li, v[r]
            nb[r, 0] = S[r, li]
            nb[r, 1], nb[r, 2] = S[r, (li - 1).clamp_min(0)], S[r, (li + 1).clamp_max(w - 1)]
            nb[r, 3], nb[r, 4] = S[r, (li - n).clamp_min(0)], S[r, (li + n).clamp_max(w - 1)]
            low = li >= plane                      # -z within the chunk, else on the previous chunk's last plane
            prev = S[r, (li - plane).clamp_min(0)]
            if last[0] is not None:
                prev = torch.where(low, prev, last[0][r, li % plane])
            nb[r, 5] = prev
            nb[r, 6] = S[r, (li + plane).clamp_max(w - 1)]
        if k0 <= zero < k0 + w:
            s0.copy_(S[:, zero - k0])
        last[0] = S[:, w - plane:].clone()

    per = planes or _field_planes(dev, nres, plane, n)
    done = gpu.in_batches(scores, keep, n, per)
    if done < per:
        log(f"[morph] shift field: out of GPU memory with {per} of {n} planes of trial shifts per pass, continued with {done}")
    last[0] = None
    ix, iy, iz = best % n, (best // n) % n, best // plane
    t = torch.stack([_parabola(ix, nb[:, 1], nb[:, 0], nb[:, 2], n, m, step),
                     _parabola(iy, nb[:, 3], nb[:, 0], nb[:, 4], n, m, step),
                     _parabola(iz, nb[:, 5], nb[:, 0], nb[:, 6], n, m, step)], 1)
    g = best_v - s0
    c = ((g - G0) / (G1 - G0)).clamp(0, 1)
    sv = SMOOTH_FRAC * res_a
    V = _gaussian_matrix(pts, sv, 2 * sv, dev)
    u = torch.sparse.mm(V, c[:, None] * t) / torch.sparse.mm(V, torch.ones(nres, 1, device=dev))
    return dict(u=u, t=t, gain=g, conf=c, search_a=search)
```

</details>

[celeris/morphfit.py lines 256-328 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/morphfit.py#L256-L328)

<details><summary><code>celeris.modelprior.restraints</code> · celeris/modelprior.py:244 · 43 lines</summary>

```python
def restraints(T, x_pred, conf: Confidence, weight: float = 1.0, labels=None) -> dict:
    """The prior's distance restraints on the C-alphas (module docstring): {i, j (atom indices), d0, sigma, w, alpha
    (arrays), per_residue (count per residue), pairs, dropped_pae, residues_free}. labels (domains per residue): without
    a PAE, pairs only within a domain (a pair across a hinge would hold the arrangement the rigid stage changes)."""
    from scipy.spatial import cKDTree
    res = conf.res
    x = np.asarray(x_pred, np.float64)
    f = factor(conf.plddt)
    use = np.flatnonzero(res["protein"] & (f > 0))
    n_res = len(res["idx"])
    empty = dict(i=np.zeros(0, np.int64), j=np.zeros(0, np.int64), d0=np.zeros(0), sigma=np.zeros(0), w=np.zeros(0),
                 alpha=np.zeros(0), per_residue=np.zeros(n_res, int), pairs=0, dropped_pae=0,
                 residues_free=int((res["protein"] & (f <= 0)).sum()))
    if len(use) < 2:
        return empty
    ca = x[res["idx"][use]]
    pr = cKDTree(ca).query_pairs(D_MAX, output_type="ndarray")
    if not len(pr):
        return empty
    a, b = use[pr[:, 0]], use[pr[:, 1]]
    same = res["chain"][a] == res["chain"][b]
    from .modelgeom import resnum_int
    num = resnum_int(res["num"])
    keep = ~same | (np.abs(num[a] - num[b]) >= SEQ_MIN)
    a, b = a[keep], b[keep]
    if conf.has_pae:
        s = conf.pair_pae(a, b)
        ok = np.isfinite(s) & (s <= PAE_MAX)
    else:
        e = plddt_error(conf.plddt)
        s = np.sqrt(e[a] ** 2 + e[b] ** 2)
        ok = (res["chain"][a] == res["chain"][b]) & (s <= PAE_MAX)
        if labels is not None:
            ok &= np.asarray(labels)[a] == np.asarray(labels)[b]
    dropped = int((~ok).sum())
    a, b, s = a[ok], b[ok], s[ok]
    ia, ib = res["idx"][a], res["idx"][b]
    d0 = np.linalg.norm(x[ia] - x[ib], axis=1)
    w = float(WEIGHT * weight) * np.minimum(f[a], f[b])
    per = np.bincount(a, minlength=n_res) + np.bincount(b, minlength=n_res)
    return dict(i=ia.astype(np.int64), j=ib.astype(np.int64), d0=d0, sigma=np.maximum(s, SIGMA_MIN), w=w,
                alpha=np.full(len(a), ALPHA), per_residue=per, pairs=int(len(a)), dropped_pae=dropped,
                residues_free=empty["residues_free"])
```

</details>

[celeris/modelprior.py lines 244-286 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/modelprior.py#L244-L286)

<details><summary><code>celeris.globalfit.sinkhorn</code> · celeris/globalfit.py:195 · 16 lines</summary>

```python
def sinkhorn(x, a, y, b, blur_a: float, reach_a: float | None = -1.0, iters: int | None = None, init=None) -> dict:
    """Entropic transport of mass a at x onto mass b at y (cost |x - y|^2 / 2, eps = blur^2; reach: KL-relaxed marginals,
    None: balanced; default REACH_A). Returns {f, g (dual potentials), target (per x the barycentre of what it is sent
    to), mass (per x the share of its mass sent)}."""
    reach_a = REACH_A if reach_a is not None and reach_a < 0 else reach_a
    iters = SINK_ITERS if iters is None else int(iters)
    eps = float(blur_a) ** 2
    lam = 1.0 if reach_a is None else 1.0 / (1.0 + eps / float(reach_a) ** 2)
    la, lb = a.clamp_min(1e-30).log(), b.clamp_min(1e-30).log()
    f, g = (torch.zeros(len(x), device=x.device), torch.zeros(len(y), device=x.device)) if init is None else init
    for _ in range(iters):
        g = lam * _softmin(eps, y, x, la + f / eps)
        f = lam * _softmin(eps, x, y, lb + g / eps)
    tgt, lse = _barycentre(eps, x, y, lb + g / eps)
    mass = torch.exp(f / eps + lse).clamp_max(1e6)        # sum_j P_ij / a_i
    return dict(f=f, g=g, target=tgt, mass=mass)
```

</details>

[celeris/globalfit.py lines 195-210 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/globalfit.py#L195-L210)

The four tests a built side chain must pass:

<details><summary><code>celeris.sidechains.accept</code> · celeris/sidechains.py:356 · 29 lines</summary>

```python
def accept(f: dict, q_margin: float = None, ratio_min: float = None, z_min: float = None,
           qb_margin: float = "default", max_res: float = None) -> tuple[bool, str, list]:
    """(kept, why not, the failed tests' codes: res / q / qb / ratio / z) of a residue's features by the rule above.
    max_res: a residue whose local resolution is coarser than this (A; default MAX_LOCAL_RES_A, 0: no limit) is not
    built whatever its density reads."""
    q_margin = Q_MARGIN if q_margin is None else q_margin
    ratio_min = RATIO_MIN if ratio_min is None else ratio_min
    z_min = Z_MIN if z_min is None else z_min
    qb_margin = QB_MARGIN if qb_margin == "default" else qb_margin
    max_res = MAX_LOCAL_RES_A if max_res is None else max_res
    why, codes = [], []
    lr = f.get("local_res_raw", f.get("local_res", np.nan))
    if max_res and np.isfinite(lr) and lr > max_res:
        why.append(f"local resolution {lr:.1f} A coarser than {max_res:g} A")
        codes.append("res")
    q, ratio, z, qb = (f.get(k, np.nan) for k in ("q", "ratio", "z", "q_backbone"))
    if not np.isfinite(q) or q - f["q_expected"] < q_margin:
        why.append(f"side-chain Q {q:.2f} < {f['q_expected'] + q_margin:.2f}")
        codes.append("q")
    if qb_margin is not None and (not np.isfinite(q) or not np.isfinite(qb) or q - qb < qb_margin):
        why.append(f"side-chain Q {q:.2f} < backbone Q {qb:.2f} {qb_margin:+.2f}")
        codes.append("qb")
    if not np.isfinite(ratio) or ratio < ratio_min:
        why.append(f"side chain / backbone density {ratio:.2f} < {ratio_min:g}")
        codes.append("ratio")
    if not np.isfinite(z) or z < z_min:
        why.append(f"side-chain density {z:.1f} sd < {z_min:g}")
        codes.append("z")
    return (not why), "; ".join(why), codes
```

</details>

[celeris/sidechains.py lines 356-384 on GitHub](https://github.com/dzyla/celeris/blob/5987584de/celeris/sidechains.py#L356-L384)

## Settings

The job has two inputs: *map*, the map job the model is refined against (or `map_path`), and *model_job*, a job
holding the model, such as a Fit model job (or `model`).

| Setting | Default | What it changes |
|---|---|---|
| `model` | (empty) | The model: a PDB ID or a .pdb / .cif file in the map's frame; empty: the model of the *model_job* input. |
| `assembly` | (empty) | For a PDB ID: a biological assembly (1, 2, ...) instead of the deposited model. |
| `conformer` | (empty) | Alternate conformers: a label (A, B, ...) refines that conformer and the shared atoms and writes only those; auto refines each residue's highest-occupancy conformer and writes the others back with their residues, moved with its backbone; empty acts as auto on a model with alternate conformers and keeps every atom otherwise. |
| `chains` | (empty) | Refine only these chains (for example "A, B"); empty: the whole model. |
| `drop_chains` | (empty) | Leave these chains out (partners the map does not hold); auto: the chains whose correlation, atom inclusion and density are far below the best chain's. The per-chain numbers are reported either way. |
| `cls` | 0 | When the map input has classes: the class (1-based); 0: the class with the most particles. |
| `map_path` | (empty) | An .mrc file instead of the map input. |
| `resolution_a` | 0 | The map's resolution $d$, which sets the blur cascade; 0: the map job's (required when the job has none). |
| `use_half` | 0 | Refine against half map 1 or 2 only, so that the report can compare the fit to the other half (overfitting); 0: the full map. |
| `rotamers` | on | The rotamer search at the last level. |
| `peptide_flips` | on | The peptide-flip search at the last level (maps of 4 Å or better). |
| `cdl` | on | Backbone angle and bond targets from the conformation-dependent library; off: the library's fixed targets. |
| `b_max` | 999 Å² | The upper bound of the B-factors. The summary counts residues near it: a weak or misplaced part at a large B adds little to CC_mask. |
| `final_blur` | 0.15 | The last level's blur as a fraction of $d$ (the other levels: 0.225). |
| `restraint_sigma_scale` | 1.0 | The standard deviations of Celeris's own restraint entries as a multiple of the measured spread. Jobs made before this setting existed refined at 1.5 and keep it when run again or opened in the editor. |
| `adp` | on | One B per residue after the coordinates. |
| `morph` | auto | The morph before the refinement: auto (when its test finds displaced parts), on, off. |
| `morph_resolution_a` | 0 | The morph's resolution $d_m$; 0: the larger of 8 Å and $2d$. |
| `morph_domains` | auto | The morph's rigid bodies: auto (structural domains, then chains and their domains), chains, domains, none (the shift field alone). |
| `map_weight` | 0 | A fixed map weight instead of the trials; 0: the trials. Larger fits the map harder at the geometry's expense. |
| `target_bonds_a` | 0.010 Å | The trials' limit on rms bond deviation. |
| `target_angles_deg` | 0.8° | The trials' limit on rms angle deviation. |
| `validate` | on | The full model report of the refined and of the input model. |
| `q_scores` | on | Q-scores per atom and residue in the report. |
| `edits` | (empty) | Set by the model editor's Save: the edited model is written and scored as this job's model, not refined again. |
| `score_only` | off | The model as given is written and scored, not refined (to open a model and a map in the editor). |
| `all_atom` | on | The report's clashscore (MolProbity's definition), with hydrogens placed as MolProbity's Reduce places them; off: no clashscore, heavy-atom contacts under that name (faster). |
| `build_side_chains` | on | Build truncated side chains where the held-out density supports them (above). |
| `side_chain_max_res_a` | 5 Å | No side chain built where the local resolution is coarser; 0: no limit. |
| `side_chain_sequence` | (empty) | A FASTA sequence naming UNK residues and poly-Ala runs; empty: the sample's sequences. |
| `truncate` | off | After refining and building: cb (side chains removed past C-beta) or ca (a C-alpha trace). |
| `truncate_res_a` | 0 | Truncate only residues whose local resolution is coarser than this; 0: every residue. |
| `ligand_restraints` | (empty) | Restraint dictionaries (monomer-library mmCIF) for ligands the library lacks or whose entry they replace; empty: such ligands are restrained to their own input geometry. |
| `disulfides` | auto | Which cysteine pairs are bonded: auto (the model's disulfide records, plus pairs with SG-SG below 3 Å), keep (the records only), off. Pairs that could close are reported, never bonded. |
| `prior` | off | A structure prediction as a prior: auto (when the model is recognised as a prediction), prediction (the B column holds pLDDT), rigid (the domain stage alone), off. |
| `prior_pae` | (empty) | The prediction's PAE file (AlphaFold DB, AlphaFold, ColabFold or AlphaFold 3 JSON, Boltz .npz), or one per chain (A=a.json, B=b.json); empty: the file beside the model, else the pLDDT alone. |
| `prior_weight` | 1.0 | The prior restraints' strength, as a multiple of the default. |
| `global_fit` | off | The global first stage for a model of another state: on, off. Two to three times the run time. |
| `global_starts` | 8 | The global stage's starts: the model as given and random turns (up to 12°) and shifts (up to 3 Å) of its domains. |

The default of `target_bonds_a` is the rms bond deviation phenix.real_space_refine aims for by default; that of
`target_angles_deg` is 0.8°, measured against the restraints' own targets, so that models refined at the defaults on
the development maps reach MolProbity angle deviations of 0.83–0.91° (Phenix's own models: 0.81–1.07°). The defaults
of `prior` and `global_fit` are off because neither met its test without a regression on public maps (above).

## Reading the results

- **The job's page** opens on the key numbers, the residues to check and the files; the map, the 3D view and the
  model editor load when *Show model in map* or *Open in Exemplar* is clicked.
- **Input against refined.** The page shows the input model's report next to the refined one's, with an improvement
  line (Q, CC_mask, clashscore). A good refinement raises CC_mask and Q while the bond and angle deviations stay near
  their targets.
- **Two sets of geometry numbers.** The job's own Ramachandran, rotamer and contact numbers come from the restraints'
  Top8000 grids and their contact term with riding hydrogens (a contact count, not a clashscore); the report's are
  [[ModelValidate: how well an atomic model explains a map|modelvalidate]]'s, whose clashscore is MolProbity's. They differ. MolProbity itself remains the reference before deposition. The reported bond and
  angle deviations are against the library's fixed targets, as MolProbity reports them against its own, also when `cdl` is on; the weight
  trials judge against the targets the refinement uses, so with the CDL the deviations from the fixed targets can exceed
  `target_angles_deg`.
- **map_weight** in the summary is the weight chosen at the last level. A very small one means the geometry targets
  could not be held with more map: a strained start, or a map weaker than its stated resolution.
- **Overfitting.** Run once with `use_half` 1: if FSC_work rises clearly above FSC_free in the report, the weight is
  too high for this map.
- **Performance against phenix.real_space_refine.** On 16 EMDB entries from a pre-specified list of 19, refined
  against one half map and scored against the other, RefineModel at its defaults fitted the half map not used in
  refinement better than phenix.real_space_refine 2.1 at its defaults on all 16 (median paired FSC difference +0.041,
  95 % interval +0.024 to +0.081), at median MolProbity angle and bond deviations of 0.86° and 0.0047 Å against 0.83°
  and 0.0037 Å, clashscore 3.2 against 9.9; with the geometry matched to Phenix's within pre-specified tolerances (15 of
  16 entries) the difference was +0.021 (+0.011 to +0.079) ([record](https://github.com/dzyla/celeris/blob/main/records/benchmarks/e4-matched-geometry-rc2.md)).
  On the 58 full-map runs that both programs finished, from 30
  public EMDB / PDB pairs at 1.8 - 4.5 Å (28 refined from both the deposited model and a start perturbed by about
  1 Å, two from one of these starts), RefineModel reached a higher median CC_mask than
  phenix.real_space_refine 1.21.2, with fewer clashes and rotamer outliers, while Phenix reached higher Q-scores and
  stayed closer to the deposited coordinates; the [benchmark report](https://github.com/dzyla/celeris/blob/main/docs/model-refine-benchmark.md) gives the details.

## Pitfalls

- **A model in the wrong place.** The cascade corrects errors of 1 - 2 Å; the morph (auto) corrects displaced parts
  up to tens of ångströms when they still overlap their density. A domain in another conformation that lies over the
  wrong density needs [[FitModel: placing an atomic model in a map|fitmodel]] with `per_chain`, or `global_fit`, first. The largest moves are the least certain:
  a chain moved tens of ångströms can land in density that is not its own, with a high CC and a low Q. Check such
  chains on the page.
- **The wrong resolution.** `resolution_a` sets the blur cascade and the expected Q-score; a value much finer than the
  map's true resolution makes the last level fit noise.
- **Overfitting at a high weight.** The weight trials protect the geometry, not the fit to the noise; the half-map
  test (`use_half`) measures that.
- **Alternate conformers** are not refined as such: by default each residue's highest-occupancy conformer is refined
  and the others only follow its backbone. Name a conformer with `conformer` to refine that one alone.
- **Limitations.** One isotropic B per residue (no per-atom, anisotropic or TLS B); occupancies are not refined, nor are the minor alternate conformers;
  riding hydrogens act in the contacts only, not in the map term; the job has no non-crystallographic-symmetry or
  secondary-structure restraints (the model editor has user, reference and hydrogen-bond restraints); the target is
  in real space only.
- **Editing by hand.** A refined model's page has an Edit tab, the model editor, with zone refinement, tugging and
  annealing on the same energy, rotamer and peptide-flip tools and loop rebuilding (Parsons et al. 2005; Canutescu
  and Dunbrack 2003). Its view, mouse, keys and map colours and its real-space refinement of a zone follow Coot
  (Emsley et al. 2010); pulling atoms while the refinement runs follows ISOLDE (Croll 2018); glycans are built tree by
  tree as in Emsley and Crispin (2018). Saving makes a new RefineModel job with `edits`. The user guide describes it.

## References

1. Afonine PV, Poon BK, Read RJ, Sobolev OV, Terwilliger TC, Urzhumtsev A, Adams PD (2018) Real-space refinement in PHENIX for cryo-EM and crystallography. *Acta Crystallographica Section D* 74:531-544. [doi:10.1107/S2059798318006551](https://doi.org/10.1107/S2059798318006551)
2. Yamashita K, Palmer CM, Burnley T, Murshudov GN (2021) Cryo-EM single-particle structure refinement and map calculation using Servalcat. *Acta Crystallographica Section D* 77:1282-1291. [doi:10.1107/S2059798321009475](https://doi.org/10.1107/S2059798321009475)
3. Croll TI (2018) ISOLDE: a physically realistic environment for model building into low-resolution electron-density maps. *Acta Crystallographica Section D* 74:519-530. [doi:10.1107/S2059798318002425](https://doi.org/10.1107/S2059798318002425)
4. Emsley P, Lohkamp B, Scott WG, Cowtan K (2010) Features and development of Coot. *Acta Crystallographica Section D* 66:486-501. [doi:10.1107/S0907444910007493](https://doi.org/10.1107/S0907444910007493)
5. Emsley P, Crispin M (2018) Structural analysis of glycoproteins: building N-linked glycans with Coot. *Acta Crystallographica Section D: Structural Biology* 74:256-263. [doi:10.1107/S2059798318005119](https://doi.org/10.1107/S2059798318005119)
6. Moriarty NW, Grosse-Kunstleve RW, Adams PD (2009) electronic Ligand Builder and Optimization Workbench (eLBOW): a tool for ligand coordinate and restraint generation. *Acta Crystallographica Section D* 65:1074-1080. [doi:10.1107/S0907444909029436](https://doi.org/10.1107/S0907444909029436)
7. Moriarty NW, Case DA, Liebschner D, Adams PD (2026) Validated ligand geometries for macromolecular refinement restraints and molecular-mechanics force fields. *Acta Crystallographica Section D* 82:216-226. [doi:10.1107/S2059798326000975](https://doi.org/10.1107/S2059798326000975)
8. Williams CJ, Headd JJ, Moriarty NW, Prisant MG, Videau LL, Deis LN, Verma V, Keedy DA, Hintze BJ, Chen VB, et al. (2018) MolProbity: More and better reference data for improved all-atom structure validation. *Protein Science* 27:293-315. [doi:10.1002/pro.3330](https://doi.org/10.1002/pro.3330)
9. Hintze BJ, Lewis SM, Richardson JS, Richardson DC (2016) Molprobity's ultimate rotamer-library distributions for model validation. *Proteins* 84:1177-1189. [doi:10.1002/prot.25039](https://doi.org/10.1002/prot.25039)
10. Engh RA, Huber R (2006) Structure quality and target parameters. *International Tables for Crystallography* F:382-392. [doi:10.1107/97809553602060000695](https://doi.org/10.1107/97809553602060000695)
11. Word JM, Lovell SC, LaBean TH, Taylor HC, Zalis ME, Presley BK, Richardson JS, Richardson DC (1999) Visualizing and quantifying molecular goodness-of-fit: small-probe contact dots with explicit hydrogen atoms. *Journal of Molecular Biology* 285:1711-1733. [doi:10.1006/jmbi.1998.2400](https://doi.org/10.1006/jmbi.1998.2400)
12. Berkholz DS, Shapovalov MV, Dunbrack RL, Karplus PA (2009) Conformation dependence of backbone geometry in proteins. *Structure* 17:1316-1325. [doi:10.1016/j.str.2009.08.012](https://doi.org/10.1016/j.str.2009.08.012)
13. Moriarty NW, Tronrud DE, Adams PD, Karplus PA (2014) Conformation-dependent backbone geometry restraints set a new standard for protein crystallographic refinement. *The FEBS Journal* 281:4061-4071. [doi:10.1111/febs.12860](https://doi.org/10.1111/febs.12860)
14. Peng LM, Ren G, Dudarev SL, Whelan MJ (1996) Robust Parameterization of Elastic and Absorptive Electron Atomic Scattering Factors. *Acta Crystallographica Section A* 52:257-276. [doi:10.1107/S0108767395014371](https://doi.org/10.1107/S0108767395014371)
15. Oeffner RD, Croll TI, Millán C, Poon BK, Schlicksup CJ, Read RJ, Terwilliger TC (2022) Putting AlphaFold models to work with phenix.process_predicted_model and ISOLDE. *Acta Crystallographica Section D* 78:1303-1314. [doi:10.1107/S2059798322010026](https://doi.org/10.1107/S2059798322010026)
16. Hiranuma N, Park H, Baek M, Anishchenko I, Dauparas J, Baker D (2021) Improved protein structure refinement guided by deep learning based accuracy estimation. *Nature Communications* 12:1340. [doi:10.1038/s41467-021-21511-x](https://doi.org/10.1038/s41467-021-21511-x)
17. Terwilliger TC, Read RJ, Adams PD, Brunger AT, Afonine PV, Grosse-Kunstleve RW, Hung LW (2012) Improved crystallographic models through iterated local density-guided model deformation and reciprocal-space refinement. *Acta Crystallographica Section D* 68:861-870. [doi:10.1107/S0907444912015636](https://doi.org/10.1107/S0907444912015636)
18. Fadini A, Li M, McCoy AJ, Banjara S, Okumura H, Napier E, Fontana P, Khan AR, Jovine L, Terwilliger TC, et al. (2026) AlphaFold as a prior: experimental structure determination conditioned on a pretrained neural network. *Nature Methods* 23:785-795. [doi:10.1038/s41592-026-03047-4](https://doi.org/10.1038/s41592-026-03047-4)
19. Raghu R, Levy A, Wetzstein G, Zhong ED (2025) Multiscale guidance of protein structure prediction with heterogeneous cryo-EM data. *Advances in Neural Information Processing Systems 38*, 11329-11357. [doi:10.52202/085713-0344](https://doi.org/10.52202/085713-0344)
20. Nicholls RA, Fischer M, McNicholas S, Murshudov GN (2014) Conformation-independent structural comparison of macromolecules with ProSMART. *Acta Crystallographica Section D* 70:2487-2499. [doi:10.1107/S1399004714016241](https://doi.org/10.1107/S1399004714016241)
21. Croll TI, Read RJ (2021) Adaptive Cartesian and torsional restraints for interactive model rebuilding. *Acta Crystallographica Section D* 77:438-446. [doi:10.1107/S2059798321001145](https://doi.org/10.1107/S2059798321001145)
22. Cuturi M (2013) Sinkhorn distances: lightspeed computation of optimal transport. *Advances in Neural Information Processing Systems 26*. <https://papers.nips.cc/paper_files/paper/2013/hash/af21d0c97db2e27e13572cbf59eb343d-Abstract.html>
23. Chizat L, Peyré G, Schmitzer B, Vialard FX (2018) Scaling algorithms for unbalanced optimal transport problems. *Mathematics of Computation* 87:2563-2609. [doi:10.1090/mcom/3303](https://doi.org/10.1090/mcom/3303)
24. Feydy J, Séjourné T, Vialard FX, Amari S, Trouvé A, Peyré G (2019) Interpolating between optimal transport and MMD using Sinkhorn divergences. *Proceedings of Machine Learning Research (AISTATS 2019)* 89:2681-2690. <https://proceedings.mlr.press/v89/feydy19a.html>
25. Pintilie G, Zhang K, Su Z, Li S, Schmid MF, Chiu W (2020) Measurement of atom resolvability in cryo-EM maps with Q-scores. *Nature Methods* 17:328-334. [doi:10.1038/s41592-020-0731-1](https://doi.org/10.1038/s41592-020-0731-1)
26. Parsons J, Holmes JB, Rojas JM, Tsai J, Strauss CEM (2005) Practical conversion from torsion space to Cartesian space for in silico protein synthesis. *Journal of Computational Chemistry* 26:1063-1068. [doi:10.1002/jcc.20237](https://doi.org/10.1002/jcc.20237)
27. Canutescu AA, Dunbrack RL Jr (2003) Cyclic coordinate descent: A robotics algorithm for protein loop closure. *Protein Science* 12:963-972. [doi:10.1110/ps.0242703](https://doi.org/10.1110/ps.0242703)
