# How it works: the Celeris wiki

The same pages are served by the dashboard at /docs/wiki (the *How it works* links beside each job form and job page). Here the source of each function is shown as it is at commit `5987584` (open a folded block; the link under it opens the file at those lines on GitHub). The pages are generated from [docs/wiki](https://github.com/dzyla/celeris/tree/5987584de/docs/wiki); the job pages are listed below and in the sidebar.

You do not need the math to start. Every page opens with a part **in plain words**, and 24 interactive
figures run the methods in small, in your browser.

## Learn by trying

A route through the interactive figures, in the order in which a data set is processed. Each takes a few minutes, and
below each is a list of things to try.

1. [[From movies to a map|overview]]: why thousands of noisy pictures are averaged.
2. [[MotionCtf: from movies to micrographs with a fitted CTF|motionctf]]: the sample moves while it is filmed; line up the frames.
3. [[The contrast transfer function|ctf]]: why a picture in focus shows almost nothing, and what defocus costs.
4. [[Pick and ManualPick: finding particles on micrographs|pick]]: slide a disc over a micrograph, and see how scores become picks.
5. [[Class2D: maximum-likelihood 2D classification|class2d]]: turn a guess until it fits a picture, and see blurs become views of the protein.
6. [[Fourier transforms, sampling and filters|fourier]]: take a picture apart into waves; most of what follows happens there.
7. [[Projections and the central slice|projection]]: each picture is a shadow of the protein, and a slice through its waves.
8. [[Reconstruct: a 3D map from images at known poses|reconstruct]]: how slices fit together along their common lines, and how they make a map.
9. [[InitialModel: an ab initio 3D map|initialmodel]]: how small groups of pictures shape random blobs, and what a refinement does differently.
10. [[Refine3D: gold-standard 3D refinement|refine3d]]: find the side from which a picture was taken, and build the map from many; further down, the search in detail and a face that appears in noise.
11. [[Resolution: the Fourier shell correlation|fsc]]: how much of the detail can be trusted.
12. [[Symmetry and the asymmetric unit|symmetry]]: search a part of all directions, and use each picture several times.
13. [[Class3D and HeteroRefine: sorting particles into 3D classes|class3d]]: decide which of two maps explains a picture, sort them all, and check whether the groups are real.
14. [[LocalRefine: a focused refinement of one region|localrefine]]: bring the swinging arm of a virus spike into focus.
15. [[Local regularisation of refinement references|localreg]]: keep the detail where there is some, and remove the noise where there is none.
16. [[Sharpen: B-factor, FSC weighting and local resolution|sharpen]]: bring out the fine detail without bringing out the noise.
17. [[RefineModel: real-space refinement of an atomic model|refinemodel]]: an atomic model between the pull of the map and the rules of chemistry.

Two more are about special samples: [[HelicalSymmetry: candidate helical symmetries from segments, a map, or both|helicalsymmetry]] for filaments and [[Reconstruct tomograms: weighted back-projection|tomoreconstruct]] for cells in three
dimensions.

## How the pages are built

Each job page has the same parts:

- **In plain words**: what the job does and what can go wrong, without math.
- **The problem**: what the job is for, in terms of the data.
- **The model**: what is assumed about the images (the physics and the noise), written as math.
- **The algorithm**: the steps the code takes, in order.
- **In the code**: the functions that do it. Their source is shown as it is in the installed version (open a block
  to read it), with a link to the file.
- **Settings**: what each important setting changes, and when to move it.
- **Reading the results**: what the job's numbers and figures mean, and the pitfalls.

Readers who want the math should read the concept pages first, in order: they build on each other.

## Concepts

- [[From movies to a map|overview]]: the whole route, from movies on the detector to a map and a model.
- [[Fourier transforms, sampling and filters|fourier]]: why most of the processing happens in Fourier space; sampling, binning, filters.
- [[The contrast transfer function|ctf]]: what the microscope does to the image, and how it is fitted and corrected.
- [[Projections and the central slice|projection]]: each image is a projection of the 3D map; the central slice theorem.
- [[Maximum likelihood and expectation-maximisation|likelihood]]: how poses and classes are decided from noisy images; expectation-maximisation.
- [[Resolution: the Fourier shell correlation|fsc]]: how resolution is measured, and why half sets have to stay apart.
- [[Symmetry and the asymmetric unit|symmetry]]: point groups, the asymmetric unit and symmetry expansion.
- [[Breaking symmetry: relaxation, expansion and localized reconstruction|symmetry-relaxation]]: nearly symmetric particles: symmetry relaxation, expansion with local refinement, and
  localized reconstruction, and which to use when.
- [[Masks, B-factors and sharpening|masks-sharpening]]: solvent masks, B-factors, sharpening and local resolution.
- [[Local regularisation of refinement references|localreg]]: how the references of a refinement are regularised region by region, from each half alone.

## Job pages

| Page | Job types |
|---|---|
| [Align tilt series: the geometry of every tilt](tomoalign) | TomoAlign |
| [AmyloidInitialModel: the first map of an amyloid from its 2D classes](amyloidinitialmodel) | AmyloidInitialModel |
| [Best micrographs: which micrographs gave the good particles](bestmicrographs) | BestMicrographs |
| [Class2D: maximum-likelihood 2D classification](class2d) | Class2D |
| [Class3D and HeteroRefine: sorting particles into 3D classes](class3d) | Class3D, HeteroRefine |
| [ClassAverages: 2D class averages again, from stored alignments](classaverages) | ClassAverages |
| [Crop subtomograms: 3D cubes with their missing wedges](tomocropsubvolumes) | TomoCropSubvolumes |
| [CtfRefine: per-particle defocus and the microscope's optics](ctfrefine) | CtfRefine |
| [Curate: which micrographs go on to picking](curate) | Curate |
| [DeepPick: learned particle picking](deeppick) | DeepPick |
| [Denoise: micrographs and tomograms for the eye](denoise) | Denoise |
| [DensityModify: half-map density modification](densitymodify) | DensityModify |
| [Export to Dynamo: picks and poses as a Dynamo table](tomoexportdynamo) | TomoExportDynamo |
| [Extract tilt stacks: particles as stacks of 2D images](tomoextract) | TomoExtract |
| [Extract: cutting particle images out of the micrographs](extract) | Extract |
| [Filaments: tracing, drawing and learning filaments](filaments) | FilamentNet, FilamentPick |
| [Fill the missing wedge: learned wedge filling of tomograms](tomodewedge) | TomoDewedge |
| [Find unexplained density: what the model leaves out](unexplained) | UnexplainedDensity |
| [FitModel: placing an atomic model in a map](fitmodel) | FitModel |
| [Gains by step: which correction improved the map](attributegains) | AttributeGains |
| [HelicalIndex: candidate helical symmetries from layer lines](helicalindex) | HelicalIndex |
| [HelicalScan: helical symmetries scanned against the class averages](helicalscan) | HelicalScan |
| [HelicalSearch: the helical symmetry of a map](helicalsearch) | HelicalSearch |
| [HelicalSymmetry: candidate helical symmetries from segments, a map, or both](helicalsymmetry) | HelicalSymmetry |
| [Import from Dynamo: a Dynamo particle table as picks in 3D](tomoimportdynamo) | TomoImportDynamo |
| [ImportPicks: another program's particle locations on this project's micrographs](importpicks) | ImportPicks |
| [InitialModel: an ab initio 3D map](initialmodel) | InitialModel |
| [Interfaces: buried surface, energies and bonds between the chains of a model](interfaces) | Interfaces |
| [Ligand report: the evidence for each bound ligand](ligandreport) | LigandReport |
| [LocalRefine: a focused refinement of one region](localrefine) | LocalRefine |
| [Manifold3D: a non-linear latent space of the particles (experimental)](manifold3d) | Manifold3D |
| [MapScore: particles against a map and against controls](mapscore) | MapScore |
| [MaskCreate: soft masks from a map](maskcreate) | MaskCreate |
| [ModelFromSequence: an atomic model from sequences and a map](modelfromsequence) | ModelFromSequence |
| [ModelMap: a map computed from an atomic model](modelmap) | ModelMap |
| [ModelMorph: an atomic model along a motion](modelmorph) | ModelMorph |
| [ModelValidate: how well an atomic model explains a map](modelvalidate) | ModelValidate |
| [Modes3D and ModeMaps: modes of variation at fixed poses](modes3d) | ModeMaps, Modes3D |
| [MotionCtf: from movies to micrographs with a fitted CTF](motionctf) | MotionCtf, RefitCtf |
| [MultiBody: rigid parts of a flexible particle, refined apart](multibody) | MultiBody |
| [ParticleCurve: particles against resolution](particlecurve) | ParticleCurve |
| [Per-tilt CTF refinement and tilt polishing](tomoctfrefine) | TomoCtfRefine, TomoPolish |
| [Pick and ManualPick: finding particles on micrographs](pick) | ManualPick, Pick |
| [Pick by hand in tomograms: particles on geometric models](tomohandpick) | TomoHandPick |
| [Pick in tomograms: template matching, spheres, filaments and a learned picker](tomopick) | TomoPick |
| [Place molecules: molecules at their poses in their tomograms](placemolecules) | PlaceMolecules |
| [Polish: per-particle motion and frame weighting](polish) | Polish |
| [Projections: 2D projections of a map](projections) | Projections |
| [RebalanceViews: preferred orientation and thinning the crowded views](rebalanceviews) | RebalanceViews |
| [Reconstruct tomograms: weighted back-projection](tomoreconstruct) | TomoReconstruct |
| [Reconstruct: a 3D map from images at known poses](reconstruct) | Reconstruct |
| [Refine3D: gold-standard 3D refinement](refine3d) | Refine3D |
| [RefineModel: real-space refinement of an atomic model](refinemodel) | RefineModel |
| [Segment membranes: Hessian sheets and plate voting](membranesegment) | MembraneSegment |
| [Sharpen: B-factor, FSC weighting and local resolution](sharpen) | Sharpen |
| [Sieve: particles ranked by their agreement with the map](sieve) | Sieve |
| [Simulate particles: a data set with a known answer](simulateparticles) | SimulateParticles |
| [StatePathway: free-energy landscape and pathway](statepathway) | StatePathway |
| [Structor: an atomic model built from the map](structor) | Structor |
| [SubParticles: localized reconstruction of a part of a symmetric particle](subparticles) | SubParticles |
| [Subtomogram 3D classification](tomoclass3d) | TomoClass3D |
| [Subtomogram averaging in 3D](subtomorefine) | SubtomoRefine |
| [Subtomogram reconstruction and refinement on tilt stacks](tomorefine) | TomoReconstructParticle, TomoRefine3D |
| [Subtract: particle images of one region](subtract) | Subtract |
| [Suggest symmetry: which point group a map supports](symmetryhint) | SymmetryHint |
| [SymExpand: one pose per symmetry copy](symexpand) | SymExpand |
| [TemplateMatch: high-resolution 2D template matching](templatematch) | TemplateMatch |
| [Tilt motion correction and CTF: from tilt movies to tilt images](tomo-preprocess) | TomoMotionCtf |
| [VolumeTools: operations on a map](volumetools) | VolumeTools |

Jobs that only move files or records around (imports, exports, selections, downloads) have no page here; the user
guides explain how to use them.

## Reading these pages on GitHub

These pages are written to be read in the dashboard, which serves them at /docs/wiki (the *How it works* links beside
each job form and job page, and *How it works (wiki)* on the New job page) and shows the source code of the installed
version in place. Read on GitHub, a page name in double square brackets, `[[…]]`, refers to the file
`docs/wiki/<name>.md`, and a line `{{code …}}` names the function, class or method whose source the dashboard shows
there. The table of job pages under *Job pages* is filled in by the dashboard; on GitHub the job pages are the other
files of docs/wiki/, one per job type (for example docs/wiki/refine3d.md).
