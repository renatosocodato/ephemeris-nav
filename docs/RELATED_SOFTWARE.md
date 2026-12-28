# Related software and work

Much of what this software computes is established. This page says where it comes from, what to use instead when another tool fits better, and what is particular here.

## Use another tool when

| you want to | consider |
|---|---|
| find and link the points in a movie | TrackMate ([2017](https://doi.org/10.1016/j.ymeth.2016.09.016), [2022](https://doi.org/10.1038/s41592-022-01507-1)); this software starts from tracks and reads its files |
| analyse the migration of immune cells in R | [celltrackR](https://doi.org/10.1016/j.immuno.2021.100003) |
| explore many tracking data sets together | [CellTracksColab](https://doi.org/10.1371/journal.pbio.3002740) |
| measure the area and shape of microglia from images | [MotiQ](https://doi.org/10.1091/mbc.E21-11-0585) |
| measure filopodia and the fluorescence at their tips | [Filopodyan](https://doi.org/10.1083/jcb.201705113) |
| follow growth and shrinkage of microtubules | [plusTipTracker](https://doi.org/10.1016/j.jsb.2011.07.009), [STADIA](https://doi.org/10.1091/mbc.E20-06-0348) |
| infer the states of single molecules | [Spot-On](https://doi.org/10.7554/eLife.33125), [vbSPT](https://doi.org/10.1038/nmeth.2367), [ExTrack](https://doi.org/10.1083/jcb.202208059) |
| map diffusion, drift and potential of molecules | [InferenceMAP](https://doi.org/10.1038/nmeth.3441), [TRamWAy](https://doi.org/10.1093/bioinformatics/btac291), [stochastic force inference](https://doi.org/10.1103/PhysRevX.10.021009) |
| model animal movement with hidden states or continuous time | [momentuHMM](https://doi.org/10.1111/2041-210X.12995), [ctmm](https://doi.org/10.1111/2041-210X.12559), [amt](https://doi.org/10.1002/ece3.4823) |
| fit your own simulator to data | [sbi](https://doi.org/10.21105/joss.02505), [pyABC](https://doi.org/10.21105/joss.04304), [BayesFlow](https://doi.org/10.1109/TNNLS.2020.3042395) |

## Where the ideas come from

- **Motion of a process tip towards or away from a point.** Avignone and co-workers tracked the tips of microglial processes and sorted them into elongating, retracting and stationary by their velocity relative to a reference point ([2015](https://doi.org/10.1186/s12974-015-0421-6)). The range rate and the radial states used here are that construction.
- **Growth, shrinkage, catastrophe and rescue** come from microtubules, and have been applied to the tips of dendrites ([Shree 2022](https://doi.org/10.1126/sciadv.abn0080)).
- **Several centres of attraction** in one movement model come from animal ecology ([McClintock 2012](https://doi.org/10.1890/11-0326.1)).
- **The error of the marks as part of the model** comes from single-particle tracking ([Berglund 2010](https://doi.org/10.1103/PhysRevE.82.011917), [Michalet 2010](https://doi.org/10.1103/PhysRevE.82.041914), [Vestergaard 2014](https://doi.org/10.1103/PhysRevE.89.022726)) and from the motion of cells ([Pedersen 2016](https://doi.org/10.1103/PhysRevE.94.062401)). Tests of methods on synthetic tracks became a community exercise with the anomalous diffusion challenges ([2021](https://doi.org/10.1038/s41467-021-26320-w), [2025](https://doi.org/10.1038/s41467-025-61949-x)).
- **Equations of motion from cell tracks**: [Selmeczi 2005](https://doi.org/10.1529/biophysj.105.061150), [Brückner 2020](https://doi.org/10.1103/PhysRevLett.125.058103), and the review of [Brückner and Broedersz 2024](https://doi.org/10.1088/1361-6633/ad36d2).
- **Simulation-based inference for cell motion**: [Heyn 2025](https://doi.org/10.1371/journal.pone.0310669), [Arruda 2026](https://doi.org/10.1038/s41540-026-00648-9).
- **Standard definitions with reference values, checked by independent implementations**: the image biomarker initiative in radiomics ([Zwanenburg 2020](https://doi.org/10.1148/radiol.2020191145)) and the comparison of simulators of biochemical networks ([Bergmann 2008](https://doi.org/10.1093/bioinformatics/btn319)). A shared format for cell tracks was proposed by [Gonzalez-Beltran 2020](https://doi.org/10.1093/gigascience/giaa041); the tables used here are not yet mapped to it.

## What is particular here

Each piece above exists somewhere. What this software adds is to hold them together:

- one written specification for every metric, implemented three times and compared cell by cell;
- a noise floor and a recoverability flag on every value of a metric, computed at the design of the data in hand;
- readings of models kept apart from measurements, with prior beside posterior, and eight physical checks between levels;
- tracks measured from two references at once, such as the cell body and a lesion.

This page is a selection, not a review. If your work belongs here, open an issue.
