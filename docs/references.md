# References

scDock2 is built on many published tools. If you use scDock2, please also cite
the tools behind the modules you ran. Each section below lists the tools of
one module, what scDock2 uses them for, and the papers to cite. Author lists
are shortened to the first authors, so see the DOI link for the full list.

To cite scDock2 itself, see the [Citation](index.md#citation) section.

## scDock

scDock2 rebuilds scDock, so please also cite it.

- Huang C-H, Oyang Y-J, Huang H-C, Juan H-F. scDock: streamlining drug
  discovery targeting cell–cell communication via scRNA-seq analysis and
  molecular docking. *Bioinformatics* 42(3), btag103 (2026).
  [doi:10.1093/bioinformatics/btag103](https://doi.org/10.1093/bioinformatics/btag103).

## module0

[Module 0](tutorials/module0.md) quantifies raw fastq files with
**kb-python**, which uses **kallisto** and **bustools**. It runs kb-python's
**nac** workflow, which quantifies nascent, mature and ambiguous counts
separately.

- Sullivan DK, Min KH, Hjörleifsson KE, et al. kallisto, bustools and
  kb-python for quantifying bulk, single-cell and single-nucleus RNA-seq.
  *Nature Protocols* 20, 587–607 (2025).
  [doi:10.1038/s41596-024-01057-0](https://doi.org/10.1038/s41596-024-01057-0).
- Sullivan DK, Hjörleifsson KE, Swarna NP, et al. Accurate quantification of
  nascent and mature RNAs from single-cell and single-nucleus RNA-seq.
  *Nucleic Acids Research* 53(1), gkae1137 (2025).
  [doi:10.1093/nar/gkae1137](https://doi.org/10.1093/nar/gkae1137).
- Melsted P, Booeshaghi AS, Liu L, et al. Modular, efficient and
  constant-memory single-cell RNA-seq preprocessing. *Nature Biotechnology*
  39, 813–818 (2021).
  [doi:10.1038/s41587-021-00870-2](https://doi.org/10.1038/s41587-021-00870-2).
- Bray NL, Pimentel H, Melsted P, Pachter L. Near-optimal probabilistic
  RNA-seq quantification. *Nature Biotechnology* 34, 525–527 (2016).
  [doi:10.1038/nbt.3519](https://doi.org/10.1038/nbt.3519).

## module1

[Module 1](tutorials/module1.md) runs QC, clustering, cell-type annotation and
cell-cell communication analysis.

**rapids-singlecell** and **scanpy** (GPU and CPU single-cell analysis):

- Dicks S, Heumos L, May L, et al. GPU-accelerated single-cell analysis at
  scale with rapids-singlecell. *arXiv* 2603.02402 (2026).
  [doi:10.48550/arXiv.2603.02402](https://doi.org/10.48550/arXiv.2603.02402).
- Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene
  expression data analysis. *Genome Biology* 19 (2018).
  [doi:10.1186/s13059-017-1382-0](https://doi.org/10.1186/s13059-017-1382-0).

**scType** (the cell-type annotation method) and **scMayoMap** (the main
source of the marker database). Some rows of the database come from other
sources, which the `source` column of `scripts/module1/sctype_marker_db.xlsx`
lists:

- Yang L, Ng YE, Sun H, et al. Single-cell Mayo Map (scMayoMap): an
  easy-to-use tool for cell type annotation in single-cell RNA-sequencing data
  analysis. *BMC Biology* 21, 223 (2023).
  [doi:10.1186/s12915-023-01728-6](https://doi.org/10.1186/s12915-023-01728-6).
- Ianevski A, Giri AK, Aittokallio T. Fully-automated and ultra-fast
  cell-type identification using specific marker combinations from
  single-cell transcriptomic data. *Nature Communications* 13 (2022).
  [doi:10.1038/s41467-022-28803-w](https://doi.org/10.1038/s41467-022-28803-w).
- Braun E, Danan-Gotthold M, Borm LE, et al. Comprehensive cell atlas of the
  first-trimester developing human brain. *Science* 382, eadf1226 (2023).
  [doi:10.1126/science.adf1226](https://doi.org/10.1126/science.adf1226).
  The `fetal brain` tissue comes from this paper.
- Kim N, Kim HK, Lee K, et al. Single-cell RNA sequencing demonstrates the
  molecular and cellular reprogramming of metastatic lung adenocarcinoma.
  *Nature Communications* 11, 2285 (2020).
  [doi:10.1038/s41467-020-16164-1](https://doi.org/10.1038/s41467-020-16164-1).
  The `LUAD_paper` tissue comes from this paper.

**LIANA** (cell-cell communication). The LIANA repository asks you to cite
both papers:

- Dimitrov D, Schäfer PSL, Farr E, et al. LIANA+ provides an all-in-one
  framework for cell–cell communication inference. *Nature Cell Biology* 26,
  1613–1622 (2024).
  [doi:10.1038/s41556-024-01469-w](https://doi.org/10.1038/s41556-024-01469-w).
- Dimitrov D, Türei D, Garrido-Rodriguez M, et al. Comparison of methods and
  resources for cell-cell communication inference from single-cell RNA-Seq
  data. *Nature Communications* 13 (2022).
  [doi:10.1038/s41467-022-30755-0](https://doi.org/10.1038/s41467-022-30755-0).

**Leiden clustering** (the default clustering method):

- Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing
  well-connected communities. *Scientific Reports* 9 (2019).
  [doi:10.1038/s41598-019-41695-z](https://doi.org/10.1038/s41598-019-41695-z).

**Harmony** (batch correction, if you turn it on with
`Run_Integration_run_integration`):

- Korsunsky I, Millard N, Fan J, et al. Fast, sensitive and accurate
  integration of single-cell data with Harmony. *Nature Methods* 16,
  1289–1296 (2019).
  [doi:10.1038/s41592-019-0619-0](https://doi.org/10.1038/s41592-019-0619-0).

**scVI** (only if you set `DR_Cluster_representation_method` to `scvi`):

- Lopez R, Regier J, Cole MB, et al. Deep generative modeling for single-cell
  transcriptomics. *Nature Methods* 15, 1053–1058 (2018).
  [doi:10.1038/s41592-018-0229-2](https://doi.org/10.1038/s41592-018-0229-2).

## module2

[Module 2](tutorials/module2.md) infers a gene regulatory network and
computes RNA velocity.

**flashSCENIC** ([repository](https://github.com/haozhu233/flashscenic))
infers the network. It replaces the slow steps of SCENIC with GPU versions,
using RegDiffusion for the network inference. Cite flashSCENIC itself,
together with the SCENIC papers and RegDiffusion below.

- Zhu H, Cardenal-Antolin G, Jin X, et al. flashscenic: accelerated GRN
  analysis with RegDiffusion for large-scale single-cell data. *bioRxiv*
  2026.10.26.761795 (2026).
  [doi:10.64898/2026.10.26.761795](https://doi.org/10.64898/2026.10.26.761795).
- Aibar S, González-Blas CB, Moerman T, et al. SCENIC: single-cell regulatory
  network inference and clustering. *Nature Methods* 14, 1083–1086 (2017).
  [doi:10.1038/nmeth.4463](https://doi.org/10.1038/nmeth.4463).
- Van de Sande B, Flerin C, Davie K, et al. A scalable SCENIC workflow for
  single-cell gene regulatory network analysis. *Nature Protocols* 15,
  2247–2276 (2020).
  [doi:10.1038/s41596-020-0336-2](https://doi.org/10.1038/s41596-020-0336-2).
- Zhu H, Slonim D. From Noise to Knowledge: Diffusion Probabilistic
  Model-Based Neural Inference of Gene Regulatory Networks. *Journal of
  Computational Biology* 31, 1087–1103 (2024).
  [doi:10.1089/cmb.2024.0607](https://doi.org/10.1089/cmb.2024.0607).

**RegVelo** computes the RNA velocity. module2 uses it together with
**scVelo**, **CellRank** and **scvi-tools**:

- Wang W, Hu Z, Weiler P, et al. RegVelo: Gene-regulatory-informed dynamics
  of single cells. *Cell* 189, 3773–3800 (2026).
  [doi:10.1016/j.cell.2026.04.022](https://doi.org/10.1016/j.cell.2026.04.022).
- Bergen V, Lange M, Peidli S, Wolf FA, Theis FJ. Generalizing RNA velocity to
  transient cell states through dynamical modeling. *Nature Biotechnology*
  38, 1408–1414 (2020).
  [doi:10.1038/s41587-020-0591-3](https://doi.org/10.1038/s41587-020-0591-3).
- Weiler P, Lange M, Klein M, et al. CellRank 2: unified fate mapping in
  multiview single-cell data. *Nature Methods* 21, 1196–1205 (2024).
  [doi:10.1038/s41592-024-02303-9](https://doi.org/10.1038/s41592-024-02303-9).
- Gayoso A, Lopez R, Xing G, et al. A Python library for probabilistic
  analysis of single-cell omics data. *Nature Biotechnology* 40, 163–166
  (2022).
  [doi:10.1038/s41587-021-01206-w](https://doi.org/10.1038/s41587-021-01206-w).

**RegVelo** and **CellRank** also run the in silico knock-out
(`key_tf_method: perturbation`), following RegVelo's TF scanning.

**decoupler** scores each TF's regulon in every cell (the default key TF
method, `key_tf_method: regulon_activity`):

- Badia-i-Mompel P, Vélez Santiago J, Braunger J, et al. decoupleR: ensemble
  of computational methods to infer biological activities from omics data.
  *Bioinformatics Advances* 2, vbac016 (2022).
  [doi:10.1093/bioadv/vbac016](https://doi.org/10.1093/bioadv/vbac016).

**MyGene.info** (converting Ensembl IDs to gene symbols):

- Xin J, Mark A, Afrasiabi C, et al. High-performance web services for
  querying gene and variant annotation. *Genome Biology* 17 (2016).
  [doi:10.1186/s13059-016-0953-9](https://doi.org/10.1186/s13059-016-0953-9).

The cisTarget ranking databases and the motif annotation that module2
downloads come from the [cisTarget resources](https://resources.aertslab.org/cistarget/)
of the Aerts lab. Please also acknowledge them.

## module3

[Module 3](tutorials/module3.md) docks drug molecules against target proteins.

**UniProt, the PDB and AlphaFold DB** provide the receptor structures:

- The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in
  2025. *Nucleic Acids Research* 53, D609–D617 (2025).
  [doi:10.1093/nar/gkae1010](https://doi.org/10.1093/nar/gkae1010).
- Berman HM, et al. The Protein Data Bank. *Nucleic Acids Research* 28,
  235–242 (2000).
  [doi:10.1093/nar/28.1.235](https://doi.org/10.1093/nar/28.1.235).
- Jumper J, Evans R, Pritzel A, et al. Highly accurate protein structure
  prediction with AlphaFold. *Nature* 596, 583–589 (2021).
  [doi:10.1038/s41586-021-03819-2](https://doi.org/10.1038/s41586-021-03819-2).
- Varadi M, Bertoni D, Magana P, et al. AlphaFold Protein Structure Database
  in 2024: providing structure coverage for over 214 million protein
  sequences. *Nucleic Acids Research* 52, D368–D375 (2024).
  [doi:10.1093/nar/gkad1011](https://doi.org/10.1093/nar/gkad1011).

**DiffDock** does the global docking. The DiffDock repository asks you to cite
the first paper, and the second one too if you use DiffDock-L:

- Corso G, Stärk H, Jing B, Barzilay R, Jaakkola T. DiffDock: Diffusion
  Steps, Twists, and Turns for Molecular Docking. *International Conference
  on Learning Representations (ICLR)* (2023).
  [arXiv:2210.01776](https://arxiv.org/abs/2210.01776).
- Corso G, Deng A, et al. Deep Confident Steps to New Pockets: Strategies for
  Docking Generalization. *International Conference on Learning
  Representations (ICLR)* (2024).
  [arXiv:2402.18396](https://arxiv.org/abs/2402.18396).

**Uni-Dock** does the local pose refinement on the GPU, with the **AutoDock Vina** scoring
function:

- Yu Y, Cai C, Wang J, Bo Z, Zhu Z, Zheng H. Uni-Dock: GPU-Accelerated
  Docking Enables Ultralarge Virtual Screening. *Journal of Chemical Theory
  and Computation* 19, 3336–3345 (2023).
  [doi:10.1021/acs.jctc.2c01145](https://doi.org/10.1021/acs.jctc.2c01145).
- Trott O, Olson AJ. AutoDock Vina: Improving the speed and accuracy of
  docking with a new scoring function, efficient optimization, and
  multithreading. *Journal of Computational Chemistry* 31, 455–461 (2010).
  [doi:10.1002/jcc.21334](https://doi.org/10.1002/jcc.21334).
- Eberhardt J, Santos-Martins D, Tillack AF, Forli S. AutoDock Vina 1.2.0:
  New Docking Methods, Expanded Force Field, and Python Bindings. *Journal of
  Chemical Information and Modeling* 61, 3891–3898 (2021).
  [doi:10.1021/acs.jcim.1c00203](https://doi.org/10.1021/acs.jcim.1c00203).

**RDKit** reads and processes the ligand files. It has no official
publication. Its recommended citation is "RDKit: Open-source cheminformatics.
https://www.rdkit.org", and it also recommends giving the DOI of the version
you used, which you can look up at
[doi:10.5281/zenodo.591637](https://doi.org/10.5281/zenodo.591637).

## Example datasets

The two example datasets come from published studies. If you use them, please
cite them.

- Verhoeven BM, Mei S, Olsen TK, et al. The immune cell atlas of human
  neuroblastoma. *Cell Reports Medicine* 3, 100657 (2022).
  [doi:10.1016/j.xcrm.2022.100657](https://doi.org/10.1016/j.xcrm.2022.100657).
  This is the data of [Neuroblastoma drug discovery (M1+M3)](tutorials/nb-m1-m3.md).
- La Manno G, Soldatov R, Zeisel A, et al. RNA velocity of single cells.
  *Nature* 560, 494–498 (2018).
  [doi:10.1038/s41586-018-0414-6](https://doi.org/10.1038/s41586-018-0414-6).
  This is the data of [Forebrain development (M0 to M3)](tutorials/forebrain-m0-m3.md).
