# Package index

## Protein sequence descriptors

Calculate protein and peptide sequence descriptors.

- [`extractAAC()`](https://nanx.me/protr/reference/extractAAC.md) :
  Amino Acid Composition Descriptor
- [`extractDC()`](https://nanx.me/protr/reference/extractDC.md) :
  Dipeptide Composition Descriptor
- [`extractTC()`](https://nanx.me/protr/reference/extractTC.md) :
  Tripeptide Composition Descriptor
- [`extractMoreauBroto()`](https://nanx.me/protr/reference/extractMoreauBroto.md)
  : Normalized Moreau-Broto Autocorrelation Descriptor
- [`extractMoran()`](https://nanx.me/protr/reference/extractMoran.md) :
  Moran Autocorrelation Descriptor
- [`extractGeary()`](https://nanx.me/protr/reference/extractGeary.md) :
  Geary Autocorrelation Descriptor
- [`extractCTDC()`](https://nanx.me/protr/reference/extractCTDC.md) :
  CTD Descriptors - Composition
- [`extractCTDCClass()`](https://nanx.me/protr/reference/extractCTDCClass.md)
  : CTD Descriptors - Composition (with customized amino acid
  classification support)
- [`extractCTDDClass()`](https://nanx.me/protr/reference/extractCTDDClass.md)
  : CTD Descriptors - Distribution (with customized amino acid
  classification support)
- [`extractCTDTClass()`](https://nanx.me/protr/reference/extractCTDTClass.md)
  : CTD Descriptors - Transition (with customized amino acid
  classification support)
- [`extractCTDT()`](https://nanx.me/protr/reference/extractCTDT.md) :
  CTD Descriptors - Transition
- [`extractCTDD()`](https://nanx.me/protr/reference/extractCTDD.md) :
  CTD Descriptors - Distribution
- [`extractCTriad()`](https://nanx.me/protr/reference/extractCTriad.md)
  : Conjoint Triad Descriptor
- [`extractCTriadClass()`](https://nanx.me/protr/reference/extractCTriadClass.md)
  : Conjoint Triad Descriptor (with customized amino acid classification
  support)
- [`extractSOCN()`](https://nanx.me/protr/reference/extractSOCN.md) :
  Sequence-Order-Coupling Numbers
- [`extractQSO()`](https://nanx.me/protr/reference/extractQSO.md) :
  Quasi-Sequence-Order (QSO) Descriptor
- [`extractPAAC()`](https://nanx.me/protr/reference/extractPAAC.md) :
  Pseudo Amino Acid Composition (PseAAC) Descriptor
- [`extractAPAAC()`](https://nanx.me/protr/reference/extractAPAAC.md) :
  Amphiphilic Pseudo Amino Acid Composition (APseAAC) Descriptor

## PSSM descriptors

Calculate PSSM (profile-based) protein and peptide sequence descriptors.

- [`extractPSSM()`](https://nanx.me/protr/reference/extractPSSM.md) :
  Compute PSSM (Position-Specific Scoring Matrix) for given protein
  sequence
- [`extractPSSMAcc()`](https://nanx.me/protr/reference/extractPSSMAcc.md)
  : Profile-based protein representation derived by PSSM
  (Position-Specific Scoring Matrix) and auto cross covariance
- [`extractPSSMFeature()`](https://nanx.me/protr/reference/extractPSSMFeature.md)
  : Profile-based protein representation derived by PSSM
  (Position-Specific Scoring Matrix)
- [`acc()`](https://nanx.me/protr/reference/ACC.md) : Auto Cross
  Covariance (ACC) for Generating Scales-Based Descriptors of the Same
  Length

## PCM descriptors

Calculate PCM (proteochemometric modeling) descriptors.

- [`extractScales()`](https://nanx.me/protr/reference/extractScales.md)
  : Scales-Based Descriptors derived by Principal Components Analysis
- [`extractScalesGap()`](https://nanx.me/protr/reference/extractScalesGap.md)
  : Scales-Based Descriptors derived by Principal Components Analysis
  (with Gap Support)
- [`extractProtFP()`](https://nanx.me/protr/reference/extractProtFP.md)
  : Amino Acid Properties Based Scales Descriptors (Protein Fingerprint)
- [`extractProtFPGap()`](https://nanx.me/protr/reference/extractProtFPGap.md)
  : Amino Acid Properties Based Scales Descriptors (Protein Fingerprint)
  with Gap Support
- [`extractDescScales()`](https://nanx.me/protr/reference/extractDescScales.md)
  : Scales-Based Descriptors with 20+ classes of Molecular Descriptors
- [`extractFAScales()`](https://nanx.me/protr/reference/extractFAScales.md)
  : Scales-Based Descriptors derived by Factor Analysis
- [`extractMDSScales()`](https://nanx.me/protr/reference/extractMDSScales.md)
  : Scales-Based Descriptors derived by Multidimensional Scaling
- [`extractBLOSUM()`](https://nanx.me/protr/reference/extractBLOSUM.md)
  : BLOSUM and PAM Matrix-Derived Descriptors

## Similarity measures between proteins

Calculate protein sequence alignment based similarity measures and
GO-based semantic similarity measures.

- [`parSeqSim()`](https://nanx.me/protr/reference/parSeqSim.md) :
  Parallel Protein Sequence Similarity Calculation Based on Sequence
  Alignment (In-Memory Version)
- [`parSeqSimDisk()`](https://nanx.me/protr/reference/parSeqSimDisk.md)
  : Parallel Protein Sequence Similarity Calculation Based on Sequence
  Alignment (Disk-Based Version)
- [`crossSetSim()`](https://nanx.me/protr/reference/crossSetSim.md) :
  Parallel Protein Sequence Similarity Calculation Between Two Sets
  Based on Sequence Alignment (In-Memory Version)
- [`crossSetSimDisk()`](https://nanx.me/protr/reference/crossSetSimDisk.md)
  : Parallel Protein Sequence Similarity Calculation Between Two Sets
  Based on Sequence Alignment (Disk-Based Version)
- [`twoSeqSim()`](https://nanx.me/protr/reference/twoSeqSim.md) :
  Protein Sequence Alignment for Two Protein Sequences
- [`parGOSim()`](https://nanx.me/protr/reference/parGOSim.md) : Protein
  Similarity Calculation based on Gene Ontology (GO) Similarity
- [`twoGOSim()`](https://nanx.me/protr/reference/twoGOSim.md) : Protein
  Similarity Calculation based on Gene Ontology (GO) Similarity

## Pre-process protein sequences

Helper functions for pre-processing protein sequences.

- [`getUniProt()`](https://nanx.me/protr/reference/getUniProt.md) :
  Retrieve Protein Sequences from UniProt by Protein ID
- [`readFASTA()`](https://nanx.me/protr/reference/readFASTA.md) : Read
  Protein Sequences in FASTA Format
- [`readPDB()`](https://nanx.me/protr/reference/readPDB.md) : Read
  Protein Sequences in PDB Format
- [`protcheck()`](https://nanx.me/protr/reference/protcheck.md) :
  Protein sequence amino acid type sanity check
- [`protseg()`](https://nanx.me/protr/reference/protseg.md) : Protein
  Sequence Segmentation/Partition
- [`removeGaps()`](https://nanx.me/protr/reference/removeGaps.md) :
  Remove or replace gaps from protein sequences.
- [`protr`](https://nanx.me/protr/reference/protr-package.md)
  [`protr-package`](https://nanx.me/protr/reference/protr-package.md) :
  protr: Generating Various Numerical Representation Schemes for Protein
  Sequences

## Precomputed molecular descriptors

Precomputed molecular descriptors for the 20 amino acids.

- [`AAindex`](https://nanx.me/protr/reference/AAindex.md) : AAindex Data
  of 544 Physicochemical and Biological Properties for 20 Amino Acids
- [`AAMetaInfo`](https://nanx.me/protr/reference/AAMetaInfo.md) : Meta
  Information for the 20 Amino Acids
- [`OptAA3d`](https://nanx.me/protr/reference/OptAA3d.md) :
  OptAA3d.sdf - 20 Amino Acids Optimized with MOE 2011.10 (Semiempirical
  AM1)
- [`AA2DACOR`](https://nanx.me/protr/reference/AA2DACOR.md) : 2D
  Autocorrelations Descriptors for 20 Amino Acids calculated by Dragon
- [`AA3DMoRSE`](https://nanx.me/protr/reference/AA3DMoRSE.md) : 3D-MoRSE
  Descriptors for 20 Amino Acids calculated by Dragon
- [`AAACF`](https://nanx.me/protr/reference/AAACF.md) : Atom-Centred
  Fragments Descriptors for 20 Amino Acids calculated by Dragon
- [`AABurden`](https://nanx.me/protr/reference/AABurden.md) : Burden
  Eigenvalues Descriptors for 20 Amino Acids calculated by Dragon
- [`AAConn`](https://nanx.me/protr/reference/AAConn.md) : Connectivity
  Indices Descriptors for 20 Amino Acids calculated by Dragon
- [`AAConst`](https://nanx.me/protr/reference/AAConst.md) :
  Constitutional Descriptors for 20 Amino Acids calculated by Dragon
- [`AACPSA`](https://nanx.me/protr/reference/AACPSA.md) : CPSA
  Descriptors for 20 Amino Acids calculated by Discovery Studio
- [`AADescAll`](https://nanx.me/protr/reference/AADescAll.md) : All 2D
  Descriptors for 20 Amino Acids calculated by Dragon
- [`AAEdgeAdj`](https://nanx.me/protr/reference/AAEdgeAdj.md) : Edge
  Adjacency Indices Descriptors for 20 Amino Acids calculated by Dragon
- [`AAEigIdx`](https://nanx.me/protr/reference/AAEigIdx.md) :
  Eigenvalue-Based Indices Descriptors for 20 Amino Acids calculated by
  Dragon
- [`AAFGC`](https://nanx.me/protr/reference/AAFGC.md) : Functional Group
  Counts Descriptors for 20 Amino Acids calculated by Dragon
- [`AAGeom`](https://nanx.me/protr/reference/AAGeom.md) : Geometrical
  Descriptors for 20 Amino Acids calculated by Dragon
- [`AAGETAWAY`](https://nanx.me/protr/reference/AAGETAWAY.md) : GETAWAY
  Descriptors for 20 Amino Acids calculated by Dragon
- [`AAInfo`](https://nanx.me/protr/reference/AAInfo.md) : Information
  Indices Descriptors for 20 Amino Acids calculated by Dragon
- [`AAMOE2D`](https://nanx.me/protr/reference/AAMOE2D.md) : 2D
  Descriptors for 20 Amino Acids calculated by MOE 2011.10
- [`AAMOE3D`](https://nanx.me/protr/reference/AAMOE3D.md) : 3D
  Descriptors for 20 Amino Acids calculated by MOE 2011.10
- [`AAMolProp`](https://nanx.me/protr/reference/AAMolProp.md) :
  Molecular Properties Descriptors for 20 Amino Acids calculated by
  Dragon
- [`AARandic`](https://nanx.me/protr/reference/AARandic.md) : Randic
  Molecular Profiles Descriptors for 20 Amino Acids calculated by Dragon
- [`AARDF`](https://nanx.me/protr/reference/AARDF.md) : RDF Descriptors
  for 20 Amino Acids calculated by Dragon
- [`AATopo`](https://nanx.me/protr/reference/AATopo.md) : Topological
  Descriptors for 20 Amino Acids calculated by Dragon
- [`AATopoChg`](https://nanx.me/protr/reference/AATopoChg.md) :
  Topological Charge Indices Descriptors for 20 Amino Acids calculated
  by Dragon
- [`AAWalk`](https://nanx.me/protr/reference/AAWalk.md) : Walk and Path
  Counts Descriptors for 20 Amino Acids calculated by Dragon
- [`AAWHIM`](https://nanx.me/protr/reference/AAWHIM.md) : WHIM
  Descriptors for 20 Amino Acids calculated by Dragon

## BLOSUM and PAM matrices

BLOSUM and PAM matrices for the 20 amino acids.

- [`AABLOSUM45`](https://nanx.me/protr/reference/AABLOSUM45.md) :
  BLOSUM45 Matrix for 20 Amino Acids
- [`AABLOSUM50`](https://nanx.me/protr/reference/AABLOSUM50.md) :
  BLOSUM50 Matrix for 20 Amino Acids
- [`AABLOSUM62`](https://nanx.me/protr/reference/AABLOSUM62.md) :
  BLOSUM62 Matrix for 20 Amino Acids
- [`AABLOSUM80`](https://nanx.me/protr/reference/AABLOSUM80.md) :
  BLOSUM80 Matrix for 20 Amino Acids
- [`AABLOSUM100`](https://nanx.me/protr/reference/AABLOSUM100.md) :
  BLOSUM100 Matrix for 20 Amino Acids
- [`AAPAM30`](https://nanx.me/protr/reference/AAPAM30.md) : PAM30 Matrix
  for 20 Amino Acids
- [`AAPAM40`](https://nanx.me/protr/reference/AAPAM40.md) : PAM40 Matrix
  for 20 Amino Acids
- [`AAPAM70`](https://nanx.me/protr/reference/AAPAM70.md) : PAM70 Matrix
  for 20 Amino Acids
- [`AAPAM120`](https://nanx.me/protr/reference/AAPAM120.md) : PAM120
  Matrix for 20 Amino Acids
- [`AAPAM250`](https://nanx.me/protr/reference/AAPAM250.md) : PAM250
  Matrix for 20 Amino Acids
