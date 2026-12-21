# Development structure amendment 02

The stock blind worker requires all observed residues to have exact native
sequence matches and identical author and UniProt numbering. This condition
is additional to STRUCTURE_REVIEW_01. None of 3PBL, 6CM4, 6A93 or 4DJH
meets it. Do not trim substitutions, model mutations or weaken preflight.

Before retrieving alternative structures, retain the assay order and all
eligibility conditions of 1d7ab82. For DRD3, DRD2, HTR2A and OPRK1 in that
order, query PDBe best structures for the registered accession. Order by
ascending reported resolution, then PDB ID and chain. Require a deposited
OPM frame, PDBe SIFTS, an experimentally resolved organic orthosteric
small molecule, validated identity, site and full observed native mapping.
Reject missing resolution, clashes in identifiers or unverified experimental
origin. Select the first passing structure per eligible series. Record failures.
No scoring before input freeze. If insufficient, amend before further data.
No change to labels, decision gates, protected methods or confirmation plan.
