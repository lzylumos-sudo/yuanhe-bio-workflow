# Prospective amendment 1 | replacement development targets

Parent protocol 84404f0 applies unchanged except for replacement order below.
Exclude ADRB2 because CHEMBL3100637 retained 10 strong, 8 weak and 4 scaffold groups.
Keep historical A2A DEV. Require direct binding only. Do not admit catalytic substrate
assays for CA2 merely because their assay classification is B.

Before requesting further activity records, register the following human targets in order:
DRD3 (P35462, 3PBL), DRD2 (P14416, 6CM4), HRH1 (P35367, 3RZE),
HTR2A (P28223, 6A93), OPRK1 (P41145, 4DJH), ADRB1 (P08588, 7BVQ).
Use the first structurally valid, assay-eligible targets until the development set
contains three targets. Do not choose on enrichment or docking performance.
Use ChEMBL 37 exact positive Ki in nM, binding type B, confidence 9, direct human
single protein, no validity comment. Require a direct binding assay description.
For each assay retain parents whose valid records all agree on one extreme class.
Use RDKit FragmentParent and full InChIKey. Require at least 10 parents per class and
8 distinct nonempty achiral Murcko scaffolds. Select largest surviving assay, ties by
assay ID. Retain all structural, series independence and cross-set similarity gates.
The candidates above are permanently excluded from confirmation. Do not access any
confirmation outcomes. Preserve all v0 metrics, stopping rules, seeds and iteration limits.
If fewer than three targets qualify, stop before fitting and preregister a new amendment.
