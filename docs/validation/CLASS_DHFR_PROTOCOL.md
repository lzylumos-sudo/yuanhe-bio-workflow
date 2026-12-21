# Prospective soluble teaching case 01

Independent engineering demonstration, excluded from model development and
confirmation. Does not count as either full membrane case or release acceptance.
The goal is to carry the same public scaffold derivative from generation through
explicit-solvent dynamics and show both failed and successful transitions.
No claims of safety, efficacy or affinity. Preserve all failed attempts.

Use the existing 1DRF prepared receptor, box and reference FOL. The scaffold
retains the pterin and aminobenzoic acid portion of FOL with one exit at
the amide nitrogen, replacing the glutamate side. One LibInvent sample of
20, CPU, seed 41, pinned prior. Use adapter validation, require distinct,
single-component products with the fixed scaffold. Exclude FOL, formal
charge other than zero, elements outside H C N O F S Cl, molecular weight
over 500, more than 10 rotatable bonds or 5 donors or 10 acceptors.
Dock all surviving structures with the stock Vina worker seed 17. Retain
only finite top poses with matching connectivity and stereochemistry,
no ligand-protein heavy atom distance below 1.5 A and at least three
protein residues within 4.5 A. Order by best Vina energy then ID. Carry
the first passing pose forward. No manual substitution, no comparison
of activity. Require the three pre-existing reference controls within 2 A.

Use ff14SB, GAFF2 with AM1-BCC, TIP3P water at least 10 A padding and
neutralizing counterions. Retain the deposited receptor preparation and
document cofactor omission. Minimize, then 100 ps equilibration and
two 1 ns runs with independent velocities (seeds 17, 41), CUDA mixed
precision, PME, 2 fs, hydrogen bond constraints, Langevin 300 K, pressure
target of 1 bar. Write data every 10 ps, checkpoint at 500 ps
and reload to finish. Require all energies finite, exactly 100 production
frames per run, and complete file digests. Report temperature, fitted
heavy-ligand positional RMSD after protein alignment and fraction of frames
with a protein contact within 4.5 A. Report between-run dispersion.
A short trajectory cannot establish convergence or binding.
