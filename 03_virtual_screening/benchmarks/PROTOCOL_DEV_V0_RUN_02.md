# Stock development run 02

Retain 84404f0, 1d7ab82, 98532b0 and 0f15c96. Freeze inputs and truth hashes
in docs/validation/dev02_freeze.json. No confirmation data. Use 2eb732e chain
fix, original blind_score.py stock settings and the prior A2A DEV results.
One stock scoring run per panel. Record infrastructure failures separately.
No outcome-based replacement. Keep all native exclusions, abstentions and
failed jobs. The historical A2A coordinate mapping uses identical chain IDs.

- DRD3 7CMV R G6O CHEMBL840215 (20/20, 13 groups), spiperone binding,
  Boeckler et al., https://doi.org/10.1021/jm049269+.
- DRD2 7JVR R 08Y CHEMBL3300162 (13/10, 10 groups), direct displacement,
  Szabo et al., https://doi.org/10.1021/jm500457x.

CHEMBL913685 describes affinity without a direct experimental procedure.
The source models prior series and shares authors with the DRD3 paper.
Primary experimental independence could not be verified. Exclude it before
scoring. The next largest eligible direct assay has explicit displacement
conditions and a separate research team. The alternative entry in
dev01_structure.json is DRD2_alt. No pair meets the similarity, identical
parent or shared nonempty scaffold criteria across the chosen panels or
against the historical A2A panels. This does not prove target independence
between related receptors. Report limitations of generalization.

7CMV and 7JVR are cryo-EM complexes. Earlier ranked 5AER B/C and 9BS9 R,
9BSB R lacked deposited OPM files at lookup (404). Use observed receptor
chain R in OPM frame, without G proteins. Verify mapped residues, ligand
and receptor rigid fit within 0.01 angstrom. Use reference heavy-atom
midpoint and span plus 12 angstrom with 22 minimum per axis as in DEV.
Keep labels separate. In evaluation translate label to active without
altering parent IDs. Preserve development decision thresholds and attempt limits.
