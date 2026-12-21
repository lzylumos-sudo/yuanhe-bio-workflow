# Development admission after 1d7ab82

ChEMBL 37, RDKit 2026.03.1. From the snapshot directory run
`python /path/to/03_virtual_screening/benchmarks/replay_dev01.py`.
The adjacent dev01_sources.json records each filename, retrieval URL and SHA-256.
Download the listed objects under those names for replay. The .audit entries are
expected numeric results, not downloads. Each stores the raw count and rows
of parent count, assay ID, strong, weak and scaffold counts. A changed upstream
response requires separate review. Replay verified every response and numeric result.

| Target | Raw rows | Numeric candidates | Description review |
|---|---:|---:|---|
| DRD3 | 7785 | 1 | CHEMBL840215 spiperone binding, 20/20, 13 groups |
| DRD2 | 11430 | 5 | CHEMBL913685 binding affinity, 24/12, 15 groups |
| HRH1 | 1414 | 0 | excluded |
| HTR2A | 6203 | 1 | secondary binding, reserve |
| OPRK1 | 4643 | 2 | displacement, reserve |
| ADRB1 | 411 | 0 | excluded |

Exclude DRD2 CHEMBL5733628, CHEMBL5734974 and CHEMBL5733294 as functional
calcium assays despite their database classification. CHEMBL3300162 is smaller.
CHEMBL913685 has a short binding description. Check primary methods before
final admission. DRD3 and DRD2 have distinct documents CHEMBL1143571 and
CHEMBL1141401 and zero common full parent keys. These checks alone do not
establish independent series. The 3PBL and 6CM4 records identify P35462 with
eticlopride and P14416 with risperidone respectively. Sequence, site and series
review remain open. No fitting, confirmation access or release decision follows
from this numeric screen.
