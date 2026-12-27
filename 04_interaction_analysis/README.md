# Zhiyu Ligand Interaction Studio (ZLIS)

Protein-ligand interaction analysis with atom-level tables, editable 2D diagrams, PyMOL scenes and real-atom PDB files.

## Run

From this directory, with the chemistry environment active:

```bash
PYTHONPATH=src python -m zlis analyze tests/data/3PTB.pdb --out results
PYTHONPATH=src python -m zlis web --port 8765
PYTHONPATH=src python -m pytest tests -q
```

The integrated workbench reaches the same code through the independent interaction module. The web service binds to loopback and has no account system; do not expose it publicly.

## Optional renderers

- **PyMOL**: set `ZLIS_PYMOL_PYTHON` to an interpreter that has PyMOL installed. It may live in a separate environment from the chemistry stack.
- **PLIP**: set `ZLIS_PLIP_PYTHON`, or place the interpreter path in `env/plip_python.txt`.

Without these settings the corresponding optional stage is reported as skipped; it is never silently replaced by a different method.

## Outputs and scientific contracts

Each ligand receives interaction tables (CSV/XLSX/JSON), 2D SVG/PNG/PDF views, an HTML layout editor, `complex_analysis.pdb`, `ligand.sdf`, PyMOL scripts and an optional PLIP crosscheck.

- ProLIF with explicit ZLIS geometry defines interactions; viewers read the resulting JSON and do not recompute assignments.
- Ligand heavy-atom coordinates always come from the input PDB; templates supply chemistry only.
- Hydrogen-bond arrows point donor to acceptor. Water bridges are reported as candidates with both legs within 3.5 Å.
- No interaction energies are calculated or fabricated. Default RCSB component protonation is flagged for confirmation.
