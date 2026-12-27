# -*- coding: utf-8 -*-
"""Small RDKit-backed 2D structure drawing helper for the workbench UI."""
from __future__ import annotations


def mol2d(smiles: str) -> dict:
    """Return an SVG string for a SMILES string, or a reason it cannot be drawn."""
    try:
        from rdkit import Chem
        from rdkit.Chem.Draw import rdMolDraw2D
    except Exception:  # noqa: BLE001 - RDKit is an optional service dependency
        return {'svg': None, 'reason': 'RDKit is not installed in the service interpreter'}
    mol = Chem.MolFromSmiles(smiles or '')
    if mol is None:
        return {'svg': None, 'reason': 'SMILES could not be parsed'}
    drawer = rdMolDraw2D.MolDraw2DSVG(360, 240)
    drawer.drawOptions().clearBackground = False
    drawer.drawOptions().bondLineWidth = 2
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return {'svg': drawer.GetDrawingText()}
