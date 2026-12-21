import unittest
import tempfile
from pathlib import Path
import numpy as np
from pepwedge.design import HEADS, TAILS, RINGS, LINKS, compose, enumerate_scaffolds
from pepwedge.pipeline import write_sdf
from pepwedge.pose import Receptor, score_pose


class Review(unittest.TestCase):
    def test_sdf_rdkit_roundtrip(self):
        from rdkit import Chem
        rows = []
        for head in HEADS.values():
            for tail in TAILS.values():
                for ring in RINGS.values():
                    for link in LINKS.values():
                        sc = compose(head, [ring, RINGS['Ph']], [LINKS['bond'], link, link], tail)
                        sc.pose = sc.atoms
                        sc.axis = ('a', 'b')
                        sc.components = {'total': 0}
                        rows.append(sc)
        with tempfile.TemporaryDirectory() as tmp:
            path = str(Path(tmp)/'poses.sdf')
            write_sdf(rows, path, len(rows))
            mols = list(Chem.SDMolSupplier(path, sanitize=True))
            self.assertEqual(len(rows), len(mols))
            for sc, mol in zip(rows, mols):
                self.assertIsNotNone(mol, sc.smiles)
                self.assertEqual(Chem.MolToSmiles(mol, False),
                                 Chem.MolToSmiles(Chem.MolFromSmiles(sc.smiles), False))
                self.assertFalse(any(len(r)==3 for r in mol.GetRingInfo().AtomRings()))

    def test_anchor(self):
        yes = np.ones(2, bool)
        rec = Receptor(np.array([[0.,0.,0.],[10.,0.,0.]]), np.ones(2), yes, ~yes,
                       yes, ~yes, ['ARG','LYS'], np.array([1,2]))
        for n in (1,2):
            lig = np.array([[0,3,0],[0,3,1],[10,3,0],[10,3,1]])[:2*n]
            def score():
                return score_pose(lig,['O']*len(lig),-np.ones(len(lig)),rec)[1]
            self.assertEqual((score()['salt'],score()['hb']), (n,0))
        rec.resid[:] = 1
        self.assertEqual(score()['salt'],1)

    def test_axis(self):
        rows = enumerate_scaffolds(10, ring_counts=(1,), head_type='anion', tail_type='aromatic')
        self.assertTrue(rows)
        self.assertTrue(all(TAILS[s.tail].feature=='aromatic' for s in rows))

    def test_spread(self):
        from unittest.mock import patch
        from pepwedge import pharmacophore as ph
        def features(cx, tag):
            return [ph.Feature(tag,'anion',np.array([float(cx),0,0]),sources=[tag+':1'])]
        with patch.object(ph,'complex_features',features), patch.object(
                ph,'superpose_complex',return_value=((np.eye(3),np.zeros(3)),)):
            rows=ph.consensus_features({'SglCJ3':0,'second':1},min_structures=2)
        self.assertAlmostEqual(rows[0].spread,0.5)
