#
#  Copyright (C) 2026 Greg Landrum and other RDKit contributors
#
#   @@ All Rights Reserved @@
#  This file is part of the RDKit.
#  The contents are covered by the terms of the BSD license
#  which is included in the file license.txt, found at the root
#  of the RDKit source tree.
#
import math
import unittest

import numpy as np

from rdkit import Chem, Geometry
from rdkit.Chem import AllChem
from rdkit.Chem import rdElectrostaticPotential as rdESP
from rdkit.Chem import rdPartialCharges

BOHR = 0.529177210903


def molWithCoords(smiles, coords):
  ps = Chem.SmilesParserParams()
  ps.removeHs = False
  mol = Chem.MolFromSmiles(smiles, ps)
  conf = Chem.Conformer(mol.GetNumAtoms())
  for i, pos in enumerate(coords):
    conf.SetAtomPosition(i, Geometry.Point3D(*pos))
  conf.Set3D(True)
  mol.AddConformer(conf, assignId=True)
  return mol


class TestCase(unittest.TestCase):

  def testSinglePointCharge(self):
    mol = molWithCoords('[Na+]', [(0, 0, 0)])
    esp = rdESP.ComputeESP(mol, [1.0], [Geometry.Point3D(BOHR, 0, 0), (0, 0, -2 * BOHR)])
    self.assertIsInstance(esp, np.ndarray)
    self.assertEqual(esp.shape, (2, ))
    self.assertAlmostEqual(esp[0], 1.0, places=10)
    self.assertAlmostEqual(esp[1], 0.5, places=10)

    esp = rdESP.ComputeESP(mol, [1.0], [(0, 1.0, 0)], units=rdESP.ESPUnits.KcalPerMol)
    self.assertAlmostEqual(esp[0], 332.0637, places=3)
    esp = rdESP.ComputeESP(mol, [1.0], [(0, 0, 2.0)], units=rdESP.ESPUnits.Volts)
    self.assertAlmostEqual(esp[0], 14.399645 / 2, places=5)
    # exported enum values
    esp = rdESP.ComputeESP(mol, [1.0], [(0, 1.0, 0)], units=rdESP.KcalPerMol)
    self.assertAlmostEqual(esp[0], 332.0637, places=3)

  def testPointInputs(self):
    mol = molWithCoords('[Na+].[Cl-]', [(-1, 0, 0), (1, 0, 0)])
    charges = [0.5, -0.5]
    pts = [(-3.0, 0.0, 0.0), (0.0, 2.0, 0.0), (2.0, 1.0, 0.5)]
    expected = rdESP.ComputeESP(mol, charges, pts)
    self.assertAlmostEqual(expected[0], (0.5 / 2 - 0.5 / 4) * BOHR, places=12)
    self.assertAlmostEqual(expected[1], 0.0, places=12)

    variants = [
      [list(p) for p in pts],
      [Geometry.Point3D(*p) for p in pts],
      np.array(pts),
      tuple(pts),
    ]
    for v in variants:
      esp = rdESP.ComputeESP(mol, np.array(charges), v)
      np.testing.assert_allclose(esp, expected, rtol=1e-14)

  def testRealMolecule(self):
    mol = Chem.AddHs(Chem.MolFromSmiles('OCC(=O)[O-]'))
    self.assertEqual(AllChem.EmbedMolecule(mol, randomSeed=0xf00d), 0)
    rdPartialCharges.ComputeGasteigerCharges(mol)
    charges = [a.GetDoubleProp('_GasteigerCharge') for a in mol.GetAtoms()]
    pos = mol.GetConformer().GetPositions()

    rng = np.random.default_rng(42)
    dirs = rng.normal(size=(500, 3))
    dirs /= np.linalg.norm(dirs, axis=1)[:, np.newaxis]
    points = pos.mean(axis=0) + 6.0 * dirs

    esp = rdESP.ComputeESP(mol, charges, points)
    dists = np.linalg.norm(points[:, np.newaxis, :] - pos[np.newaxis, :, :], axis=2)
    ref = (np.array(charges)[np.newaxis, :] / (dists / BOHR)).sum(axis=1)
    np.testing.assert_allclose(esp, ref, rtol=1e-10)
    # the molecule is an anion, so the ESP is negative on average
    self.assertLess(esp.mean(), 0.0)

    mt = rdESP.ComputeESP(mol, charges, points, numThreads=4)
    np.testing.assert_array_equal(mt, esp)
    mt = rdESP.ComputeESP(mol, charges, points, numThreads=0)
    np.testing.assert_array_equal(mt, esp)

  def testConformers(self):
    mol = molWithCoords('[Na+]', [(0, 0, 0)])
    conf = Chem.Conformer(1)
    conf.SetAtomPosition(0, Geometry.Point3D(BOHR, 0, 0))
    conf.SetId(5)
    mol.AddConformer(conf)
    pts = [(2 * BOHR, 0, 0)]
    self.assertAlmostEqual(rdESP.ComputeESP(mol, [1.0], pts, confId=0)[0], 0.5, places=10)
    self.assertAlmostEqual(rdESP.ComputeESP(mol, [1.0], pts, confId=5)[0], 1.0, places=10)
    with self.assertRaises(ValueError):
      rdESP.ComputeESP(mol, [1.0], pts, confId=3)

  def testEdgeCases(self):
    mol = molWithCoords('[Na+].[Cl-]', [(-1, 0, 0), (1, 0, 0)])
    esp = rdESP.ComputeESP(mol, [1.0, -1.0], [])
    self.assertIsInstance(esp, np.ndarray)
    self.assertEqual(esp.shape, (0, ))

    with self.assertRaises(ValueError):
      rdESP.ComputeESP(mol, [1.0], [(0, 0, 0)])
    with self.assertRaises(ValueError):
      rdESP.ComputeESP(mol, [1.0, -1.0], [(0, 0)])
    with self.assertRaises(ValueError):
      rdESP.ComputeESP(mol, [1.0, -1.0], None)
    with self.assertRaises(ValueError):
      rdESP.ComputeESP(Chem.MolFromSmiles('CC'), [0.1, -0.1], [(0, 0, 0)])

    esp = rdESP.ComputeESP(mol, [1.0, -1.0], [(-1, 0, 0)])
    self.assertTrue(math.isinf(esp[0]))
    self.assertGreater(esp[0], 0)


if __name__ == '__main__':
  unittest.main()
