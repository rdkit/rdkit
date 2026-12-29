import unittest

from rdkit import Chem
from rdkit.Chem import AllChem


def makeWaterForceField(coords, variant="MMFF94"):
  mol = Chem.AddHs(Chem.MolFromSmiles("O"))
  conf = Chem.Conformer(3)
  for i, pt in enumerate(coords):
    conf.SetAtomPosition(i, pt)
  mol.AddConformer(conf)
  if variant == "UFF":
    ff = AllChem.UFFGetMoleculeForceField(mol)
  else:
    props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant=variant)
    ff = AllChem.MMFFGetMoleculeForceField(mol, props)
  ff.Initialize()
  return mol, ff


class TestCase(unittest.TestCase):

  def testGithub10085StaleDistanceCache(self):
    ptsA = [(0.0, 0.0, 0.0), (0.96, 0.0, 0.0), (-0.24, 0.93, 0.0)]
    ptsB = [(0.0, 0.0, 0.0), (0.97, 0.0, 0.0), (-0.24, 0.93, 0.0)]

    for variant in ("MMFF94", "MMFF94s", "UFF"):
      molA, ffA = makeWaterForceField(ptsA, variant)
      _, ffB = makeWaterForceField(ptsB, variant)

      posA = list(ffA.Positions())
      posB = list(ffB.Positions())

      energyA = ffA.CalcEnergy()
      gradA = list(ffA.CalcGrad())
      gradB = list(ffB.CalcGrad())

      gradBFromA = list(ffA.CalcGrad(posB))
      maxGradErrB = max(abs(x - y) for x, y in zip(gradB, gradBFromA))
      self.assertLess(maxGradErrB, 1e-8)

      ffA.CalcEnergy(posB)
      self.assertAlmostEqual(ffA.CalcEnergy(), energyA, places=10)
      gradAAfter = list(ffA.CalcGrad())
      maxGradErrA = max(abs(x - y) for x, y in zip(gradA, gradAAfter))
      self.assertLess(maxGradErrA, 1e-8)
      self.assertEqual(list(ffA.Positions()), posA)
      self.assertEqual(molA.GetNumAtoms(), 3)


if __name__ == '__main__':
  unittest.main()
