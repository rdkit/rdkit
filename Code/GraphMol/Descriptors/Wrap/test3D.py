import math
import os
import time
import unittest

from rdkit import Chem, RDConfig
from rdkit.Chem import rdMolDescriptors as rdMD

haveDescrs3D = hasattr(rdMD, 'CalcAUTOCORR3D')


def _gen3D(m, calculator):
  return calculator(m)


class TestCase(unittest.TestCase):

  def setUp(self):
    self.dataDir = os.path.join(RDConfig.RDBaseDir, 'Code', 'GraphMol', 'Descriptors', 'test_data')
    self.suppl = Chem.SDMolSupplier(os.path.join(self.dataDir, 'PBF_egfr.sdf'), removeHs=False)

  @unittest.skipIf(not haveDescrs3D, "3d descriptors not present")
  def test1AUTOCORR2D(self):
    # not really a 3D descriptor, but this was added at the same time
    with open(os.path.join(self.dataDir, 'auto2D.out')) as refFile:
      for i, m in enumerate(self.suppl):
        if i > 10:
          break
        nm = m.GetProp('_Name')
        inl = refFile.readline()
        split = inl.split('\t')
        self.assertEqual(split[0], nm)
        split.pop(0)
        vs = rdMD.CalcAUTOCORR2D(m)
        for rv, nv in zip(split, vs):
          self.assertAlmostEqual(float(rv), nv, delta=0.05)

  @unittest.skipIf(not haveDescrs3D, "3d descriptors not present")
  def test2AUTOCORR3D(self):
    with open(os.path.join(self.dataDir, 'auto3D_dragon.out')) as refFile:
      for i, m in enumerate(self.suppl):
        if i > 10:
          break
        nm = m.GetProp('_Name')
        inl = refFile.readline()
        split = inl.split('\t')
        self.assertEqual(split[0], nm)
        split.pop(0)
        vs = _gen3D(m, rdMD.CalcAUTOCORR3D)
        for rv, nv in zip(split, vs):
          self.assertAlmostEqual(float(rv), nv, delta=0.05)

  @unittest.skipIf(not haveDescrs3D, "3d descriptors not present")
  def test3GETAWAY(self):
    with open(os.path.join(self.dataDir, 'GETAWAY.new.out')) as refFile:
      for i, m in enumerate(self.suppl):
        if i > 10:
          break
        nm = m.GetProp('_Name')
        inl = refFile.readline()
        split = inl.split('\t')
        self.assertEqual(split[0], nm)
        split.pop(0)
        vs = _gen3D(m, rdMD.CalcGETAWAY)
        for rv, nv in zip(split, vs):
          self.assertAlmostEqual(float(rv), nv, delta=0.05)

  @unittest.skipIf(not haveDescrs3D, "3d descriptors not present")
  def test4MORSE(self):
    with open(os.path.join(self.dataDir, 'MORSE.out')) as refFile:
      for i, m in enumerate(self.suppl):
        if i > 10:
          break
        nm = m.GetProp('_Name')
        inl = refFile.readline()
        split = inl.split('\t')
        self.assertEqual(split[0], nm)
        split.pop(0)
        vs = _gen3D(m, rdMD.CalcMORSE)
        for rv, nv in zip(split, vs):
          ref = float(rv)
          self.assertTrue(ref < 1 or abs(ref - nv) / ref < 0.02)

  @unittest.skipIf(not haveDescrs3D, "3d descriptors not present")
  def test5RDF(self):
    with open(os.path.join(self.dataDir, 'RDF.out')) as refFile:
      for i, m in enumerate(self.suppl):
        if i > 10:
          break
        nm = m.GetProp('_Name')
        inl = refFile.readline()
        split = inl.split('\t')
        self.assertEqual(split[0], nm)
        split.pop(0)
        vs = _gen3D(m, rdMD.CalcRDF)
        for rv, nv in zip(split, vs):
          ref = float(rv)
          self.assertTrue(ref < 0.5 or abs(ref - nv) / ref < 0.02)

  @unittest.skipIf(not haveDescrs3D, "3d descriptors not present")
  def test6WHIM(self):
    with open(os.path.join(self.dataDir, 'whim.new.out')) as refFile:
      for i, m in enumerate(self.suppl):
        if i > 10:
          break
        nm = m.GetProp('_Name')
        inl = refFile.readline()
        split = inl.split('\t')
        self.assertEqual(split[0], nm)
        split.pop(0)
        vs = _gen3D(m, lambda x: rdMD.CalcWHIM(x, thresh=0.01))
        for rv, nv in zip(split, vs):
          self.assertAlmostEqual(float(rv), nv, delta=0.01)

  @unittest.skipIf(not haveDescrs3D, "3d descriptors not present")
  def testGithub2037(self):
    m = Chem.MultiConfMolFromSDF(os.path.join(self.dataDir, "heptane.sdf"), removeHs=False)
    # start with defaults (which does not cache results):
    npr1s = []
    npr2s = []
    for cid in range(m.GetNumConformers()):
      npr1s.append(rdMD.CalcNPR1(m, confId=cid))
      npr2s.append(rdMD.CalcNPR2(m, confId=cid))
    for i in range(1, len(npr1s)):
      self.assertNotAlmostEqual(npr1s[0], npr1s[i])
      self.assertNotAlmostEqual(npr2s[0], npr2s[i])

    # now ensure that we can cache:
    npr1s = []
    npr2s = []
    for cid in range(m.GetNumConformers()):
      npr1s.append(rdMD.CalcNPR1(m, confId=cid, force=False))
      npr2s.append(rdMD.CalcNPR2(m, confId=cid, force=False))
    for i in range(1, len(npr1s)):
      self.assertAlmostEqual(npr1s[0], npr1s[i])
      self.assertAlmostEqual(npr2s[0], npr2s[i])

  @unittest.skipIf(not haveDescrs3D, "3d descriptors not present")
  def testGithub9960(self):
    # An atom without an entry in the property tables has the weight 0, the weight of
    # carbon is 1. The same weights in a custom atom property have to give the same values.
    m = Chem.MolFromSmiles('*C(C)C |(0,0,0;1.5,0,0;2,1.4,0;2,-0.7,1.2)|')
    for atom in m.GetAtoms():
      atom.SetDoubleProp('weight', 0.0 if atom.GetIdx() == 0 else 1.0)
    # start of the values, start of the values for the custom property, values per property
    blocks = (
      (rdMD.CalcAUTOCORR3D, 0, 0, 10),
      (rdMD.CalcRDF, 0, 0, 30),
      (rdMD.CalcMORSE, 0, 0, 32),
      (rdMD.CalcWHIM, 0, 0, 11),
      (rdMD.CalcGETAWAY, 4, 4, 20),
      (rdMD.CalcGETAWAY, 147, 27, 18),
    )
    for atomicNum in (0, 111, 112, 113, 114, 115, 116, 117, 118):
      m.GetAtomWithIdx(0).SetAtomicNum(atomicNum)
      # the mean of the weights 0, 1, 1, 1 is 3/4, as is the sum of the squared deviations
      # from it. The first atom has one neighbor and two atoms at distance 2.
      vals = rdMD.CalcAUTOCORR2D(m)
      for prop in range(5):
        for offset, expected in ((0, (math.log(3), math.log(2))), (48, (5 / 16, 7 / 16)),
                                 (96, (-1 / 9, -5 / 9)), (144, (2 / 3, 4 / 3))):
          for lag in range(2):
            with self.subTest(atomicNum=atomicNum, prop=prop, offset=offset, lag=lag):
              self.assertAlmostEqual(vals[offset + 8 * prop + lag], expected[lag], delta=0.0006)
      for calculator, start, customStart, blockSize in blocks:
        vals = list(calculator(m))
        expected = list(calculator(m, CustomAtomProperty='weight'))
        for prop in range(1, 6):
          with self.subTest(atomicNum=atomicNum, calculator=calculator.__name__, prop=prop):
            begin = start + prop * blockSize
            self.assertEqual(vals[begin:begin + blockSize],
                             expected[customStart:customStart + blockSize])

  @unittest.skipIf(not haveDescrs3D, "3d descriptors not present")
  def testGithub4167(self):
    with Chem.SDMolSupplier(os.path.join(self.dataDir, 'github4167.sdf'), removeHs=False,
                            sanitize=True) as suppl:
      m1 = suppl[0]
      m2 = suppl[1]
    m1.AddConformer(Chem.Conformer(m2.GetConformer()), assignId=True)
    v1_0 = rdMD.CalcSpherocityIndex(m1)
    v1_1 = rdMD.CalcSpherocityIndex(m1, confId=1, force=True)
    v2 = rdMD.CalcSpherocityIndex(m2)
    self.assertNotEqual(v1_0, v1_1)
    self.assertEqual(v1_1, v2)


if (__name__ == '__main__'):
  unittest.main()
