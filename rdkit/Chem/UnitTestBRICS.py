#
#  Copyright (c) 2009, Novartis Institutes for BioMedical Research Inc.
#  All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are
# met:
#
#     * Redistributions of source code must retain the above copyright
#       notice, this list of conditions and the following disclaimer.
#     * Redistributions in binary form must reproduce the above
#       copyright notice, this list of conditions and the following
#       disclaimer in the documentation and/or other materials provided
#       with the distribution.
#     * Neither the name of Novartis Institutes for BioMedical Research Inc.
#       nor the names of its contributors may be used to endorse or promote
#       products derived from this software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
# "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
# LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
# A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
# OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
# SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
# LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
# DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
# THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
# (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
# OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#
# Created by Greg Landrum, Nov 2008
from rdkit import Chem
from rdkit.Chem.BRICS import BRICSDecompose, BRICSBuild, BreakBRICSBonds, FindBRICSBonds
import random
import unittest

import unittest
class TestCase(unittest.TestCase):
    def test1(self):
      m = Chem.MolFromSmiles('CC(=O)OC')
      res = BRICSDecompose(m)
      self.assertTrue(res)
      self.assertTrue(len(res) == 2)

      m = Chem.MolFromSmiles('CC(=O)N1CCC1=O')
      res = BRICSDecompose(m)
      self.assertTrue(res)
      self.assertTrue(len(res) == 2, res)

      m = Chem.MolFromSmiles('c1ccccc1N(C)C')
      res = BRICSDecompose(m)
      self.assertTrue(res)
      self.assertTrue(len(res) == 2, res)

      m = Chem.MolFromSmiles('c1cccnc1N(C)C')
      res = BRICSDecompose(m)
      self.assertTrue(res)
      self.assertTrue(len(res) == 2, res)

      m = Chem.MolFromSmiles('o1ccnc1N(C)C')
      res = BRICSDecompose(m)
      self.assertTrue(res)
      self.assertTrue(len(res) == 2)

      m = Chem.MolFromSmiles('c1ccccc1OC')
      res = BRICSDecompose(m)
      self.assertTrue(res)
      self.assertTrue(len(res) == 2)

      m = Chem.MolFromSmiles('o1ccnc1OC')
      res = BRICSDecompose(m)
      self.assertTrue(res)
      self.assertTrue(len(res) == 2)

      m = Chem.MolFromSmiles('O1CCNC1OC')
      res = BRICSDecompose(m)
      self.assertTrue(res)
      self.assertTrue(len(res) == 2)

      m = Chem.MolFromSmiles('CCCSCC')
      res = BRICSDecompose(m)
      self.assertTrue(res)
      self.assertTrue(len(res) == 3, res)
      self.assertTrue('[11*]S[11*]' in res, res)

      m = Chem.MolFromSmiles('CCNC(=O)C1CC1')
      res = BRICSDecompose(m)
      self.assertTrue(res)
      self.assertTrue(len(res) == 4, res)
      self.assertTrue('[5*]N[5*]' in res, res)

    def test2(self):
      # example from the paper, nexavar:
      m = Chem.MolFromSmiles('CNC(=O)C1=NC=CC(OC2=CC=C(NC(=O)NC3=CC(=C(Cl)C=C3)C(F)(F)F)C=C2)=C1')
      res = BRICSDecompose(m)
      self.assertTrue(res)
      self.assertTrue(len(res) == 9, res)

    def test3(self):
      m = Chem.MolFromSmiles('FC(F)(F)C1=C(Cl)C=CC(NC(=O)NC2=CC=CC=C2)=C1')
      res = BRICSDecompose(m)
      self.assertTrue(res)
      self.assertTrue(len(res) == 5, res)
      self.assertTrue('[5*]N[5*]' in res, res)
      self.assertTrue('[16*]c1ccccc1' in res, res)
      self.assertTrue('[8*]C(F)(F)F' in res, res)

    def test4(self):
      allNodes = set()
      m = Chem.MolFromSmiles('c1ccccc1OCCC')
      res = BRICSDecompose(m, allNodes=allNodes)
      self.assertTrue(res)
      leaves = res
      self.assertTrue(len(leaves) == 3, leaves)
      self.assertTrue(len(allNodes) == 6, allNodes)
      res = BRICSDecompose(m, allNodes=allNodes)
      self.assertFalse(res)
      self.assertTrue(len(allNodes) == 6, allNodes)

      m = Chem.MolFromSmiles('c1ccccc1OCCCC')
      res = BRICSDecompose(m, allNodes=allNodes)
      self.assertTrue(res)
      leaves.update(res)
      self.assertTrue(len(allNodes) == 9, allNodes)
      self.assertTrue(len(leaves) == 4, leaves)

      m = Chem.MolFromSmiles('c1cc(C(=O)NCC)ccc1OCCC')
      res = BRICSDecompose(m, allNodes=allNodes)
      self.assertTrue(res)
      leaves.update(res)
      self.assertTrue(len(leaves) == 8, leaves)
      self.assertTrue(len(allNodes) == 18, allNodes)

    def test5(self):
      allNodes = set()
      frags = [
        '[14*]c1ncncn1',
        '[16*]c1ccccc1',
        '[14*]c1ncccc1',
      ]
      frags = [Chem.MolFromSmiles(x) for x in frags]
      res = BRICSBuild(frags)
      self.assertTrue(res)
      res = list(res)
      self.assertTrue(len(res) == 6)
      smis = [Chem.MolToSmiles(x, True) for x in res]
      self.assertTrue('c1ccc(-c2ccccc2)cc1' in smis)
      self.assertTrue('c1ccc(-c2ccccn2)cc1' in smis)

    def test5a(self):
      allNodes = set()
      frags = [
        '[3*]O[3*]',
        '[16*]c1ccccc1',
      ]
      frags = [Chem.MolFromSmiles(x) for x in frags]
      res = BRICSBuild(frags)
      self.assertTrue(res)
      res = list(res)
      smis = [Chem.MolToSmiles(x, True) for x in res]
      self.assertTrue(len(smis) == 2, smis)
      self.assertTrue('c1ccc(Oc2ccccc2)cc1' in smis)
      self.assertTrue('c1ccc(-c2ccccc2)cc1' in smis)

    def test6(self):
      allNodes = set()
      frags = [
        '[16*]c1ccccc1',
        '[3*]OC',
        '[9*]n1cccc1',
      ]
      frags = [Chem.MolFromSmiles(x) for x in frags]
      res = BRICSBuild(frags)
      self.assertTrue(res)
      res = list(res)
      self.assertTrue(len(res) == 3)
      smis = [Chem.MolToSmiles(x, True) for x in res]
      self.assertTrue('c1ccc(-c2ccccc2)cc1' in smis)
      self.assertTrue('COc1ccccc1' in smis)
      self.assertTrue('c1ccc(-n2cccc2)cc1' in smis, smis)

    def test7(self):
      allNodes = set()
      frags = [
        '[16*]c1ccccc1',
        '[3*]OC',
        '[3*]OCC(=O)[6*]',
      ]
      frags = [Chem.MolFromSmiles(x) for x in frags]
      res = BRICSBuild(frags)
      self.assertTrue(res)
      res = list(res)
      smis = [Chem.MolToSmiles(x, True) for x in res]
      self.assertTrue(len(res) == 3)
      self.assertTrue('c1ccc(-c2ccccc2)cc1' in smis)
      self.assertTrue('COc1ccccc1' in smis)
      self.assertTrue('O=C(COc1ccccc1)c1ccccc1' in smis)

    def test8(self):
      random.seed(23)
      base = Chem.MolFromSmiles("n1cncnc1OCC(C1CC1)OC1CNC1")
      catalog = BRICSDecompose(base)
      self.assertTrue(len(catalog) == 5, catalog)
      catalog = [Chem.MolFromSmiles(x) for x in catalog]
      ms = list(BRICSBuild(catalog, maxDepth=4, scrambleReagents=False))
      for m in ms:
        Chem.SanitizeMol(m)
      ms = [Chem.MolToSmiles(x) for x in ms]
      self.assertEqual(len(ms), 36)

      ts = [
        'n1cnc(C2CNC2)nc1', 'n1cnc(-c2ncncn2)nc1', 'C(OC1CNC1)C(C1CC1)OC1CNC1',
        'n1cnc(OC(COC2CNC2)C2CC2)nc1', 'n1cnc(OCC(OC2CNC2)C2CNC2)nc1'
      ]
      ts = [Chem.MolToSmiles(Chem.MolFromSmiles(x), True) for x in ts]
      for t in ts:
        self.assertTrue(t in ms, (t, ms))

      ms2 = list(BRICSBuild(catalog, maxDepth=4, scrambleReagents=False))
      for m in ms2:
        Chem.SanitizeMol(m)
      ms2 = [Chem.MolToSmiles(x) for x in ms2]
      self.assertEqual(ms, ms2)

      ms2 = list(BRICSBuild(catalog, maxDepth=4, scrambleReagents=True))
      for m in ms2:
        Chem.SanitizeMol(m)
      ms2 = [Chem.MolToSmiles(x) for x in ms2]
      self.assertNotEqual(ms, ms2)

    def test9(self):
      m = Chem.MolFromSmiles('CCOc1ccccc1c1ncc(c2nc(NCCCC)ncn2)cc1')
      res = BRICSDecompose(m)
      self.assertEqual(len(res), 7)
      self.assertTrue('[3*]O[3*]' in res)
      self.assertFalse('[14*]c1ncnc(NCCCC)n1' in res)
      res = BRICSDecompose(m, singlePass=True)
      self.assertEqual(len(res), 13)
      self.assertTrue('[3*]OCC' in res)
      self.assertTrue('[14*]c1ncnc(NCCCC)n1' in res)

    def test10(self):
      m = Chem.MolFromSmiles('C1CCCCN1c1ccccc1')
      res = BRICSDecompose(m)
      self.assertEqual(len(res), 2, res)

    def test11(self):
      # test coordinate preservation:
      molblock = """
     RDKit          3D

 13 14  0  0  0  0  0  0  0  0999 V2000
   -1.2004    0.5900    0.6110 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.2328    1.3173    0.0343 C   0  0  0  0  0  0  0  0  0  0  0  0
   -3.4299    0.6533   -0.1500 C   0  0  0  0  0  0  0  0  0  0  0  0
   -3.3633   -0.7217   -0.3299 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.1552   -1.3791   -0.2207 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.1425   -0.7969    0.5335 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.1458   -1.4244    0.4108 O   0  0  0  0  0  0  0  0  0  0  0  0
    1.2976   -0.7398   -0.1026 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.4889   -0.7939    0.5501 N   0  0  0  0  0  0  0  0  0  0  0  0
    3.4615    0.1460    0.3535 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.0116    1.4034   -0.0296 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.9786    1.4264   -0.9435 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.1399    0.3193   -0.9885 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  2  0
  2  3  1  0
  3  4  2  0
  4  5  1  0
  5  6  2  0
  6  7  1  0
  7  8  1  0
  8  9  2  0
  9 10  1  0
 10 11  2  0
 11 12  1  0
 12 13  2  0
  6  1  1  0
 13  8  1  0
M  END
"""
      m = Chem.MolFromMolBlock(molblock)
      pieces = BreakBRICSBonds(m)

      frags = Chem.GetMolFrags(pieces, asMols=True)
      self.assertEqual(len(frags), 3)
      self.assertEqual(frags[0].GetNumAtoms(), 7)
      self.assertEqual(frags[1].GetNumAtoms(), 3)
      self.assertEqual(frags[2].GetNumAtoms(), 7)

      c1 = m.GetConformer()
      c2 = frags[0].GetConformer()
      for i in range(6):
        p1 = c1.GetAtomPosition(i)
        p2 = c2.GetAtomPosition(i)
        self.assertEqual((p1 - p2).Length(), 0.0)
      p1 = c1.GetAtomPosition(6)
      p2 = c2.GetAtomPosition(6)
      self.assertEqual((p1 - p2).Length(), 0.0)

      c2 = frags[2].GetConformer()
      for i in range(6):
        p1 = c1.GetAtomPosition(i + 7)
        p2 = c2.GetAtomPosition(i)
        self.assertEqual((p1 - p2).Length(), 0.0)
      p1 = c1.GetAtomPosition(6)
      p2 = c2.GetAtomPosition(6)
      self.assertEqual((p1 - p2).Length(), 0.0)

      c2 = frags[1].GetConformer()
      for i in range(1):
        p1 = c1.GetAtomPosition(i + 6)
        p2 = c2.GetAtomPosition(i)
        self.assertEqual((p1 - p2).Length(), 0.0)
      p1 = c1.GetAtomPosition(5)
      p2 = c2.GetAtomPosition(1)
      self.assertEqual((p1 - p2).Length(), 0.0)
      p1 = c1.GetAtomPosition(6)
      p2 = c2.GetAtomPosition(0)
      self.assertEqual((p1 - p2).Length(), 0.0)

      # make sure multiple conformations (include 2D) also work:
      molblock = """
     RDKit          2D

 13 14  0  0  0  0  0  0  0  0999 V2000
   -1.2990   -0.8654    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.5981   -1.6154    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -3.8971   -0.8654    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -3.8971    0.6346    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -2.5981    1.3846    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -1.2990    0.6346    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.0000    1.3846    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
    1.2990    0.6346    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.2990   -0.8654    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
    2.5981   -1.6154    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.8971   -0.8654    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    3.8971    0.6346    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    2.5981    1.3846    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  2  0
  2  3  1  0
  3  4  2  0
  4  5  1  0
  5  6  2  0
  6  7  1  0
  7  8  1  0
  8  9  2  0
  9 10  1  0
 10 11  2  0
 11 12  1  0
 12 13  2  0
  6  1  1  0
 13  8  1  0
M  END
"""
      m2 = Chem.MolFromMolBlock(molblock)
      m.AddConformer(m2.GetConformer(), assignId=True)
      self.assertEqual(m.GetNumConformers(), 2)

      pieces = BreakBRICSBonds(m)
      frags = Chem.GetMolFrags(pieces, asMols=True)
      self.assertEqual(len(frags), 3)
      self.assertEqual(frags[0].GetNumAtoms(), 7)
      self.assertEqual(frags[1].GetNumAtoms(), 3)
      self.assertEqual(frags[2].GetNumAtoms(), 7)
      self.assertEqual(frags[0].GetNumConformers(), 2)
      self.assertEqual(frags[1].GetNumConformers(), 2)
      self.assertEqual(frags[2].GetNumConformers(), 2)

      c1 = m.GetConformer(0)
      c2 = frags[0].GetConformer(0)
      for i in range(6):
        p1 = c1.GetAtomPosition(i)
        p2 = c2.GetAtomPosition(i)
        self.assertEqual((p1 - p2).Length(), 0.0)
      p1 = c1.GetAtomPosition(6)
      p2 = c2.GetAtomPosition(6)
      self.assertEqual((p1 - p2).Length(), 0.0)

      c2 = frags[2].GetConformer(0)
      for i in range(6):
        p1 = c1.GetAtomPosition(i + 7)
        p2 = c2.GetAtomPosition(i)
        self.assertEqual((p1 - p2).Length(), 0.0)
      p1 = c1.GetAtomPosition(6)
      p2 = c2.GetAtomPosition(6)
      self.assertEqual((p1 - p2).Length(), 0.0)

      c2 = frags[1].GetConformer(0)
      for i in range(1):
        p1 = c1.GetAtomPosition(i + 6)
        p2 = c2.GetAtomPosition(i)
        self.assertEqual((p1 - p2).Length(), 0.0)
      p1 = c1.GetAtomPosition(5)
      p2 = c2.GetAtomPosition(1)
      self.assertEqual((p1 - p2).Length(), 0.0)
      p1 = c1.GetAtomPosition(6)
      p2 = c2.GetAtomPosition(0)
      self.assertEqual((p1 - p2).Length(), 0.0)

      c1 = m.GetConformer(1)
      c2 = frags[0].GetConformer(1)
      for i in range(6):
        p1 = c1.GetAtomPosition(i)
        p2 = c2.GetAtomPosition(i)
        self.assertEqual((p1 - p2).Length(), 0.0)
      p1 = c1.GetAtomPosition(6)
      p2 = c2.GetAtomPosition(6)
      self.assertEqual((p1 - p2).Length(), 0.0)

      c2 = frags[2].GetConformer(1)
      for i in range(6):
        p1 = c1.GetAtomPosition(i + 7)
        p2 = c2.GetAtomPosition(i)
        self.assertEqual((p1 - p2).Length(), 0.0)
      p1 = c1.GetAtomPosition(6)
      p2 = c2.GetAtomPosition(6)
      self.assertEqual((p1 - p2).Length(), 0.0)

      c2 = frags[1].GetConformer(1)
      for i in range(1):
        p1 = c1.GetAtomPosition(i + 6)
        p2 = c2.GetAtomPosition(i)
        self.assertEqual((p1 - p2).Length(), 0.0)
      p1 = c1.GetAtomPosition(5)
      p2 = c2.GetAtomPosition(1)
      self.assertEqual((p1 - p2).Length(), 0.0)
      p1 = c1.GetAtomPosition(6)
      p2 = c2.GetAtomPosition(0)
      self.assertEqual((p1 - p2).Length(), 0.0)

    def test12(self):
      m = Chem.MolFromSmiles('CCS(=O)(=O)NCC')
      res = list(FindBRICSBonds(m))
      self.assertEqual(len(res), 2, res)
      atIds = [x[0] for x in res]
      atIds.sort()
      self.assertEqual(atIds, [(5, 2), (6, 5)])

    def testGithub1734(self):
      m = Chem.MolFromSmiles('c1ccccc1[C@H](C)NC')
      res = BRICSDecompose(m)
      self.assertEqual(len(res), 3)
      self.assertTrue('[4*][C@H]([8*])C' in res)
      res = BreakBRICSBonds(m)
      self.assertEqual(Chem.MolToSmiles(res, isomericSmiles=True),
                       '[16*]c1ccccc1.[4*][C@H]([8*])C.[5*]NC')

    def testExplicitBondChirality(self):
      for smi, expected in [('C[C@H](OCC)F', '[3*]OCC.[4*][C@@H](C)F'),
                            ('C[C@@H](OCC)F', '[3*]OCC.[4*][C@H](C)F')]:
        with self.subTest(smi=smi):
          mol = Chem.MolFromSmiles(smi)
          res = BreakBRICSBonds(mol, [((2, 1), ('3', '4'))])
          self.assertEqual(Chem.MolToSmiles(res), expected)

      # Cutting two bonds at one stereocenter must also work in either order.
      mol = Chem.MolFromSmiles('c1ccccc1[C@H](C)NC')
      bonds = list(FindBRICSBonds(mol))
      expected = Chem.MolToSmiles(BreakBRICSBonds(mol))
      for cuts in (bonds, bonds[::-1]):
        with self.subTest(cuts=cuts):
          self.assertEqual(Chem.MolToSmiles(BreakBRICSBonds(mol, cuts)), expected)

    def testBuildAfterExplicitBondCuts(self):
      for smi in ('C[C@H](OCC)F', 'C[C@@H](OCC)F', 'CC(OCC)F', 'c1ccccc1[C@H](C)NC'):
        with self.subTest(smi=smi):
          mol = Chem.MolFromSmiles(smi)
          bonds = list(FindBRICSBonds(mol))
          cut = BreakBRICSBonds(mol, bonds)
          fragments = Chem.GetMolFrags(cut, asMols=True)
          products = BRICSBuild(fragments, scrambleReagents=False)
          # BRICS can also build other molecules from the same fragments.
          skeleton = Chem.MolToSmiles(mol, isomericSmiles=False)
          rebuilt = {Chem.MolToSmiles(p) for p in products
                     if Chem.MolToSmiles(p, isomericSmiles=False) == skeleton}
          self.assertEqual(rebuilt, {Chem.MolToSmiles(mol)})
