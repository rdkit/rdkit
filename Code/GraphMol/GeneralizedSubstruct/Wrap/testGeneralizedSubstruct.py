#
#  Copyright (C) 2023 Greg Landrum and other RDKit contributors
#   @@ All Rights Reserved @@
#
#  This file is part of the RDKit.
#  The contents are covered by the terms of the BSD license
#  which is included in the file license.txt, found at the root
#  of the RDKit source tree.

import unittest

from rdkit import Chem
from rdkit.Chem import rdGeneralizedSubstruct
from rdkit import rdBase


def do_generalized_search(m, q):
  Chem.SetGenericQueriesFromProperties(q)
  qp = rdGeneralizedSubstruct.CreateExtendedQueryMol(q)
  ps = Chem.SubstructMatchParameters()
  ps.useGenericMatchers = True
  ps.useChirality = True
  ps.useEnhancedStereo = True
  ps.atomProperties = ['atomLabel']

  return rdGeneralizedSubstruct.MolGetSubstructMatch(m, qp, ps)


# target, query (CXSMILES), and whether the query should match
CXSMILES_SEARCHES = [{
  'target': 'OCc1ccccc1',
  'query': 'OC* |$;;ARY$|',
  'expected': True,
  'status': 'FAIL',
  'row': 0
}, {
  'target': 'OCc1ccccn1',
  'query': 'OC* |$;;ARY$|',
  'expected': False,
  'status': 'PASS',
  'row': 1
}, {
  'target': 'OCC1CCCCC1',
  'query': 'OC* |$;;ARY$|',
  'expected': False,
  'status': 'PASS',
  'row': 2
}, {
  'target': 'n1ccccc1',
  'query': '* |$AHC$|',
  'expected': False,
  'status': 'FAIL',
  'row': 3
}, {
  'target': 'c1ccccc1',
  'query': '* |$AHC$|',
  'expected': False,
  'status': 'PASS',
  'row': 4
}, {
  'target': 'NCCCCCC',
  'query': '* |$AHC$|',
  'expected': True,
  'status': 'FAIL',
  'row': '3b'
}, {
  'target': 'CCCCC',
  'query': '* |$AHC$|',
  'expected': False,
  'status': 'PASS',
  'row': '4b'
}, {
  'target': 'c1ccccc1',
  'query': '* |$ARY$|',
  'expected': True,
  'status': 'PASS',
  'row': 5
}, {
  'target': 'n1ccccc1',
  'query': '* |$ARY$|',
  'expected': False,
  'status': 'PASS',
  'row': 6
}, {
  'target': 'C1CCCC1',
  'query': '* |$CAL$|',
  'expected': True,
  'status': 'PASS',
  'row': 7
}, {
  'target': 'CCCC',
  'query': '* |$CAL$|',
  'expected': False,
  'status': 'PASS',
  'row': 8
}, {
  'target': 'CCCC',
  'query': '* |$ALK$|',
  'expected': True,
  'status': 'PASS',
  'row': 9
}, {
  'target': 'C1CCCC1',
  'query': '* |$ALK$|',
  'expected': False,
  'status': 'PASS',
  'row': 10
}, {
  'target': 'N[C@H](C)C(=O)O |&1:1|',
  'query': 'N[C@H](C)C(=O)O |&1:1|',
  'expected': True,
  'status': 'PASS',
  'row': 11
}, {
  'target': 'N[C@H](C)C(=O)O |a:1|',
  'query': 'N[C@H](C)C(=O)O |&1:1|',
  'expected': False,
  'status': 'PASS',
  'row': 12
}, {
  'target': 'C[C@H](O)CC |o1:1|',
  'query': 'C[C@H](O)CC |o1:1|',
  'expected': True,
  'status': 'PASS',
  'row': 13
}, {
  'target': 'C[C@H](O)CC |&1:1|',
  'query': 'C[C@H](O)CC |o1:1|',
  'expected': True,
  'status': 'FAIL',
  'row': 14
}, {
  'target': 'C[C@@H](O)CC |o1:1|',
  'query': 'C[C@H](O)CC |&1:1|',
  'expected': False,
  'status': 'PASS',
  'row': 15
}, {
  'target': 'NCC=O',
  'query': 'NCC=O |LN:1:1.3|',
  'expected': True,
  'status': 'PASS',
  'row': 16
}, {
  'target': 'NCCCC=O',
  'query': 'NCC=O |LN:1:1.3|',
  'expected': True,
  'status': 'PASS',
  'row': 17
}, {
  'target': 'NCCCCCC=O',
  'query': 'NCC=O |LN:1:1.3|',
  'expected': False,
  'status': 'PASS',
  'row': 18
}, {
  'target': 'C1CCCC1CC',
  'query': 'C1CCCC1CCC |LN:5:1.3|',
  'expected': False,
  'status': 'FAIL',
  'row': 19
}, {
  'target': 'C1CCCC1CCCC',
  'query': 'C1CCCC1CCC |LN:5:1.3|',
  'expected': True,
  'status': 'PASS',
  'row': 20
}, {
  'target': 'C1CCCC1CCCCCCCC',
  'query': 'C1CCCC1CCC |LN:5:1.3|',
  'expected': True,
  'status': 'FAIL',
  'row': 21
}, {
  'target': 'Clc1ccccc1',
  'query': 'Cl*.c1ccccc1 |m:1:2.3.4.5.6.7|',
  'expected': True,
  'status': 'PASS',
  'row': 22
}, {
  'target': 'Brc1ccccc1',
  'query': 'Cl*.c1ccccc1 |m:1:2.3.4.5.6.7|',
  'expected': False,
  'status': 'PASS',
  'row': 23
}, {
  'target': 'Cc1ccccc1',
  'query': 'Cl*.c1ccccc1 |m:1:2.3.4.5.6.7|',
  'expected': False,
  'status': 'PASS',
  'row': 24
}, {
  'target': 'COc1ccc2[nH]ccc2c1',
  'query': 'CO*.c1ccc2[nH]ccc2c1 |m:2:3.11|',
  'expected': True,
  'status': 'FAIL',
  'row': 25
}, {
  'target': 'COc1ccc2[nH]ccc2c1',
  'query': 'CO*.c1ccc2[nH]ccc2c1 |m:2:3.11|',
  'expected': True,
  'status': 'FAIL',
  'row': 25
}, {
  'target': 'c1ccc2[nH]ccc2c1',
  'query': 'CO*.c1ccc2[nH]ccc2c1 |m:2:6.7|',
  'expected': False,
  'status': 'PASS',
  'row': 26
}, {
  'target': 'c1nc(C)ccc1 |$;;;R1;;;$|',
  'query': 'c1nc(*)ccc1 |$;;;R1;;;$|',
  'expected': True,
  'status': 'PASS',
  'row': 27
}, {
  'target': 'c1nc(C)ccc1 |$;;;R2;;;$|',
  'query': 'c1nc(*)ccc1 |$;;;R1;;;$|',
  'expected': False,
  'status': 'FAIL',
  'row': 28
}]


@unittest.skipIf(not rdBase._serializationEnabled, "not built with serialization support")
class TestCase(unittest.TestCase):

  def test1CreationAndSubstruct(self):
    m = Chem.MolFromSmiles('COCc1n[nH]c(F)c1 |LN:1:1.3|')
    xqm = rdGeneralizedSubstruct.CreateExtendedQueryMol(m)

    mol = Chem.MolFromSmiles('COOCc1n[nH]c(F)c1')
    matches = rdGeneralizedSubstruct.MolGetSubstructMatches(mol, xqm)
    self.assertEqual(len(matches), 1)
    self.assertEqual(tuple(matches[0]), (0, 1, 2, 3, 4, 5, 9, 6, 7, 8))

    match = rdGeneralizedSubstruct.MolGetSubstructMatch(mol, xqm)
    self.assertEqual(tuple(match), (0, 1, 2, 3, 4, 5, 9, 6, 7, 8))

    self.assertTrue(rdGeneralizedSubstruct.MolHasSubstructMatch(mol, xqm))

  def test2Params(self):
    m = Chem.MolFromSmiles('COCc1n[nH]c(F)c1[C@H](F)Cl |LN:1:1.3|')
    xqm = rdGeneralizedSubstruct.CreateExtendedQueryMol(m)

    mol1 = Chem.MolFromSmiles('COOCc1n[nH]c(F)c1[C@H](F)Cl')
    mol2 = Chem.MolFromSmiles('COOCc1n[nH]c(F)c1[C@@H](F)Cl')
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol1, xqm)), 1)
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol2, xqm)), 0)
    ps = Chem.SubstructMatchParameters()
    ps.useChirality = False
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol1, xqm, ps)), 1)
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol2, xqm, ps)), 1)

    params = Chem.SubstructMatchParameters()
    params.useChirality = True
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol1, xqm, params)), 1)
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol2, xqm, params)), 0)

  def test3MultipleResults(self):
    m = Chem.MolFromSmiles('COC |LN:1:1.3|')
    xqm = rdGeneralizedSubstruct.CreateExtendedQueryMol(m)

    mol1 = Chem.MolFromSmiles('COOCC')
    mol2 = Chem.MolFromSmiles('COCC')

    params = Chem.SubstructMatchParameters()
    params.uniquify = False
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol1, xqm, params)), 2)
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol2, xqm, params)), 2)

  def test4AdjustQueryProperties(self):
    m = Chem.MolFromSmiles('COCc1n[nH]cc1 |LN:1:1.3|')
    xqm1 = rdGeneralizedSubstruct.CreateExtendedQueryMol(m)
    xqm2 = rdGeneralizedSubstruct.CreateExtendedQueryMol(
      m, adjustQueryProperties=True, adjustQueryParameters=Chem.AdjustQueryParameters())
    nops = Chem.AdjustQueryParameters.NoAdjustments()
    xqm3 = rdGeneralizedSubstruct.CreateExtendedQueryMol(m, adjustQueryProperties=True,
                                                         adjustQueryParameters=nops)

    mol1 = Chem.MolFromSmiles('COCc1n[nH]cc1')
    mol2 = Chem.MolFromSmiles('COCc1n[nH]c(F)c1')
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol1, xqm1)), 1)
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol1, xqm2)), 1)
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol1, xqm3)), 1)
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol2, xqm1)), 1)
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol2, xqm2)), 0)
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol2, xqm3)), 1)

  def test5ControlSteps(self):
    m = Chem.MolFromSmiles('COCC1OC(N)=N1 |LN:1:1.3|')
    xqm1 = rdGeneralizedSubstruct.CreateExtendedQueryMol(m)
    xqm2 = rdGeneralizedSubstruct.CreateExtendedQueryMol(m, doEnumeration=False)
    xqm3 = rdGeneralizedSubstruct.CreateExtendedQueryMol(m, doTautomers=False)
    xqm4 = rdGeneralizedSubstruct.CreateExtendedQueryMol(m, doEnumeration=False, doTautomers=False)

    mol1 = Chem.MolFromSmiles('COCC1OC(N)=N1')
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol1, xqm1)), 1)
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol1, xqm2)), 1)
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol1, xqm3)), 1)
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol1, xqm4)), 1)

    mol2 = Chem.MolFromSmiles('COCC1OC(=N)N1')
    self.assertEqual(len(mol2.GetSubstructMatches(m)), 0)
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol2, xqm1)), 1)
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol2, xqm2)), 1)
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol2, xqm3)), 0)
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol2, xqm4)), 0)

    mol3 = Chem.MolFromSmiles('COOCC1OC(N)=N1')
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol3, xqm1)), 1)
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol3, xqm2)), 0)
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol3, xqm3)), 1)
    self.assertEqual(len(rdGeneralizedSubstruct.MolGetSubstructMatches(mol3, xqm4)), 0)

  def test6Serialization(self):
    m = Chem.MolFromSmiles('COCc1n[nH]c(F)c1 |LN:1:1.3|')
    xqm = rdGeneralizedSubstruct.CreateExtendedQueryMol(m)

    mol = Chem.MolFromSmiles('COOCc1n[nH]c(F)c1')
    matches = rdGeneralizedSubstruct.MolGetSubstructMatches(mol, xqm)
    self.assertEqual(len(matches), 1)
    self.assertEqual(tuple(matches[0]), (0, 1, 2, 3, 4, 5, 9, 6, 7, 8))

    xqm2 = rdGeneralizedSubstruct.ExtendedQueryMol(xqm.ToBinary())
    matches = rdGeneralizedSubstruct.MolGetSubstructMatches(mol, xqm2)
    self.assertEqual(len(matches), 1)

  def test7GenericMatchers(self):
    m = Chem.MolFromSmiles('COC1=NNC(*)=C1 |$;;;;;;AEL_p;$,LN:1:1.3|')
    qps = Chem.AdjustQueryParameters.NoAdjustments()
    qps.makeDummiesQueries = True
    m = Chem.AdjustQueryProperties(m, qps)
    Chem.SetGenericQueriesFromProperties(m)
    ps = Chem.SubstructMatchParameters()
    ps.useGenericMatchers = True

    mol1 = Chem.MolFromSmiles('COC1=NNC(C=C)=C1')
    mol2 = Chem.MolFromSmiles('COC1=NNC(CC)=C1')
    mol3 = Chem.MolFromSmiles('COOC1=NNC(C=C)=C1')
    mol4 = Chem.MolFromSmiles('COOC1=NNC(CC)=C1')

    self.assertTrue(mol1.HasSubstructMatch(m, ps))
    self.assertFalse(mol2.HasSubstructMatch(m, ps))
    self.assertFalse(mol3.HasSubstructMatch(m, ps))
    self.assertFalse(mol4.HasSubstructMatch(m, ps))

    xqm = rdGeneralizedSubstruct.CreateExtendedQueryMol(m)
    self.assertTrue(rdGeneralizedSubstruct.MolHasSubstructMatch(mol1, xqm, ps))
    self.assertFalse(rdGeneralizedSubstruct.MolHasSubstructMatch(mol2, xqm, ps))
    self.assertTrue(rdGeneralizedSubstruct.MolHasSubstructMatch(mol3, xqm, ps))
    self.assertFalse(rdGeneralizedSubstruct.MolHasSubstructMatch(mol4, xqm, ps))

    xqm2 = rdGeneralizedSubstruct.ExtendedQueryMol(xqm.ToBinary())
    self.assertTrue(rdGeneralizedSubstruct.MolHasSubstructMatch(mol1, xqm2, ps))
    self.assertFalse(rdGeneralizedSubstruct.MolHasSubstructMatch(mol2, xqm2, ps))
    self.assertTrue(rdGeneralizedSubstruct.MolHasSubstructMatch(mol3, xqm2, ps))
    self.assertFalse(rdGeneralizedSubstruct.MolHasSubstructMatch(mol4, xqm2, ps))

  def testCXSMiles(self):
    data = CXSMILES_SEARCHES
    actual_results = []
    statuses = []

    good = 0
    for idx, d in enumerate(data):
      target = d['target']
      query = d['query']
      expected = bool(d['expected'])
      idx = d['row']
      t = Chem.MolFromSmiles(target)
      q = Chem.MolFromSmarts(query)
      actual = bool(do_generalized_search(t, q))

      status = "PASS" if actual == expected else "FAIL"
      if status == "PASS":
        good += 1
      else:
        print(d)
        print(idx, actual, expected, t, q)

      actual_results.append(actual)
      statuses.append(status)

    self.assertEqual(good, len(data))

  def testCreateExtendedQueryMolDefaults(self):
    for d in CXSMILES_SEARCHES:
      target = Chem.MolFromSmiles(d['target'])
      for query in (Chem.MolFromSmarts(d['query']), Chem.MolFromSmiles(d['query'])):
        xqm = rdGeneralizedSubstruct.CreateExtendedQueryMol(query)
        self.assertIsInstance(xqm, rdGeneralizedSubstruct.ExtendedQueryMol)
        self.assertEqual(rdGeneralizedSubstruct.MolHasSubstructMatch(target, xqm), d['expected'], d)
        self.assertEqual(
          len(rdGeneralizedSubstruct.MolGetSubstructMatch(target, xqm)) > 0, d['expected'], d)
        self.assertEqual(
          len(rdGeneralizedSubstruct.MolGetSubstructMatches(target, xqm)) > 0, d['expected'], d)
        # the params overload has the same defaults
        xqm = rdGeneralizedSubstruct.CreateExtendedQueryMol(
          query, rdGeneralizedSubstruct.ExtendedQueryMolParams())
        self.assertEqual(rdGeneralizedSubstruct.MolHasSubstructMatch(target, xqm), d['expected'], d)

  def testGenericGroupsNeedMatchParams(self):
    query = Chem.MolFromSmiles('OC* |$;;ARY$|')
    aryl = Chem.MolFromSmiles('OCc1ccccc1')
    pyridyl = Chem.MolFromSmiles('OCc1ccccn1')
    xqm = rdGeneralizedSubstruct.CreateExtendedQueryMol(query)
    self.assertTrue(rdGeneralizedSubstruct.MolHasSubstructMatch(aryl, xqm))
    self.assertFalse(rdGeneralizedSubstruct.MolHasSubstructMatch(pyridyl, xqm))
    # without generic matchers the generic query matches anything
    ps = Chem.SubstructMatchParameters()
    self.assertTrue(rdGeneralizedSubstruct.MolHasSubstructMatch(aryl, xqm, ps))
    self.assertTrue(rdGeneralizedSubstruct.MolHasSubstructMatch(pyridyl, xqm, ps))
    ps.useGenericMatchers = True
    ps.atomProperties = ['atomLabel']
    self.assertTrue(rdGeneralizedSubstruct.MolHasSubstructMatch(aryl, xqm, ps))
    self.assertFalse(rdGeneralizedSubstruct.MolHasSubstructMatch(pyridyl, xqm, ps))

  def testExtendedQueryMolParams(self):
    params = rdGeneralizedSubstruct.ExtendedQueryMolParams()
    self.assertTrue(params.doEnumeration)
    self.assertTrue(params.doTautomers)
    self.assertTrue(params.setGenericQueriesFromProps)
    self.assertTrue(params.adjustQueryProperties)
    self.assertTrue(params.adjustQueryParameters.makeDummiesQueries)

    # nested parameters are modified in place, not on a copy
    params.adjustQueryParameters.makeDummiesQueries = False
    self.assertFalse(params.adjustQueryParameters.makeDummiesQueries)
    # and can be replaced
    aqps = Chem.AdjustQueryParameters()
    aqps.makeDummiesQueries = False
    params.adjustQueryParameters = aqps
    self.assertFalse(params.adjustQueryParameters.makeDummiesQueries)

    # the params control the conversion: the link node is only enumerated
    # when doEnumeration is set
    query = Chem.MolFromSmiles('NCC=O |LN:1:1.3|')
    target = Chem.MolFromSmiles('NCCCC=O')
    params = rdGeneralizedSubstruct.ExtendedQueryMolParams()
    xqm = rdGeneralizedSubstruct.CreateExtendedQueryMol(query, params)
    self.assertTrue(rdGeneralizedSubstruct.MolHasSubstructMatch(target, xqm))
    params.doEnumeration = False
    xqm = rdGeneralizedSubstruct.CreateExtendedQueryMol(query, params)
    self.assertFalse(rdGeneralizedSubstruct.MolHasSubstructMatch(target, xqm))

    xqm = rdGeneralizedSubstruct.CreateExtendedQueryMol(query, doEnumeration=False)
    self.assertFalse(rdGeneralizedSubstruct.MolHasSubstructMatch(target, xqm))


if __name__ == '__main__':  # pragma: nocover
  unittest.main()
