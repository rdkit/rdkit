"""
Tests for the osmordred Python API that is not covered elsewhere:

  - OsmordredProperties (the Properties-based osmordred calculator)
  - OsmordredOptions (timeout, IsValid)
  - CalcOsmordred: single molecule and the batch overloads
  - osmordred property functors looked up through Properties
  - every wrapped per-block Calc* function is called, not just looked up

These run against both the boost.python and the nanobind wrappers.
"""

import math
import unittest

import numpy as np

from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors as rdMD

HAS_OSMORDRED = rdMD.HasOsmordredSupport()

SMILES = [
  "CCO",
  "c1ccccc1",
  "CC(=O)Oc1ccccc1C(=O)O",
  "C[N+](C)(C)CC(=O)[O-]",
  "CC1=C(C=C(C=C1)NC(=O)C2=CC=C(C=C2)CN3CCN(CC3)C)NC4=NC=CC(=N4)C5=CN=CC=C5",
]

# the per-block functions wrapped from osmordred, all take a single molecule
BLOCK_FUNCTIONS = [
  'CalcABCIndex', 'CalcAcidBase', 'CalcAromatic', 'CalcAtomCount', 'CalcBondCount',
  'CalcVertexAdjacencyInformation', 'CalcWeight', 'CalcWienerIndex', 'CalcVdwVolumeABC',
  'CalcTopoPSA', 'CalcSLogP', 'CalcHydrogenBond', 'CalcLogS', 'CalcLipinski',
  'CalcMcGowanVolume', 'CalcPolarizability', 'CalcRotatableBond', 'CalcFragmentComplexity',
  'CalcConstitutional', 'CalcTopologicalIndex', 'CalcDetourMatrixEigen', 'CalcDetourMatrix',
  'CalcDistanceMatrixEigen', 'CalcDistanceMatrix', 'CalcAdjacencyMatrixEigen',
  'CalcAdjacencyMatrix', 'CalcCarbonTypes', 'CalcEccentricConnectivityIndex',
  'CalcBaryszMatrix', 'CalcBaryszMatrixEigen', 'CalcZagrebIndex', 'CalcMoeType',
  'CalcMolecularDistanceEdge', 'CalcWalkCount', 'CalcTopologicalCharge', 'CalcChi',
  'CalcPathCount', 'CalcKappaShapeIndex', 'CalcRingDescriptors', 'CalcMolecularId',
  'CalcBCUT', 'CalcAutocorrelation', 'CalcFramework', 'CalcExtendedTopochemicalAtom',
  'CalcChipath', 'CalcChichain', 'CalcChicluster', 'CalcChipathcluster',
  'CalcAcidicGroupCount', 'CalcBasicGroupCount', 'CalcCountAromaticAtoms',
  'CalcCountAromaticBonds', 'CalcBEState', 'CalcHEState', 'CalcAlphaKappaShapeIndex',
  'CalcAbrahams', 'CalcPol', 'CalcMR', 'CalcFlexibility', 'CalcSchultz', 'CalcRNCGRPCG',
  'CalcAZV', 'CalcASV', 'CalcDSV', 'CalcAZS', 'CalcASZ', 'CalcDN2S', 'CalcDN2I', 'CalcASI',
  'CalcDSI', 'CalcASN', 'CalcDSN', 'CalcDN2N', 'CalcANS', 'CalcANV', 'CalcAZN', 'CalcANZ',
  'CalcANI', 'CalcDSZ', 'CalcANN', 'CalcDN2Z', 'CalcANMat', 'CalcAZMat', 'CalcASMat',
  'CalcDSMat', 'CalcDN2Mat', 'CalcFrags', 'CalcAddFeatures'
]


def assertRowsEqual(a, b):
  np.testing.assert_allclose(np.asarray(a, dtype=float), np.asarray(b, dtype=float), rtol=1e-12,
                             atol=1e-12, equal_nan=True)


@unittest.skipUnless(HAS_OSMORDRED, "No osmordred support")
class TestOsmordredProperties(unittest.TestCase):

  @classmethod
  def setUpClass(cls):
    cls.mols = [Chem.MolFromSmiles(smi) for smi in SMILES]
    cls.names = list(rdMD.GetOsmordredDescriptorNames())

  def test_names(self):
    props = rdMD.OsmordredProperties()
    self.assertIsInstance(props, rdMD.Properties)
    self.assertEqual(list(props.GetPropertyNames()), self.names)
    self.assertEqual(len(self.names), rdMD.GetNumOsmordredDescriptors())
    self.assertEqual(len(set(self.names)), len(self.names))

  def test_single_matches_calc_osmordred(self):
    props = rdMD.OsmordredProperties()
    for mol in self.mols:
      vals = list(props.ComputeProperties(mol))
      self.assertEqual(len(vals), len(self.names))
      assertRowsEqual(vals, rdMD.CalcOsmordred(mol))
      # most of the descriptors are defined for these molecules
      self.assertGreater(sum(1 for v in vals if not math.isnan(v)), len(vals) // 2)

  def test_batch(self):
    props = rdMD.OsmordredProperties()
    mols = self.mols + [None]
    singles = [list(props.ComputeProperties(m)) for m in self.mols]
    for numThreads in (1, 2):
      for method in (props.ComputeProperties, props.ComputePropertiesForMols):
        res = method(mols, numThreads=numThreads)
        self.assertIsInstance(res, np.ndarray)
        self.assertEqual(res.shape, (len(mols), len(self.names)))
        for i, row in enumerate(singles):
          assertRowsEqual(res[i], row)
        self.assertTrue(np.all(np.isnan(res[-1])))
    # any iterable works, and an empty one gives an empty matrix
    res = props.ComputeProperties(m for m in self.mols[:2])
    self.assertEqual(res.shape, (2, len(self.names)))
    res = props.ComputeProperties([])
    self.assertEqual(res.shape[0], 0)
    with self.assertRaises(TypeError):
      props.ComputeProperties([self.mols[0], "CCO"])

  def test_matches_batch_calc_osmordred(self):
    props = rdMD.OsmordredProperties()
    res = props.ComputeProperties(self.mols, numThreads=2)
    for row, ref in zip(res, rdMD.CalcOsmordred(self.mols, 2)):
      assertRowsEqual(row, ref)

  def test_annotate(self):
    props = rdMD.OsmordredProperties()
    mol = Chem.MolFromSmiles("c1ccccc1O")
    vals = list(props.ComputeProperties(mol, annotateMol=True))
    for name, val in zip(self.names, vals):
      self.assertTrue(mol.HasProp(name), name)
      if math.isnan(val):
        self.assertTrue(math.isnan(mol.GetDoubleProp(name)))
      else:
        self.assertAlmostEqual(mol.GetDoubleProp(name), val)

    mol2 = Chem.MolFromSmiles("c1ccccc1O")
    props.AnnotateProperties(mol2)
    for name in self.names[:10]:
      self.assertTrue(mol2.HasProp(name), name)

  def test_timeout(self):
    opts = rdMD.OsmordredOptions()
    self.assertEqual(opts.timeout, 60)
    props = rdMD.OsmordredProperties(opts)
    self.assertTrue(props.HasTimeout())
    self.assertEqual(props.GetTimeout(), 60)
    self.assertEqual(props.GetOptions().timeout, 60)

    opts.timeout = 5
    props = rdMD.OsmordredProperties(opts=opts)
    self.assertEqual(props.GetTimeout(), 5)
    self.assertEqual(props.GetOptions().timeout, 5)

    mol = self.mols[2]
    ref = list(props.ComputeProperties(mol))
    # with a zero limit every molecule times out after its first block
    props.SetTimeout(0)
    self.assertEqual(props.GetTimeout(), 0)
    RDLogger.DisableLog('rdApp.error')
    try:
      self.assertTrue(all(math.isnan(v) for v in props.ComputeProperties(mol)))
      res = props.ComputeProperties([mol, mol])
      self.assertTrue(np.all(np.isnan(res)))
    finally:
      RDLogger.EnableLog('rdApp.error')

    props.ClearTimeout()
    self.assertFalse(props.HasTimeout())
    self.assertLess(props.GetTimeout(), 0)
    assertRowsEqual(props.ComputeProperties(mol), ref)

  def test_calc_osmordred_timeout(self):
    opts = rdMD.OsmordredOptions()
    opts.timeout = 0
    RDLogger.DisableLog('rdApp.error')
    try:
      vals = rdMD.CalcOsmordred(self.mols[2], opts)
      self.assertEqual(len(vals), len(self.names))
      self.assertTrue(all(math.isnan(v) for v in vals))
    finally:
      RDLogger.EnableLog('rdApp.error')

  def test_ic_options(self):
    mol = self.mols[2]
    ic_cols = [i for i, n in enumerate(self.names) if n.startswith("IC")]
    self.assertTrue(ic_cols)

    opts = rdMD.OsmordredOptions()
    self.assertEqual(opts.icOptions.keyFlavor, rdMD.ICKeyFlavor.BASAK)
    opts.icOptions.keyFlavor = rdMD.ICKeyFlavor.EXTENDED
    self.assertEqual(opts.icOptions.keyFlavor, rdMD.ICKeyFlavor.EXTENDED)
    props = rdMD.OsmordredProperties(opts)
    self.assertEqual(props.GetOptions().icOptions.keyFlavor, rdMD.ICKeyFlavor.EXTENDED)

    vals = list(props.ComputeProperties(mol))
    assertRowsEqual(vals, rdMD.CalcOsmordred(mol, opts))

    # the IC block is what the options select
    icopts = rdMD.InformationContentOptions()
    icopts.keyFlavor = rdMD.ICKeyFlavor.EXTENDED
    ic = list(rdMD.CalcInformationContent(mol, icopts))
    self.assertEqual(len(ic), 7 * (icopts.maxradius + 1))
    start = self.names.index("IC0")
    assertRowsEqual(vals[start:start + len(ic)], ic)

  def test_invalid_options(self):
    opts = rdMD.OsmordredOptions()
    self.assertTrue(opts.IsValid())
    opts.icOptions.maxradius = 3
    RDLogger.DisableLog('rdApp.error')
    try:
      self.assertFalse(opts.IsValid())
      with self.assertRaises(RuntimeError):
        rdMD.OsmordredProperties(opts)
      with self.assertRaises(RuntimeError):
        rdMD.CalcOsmordred(self.mols[0], opts)
    finally:
      RDLogger.EnableLog('rdApp.error')

  def test_property_functors(self):
    # the osmordred properties can be used one at a time through Properties
    self.assertEqual(self.names[:2], ["ABC", "ABCGG"])
    mol = self.mols[2]
    props = rdMD.Properties(["ABC", "ABCGG", "exactmw"])
    self.assertEqual(list(props.GetPropertyNames()), ["ABC", "ABCGG", "exactmw"])
    vals = list(props.ComputeProperties(mol))
    abc = list(rdMD.CalcABCIndex(mol))
    self.assertAlmostEqual(vals[0], abc[0])
    self.assertAlmostEqual(vals[1], abc[1])
    self.assertAlmostEqual(vals[2], rdMD.CalcExactMolWt(mol))

    full = list(rdMD.CalcOsmordred(mol))
    for name in ("ABC", "nAcid", self.names[-1]):
      functor = rdMD.Properties.GetProperty(name)
      self.assertIsNotNone(functor)
      self.assertEqual(functor.GetName(), name)
      self.assertEqual(functor.GetVersion(), rdMD._OsmordredVersion)
      ref = full[self.names.index(name)]
      if math.isnan(ref):
        self.assertTrue(math.isnan(functor(mol)))
      else:
        self.assertAlmostEqual(functor(mol), ref)


@unittest.skipUnless(HAS_OSMORDRED, "No osmordred support")
class TestCalcOsmordredBatch(unittest.TestCase):

  @classmethod
  def setUpClass(cls):
    cls.mols = [Chem.MolFromSmiles(smi) for smi in SMILES]
    cls.nDescs = rdMD.GetNumOsmordredDescriptors()

  def test_mols_and_smiles(self):
    from_mols = rdMD.CalcOsmordred(self.mols)
    from_smiles = rdMD.CalcOsmordred(SMILES, n_jobs=2)
    self.assertEqual(len(from_mols), len(SMILES))
    self.assertEqual(len(from_smiles), len(SMILES))
    for mol, row_m, row_s in zip(self.mols, from_mols, from_smiles):
      self.assertEqual(len(row_m), self.nDescs)
      assertRowsEqual(row_m, row_s)
      assertRowsEqual(row_m, rdMD.CalcOsmordred(mol))

  def test_keywords(self):
    opts = rdMD.OsmordredOptions()
    res = rdMD.CalcOsmordred(mols=SMILES[:2], n_jobs=1, opts=opts)
    self.assertEqual(len(res), 2)
    res = rdMD.CalcOsmordred(mol=self.mols[0], opts=opts)
    self.assertEqual(len(res), self.nDescs)

  def test_bad_smiles(self):
    RDLogger.DisableLog('rdApp.*')
    try:
      res = rdMD.CalcOsmordred(["CCO", "not a smiles", "c1ccccc1"])
    finally:
      RDLogger.EnableLog('rdApp.*')
    self.assertEqual(len(res), 3)
    self.assertTrue(all(math.isnan(v) for v in res[1]))
    self.assertFalse(all(math.isnan(v) for v in res[0]))
    self.assertFalse(all(math.isnan(v) for v in res[2]))

  def test_empty(self):
    self.assertEqual(len(rdMD.CalcOsmordred([])), 0)

  def test_mixed_input(self):
    with self.assertRaises(TypeError):
      rdMD.CalcOsmordred(["CCO", self.mols[0]])
    with self.assertRaises(TypeError):
      rdMD.CalcOsmordred([self.mols[0], "CCO"])
    with self.assertRaises(TypeError):
      rdMD.CalcOsmordred([1, 2])

  def test_empty_molecule(self):
    vals = rdMD.CalcOsmordred(Chem.Mol())
    self.assertEqual(len(vals), self.nDescs)
    props = rdMD.OsmordredProperties()
    self.assertEqual(len(props.ComputeProperties(Chem.Mol())), self.nDescs)


@unittest.skipUnless(HAS_OSMORDRED, "No osmordred support")
class TestOsmordredBlockFunctions(unittest.TestCase):
  """Calls each per-block function; test_osmordred_basic only checks most of them exist."""

  @classmethod
  def setUpClass(cls):
    cls.mols = [Chem.MolFromSmiles(smi) for smi in SMILES]

  def _as_list(self, res):
    if isinstance(res, (int, float)):
      return [float(res)]
    return [float(v) for v in res]

  def test_all_block_functions(self):
    for name in BLOCK_FUNCTIONS:
      fn = getattr(rdMD, name)
      sizes = set()
      for mol in self.mols:
        with self.subTest(function=name, smiles=Chem.MolToSmiles(mol)):
          res = self._as_list(fn(mol))
          self.assertGreater(len(res), 0)
          # deterministic
          self.assertEqual(len(res), len(self._as_list(fn(mol))))
          assertRowsEqual(res, self._as_list(fn(mol)))
          sizes.add(len(res))
      # the descriptor blocks have a fixed size
      with self.subTest(function=name):
        self.assertEqual(len(sizes), 1, f"{name} returns {sizes} values")

  def test_empty_molecule(self):
    # an empty molecule may raise, but must not crash
    empty = Chem.Mol()
    RDLogger.DisableLog('rdApp.*')
    try:
      for name in BLOCK_FUNCTIONS + ['CalcInformationContent']:
        with self.subTest(function=name):
          try:
            getattr(rdMD, name)(empty)
          except (ValueError, RuntimeError):
            pass
    finally:
      RDLogger.EnableLog('rdApp.*')

  def test_estate(self):
    mol = self.mols[2]
    plain = self._as_list(rdMD.CalcEState(mol, False))
    extended = self._as_list(rdMD.CalcEState(mol, True))
    self.assertGreater(len(plain), 0)
    self.assertGreater(len(extended), 0)
    self.assertNotEqual(len(plain), len(extended))

  def test_simple_values(self):
    ethanol = self.mols[0]
    # CalcCountAromaticAtoms/Bonds on benzene
    benzene = self.mols[1]
    self.assertEqual(self._as_list(rdMD.CalcCountAromaticAtoms(benzene))[0], 6)
    self.assertEqual(self._as_list(rdMD.CalcCountAromaticBonds(benzene))[0], 6)
    self.assertEqual(self._as_list(rdMD.CalcCountAromaticAtoms(ethanol))[0], 0)
    # aspirin has one acidic group, betaine none in the ionized sense below
    aspirin = self.mols[2]
    self.assertEqual(self._as_list(rdMD.CalcAcidicGroupCount(aspirin))[0], 1)
    self.assertEqual(self._as_list(rdMD.CalcBasicGroupCount(aspirin))[0], 0)
    # Wiener index of ethanol's heavy atom path graph C-C-O: 1 + 1 + 2 = 4
    self.assertEqual(self._as_list(rdMD.CalcWienerIndex(ethanol))[0], 4)


if __name__ == '__main__':
  unittest.main()
