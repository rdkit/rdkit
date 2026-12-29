#
#  Copyright (C) 2026 Greg Landrum and other RDKit contributors
#   @@ All Rights Reserved @@
#  This file is part of the RDKit.
#  The contents are covered by the terms of the BSD license
#  which is included in the file license.txt, found at the root
#  of the RDKit source tree.
#
import collections.abc
import doctest
import os
import pickle
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor

import numpy

from rdkit import Chem, DataStructs, RDConfig
from rdkit.Chem import rdArrowSubstructLibrary as rdASL
from rdkit.Chem import rdSubstructLibrary, rdTautomerQuery

try:
  import pyarrow as pa
  import pyarrow.feather
  import pyarrow.parquet
except ImportError:
  pa = None


def load_tests(loader, tests, ignore):
  if pa is not None:
    # doctest doesn't find the docstrings of wrapped classes on its own
    parser = doctest.DocTestParser()
    test = parser.get_doctest(rdASL.ArrowSubstructLibrary.__doc__, {}, 'ArrowSubstructLibrary',
                              None, None)
    tests.addTest(doctest.DocTestCase(test))
  # only use the examples, Boost.Python adds signatures to the docstrings
  doc = rdASL.BuildSortedArrowSubstructLibrary.__doc__
  start = doc.index('>>>')
  doc = doc[doc.rindex('\n', 0, start) + 1:doc.index("'CCCO']", start) + len("'CCCO']")]
  test = doctest.DocTestParser().get_doctest(doc, {}, 'BuildSortedArrowSubstructLibrary', None,
                                             None)
  tests.addTest(doctest.DocTestCase(test))
  return tests


class TestCase(unittest.TestCase):

  @classmethod
  def setUpClass(cls):
    fname = os.path.join(RDConfig.RDDataDir, 'NCI', 'first_200.props.sdf')
    cls.mols = [m for m in Chem.SDMolSupplier(fname) if m is not None]
    cls.query = Chem.MolFromSmarts('CCCCOC')

  def _makeLibrary(self, **kwargs):
    opts = rdASL.ArrowSubstructLibraryOptions()
    for k, v in kwargs.items():
      setattr(opts, k, v)
    lib = rdASL.ArrowSubstructLibrary(opts)
    for i, m in enumerate(self.mols):
      self.assertEqual(lib.AddMol(m), i)
    return lib

  def testMatchesSubstructLibrary(self):
    ref = rdSubstructLibrary.SubstructLibrary(rdSubstructLibrary.CachedMolHolder(),
                                              rdSubstructLibrary.PatternHolder())
    for m in self.mols:
      ref.AddMol(m)
    expected = list(ref.GetMatches(self.query))
    self.assertEqual(len(expected), 11)
    ps = Chem.SubstructMatchParameters()
    for fmt in (rdASL.MolFormat.Pickle, rdASL.MolFormat.TrustedSmiles):
      for fpt in (rdASL.FingerprintType.NoFingerprint, rdASL.FingerprintType.Pattern,
                  rdASL.FingerprintType.TautomerPattern):
        lib = self._makeLibrary(molFormat=fmt, fingerprintType=fpt, batchSize=64)
        self.assertEqual(len(lib), len(self.mols))
        self.assertEqual(lib.GetMatches(self.query), expected)
        self.assertEqual(lib.GetMatches(self.query, ps), expected)
        self.assertEqual(lib.GetMatches(self.query, numThreads=2, maxResults=3), expected[:3])
        self.assertEqual(lib.GetMatches(self.query, 0, expected[-1]), expected[:-1])
        self.assertEqual(lib.GetMatches(self.query, 0, expected[-1], ps), expected[:-1])
        self.assertEqual(lib.CountMatches(self.query), 11)
        self.assertEqual(lib.CountMatches(self.query, 0, expected[-1]), 10)
        self.assertEqual(lib.CountMatches(self.query, ps), 11)
        self.assertIs(lib.HasMatch(self.query), True)
        self.assertIs(lib.HasMatch(self.query, 0, expected[0]), False)

  def testOtherQueries(self):
    lib = self._makeLibrary(fingerprintType=rdASL.FingerprintType.TautomerPattern)
    m = Chem.MolFromSmiles('Cc1ccccc1O')
    tq = rdTautomerQuery.TautomerQuery(m)
    self.assertGreater(len(lib.GetMatches(tq)), 0)
    self.assertEqual(lib.GetMatches(tq), lib.GetMatches(m))
    bndl = Chem.MolBundle()
    bndl.AddMol(self.query)
    self.assertEqual(lib.GetMatches(bndl), lib.GetMatches(self.query))

  def testKeys(self):
    opts = rdASL.ArrowSubstructLibraryOptions()
    opts.keyColumns = ['_Name', 'id']
    lib = rdASL.ArrowSubstructLibrary(opts)
    m = Chem.MolFromSmiles('CCO')
    m.SetProp('_Name', 'm1')
    m.SetIntProp('id', 12)
    lib.AddMol(m)
    lib.AddMol(Chem.MolFromSmiles('CCN'))
    self.assertEqual(lib.GetKeys([0, 1]), ['m1', None])
    self.assertEqual(lib.GetKeys([1, 0], 'id'), [None, '12'])
    self.assertEqual(lib.GetKey(0), 'm1')
    self.assertIsNone(lib.GetKey(1, column='id'))
    with self.assertRaises(KeyError):
      lib.GetKey(0, 'bogus')
    with self.assertRaises(IndexError):
      lib.GetKey(2)
    self.assertEqual(lib.GetOptions().keyColumns, ['_Name', 'id'])

  def testAccessors(self):
    lib = self._makeLibrary(molFormat=rdASL.MolFormat.TrustedSmiles)
    self.assertEqual(lib.GetMolData(3), Chem.MolToSmiles(self.mols[3]))
    self.assertEqual(Chem.MolToSmiles(lib.GetMol(3)), Chem.MolToSmiles(self.mols[3]))
    self.assertEqual(lib.GetFingerprint(3), Chem.PatternFingerprint(self.mols[3]))
    with self.assertRaises(IndexError):
      lib.GetMol(len(lib))
    for fmt in (rdASL.MolFormat.Pickle, rdASL.MolFormat.TrustedSmiles):
      mol = self._makeLibrary(molFormat=fmt).GetMol(3)
      self.assertIsInstance(mol, Chem.RWMol)
      natoms = mol.GetNumAtoms()
      mol.RemoveAtom(0)
      self.assertEqual(mol.GetNumAtoms(), natoms - 1)
    lib = self._makeLibrary(fingerprintType=rdASL.FingerprintType.NoFingerprint)
    self.assertEqual(Chem.MolToSmiles(Chem.Mol(lib.GetMolData(3))), Chem.MolToSmiles(self.mols[3]))
    with self.assertRaises(ValueError):
      lib.GetFingerprint(3)
    lib.SetSearchOrder([2, 1, 0])
    self.assertEqual(lib.GetSearchOrder(), [2, 1, 0])
    lib.SetSearchOrder(None)
    self.assertEqual(lib.GetSearchOrder(), [])
    with self.assertRaises(AttributeError):
      rdASL.ArrowSubstructLibraryOptions().keyColumn = ['id']

  def testSequence(self):
    for fmt in (rdASL.MolFormat.Pickle, rdASL.MolFormat.TrustedSmiles):
      lib = self._makeLibrary(molFormat=fmt, batchSize=64)
      expected = [Chem.MolToSmiles(m) for m in self.mols]
      self.assertIsInstance(lib, collections.abc.Iterable)
      self.assertIsInstance(iter(lib), collections.abc.Iterator)
      self.assertEqual([Chem.MolToSmiles(m) for m in lib], expected)
      # iterators are independent
      self.assertEqual(sum(1 for _ in zip(lib, lib)), len(lib))
      self.assertEqual([Chem.MolToSmiles(m) for m in reversed(lib)], expected[::-1])
      for i in (0, 70, len(lib) - 1, -1, -len(lib)):
        self.assertIsInstance(lib[i], Chem.RWMol)
        self.assertEqual(Chem.MolToSmiles(lib[i]), expected[i])
      self.assertEqual(Chem.MolToSmiles(lib[numpy.int64(3)]), expected[3])
      for slc in (slice(3), slice(60, 70), slice(-3, None), slice(None, None,
                                                                  -50), slice(5,
                                                                              2), slice(190, 1000)):
        self.assertEqual([Chem.MolToSmiles(m) for m in lib[slc]], expected[slc])
      for bad in (len(lib), -len(lib) - 1, 2**80):
        with self.assertRaises(IndexError):
          lib[bad]
      for bad in ('1', 1.0, None):
        with self.assertRaises(TypeError):
          lib[bad]
      with self.assertRaises(ValueError):
        lib[::0]
    self.assertEqual(list(rdASL.ArrowSubstructLibrary()), [])
    # iterators should raise StopIteration when exhausted
    nlib = self._makeLibrary()
    it = iter(nlib)
    for _ in range(len(expected)):
      next(it)
    with self.assertRaises(StopIteration):
      next(it)
    # even if the library is modified:
    nlib.AddMol(self.mols[0])
    with self.assertRaises(StopIteration):
      next(it)

    # an iterator needs to keep the library alive
    it = iter(self._makeLibrary())
    self.assertEqual(Chem.MolToSmiles(next(it)), expected[0])
    self.assertEqual(len(list(it)), len(expected) - 1)
    # exhausted iterators stay that way
    self.assertEqual(list(it), [])

  def testThreadedPopulation(self):
    for i, m in enumerate(self.mols):
      m.SetProp('key', str(i))
    opts = rdASL.ArrowSubstructLibraryOptions()
    opts.keyColumns = ['key']
    opts.batchSize = 64
    lib = rdASL.ArrowSubstructLibrary(opts)
    ref = self._makeLibrary(keyColumns=['key'])
    nCopies = 5

    # use the library while it is being populated
    done = False

    def useLibrary():
      while not done:
        sz = len(lib)
        if sz:
          lib.GetMatches(self.query, numThreads=2)
          mol = self.mols[int(lib.GetKey(sz - 1))]
          self.assertEqual(lib[sz - 1].GetNumAtoms(), mol.GetNumAtoms())
          self.assertEqual(len(lib.GetKeys(range(sz))), sz)

    with ThreadPoolExecutor(max_workers=6) as executor:
      users = [executor.submit(useLibrary) for _ in range(2)]
      try:
        indices = list(executor.map(lib.AddMol, self.mols * nCopies))
      finally:
        done = True
      for user in users:
        user.result()
    self.assertEqual(sorted(indices), list(range(nCopies * len(self.mols))))
    self.assertEqual(lib.GetKeys(indices), ref.GetKeys(range(len(ref))) * nCopies)
    for i, idx in enumerate(indices):
      self.assertEqual(lib.GetFingerprint(idx), ref.GetFingerprint(i % len(ref)))
      self.assertEqual(lib.GetMolData(idx), ref.GetMolData(i % len(ref)))
    self.assertEqual(lib.CountMatches(self.query), nCopies * ref.CountMatches(self.query))

  def testArguments(self):
    lib = self._makeLibrary()
    expected = lib.GetMatches(self.query)
    ps = Chem.SubstructMatchParameters()
    end = expected[-1]
    # all arguments should be usable as keywords
    self.assertEqual(
      lib.GetMatches(query=self.query, startIdx=0, endIdx=end, recursionPossible=True,
                     useChirality=True, useQueryQueryMatches=False, numThreads=1, maxResults=2),
      expected[:2])
    self.assertEqual(
      lib.GetMatches(query=self.query, startIdx=0, endIdx=end, parameters=ps, numThreads=1,
                     maxResults=2), expected[:2])
    self.assertEqual(lib.GetMatches(query=self.query, parameters=ps, maxResults=2), expected[:2])
    for func, val in ((lib.CountMatches, len(expected) - 1), (lib.HasMatch, True)):
      self.assertEqual(
        func(query=self.query, startIdx=0, endIdx=end, recursionPossible=True, useChirality=True,
             useQueryQueryMatches=False, numThreads=1), val)
      self.assertEqual(func(query=self.query, startIdx=0, endIdx=end, parameters=ps, numThreads=1),
                       val)
    # chirality flag
    opts = rdASL.ArrowSubstructLibraryOptions()
    lib = rdASL.ArrowSubstructLibrary(options=opts)
    lib.AddMol(Chem.MolFromSmiles('C[C@H](F)Cl'))
    q = Chem.MolFromSmiles('C[C@@H](F)Cl')
    self.assertEqual(lib.CountMatches(q), 0)
    self.assertEqual(lib.CountMatches(q, useChirality=False), 1)
    ps.useChirality = False
    self.assertEqual(lib.CountMatches(q, ps), 1)
    # invalid arguments
    with self.assertRaises(TypeError):
      opts.keyColumns = '_Name'
    self.assertEqual(opts.keyColumns, [])
    with self.assertRaises(Exception):
      lib.AddMol(None)
    self.assertEqual(len(lib), 1)

  def testSerialization(self):
    lib = self._makeLibrary(keyColumns=['_Name'], batchSize=64)
    expected = lib.GetMatches(self.query)
    self.assertTrue(lib.Serialize().startswith(b'PAR1'))
    ipc = lib.Serialize(format=rdASL.FileFormat.ArrowIPC)
    self.assertFalse(ipc.startswith(b'PAR1'))
    for lib2 in (rdASL.ArrowSubstructLibrary(lib.Serialize()), rdASL.ArrowSubstructLibrary(ipc),
                 pickle.loads(pickle.dumps(lib))):
      self.assertEqual(len(lib2), len(lib))
      self.assertEqual(lib2.GetMatches(self.query), expected)
      self.assertEqual(lib2.GetKeys(expected), lib.GetKeys(expected))
    with self.assertRaises(ValueError):
      rdASL.ArrowSubstructLibrary(b'nope')
    with tempfile.TemporaryDirectory() as tdir:
      pname = os.path.join(tdir, 'lib.parquet')
      aname = os.path.join(tdir, 'lib.arrow')
      lib.WriteFile(pname)
      lib.WriteFile(aname, rdASL.FileFormat.ArrowIPC)
      for fname in (pname, aname):
        for memoryMap in (True, False):
          lib2 = rdASL.ArrowSubstructLibrary.FromFile(fname, memoryMap=memoryMap)
          self.assertEqual(lib2.GetMatches(self.query), expected)
      if pa is not None:
        # make sure that other software can read the files
        self.assertTrue(pa.parquet.read_table(pname).equals(pa.table(lib)))
        self.assertTrue(pa.feather.read_table(aname).equals(pa.table(lib)))
        # and that we can read what it writes
        pa.parquet.write_table(pa.table(lib), pname)
        lib2 = rdASL.ArrowSubstructLibrary.FromFile(pname)
        self.assertEqual(lib2.GetMatches(self.query), expected)
      del lib2
      with self.assertRaises(Exception):
        rdASL.ArrowSubstructLibrary.FromFile(os.path.join(tdir, 'missing.arrow'))

  @unittest.skipIf(pa is None, 'pyarrow not available')
  def testPyArrow(self):
    lib = self._makeLibrary(keyColumns=['_Name'], batchSize=64)
    expected = lib.GetMatches(self.query)
    table = pa.table(lib)
    table.validate(full=True)
    self.assertEqual(table.column_names, ['mol', 'pattern_fp', '_Name'])
    self.assertEqual(
      table.schema.types, [pa.binary(), pa.binary(256), pa.string()])
    self.assertEqual(table['pattern_fp'][5].as_py(),
                     DataStructs.BitVectToBinaryText(Chem.PatternFingerprint(self.mols[5])))
    self.assertEqual(table['_Name'][5].as_py(), self.mols[5].GetProp('_Name'))
    # the table needs to stay valid after the library is gone and vice versa
    lib2 = rdASL.ArrowSubstructLibrary(table)
    keys = lib.GetKeys(expected)
    del lib, table
    self.assertEqual(lib2.GetMatches(self.query), expected)
    self.assertEqual(lib2.GetKeys(expected), keys)
    # an unused capsule should be cleaned up properly
    capsule = lib2.__arrow_c_stream__()
    del capsule

  @unittest.skipIf(pa is None, 'pyarrow not available')
  def testExternalTable(self):
    smis = [Chem.MolToSmiles(m) for m in self.mols]
    fps = [
      DataStructs.BitVectToBinaryText(Chem.PatternFingerprint(m, fpSize=1024)) for m in self.mols
    ]
    table = pa.table({
      'extra': list(range(len(smis))),
      'smiles': smis,
      'fp': pa.array(fps, pa.binary(128)),
      'id': [f'id-{i}' for i in range(len(smis))]
    })
    with self.assertRaises(ValueError):
      rdASL.ArrowSubstructLibrary(table)
    opts = rdASL.ArrowSubstructLibraryOptions()
    opts.molFormat = rdASL.MolFormat.TrustedSmiles
    opts.molColumn = 'smiles'
    opts.fingerprintColumn = 'fp'
    opts.numBits = 1024
    opts.keyColumns = ['id']
    lib = rdASL.ArrowSubstructLibrary(table, opts)
    matches = lib.GetMatches(self.query)
    self.assertEqual(len(matches), 11)
    self.assertEqual(lib.GetKeys(matches), [f'id-{i}' for i in matches])
    opts.numBits = 2048
    with self.assertRaises(ValueError):
      rdASL.ArrowSubstructLibrary(table, opts)
    with self.assertRaises(TypeError):
      rdASL.ArrowSubstructLibrary(42)

  def testBuildSorted(self):
    # sorted() is also stable
    expected = [
      m.GetProp('SMILES') for m in sorted(self.mols, key=lambda m: m.GetNumHeavyAtoms())
    ]
    self.assertNotEqual(expected, [m.GetProp('SMILES') for m in self.mols])
    opts = rdASL.ArrowSubstructLibraryOptions()
    opts.keyColumns = ['SMILES']
    opts.batchSize = 50
    sdf = os.path.join(RDConfig.RDDataDir, 'NCI', 'first_200.props.sdf')
    with tempfile.TemporaryDirectory() as tdir:
      fname = os.path.join(tdir, 'sorted.arrow')
      sources = (
        lambda: self.mols,
        lambda: Chem.SDMolSupplier(sdf),
        lambda: Chem.ForwardSDMolSupplier(sdf),
        # Nones are ignored, the same molecule can be there more than once
        lambda: (m for pr in zip(self.mols, [None] * len(self.mols)) for m in pr),
      )
      for source in sources:
        for kwargs in ({}, dict(maxBufferSize=1, numThreads=1), dict(maxBufferSize=20000,
                                                                     tempDir=tdir, numThreads=4)):
          lib = rdASL.BuildSortedArrowSubstructLibrary(source(), fname, opts, **kwargs)
          self.assertEqual(os.listdir(tdir), ['sorted.arrow'])
          self.assertEqual(len(lib), len(self.mols))
          self.assertEqual(lib.GetKeys(range(len(lib))), expected)
          self.assertEqual(lib.CountMatches(self.query), 11)
          del lib
      lib = rdASL.ArrowSubstructLibrary.FromFile(fname)
      self.assertEqual(lib.GetKeys(range(len(lib))), expected)
      del lib

      lib = rdASL.BuildSortedArrowSubstructLibrary([self.mols[0]] * 1000, fname, numThreads=4)
      self.assertEqual(len(lib), 1000)
      del lib
      os.unlink(fname)

      # errors in the Python code are passed through
      def badSource():
        yield from self.mols
        raise KeyError('from the generator')

      for kwargs in ({}, dict(maxBufferSize=1)):
        with self.assertRaisesRegex(KeyError, 'from the generator'):
          rdASL.BuildSortedArrowSubstructLibrary(badSource(), fname, **kwargs)
        with self.assertRaises(Exception):
          rdASL.BuildSortedArrowSubstructLibrary(self.mols + ['CCO'], fname, **kwargs)
      with self.assertRaises(TypeError):
        rdASL.BuildSortedArrowSubstructLibrary(3, fname)
      self.assertEqual(os.listdir(tdir), [])


if __name__ == '__main__':
  unittest.main()
