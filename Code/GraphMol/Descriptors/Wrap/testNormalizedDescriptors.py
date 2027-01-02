#
#  Copyright (C) 2026 Brian Kelley
#
#   @@ All Rights Reserved @@
#  This file is part of the RDKit.
#  The contents are covered by the terms of the BSD license
#  which is included in the file license.txt, found at the root
#  of the RDKit source tree.
#
import csv
import math
import os
import unittest

from rdkit import Chem
from rdkit import RDConfig
from rdkit.Chem import rdMolDescriptors as rdMD

refFile = os.path.join(RDConfig.RDBaseDir, 'Code', 'GraphMol', 'Descriptors', 'NormalizedDescriptors',
                       'test_data',
                       'reference_descriptors.tsv')


def readReference():
  """returns (versions, names, rows) of the reference file, whose first line
  gives the descriptor versions and second the names"""
  with open(refFile) as inf:
    rows = list(csv.reader(inf, delimiter='\t'))
  assert rows[0][0] == '#version'
  return tuple(rows[0][1:]), tuple(rows[1][1:]), rows[2:]


class TestCase(unittest.TestCase):

  def testCumulativeHistogram(self):
    table = rdMD.CumulativeHistogram([0.0, 2.0, 4.0, 8.0], [0.1, 0.5, 0.7, 0.9])
    self.assertEqual(table.Normalize(2.0), 0.5)
    self.assertEqual(table.Normalize(1.0), 0.5)
    self.assertEqual(table(3.0), 0.7)
    self.assertEqual(table.Normalize(-5.0), 0.1)
    self.assertEqual(table.Normalize(100.0), 1.0)
    self.assertEqual(table.Normalize(math.nan), 0.0)
    self.assertEqual(table.GetEdges(), (0.0, 2.0, 4.0, 8.0))
    self.assertEqual(table.GetFractions(), (0.1, 0.5, 0.7, 0.9))
    with self.assertRaises(ValueError):
      rdMD.CumulativeHistogram([1.0, 0.0], [0.0, 1.0])

  def testHistogramSet(self):
    tables = rdMD.HistogramSet()
    tables.LoadFromString("# comment\nhistogram foo 3 1.0.0\n0 0.2\n5 0.5\n10 1\n")
    tables.AddTable("bar", rdMD.CumulativeHistogram([-1, 1], [0.25, 0.75]), "1.0.0")
    self.assertEqual(len(tables), 2)
    self.assertEqual(tables.GetNames(), ["foo", "bar"])
    self.assertEqual(tables.GetTableIndex("bar"), 1)
    self.assertEqual(tables.GetTableIndex("baz"), -1)
    self.assertEqual(tables.GetTable(1).GetFractions(), tables.GetTable("bar").GetFractions())
    self.assertEqual(tables.Normalize(0, 2.5), 0.5)
    with self.assertRaises(IndexError):
      tables.GetTable(2)
    self.assertEqual(tables.Normalize("foo", 2.5), 0.5)
    self.assertEqual(tables.Normalize("bar", 0.0), 0.75)
    self.assertEqual(tables.Normalize("baz", 1.0), 0.0)
    self.assertFalse(tables.HasTable("baz"))
    with self.assertRaises(KeyError):
      tables.GetTable("baz")
    self.assertEqual(tables.GetVersion("foo"), "1.0.0")
    # the version is required
    with self.assertRaises(TypeError):
      tables.AddTable("baz", rdMD.CumulativeHistogram([0], [1.0]))
    with self.assertRaises(ValueError):
      tables.AddTable("baz", rdMD.CumulativeHistogram([0], [1.0]), "")
    self.assertFalse(tables.HasTable("baz"))
    tables.AddTable("baz", rdMD.CumulativeHistogram([0], [1.0]), version="1.2.0")
    self.assertEqual(tables.GetVersion("baz"), "1.2.0")
    self.assertEqual(tables.GetVersion(2), "1.2.0")
    self.assertIn("histogram baz 1 1.2.0\n", tables.ToString())
    with self.assertRaises(KeyError):
      tables.GetVersion("qux")
    tables2 = rdMD.HistogramSet()
    tables2.LoadFromString(tables.ToString())
    self.assertEqual(tables2.GetVersion("baz"), "1.2.0")
    self.assertEqual(tables2.GetNames(), tables.GetNames())
    self.assertEqual(tables2.GetTable("foo").GetEdges(), tables.GetTable("foo").GetEdges())
    self.assertEqual(tables2.GetTable("foo").GetFractions(),
                     tables.GetTable("foo").GetFractions())
    with self.assertRaises(ValueError):
      rdMD.HistogramSet().LoadFromString("histogram foo 2 1.0.0\n0 0\n")
    with self.assertRaises(ValueError):
      rdMD.HistogramSet().LoadFromString("histogram foo 1\n0 0\n")

  def testTableLifetime(self):
    # tables handed out by a set stay valid after the set changes or goes away
    tables = rdMD.HistogramSet()
    tables.AddTable("foo", rdMD.CumulativeHistogram([0, 1], [0.25, 0.5]), "1.0.0")
    foo = tables.GetTable("foo")
    for i in range(100):  # used to reallocate the set's storage under foo
      tables.AddTable(f"t{i}", rdMD.CumulativeHistogram([0], [1.0]), "1.0.0")
    tables.AddTable("foo", rdMD.CumulativeHistogram([0, 1], [0.1, 0.2]), "1.0.0")
    self.assertEqual(tables.Normalize("foo", 0.5), 0.2)
    self.assertEqual(foo.GetFractions(), (0.25, 0.5))
    del tables
    self.assertEqual(foo(0.5), 0.5)

  def testDefaultTables(self):
    tables = rdMD.GetDefaultTables()
    self.assertEqual(len(tables), len(rdMD.GetNormalizedDescriptorNames()))
    # descriptastorus' lookup, bins[bisect(bins, (v,))][1], on the default bins
    self.assertEqual(rdMD.NormalizeDescriptor("MolLogP", 2.5), 0.41491414914149144)
    self.assertEqual(tables.Normalize("ExactMolWt", 350.1), 0.3968139681396814)
    self.assertEqual(rdMD.NormalizeDescriptor("NotADescriptor", 1.0), 0.0)

  def testCalcNormalizedDescriptors(self):
    names = rdMD.GetNormalizedDescriptorNames()
    self.assertEqual(len(names), 217)
    _, refNames, rows = readReference()
    self.assertEqual(refNames, names)
    tables = rdMD.GetDefaultTables()
    props = rdMD.NormalizedProperties()
    for row in rows:
      mol = Chem.MolFromSmiles(row[0])
      raw = rdMD.CalcDescriptorValues(mol)
      normalized = rdMD.CalcNormalizedDescriptors(mol)
      self.assertEqual(len(raw), len(names))
      self.assertEqual(rdMD.CalcNormalizedDescriptors(mol, tables), normalized)
      for name, val, ref, nval in zip(names, raw, row[1:], normalized):
        ref = float(ref)
        self.assertAlmostEqual(val, ref, delta=1e-4 * max(1.0, abs(ref)), msg=f'{row[0]} {name}')
        self.assertEqual(nval, tables.Normalize(name, val), msg=f'{row[0]} {name}')
      self.assertEqual(list(props.ComputeProperties(mol)), normalized)
      self.assertEqual(list(props.ComputeRawProperties(mol)), raw)
    # a table set without a descriptor gives 0.0 for it
    empty = rdMD.CalcNormalizedDescriptors(Chem.MolFromSmiles('CCO'), rdMD.HistogramSet())
    self.assertEqual(set(empty), {0.0})

  def testVersionsAreUpToDate(self):
    props = rdMD.NormalizedProperties()
    names = list(props.GetPropertyNames())
    versions = list(props.GetPropertyVersions())
    self.assertEqual(versions, [
      rdMD.Properties.GetProperty(rdMD.GetPropertyName(n)).GetVersion() for n in names
    ])
    refVersions, refNames, _ = readReference()
    self.assertEqual(list(refNames), names)
    for name, version, refVersion in zip(names, versions, refVersions):
      self.assertEqual(
        refVersion, version, f'{name} has version {version} but {refFile} was made with '
        f'version {refVersion}: regenerate it with test_data/make_reference.py')
    tableVersions = list(props.GetTableVersions())
    for name, version, tableVersion in zip(names, versions, tableVersions):
      self.assertEqual(
        tableVersion, version, f'{name} has version {version} but its histogram in '
        f'{rdMD.GetDefaultTablePath()} was made with version {tableVersion!r}: rebuild it')
    self.assertEqual(list(props.GetOutdatedTables()), [])

  def testNormalizedProperties(self):
    props = rdMD.NormalizedProperties()
    self.assertIsInstance(props, rdMD.Properties)
    self.assertEqual(list(props.GetPropertyNames()), list(rdMD.GetNormalizedDescriptorNames()))

    mol = Chem.MolFromSmiles('c1ccccc1C(=O)O')
    tables = rdMD.HistogramSet()
    exactmw = rdMD.Properties.GetProperty('exactmw').GetVersion()
    tables.AddTable('ExactMolWt', rdMD.CumulativeHistogram([0, 200], [0.25, 0.5]), exactmw)
    sub = rdMD.NormalizedProperties(['ExactMolWt', 'NumHDonors'], tables)
    self.assertEqual(list(sub.GetPropertyNames()), ['ExactMolWt', 'NumHDonors'])
    self.assertEqual(list(sub.ComputeProperties(mol)), [0.5, 0.0])
    sub.AnnotateProperties(mol)
    self.assertEqual(mol.GetDoubleProp('ExactMolWt'), 0.5)
    with self.assertRaises(KeyError):
      rdMD.NormalizedProperties(['NotADescriptor'], rdMD.HistogramSet())

    tables.AddTable('TPSA', rdMD.CumulativeHistogram([0], [0.5]), '0.0.1')
    sub = rdMD.NormalizedProperties(['ExactMolWt', 'TPSA'], tables)
    self.assertEqual(list(sub.GetPropertyVersions()),
                     [rdMD.Properties.GetProperty(n).GetVersion() for n in ('exactmw', 'tpsa')])
    self.assertEqual(list(sub.GetTableVersions()), [exactmw, '0.0.1'])
    self.assertEqual(list(sub.GetOutdatedTables()), ['TPSA'])

    mol2 = Chem.MolFromSmiles('c1ccccc1C(=O)O')
    sub = rdMD.NormalizedProperties(['ExactMolWt', 'NumHDonors'], tables)
    res = sub.ComputePropertiesForMols([mol, mol2])
    self.assertEqual(list(res[0]), [0.5, 0.0])
    self.assertEqual(list(res[1]), [0.5, 0.0])
    

if __name__ == '__main__':
  unittest.main()
