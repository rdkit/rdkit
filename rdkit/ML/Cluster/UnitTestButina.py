# Copyright (C) 2007-2024 Greg Landrum and other RDKit contributors
#  All Rights Reserved
#
import unittest

import numpy as np

from rdkit.ML.Cluster import Butina


class TestCase(unittest.TestCase):

  def testCondensedDistances(self):
    matrix = np.array([[0, 1, 3, 4], [1, 0, 2, 5], [3, 2, 0, 1], [4, 5, 1, 0]])
    data = [1, 3, 2, 4, 5, 1]
    # Exercise row boundaries and non-contiguous condensed input.
    strided = np.repeat(data, 2)[::2]
    for reorder in (False, True):
      for cutoff in range(6):
        expected = Butina.ClusterData(matrix, 4, cutoff, True, reordering=reorder)
        for values in (data, tuple(data), np.array(data), strided):
          result = Butina.ClusterData(values, 4, cutoff, True, reordering=reorder)
          self.assertEqual(result, expected)

  def testIntegerDistances(self):
    points = np.array([[0], [16]], dtype=np.uint8)
    self.assertEqual(Butina.EuclideanDist(points[0], points[1]), 16)
    self.assertEqual(Butina.EuclideanDist(points[1], points[0]), 16)
    self.assertEqual(len(Butina.ClusterData(points, 2, 1)), 2)

  def testLargeIntegerDistances(self):
    # Double precision avoids overflow even across the full signed integer range.
    limits = np.iinfo(np.int64)
    self.assertEqual(Butina.EuclideanDist([limits.min], [limits.max]), float(2**64 - 1))

  def test1(self):
    dists = [1, 2, 1, 4, 3, 2, 6, 5, 4, 2, 7, 6, 5, 3, 1]
    nPts = 6
    cs = Butina.ClusterData(dists, nPts, 1.1, isDistData=1)
    self.assertTrue(len(cs) == 3)

    self.assertTrue(cs[0] == (1, 0, 2))
    self.assertTrue(cs[1] == (5, 4))
    self.assertTrue(cs[2] == (3, ))

  def test2(self):
    dists = [
      .5,
      1,
      .5,
      2,
      1.5,
      1,
      3,
      2.5,
      2,
      1,
      5,
      4.5,
      4,
      3,
      2,
      8,
      7.5,
      7,
      6,
      5,
      3,
      9,
      8.5,
      8,
      7,
      6,
      4,
      1,
    ]
    nPts = 8
    cs = Butina.ClusterData(dists, nPts, 2.1, isDistData=1)

    self.assertTrue(len(cs) == 3)

    self.assertTrue(cs[0] == (3, 0, 1, 2, 4))
    self.assertTrue(cs[1] == (7, 6))
    self.assertTrue(cs[2] == (5, ))

  def test3_singletons(self):
    # " edge case: everything a singleton "
    dists = [
      1,
      2,
      1,
    ]
    nPts = 3
    cs = Butina.ClusterData(dists, nPts, 0.9, isDistData=1)
    self.assertTrue(len(cs) == 3)

    self.assertTrue(cs[0] == (2, ))
    self.assertTrue(cs[1] == (1, ))
    self.assertTrue(cs[2] == (0, ))

  def test4_one_cluster(self):
    # " edge case: everything in one cluster "
    dists = [
      1,
      2,
      1,
      3,
      2,
      1,
    ]
    nPts = 4
    cs = Butina.ClusterData(dists, nPts, 2, isDistData=1)
    self.assertTrue(len(cs) == 1)
    self.assertEqual(cs[0], (2, 0, 1, 3))

  def test4b_middle_leaves(self):
    # " edge case: one in the middle leaves the edges lonely "
    dists = [
      1.5,
      2.5,
      1,
      3.5,
      2,
      1,
      5,
      3.5,
      2.5,
      1.5,
    ]
    nPts = 5
    cs = Butina.ClusterData(dists, nPts, 1.1, isDistData=1)
    self.assertTrue(len(cs) == 3)
    self.assertTrue(cs[0] == (2, 1, 3))
    self.assertTrue(cs[1] == (4, ))
    self.assertTrue(cs[2] == (0, ))

  def test6_zero_distances(self):
    # " edge case: zero distances: "
    dists = [
      1,
      2,
      0,
      2,
      0,
      0,
      4,
      2,
      2,
      2,
    ]
    nPts = 5
    cs = Butina.ClusterData(dists, nPts, 0.9, isDistData=1)
    self.assertTrue(len(cs) == 3)
    self.assertTrue(cs[0] == (3, 1, 2))
    self.assertTrue(cs[1] == (4, ))
    self.assertTrue(cs[2] == (0, ))

  def test7_reordering_nochanges(self):
    # " reordering: no changes "
    dists = [1, 2, 1, 4, 3, 2, 6, 5, 4, 2, 7, 6, 5, 3, 1]
    nPts = 6
    cs = Butina.ClusterData(dists, nPts, 1.1, isDistData=1, reordering=True)
    self.assertTrue(len(cs) == 3)

    self.assertTrue(cs[0] == (1, 0, 2))
    self.assertTrue(cs[1] == (5, 4))
    self.assertTrue(cs[2] == (3, ))

  def test8_reordering_changes(self):
    # " reordering: changes"
    dists = [
      2,
      3.5,
      1.5,
      5,
      3,
      1.5,
      7,
      5,
      3.5,
      2,
      8,
      6,
      4.5,
      3,
      1,
      9,
      7,
      5.5,
      4,
      2,
      1,
    ]
    nPts = 7
    # without reordering
    cs = Butina.ClusterData(dists, nPts, 2.1, isDistData=1)
    self.assertTrue(len(cs) == 3)
    self.assertTrue(cs[0] == (4, 3, 5, 6))
    self.assertTrue(cs[1] == (2, 1))
    self.assertTrue(cs[2] == (0, ))

    # with reordering
    cs = Butina.ClusterData(dists, nPts, 2.1, isDistData=1, reordering=True)
    self.assertTrue(len(cs) == 2)
    self.assertTrue(cs[0] == (4, 3, 5, 6))
    self.assertTrue(cs[1] == (1, 0, 2))
  
  def test9_empty_input(self):
    # " edge case: empty input "
    cs = Butina.ClusterData([], 0, 2, isDistData=1, reordering=True)
    self.assertTrue(len(cs) == 0)

  def test10_error_messages(self):
    # " error case: mismatched data dimension and nPts "
    with self.assertRaises(ValueError) as cm:
      _ = Butina.ClusterData([1, 2, 3], 1, 2, isDistData=1, reordering=True)
    self.assertEqual(str(cm.exception), "Mismatched input data dimension and nPts")
    
    # " error case: invalid input data type "
    with self.assertRaises(TypeError) as cm:
      _ = Butina.ClusterData(0, 1, 2, isDistData=1, reordering=True)
    self.assertEqual(str(cm.exception), f"Unsupported type for data, {type(0)}")

profileTest = 0

if __name__ == '__main__':  # pragma: nocover
  unittest.main()
