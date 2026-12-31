#!/usr/bin/env python
#  Copyright (C) 2026 Brian Kelley and other RDKit contributors
#
#   @@ All Rights Reserved @@
#  This file is part of the RDKit.
#  The contents are covered by the terms of the BSD license
#  which is included in the file license.txt, found at the root
#  of the RDKit source tree.
#
"""Make normalized-descriptor histograms for an rdMolDescriptors.Properties.

Computes every property of a Properties object (rdMolDescriptors.Properties,
or rdMolDescriptors.NormalizedProperties, whose raw values are used)
over a reference set of molecules, by default data/chembl_100k.smi.gz, bins
each one the way descriptastorus does (see make_normalized_histograms.py) and
writes a table that HistogramSet / NormalizedProperties can load.

Tables are named by Properties.GetPropertyNames(). A plain Properties uses
registry names (e.g. "exactmw"); a NormalizedProperties uses the
rdkit.Chem.Descriptors._descList names (e.g. "ExactMolWt") that the default
tables use. Either way, NormalizedProperties built with the same names finds
the tables. Each table records the version of its property
(Properties.GetPropertyVersions()).

From python:

  from rdkit.Chem import rdMolDescriptors
  import make_property_distributions as mpd
  props = rdMolDescriptors.Properties(['exactmw', 'NumHBD', 'tpsa'])
  hists = mpd.make_distributions(props)       # {name: [(edge, cdf), ...]}
  mpd.write_hist_table(hists, 'my_hists.txt') # with hists.versions

  tables = rdMolDescriptors.HistogramSet()
  tables.LoadFromFile('my_hists.txt')
  nprops = rdMolDescriptors.NormalizedProperties(['exactmw', 'NumHBD', 'tpsa'], tables)

From the command line, the properties are given by name (the default is
every descriptor of rdMolDescriptors.NormalizedProperties()):

  python make_property_distributions.py --out my_hists.txt exactmw NumHBD tpsa
  python make_property_distributions.py --normalized --out all_hists.txt
  # update the descriptors in the default table, keeping the others
  python make_property_distributions.py --normalized --merge \\
      --out ../data/normalized_descriptor_histograms.txt

Requires numpy and the RDKit python wrappers.
"""

import argparse
import gzip
import math
import multiprocessing
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from make_normalized_histograms import (DATA_DIR, HistTable, log,
                                        make_histogram, read_hist_table,
                                        write_hist_table, write_sample)

DEFAULT_SMILES = os.path.join(DATA_DIR, "chembl_100k.smi.gz")
CHUNK_SIZE = 500

# ---------------------------------------------------------------------------
# reading molecules


def read_smiles(path, limit=None):
  """SMILES from the first column of a (optionally gzipped) SMILES file;
  blank lines, '#' comments and a 'smiles' header line are skipped."""
  opener = gzip.open if path.endswith(".gz") else open
  smiles = []
  with opener(path, "rt") as f:
    for line in f:
      line = line.strip()
      if not line or line.startswith("#"):
        continue
      smi = line.split()[0]
      if smi.lower() == "smiles":
        continue
      smiles.append(smi)
      if limit and len(smiles) >= limit:
        break
  return smiles


# ---------------------------------------------------------------------------
# computing


def property_names(props):
  return list(props.GetPropertyNames())


def property_versions(props):
  """{property name: version} for props"""
  return dict(zip(property_names(props), props.GetPropertyVersions()))


def _raw_computer(props):
  """returns f(mol) -> list of raw values, NaN where a property fails"""
  names = property_names(props)
  # NormalizedProperties.ComputeProperties returns normalized values, we
  # need the raw ones
  compute = getattr(props, "ComputeRawProperties", props.ComputeProperties)
  funcs = None

  def one_by_one(mol):
    nonlocal funcs
    if funcs is None:
      from rdkit.Chem import rdMolDescriptors
      getname = getattr(rdMolDescriptors, "GetPropertyName", lambda n: n)
      funcs = [rdMolDescriptors.Properties.GetProperty(getname(n))
               for n in names]
    res = []
    for f in funcs:
      try:
        res.append(float(f(mol)))
      except Exception:
        res.append(math.nan)
    return res

  def raw(mol):
    try:
      return [float(v) for v in compute(mol)]
    except Exception:
      # some RDKit versions throw for the whole molecule when one property
      # fails rather than returning NaN for it
      return one_by_one(mol)

  return raw


# set in the parent before forking, so the (unpicklable) Properties object is
# inherited by the workers
_worker_props = None


def _compute_chunk(smiles):
  from rdkit import Chem, RDLogger
  RDLogger.DisableLog("rdApp.*")
  raw = _raw_computer(_worker_props)
  rows = []
  nfailed = 0
  for smi in smiles:
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
      nfailed += 1
      continue
    rows.append(raw(mol))
  return np.array(rows, dtype=float).reshape(len(rows), -1), nfailed


def compute_values(props, smiles, nprocs=0):
  """Computes the raw values of every property of props for each SMILES.

  Returns (values, nfailed): an array with one row per parsed molecule and one
  column per props.GetPropertyNames() entry (NaN where a property failed),
  and the number of SMILES that failed to parse.

  nprocs: worker processes, 0 for all CPUs. Properties objects can't be
  pickled, so workers are forked; where fork isn't available (Windows, macOS
  spawn) the calculation runs in this process.
  """
  global _worker_props
  names = property_names(props)
  chunks = [smiles[i:i + CHUNK_SIZE] for i in range(0, len(smiles), CHUNK_SIZE)]
  nprocs = nprocs or os.cpu_count() or 1
  _worker_props = props
  blocks = []
  nfailed = 0
  start = time.time()

  def collect(results):
    nonlocal nfailed
    for i, (block, nf) in enumerate(results):
      blocks.append(block)
      nfailed += nf
      if i % 20 == 19:
        done = min((i + 1) * CHUNK_SIZE, len(smiles))
        log(f"  {done} molecules done ({time.time() - start:.0f}s)")

  try:
    if nprocs > 1 and "fork" in multiprocessing.get_all_start_methods():
      with multiprocessing.get_context("fork").Pool(nprocs) as pool:
        collect(pool.imap(_compute_chunk, chunks))
    else:
      collect(map(_compute_chunk, chunks))
  finally:
    _worker_props = None
  if not blocks:
    return np.empty((0, len(names))), nfailed
  return np.vstack(blocks), nfailed


def make_distributions(props, smiles=DEFAULT_SMILES, nprocs=0, limit=None,
                       samples_dir=None):
  """Computes the properties of props over the molecules in smiles and
  returns {property name: histogram}, a histogram being the list of
  (left edge, cumulative fraction) bins that HistogramSet reads. The result
  is a HistTable, whose versions give each property's version.

  props: rdMolDescriptors.Properties or rdMolDescriptors.
         NormalizedProperties (its raw values are binned)
  smiles: SMILES file (optionally gzipped) or a list of SMILES; default
          data/chembl_100k.smi.gz
  nprocs: worker processes, 0 for all CPUs
  limit: only use the first limit molecules
  samples_dir: if set, also write each property's raw values there as
               d_<name>.gz (descriptastorus' data/d_descriptors format, which
               make_normalized_histograms.py histogram reads)

  Non-finite values (failures) are left out of the histograms. A property
  with no finite values at all gets no histogram (NormalizedProperties then
  normalizes it to 0.0).
  """
  names = property_names(props)
  if isinstance(smiles, str):
    log(f"Reading {smiles}")
    smiles = read_smiles(smiles, limit)
  elif limit:
    smiles = list(smiles)[:limit]
  log(f"Computing {len(names)} properties for {len(smiles)} molecules")
  values, nfailed = compute_values(props, smiles, nprocs)
  if nfailed:
    log(f"{nfailed} SMILES failed to parse and were skipped")
  if samples_dir:
    os.makedirs(samples_dir, exist_ok=True)

  versions = property_versions(props)
  hists = HistTable()
  for j, name in enumerate(names):
    col = values[:, j]
    finite = col[np.isfinite(col)]
    if samples_dir:
      write_sample(os.path.join(samples_dir, f"d_{name}.gz"), finite,
                   versions[name])
    nbad = len(col) - len(finite)
    if not len(finite):
      log(f"{name}: no finite values, no histogram made")
      continue
    hists[name] = make_histogram(finite)
    hists.versions[name] = versions[name]
    msg = f"{name}: {len(hists[name])} bins from {len(finite)} values"
    if nbad:
      msg += f" ({nbad} failed or non-finite)"
    log(msg)
  return hists


# ---------------------------------------------------------------------------


def main(argv=None):
  p = argparse.ArgumentParser(
    description=__doc__.split("\n\n")[0],
    formatter_class=argparse.RawDescriptionHelpFormatter,
    epilog=__doc__.split("\n\n", 1)[1])
  p.add_argument("properties", nargs="*",
                 help="property names (default: every descriptor of "
                 "NormalizedProperties())")
  p.add_argument("--normalized", action="store_true",
                 help="build the Properties object as rdMolDescriptors."
                 "NormalizedProperties, so names are _descList names "
                 "(implied when no properties are given)")
  p.add_argument("--smiles", default=DEFAULT_SMILES,
                 help="SMILES file, optionally gzipped (default: %(default)s)")
  p.add_argument("--out", required=True, help="histogram table to write")
  p.add_argument("--merge", action="store_true",
                 help="keep the histograms already in --out, replacing only "
                 "the ones computed here")
  p.add_argument("--samples", default=None,
                 help="also write raw values to this directory as d_<name>.gz")
  p.add_argument("--nprocs", type=int, default=0,
                 help="worker processes (default: all CPUs)")
  p.add_argument("--limit", type=int, default=None,
                 help="only use the first LIMIT molecules (for testing)")
  args = p.parse_args(argv)

  from rdkit.Chem import rdMolDescriptors
  if args.normalized or not args.properties:
    if args.properties:
      props = rdMolDescriptors.NormalizedProperties(args.properties)
    else:
      props = rdMolDescriptors.NormalizedProperties()
  else:
    props = rdMolDescriptors.Properties(args.properties)

  hists = make_distributions(props, args.smiles, nprocs=args.nprocs,
                             limit=args.limit, samples_dir=args.samples)
  if args.merge:
    table = read_hist_table(args.out)
    table.update(hists)
    hists = table
  write_hist_table(hists, args.out)


if __name__ == "__main__":
  main()
