#!/usr/bin/env python
#  Copyright (C) 2026 Greg Landrum and other RDKit contributors
#
#   @@ All Rights Reserved @@
#  This file is part of the RDKit.
#  The contents are covered by the terms of the BSD license
#  which is included in the file license.txt, found at the root
#  of the RDKit source tree.
#
"""Build the histogram table used by the NormalizedDescriptors extension.

This ports descriptastorus' RDKit2DHistogramNormalized
The raw descriptor values over a reference set of molecules are
binned with numpy.histogram (min(1000, number of distinct values)
equal-width bins) exactly as descriptastorus'
data/d_descriptors/make_histdists.py does, giving (left edge, cumulative
fraction) pairs, and a value v is looked up the way descriptastorus does it:

    p = bisect.bisect(bins, (v,))       # number of edges < v
    normalized(v) = bins[p][1] if p < len(bins) else 1.0

see https://github.com/bp-kelley/descriptastorus.git

Table (relative to Code/GraphMol/Descriptors/NormalizedDescriptors):

  data/normalized_descriptor_histograms.txt

Subcommands:

  compute       compute descriptor values for a SMILES file (descriptastorus'
                data/chembl_100k.smi) and write one d_<name>.gz sample file
                per descriptor, in the same format as descriptastorus'
                data/d_descriptors with a first line giving the descriptor's
                version
  histogram     bin each sample file and add it to the table, with the
                version from the sample file
  missing       list RDKit descriptors that have no histogram yet
  outdated      list histograms made with a different version of their
                descriptor than the installed RDKit has
  stamp-versions  record the installed RDKit's descriptor versions in the
                table without rebinning
  check         compare table lookups against a descriptastorus hists.py

Each histogram records the version of the descriptor
(rdMolDescriptors.Properties.GetProperty(name).GetVersion()) whose values were
binned. When a descriptor's version changes, rebuild its histogram (or, if the
change does not affect its distribution, stamp-versions it); the tests check
that the table's versions match the installed RDKit's.

Adding new descriptors (e.g. everything RDKit has that isn't in the table):

  python make_normalized_histograms.py compute \\
      --smiles /path/to/descriptastorus/data/chembl_100k.smi \\
      --out samples $(python make_normalized_histograms.py missing)
  python make_normalized_histograms.py histogram samples/d_*.gz

Rebuilding every histogram with the current RDKit (use --replace):

  python make_normalized_histograms.py compute --smiles ... --out samples \\
      $(python make_normalized_histograms.py names)
  python make_normalized_histograms.py histogram --replace samples/d_*.gz

Requires numpy; and the RDKit python wrappers
"""

import argparse
import ast
import bisect
import gzip
import math
import multiprocessing
import operator
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.normpath(os.path.join(HERE, "..", "data"))
DEFAULT_HISTS = os.path.join(DATA_DIR, "normalized_descriptor_histograms.txt")

TABLE_FORMAT_VERSION = 1

# descriptastorus make_histdists.py uses at most this many bins
MAX_HIST_BINS = 1000


def log(*args):
  print(*args, file=sys.stderr, flush=True)


def safe_literal_eval(txt):
  node = ast.parse(txt, mode='eval').body

  def _eval(n):
      if isinstance(n, ast.Constant):
          return n.value
      elif isinstance(n, ast.Name):
          low = n.id.lower()
          if low == 'nan':
              return float('nan')
          elif low == 'inf':
              return float('inf')
      elif isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.UAdd, ast.USub)):
          operand = _eval(n.operand)
          if isinstance(operand, (int, float)):
              return +operand if isinstance(n.op, ast.UAdd) else -operand
      elif isinstance(n, ast.List):
          return [_eval(x) for x in n.elts]
      elif isinstance(n, ast.Tuple):
          return tuple(_eval(x) for x in n.elts)
      elif isinstance(n, ast.Set):
          return {_eval(x) for x in n.elts}
      elif isinstance(n, ast.Dict):
          return {_eval(k): _eval(v) for k, v in zip(n.keys, n.values)}

      raise ValueError(f"Unsupported syntax: {ast.dump(n)}")

  return _eval(node)

# ---------------------------------------------------------------------------
# descriptor versions


def descriptor_versions(names):
  """{name: version} for descriptors named as in
  rdkit.Chem.Descriptors._descList or the property registry, from
  rdMolDescriptors.Properties. Names the registry doesn't have use the
  version attribute of their rdkit.Chem.Descriptors function; names with
  neither are left out."""
  from rdkit.Chem import rdMolDescriptors
  # rdMolDescriptors only has GetPropertyName when the RDKit is built with
  # the normalized descriptors
  GetPropertyName = getattr(rdMolDescriptors, "GetPropertyName", lambda n: n)
  funcs = None
  res = {}
  for name in names:
    try:
      res[name] = rdMolDescriptors.Properties.GetProperty(
        GetPropertyName(name)).GetVersion()
      continue
    except (KeyError, RuntimeError):
      pass
    if funcs is None:
      funcs = rdkit_descriptor_functions()
    version = getattr(funcs.get(name), "version", "")
    if version:
      res[name] = version
  return res


class HistTable(dict):
  """{descriptor name: [(edge, cumulative fraction), ...]}; versions maps a
  descriptor name to the version of the descriptor its histogram was made
  with"""

  def __init__(self, *args, **kwargs):
    super().__init__(*args, **kwargs)
    self.versions = {}

  def update(self, other=(), **kwargs):
    super().update(other, **kwargs)
    for name in dict(other, **kwargs):
      self.versions.pop(name, None)
    self.versions.update(getattr(other, "versions", {}))


# ---------------------------------------------------------------------------
# samples: a first line "# version <descriptor version>", then the values as
# a python list (descriptastorus' data/d_descriptors format), gzipped

SAMPLE_VERSION_PREFIX = "# version "


def read_sample(path):
  """returns (finite values, descriptor version) of a sample file"""
  with gzip.open(path, "rt") as f:
    txt = f.read()
  first, _, txt = txt.partition("\n")
  version = first[len(SAMPLE_VERSION_PREFIX):].strip()
  if not first.startswith(SAMPLE_VERSION_PREFIX) or not version:
    raise ValueError(f"{path}: the first line must be "
                     f"'{SAMPLE_VERSION_PREFIX}<descriptor version>'")

  vals = safe_literal_eval(txt)

  vals = np.asarray(vals, dtype=float)
  return vals[np.isfinite(vals)], version


def sample_name(path):
  base = os.path.basename(path)
  if base.endswith(".gz"):
    base = base[:-3]
  if base.startswith("d_"):
    base = base[2:]
  return base


def write_sample(path, values, version):
  """writes a sample file; version is the descriptor's version, written as
  the first line"""
  if not version:
    raise ValueError(f"{path}: no descriptor version")
  with gzip.open(path, "wt") as f:
    f.write(f"{SAMPLE_VERSION_PREFIX}{version}\n")
    f.write(repr([float(v) for v in values]))


# ---------------------------------------------------------------------------
# compute


def rdkit_descriptor_functions():
  from rdkit.Chem import Descriptors
  return dict(Descriptors._descList)


_worker_names = None


def _compute_init(names):
  global _worker_names
  _worker_names = names


def _compute_chunk(smiles):
  from rdkit import Chem, RDLogger
  RDLogger.DisableLog("rdApp.*")
  funcs = rdkit_descriptor_functions()
  res = {n: [] for n in _worker_names}
  nfailed = 0
  for smi in smiles:
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
      nfailed += 1
      continue
    for n in _worker_names:
      try:
        res[n].append(float(funcs[n](mol)))
      except Exception:
        pass
  return res, nfailed


def read_smiles(path):
  smiles = []
  opener = gzip.open if path.endswith(".gz") else open
  with opener(path, "rt") as f:
    for line in f:
      line = line.strip()
      if not line or line.startswith("#"):
        continue
      smi = line.split()[0]
      if smi.lower() == "smiles":
        continue
      smiles.append(smi)
  return smiles


def cmd_compute(args):
  funcs = rdkit_descriptor_functions()
  unknown = [n for n in args.descriptors if n not in funcs]
  if unknown:
    log(f"Skipping names RDKit doesn't compute: {' '.join(unknown)}")
    args.descriptors = [n for n in args.descriptors if n in funcs]
  versions = descriptor_versions(args.descriptors)
  unversioned = [n for n in args.descriptors if n not in versions]
  if unversioned:
    log(f"Skipping descriptors without a version: {' '.join(unversioned)}")
    args.descriptors = [n for n in args.descriptors if n in versions]
  smiles = read_smiles(args.smiles)
  log(f"Computing {len(args.descriptors)} descriptors for {len(smiles)} "
      f"molecules from {args.smiles}")
  chunks = [smiles[i:i + 500] for i in range(0, len(smiles), 500)]
  values = {n: [] for n in args.descriptors}
  nfailed = 0
  with multiprocessing.Pool(args.nprocs or None, _compute_init,
                            (args.descriptors, )) as pool:
    for i, (res, nf) in enumerate(pool.imap(_compute_chunk, chunks)):
      if i % 20 == 19:
        log(f"  {min((i + 1) * 500, len(smiles))} molecules done")
      nfailed += nf
      for n, vs in res.items():
        values[n].extend(vs)
  if nfailed:
    log(f"{nfailed} SMILES failed to parse and were skipped")
  os.makedirs(args.out, exist_ok=True)
  for n, vs in values.items():
    path = os.path.join(args.out, f"d_{n}.gz")
    write_sample(path, vs, versions[n])
    log(f"Wrote {len(vs)} values to {path}")


def cmd_missing(args):
  have = read_hist_table(args.table)
  for n in rdkit_descriptor_functions():
    if n not in have:
      print(n)


def cmd_names(args):
  for n in sorted(read_hist_table(args.table)):
    print(n)


def outdated_histograms(table):
  """the descriptors whose histogram was made with a different version of
  the descriptor than the installed RDKit has, as
  {name: (table version, current version)}"""
  current = descriptor_versions(table)
  res = {}
  for name in table:
    have = table.versions[name]
    if name in current and have != current[name]:
      res[name] = (have, current[name])
  return res


def cmd_outdated(args):
  for name, (have, current) in sorted(
      outdated_histograms(read_hist_table(args.table)).items()):
    print(f"{name}\t{have}\t{current}")


def cmd_stamp_versions(args):
  table = read_hist_table(args.table)
  names = args.descriptors or list(table)
  unknown = [n for n in names if n not in table]
  if unknown:
    log(f"Skipping names without a histogram: {' '.join(unknown)}")
  current = descriptor_versions([n for n in names if n in table])
  for name, version in current.items():
    if table.versions[name] != version:
      log(f"{name}: {table.versions[name]} -> {version}")
    table.versions[name] = version
  write_hist_table(table, args.table)


# ---------------------------------------------------------------------------
# histograms


def make_histogram(vals):
  """descriptastorus data/d_descriptors/make_histdists.py, unchanged:
  (left bin edge, cumulative fraction of values up to and including that
  bin) for min(1000, distinct values) equal-width bins."""
  vals = np.asarray(vals, dtype=float)
  vals = vals[np.isfinite(vals)]
  n = min(MAX_HIST_BINS, len(set(vals)))
  hist, xaxis = np.histogram(vals, bins=n)
  total = hist.sum()
  bins = []
  last = 0.0
  for value, x in zip(hist, xaxis):
    last += value
    bins.append((float(x), float(last / total)))
  return bins


def hist_lookup(bins, v):
  """descriptastorus rdNormalizedDescriptors.histcdf, unchanged."""
  p = bisect.bisect(bins, (v, ))
  if p < len(bins):
    return bins[p][1]
  return 1.0


def read_hist_table(path):
  """returns a HistTable, empty if path doesn't exist"""
  hists = HistTable()
  if not os.path.exists(path):
    return hists
  with open(path) as f:
    it = (l for l in f if l.strip() and not l.startswith("#"))
    for line in it:
      fields = line.split()
      if len(fields) != 4 or fields[0] != "histogram":
        raise ValueError(f"{path}: expected 'histogram <name> <nbins> "
                         f"<version>', got {line.strip()!r}")
      _, name, n, version = fields
      bins = []
      for _ in range(int(n)):
        x, c = next(it).split()
        bins.append((float(x), float(c)))
      hists[name] = bins
      hists.versions[name] = version
  return hists


def write_hist_table(hists, path, versions=None):
  """writes hists, {name: bins}, to path. versions, {name: descriptor
  version}, defaults to hists.versions for a HistTable, and must give a
  version for every histogram"""
  if versions is None:
    versions = getattr(hists, "versions", {})
  unversioned = sorted(n for n in hists if not versions.get(n))
  if unversioned:
    raise ValueError(f"no descriptor version for {' '.join(unversioned)}")
  lines = [
    "# NormalizedDescriptors histogram table, format version "
    f"{TABLE_FORMAT_VERSION}",
    "# Generated by the scripts in tools/; do not edit.",
    "#",
    "# Raw-data histograms (no fitted distribution), as descriptastorus'",
    "# RDKit2DHistogramNormalized. For each descriptor, nbins lines of",
    "# <left edge> <cumulative fraction>, edges ascending. normalized(v) is",
    "# the fraction of the first bin whose edge is >= v, or 1.0 when v is",
    "# greater than every edge (python: bins[bisect(bins, (v,))][1]).",
    "# No interpolation and no clipping.",
    "#",
    "# histogram <name> <nbins> <descriptor version>",
    "# <edge> <cumulative fraction>   (nbins lines)",
  ]
  for name in sorted(hists):
    bins = hists[name]
    lines.append(f"histogram {name} {len(bins)} {versions[name]}")
    lines.extend(f"{x!r} {c!r}" for x, c in bins)
  with open(path, "w") as f:
    f.write("\n".join(lines))
    f.write("\n")
  log(f"Wrote {len(hists)} histograms to {path}")


def read_hists_py(path):
  """Read a descriptastorus hists.py without importing descriptastorus."""
  ns = {"inf": math.inf, "nan": math.nan}
  with open(path) as f:
    exec(f.read(), ns)
  return ns["hists"]


def cmd_histogram(args):
  hists = read_hist_table(args.table)
  for path in args.samples:
    name = sample_name(path)
    if name in hists and not args.replace:
      log(f"Skipping {name}: already has a histogram (use --replace)")
      continue
    vals, version = read_sample(path)
    if len(vals) == 0:
      log(f"Skipping {name}: no finite values in {path}")
      continue
    hists[name] = make_histogram(vals)
    hists.versions[name] = version
    log(f"{name}: {len(hists[name])} bins from {len(vals)} values")
  write_hist_table(hists, args.table)


def cmd_check_hists(args):
  table = read_hist_table(args.table)
  ref = read_hists_py(args.hists_py)
  rng = np.random.default_rng(0)
  bad = 0
  for name, bins in ref.items():
    if name not in table:
      log(f"{name}: in {args.hists_py} but not the table")
      bad += 1
      continue
    edges = np.array([b[0] for b in bins])
    probes = np.concatenate([
      edges, edges + 1e-9,
      rng.uniform(edges[0] - 1, edges[-1] + 1, 2000)
    ])
    diff = max(
      abs(hist_lookup(table[name], v) - hist_lookup(bins, v)) for v in probes)
    if diff:
      log(f"{name}: lookups differ by up to {diff}")
      bad += 1
  log(f"Checked {len(ref)} histograms, {bad} differ")
  if bad:
    sys.exit(1)


# ---------------------------------------------------------------------------


def main(argv=None):
  p = argparse.ArgumentParser(
    description=__doc__.split("\n\n")[0],
    formatter_class=argparse.RawDescriptionHelpFormatter,
    epilog=__doc__.split("\n\n", 1)[1])
  p.add_argument("--table", default=DEFAULT_HISTS,
                 help="histogram table (default: %(default)s)")
  sub = p.add_subparsers(dest="cmd", required=True)

  s = sub.add_parser("compute", help="compute descriptor samples")
  s.add_argument("descriptors", nargs="+", help="RDKit descriptor names")
  s.add_argument("--smiles", required=True,
                 help="SMILES file, e.g. descriptastorus/data/chembl_100k.smi")
  s.add_argument("--out", default="samples",
                 help="directory for d_<name>.gz files (default: %(default)s)")
  s.add_argument("--nprocs", type=int, default=0)
  s.set_defaults(func=cmd_compute)

  s = sub.add_parser("histogram", help="add histograms of sample files")
  s.add_argument("samples", nargs="+", help="d_<name>.gz sample files")
  s.add_argument("--replace", action="store_true",
                 help="rebuild histograms already in the table")
  s.set_defaults(func=cmd_histogram)

  s = sub.add_parser("missing",
                     help="list RDKit descriptors without a histogram")
  s.set_defaults(func=cmd_missing)

  s = sub.add_parser("names", help="list descriptors in the table")
  s.set_defaults(func=cmd_names)

  s = sub.add_parser("outdated",
                     help="list histograms whose descriptor version differs "
                     "from the installed RDKit's (name, table version, "
                     "current version)")
  s.set_defaults(func=cmd_outdated)

  s = sub.add_parser("stamp-versions",
                     help="record the installed RDKit's descriptor versions "
                     "in the table, without rebinning")
  s.add_argument("descriptors", nargs="*",
                 help="descriptor names (default: every histogram)")
  s.set_defaults(func=cmd_stamp_versions)

  s = sub.add_parser("check",
                     help="check table lookups against a descriptastorus "
                     "hists.py")
  s.add_argument("hists_py")
  s.set_defaults(func=cmd_check_hists)

  args = p.parse_args(argv)
  args.func(args)


if __name__ == "__main__":
  main()
