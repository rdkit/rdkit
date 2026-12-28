# Building the normalized descriptor histograms

`make_normalized_histograms.py` maintains the data behind the
NormalizedDescriptors extension, a port of descriptastorus'
`RDKit2DHistogramNormalized` descriptors.

No distribution is fitted. Each descriptor's raw values over a reference set of
molecules are binned with `numpy.histogram`, exactly as descriptastorus'
`data/d_descriptors/make_histdists.py` does, and a value is normalized by
looking it up in the cumulative bins, exactly as descriptastorus does.

## Table

`../data/normalized_descriptor_histograms.txt`. Every histogram is binned from
the property registry's values for descriptastorus' `data/chembl_100k.smi`,
which is also in this repository as `../data/chembl_100k.smi.gz` (both
scripts read gzipped SMILES), by `make_property_distributions.py` (see
[Rebuilding the default table](#rebuilding-the-default-table)).

    # comment lines start with #
    histogram <name> <nbins> <descriptor version>
    <left edge> <cumulative fraction>
    ... (nbins lines, edges ascending)

The descriptor version is the registry's
(`rdMolDescriptors.Properties.GetProperty(name).GetVersion()`) for the values
that were binned. Every histogram has one; the tools refuse to read or write a
table without them.

There are `min(1000, distinct values)` equal-width bins. The cumulative
fraction on each line is the share of values up to and including that bin.

To normalize `v`: take the cumulative fraction of the first bin whose edge is
`>= v`, or `1.0` when `v` is greater than every edge. In python this is
`bins[bisect.bisect(bins, (v,))][1]`. There is no interpolation and no
clipping.

## Commands

    # check a table against a descriptastorus hists.py, lookup for lookup
    # (the default table is binned with the current RDKit, so most of its
    # histograms differ from descriptastorus')
    python make_normalized_histograms.py check /path/to/descriptastorus/descriptastorus/descriptors/hists.py

    # RDKit descriptors that have no histogram yet
    python make_normalized_histograms.py missing

    # histograms made with another version of their descriptor than the
    # installed RDKit's (name, table version, current version)
    python make_normalized_histograms.py outdated

    # compute them (one d_<name>.gz per descriptor, the same format as
    # descriptastorus' data/d_descriptors) and bin them into the table
    python make_normalized_histograms.py compute \
        --smiles /path/to/descriptastorus/data/chembl_100k.smi \
        --out samples $(python make_normalized_histograms.py missing)
    python make_normalized_histograms.py histogram samples/d_*.gz

`compute` writes the descriptor's version as the first line of each sample
file (`# version <version>`), and `histogram` records it in the table. A
sample file without that line (such as descriptastorus' own d_descriptors
files) is refused, and `compute` skips descriptors that have no version.

    # record the installed RDKit's versions without rebinning, e.g. after a
    # version bump that doesn't change a descriptor's distribution
    python make_normalized_histograms.py stamp-versions [names]

## Histograms for any `Properties` object

`make_property_distributions.py` builds histograms straight from an
`rdMolDescriptors.Properties` (or an `rdMolDescriptors.NormalizedProperties`,
whose raw values are used). It computes every property over
`../data/chembl_100k.smi.gz` (or `--smiles`), bins each one exactly as above
and writes a table in the format above. Tables are named by
`GetPropertyNames()`: registry names (`exactmw`) for a plain `Properties`,
`_descList` names (`ExactMolWt`) for a `NormalizedProperties`. A
`NormalizedProperties` made with the same names and the table finds them.

```python
import sys; sys.path.append('Code/GraphMol/Descriptors/NormalizedDescriptors/tools')
import make_property_distributions as mpd
from rdkit.Chem import rdMolDescriptors

props = rdMolDescriptors.Properties(['exactmw', 'NumHBD', 'tpsa'])
hists = mpd.make_distributions(props)   # {name: [(edge, cdf), ...]}
hists.versions                          # {name: property version}
mpd.write_hist_table(hists, 'my_hists.txt')

tables = rdMolDescriptors.HistogramSet()
tables.LoadFromFile('my_hists.txt')
nprops = rdMolDescriptors.NormalizedProperties(['exactmw', 'NumHBD', 'tpsa'], tables)
```

From the command line:

    # named registry properties
    python make_property_distributions.py --out my_hists.txt exactmw NumHBD tpsa
    # every NormalizedProperties() descriptor, i.e. a full rebuild of the
    # default table with the installed RDKit
    python make_property_distributions.py --out ../data/normalized_descriptor_histograms.txt
    # only some descriptors, keeping the rest of an existing table
    python make_property_distributions.py --normalized --merge \
        --out ../data/normalized_descriptor_histograms.txt SPS AvgIpc

Each table records its property's version (`GetPropertyVersions()`).
`--samples DIR` also writes the raw values as `d_<name>.gz`, `--limit N` uses
only the first N molecules, and `--nprocs` sets the number of worker
processes (forked, since `Properties` objects can't be pickled; without fork
the calculation runs in one process). Values that fail to compute (NaN) are
left out of the histograms.

## Rebuilding the default table

The default table is every `NormalizedProperties()` descriptor, binned from the
registry's values (the ones `NormalizedProperties` normalizes) for
`../data/chembl_100k.smi.gz` with the installed RDKit:

    python make_property_distributions.py \
        --out ../data/normalized_descriptor_histograms.txt

or, after a descriptor's version changes, only that descriptor:

    python make_property_distributions.py --normalized --merge \
        --out ../data/normalized_descriptor_histograms.txt VSA_EState1

A full rebuild takes about 10 CPU-minutes. Regenerate
`../test_data/reference_descriptors.tsv` (`../test_data/make_reference.py`)
at the same time.

`make_normalized_histograms.py compute` bins the values of
`rdkit.Chem.Descriptors._descList` instead, which are the same where the
python descriptors are ports of the registry's.

Requires numpy; `compute` also needs the RDKit python wrappers.
