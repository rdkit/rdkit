# Building the normalized descriptor histograms

`make_normalized_histograms.py` maintains the data behind the
NormalizedDescriptors extension, a port of descriptastorus'
`RDKit2DHistogramNormalized` descriptors.

No distribution is fitted. Each descriptor's raw values over a reference set of
molecules are binned with `numpy.histogram`, exactly as descriptastorus'
`data/d_descriptors/make_histdists.py` does, and a value is normalized by
looking it up in the cumulative bins, exactly as descriptastorus does.

## Table

`../data/normalized_descriptor_histograms.txt`. The first 201 histograms are
imported unchanged from descriptastorus' `descriptastorus/descriptors/hists.py`.
The other 17 (SPS, AvgIpc, Phi, BCUT2D_* and the newer counts) are binned from
descriptastorus' `data/chembl_100k.smi`, which is also in this repository as
`../data/chembl_100k.smi.gz` (both scripts read gzipped SMILES).

    # comment lines start with #
    histogram <name> <nbins>
    <left edge> <cumulative fraction>
    ... (nbins lines, edges ascending)

There are `min(1000, distinct values)` equal-width bins. The cumulative
fraction on each line is the share of values up to and including that bin.

To normalize `v`: take the cumulative fraction of the first bin whose edge is
`>= v`, or `1.0` when `v` is greater than every edge. In python this is
`bins[bisect.bisect(bins, (v,))][1]`. There is no interpolation and no
clipping.

## Commands

    # check the table against a descriptastorus hists.py, lookup for lookup
    python make_normalized_histograms.py check /path/to/descriptastorus/descriptastorus/descriptors/hists.py

    # RDKit descriptors that have no histogram yet
    python make_normalized_histograms.py missing

    # compute them (one d_<name>.gz per descriptor, the same format as
    # descriptastorus' data/d_descriptors) and bin them into the table
    python make_normalized_histograms.py compute \
        --smiles /path/to/descriptastorus/data/chembl_100k.smi \
        --out samples $(python make_normalized_histograms.py missing)
    python make_normalized_histograms.py histogram samples/d_*.gz

## Histograms for any `Properties` object

`make_property_distributions.py` builds histograms straight from an
`rdMolDescriptors.Properties` (or an `rdNormalizedDescriptors.NormalizedProperties`,
whose raw values are used). It computes every property over
`../data/chembl_100k.smi.gz` (or `--smiles`), bins each one exactly as above
and writes a table in the format above. Tables are named by
`GetPropertyNames()`: registry names (`exactmw`) for a plain `Properties`,
`_descList` names (`ExactMolWt`) for a `NormalizedProperties`. A
`NormalizedProperties` made with the same names and the table finds them.

```python
import sys; sys.path.append('External/NormalizedDescriptors/tools')
import make_property_distributions as mpd
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem import rdNormalizedDescriptors as rdnd

props = rdMolDescriptors.Properties(['exactmw', 'NumHBD', 'tpsa'])
hists = mpd.make_distributions(props)   # {name: [(edge, cdf), ...]}
mpd.write_hist_table(hists, 'my_hists.txt')

tables = rdnd.HistogramSet()
tables.LoadFromFile('my_hists.txt')
nprops = rdnd.NormalizedProperties(['exactmw', 'NumHBD', 'tpsa'], tables)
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

`--samples DIR` also writes the raw values as `d_<name>.gz`, `--limit N` uses
only the first N molecules, and `--nprocs` sets the number of worker
processes (forked, since `Properties` objects can't be pickled; without fork
the calculation runs in one process). Values that fail to compute (NaN) are
left out of the histograms.

## Rebuilding with the current RDKit

The imported histograms were computed with an older RDKit on a different
molecule set. To rebuild every histogram with the installed RDKit on
`chembl_100k.smi`:

    python make_normalized_histograms.py compute \
        --smiles /path/to/descriptastorus/data/chembl_100k.smi \
        --out samples $(python make_normalized_histograms.py names)
    python make_normalized_histograms.py histogram --replace samples/d_*.gz

`compute` uses `rdkit.Chem.Descriptors._descList`. Of the 218 names, only
`RDKit2D_calculated` (descriptastorus' marker column) is not in it, so that
one is kept as imported. AvgIpc is slow on large peptides, and computing it for
100k molecules takes on the order of 40 CPU-minutes.

Requires numpy; `compute` also needs the RDKit python wrappers.
