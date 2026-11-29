//
//  Copyright (C) 2004-2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
#include <RDBoost/python.h>
#define PY_ARRAY_UNIQUE_SYMBOL rdDistGeom_array_API
#include <RDBoost/import_array.h>
#include "numpy/arrayobject.h"
#include <DistGeom/BoundsMatrix.h>
#include <DistGeom/TriangleSmooth.h>
#include <GraphMol/ForceFieldHelpers/CrystalFF/TorsionPreferences.h>

#include <GraphMol/GraphMol.h>
#include <GraphMol/Conformer.h>
#include <RDBoost/Wrap.h>
#include <DistGeom/ChiralSet.h>
#include <RDGeneral/ControlCHandler.h>

#include <GraphMol/DistGeomHelpers/BoundsMatrixBuilderDetails.h>
#include <GraphMol/DistGeomHelpers/BoundsMatrixBuilder.h>
#include <GraphMol/DistGeomHelpers/Embedder.h>

namespace python = boost::python;

namespace {
struct PyEmbedParameters
    : public RDKit::DGeomHelpers::EmbedParameters,
      public python::wrapper<RDKit::DGeomHelpers::EmbedParameters> {
 public:
  PyEmbedParameters() : RDKit::DGeomHelpers::EmbedParameters() {}
  PyEmbedParameters(const RDKit::DGeomHelpers::EmbedParameters &other)
      : RDKit::DGeomHelpers::EmbedParameters(other) {}
  void setCoordMap(const python::dict &cmap) {
    // the EmbedParameters object doesn't own the memory for the coordMap, so we
    // have to take ownership here.
    d_coordMap.reset(new std::map<int, RDGeom::Point3D>());
    const auto items = cmap.items();
    for (unsigned int i = 0; i < python::len(items); ++i) {
      const auto item = items[i];
      (*d_coordMap)[python::extract<int>(item[0])] =
          python::extract<RDGeom::Point3D>(item[1]);
    }
    coordMap = d_coordMap.get();
  }
  python::tuple getFailureCounts() {
    python::list lst;
    for (auto failure : failures) {
      lst.append(failure);
    }
    return python::tuple(lst);
  }
  void setCPCI(const python::dict &CPCIdict) {
    // CPCI has the atom pair tuple as key and charge product as value
    CPCI = std::shared_ptr<
        std::map<std::pair<unsigned int, unsigned int>, double>>(
        new std::map<std::pair<unsigned int, unsigned int>, double>);

    python::list ks = CPCIdict.keys();
    unsigned int nKeys = python::len(ks);

    for (unsigned int i = 0; i < nKeys; ++i) {
      python::tuple id = python::extract<python::tuple>(ks[i]);
      unsigned int a = python::extract<unsigned int>(id[0]);
      unsigned int b = python::extract<unsigned int>(id[1]);
      (*CPCI)[std::make_pair(a, b)] = python::extract<double>(CPCIdict[id]);
    }
  }

  void setBoundsMatrix(const python::object &boundsMatArg) {
    PyObject *boundsMatObj = boundsMatArg.ptr();
    if (!PyArray_Check(boundsMatObj)) {
      throw_value_error("Argument isn't an array");
    }

    auto *boundsMat = reinterpret_cast<PyArrayObject *>(boundsMatObj);
    // get the dimensions of the array
    int nrows = PyArray_DIM(boundsMat, 0);
    int ncols = PyArray_DIM(boundsMat, 1);
    if (nrows != ncols) {
      throw_value_error("The array has to be square");
    }
    if (nrows <= 0) {
      throw_value_error("The array has to have a nonzero size");
    }
    if (PyArray_DESCR(boundsMat)->type_num != NPY_DOUBLE) {
      throw_value_error("Only double arrays are currently supported");
    }

    unsigned int dSize = nrows * nrows;
    auto *cData = new double[dSize];
    auto *inData = reinterpret_cast<double *>(PyArray_DATA(boundsMat));
    memcpy(static_cast<void *>(cData), static_cast<const void *>(inData),
           dSize * sizeof(double));
    DistGeom::BoundsMatrix::DATA_SPTR sdata(cData);
    this->boundsMat = boost::shared_ptr<const DistGeom::BoundsMatrix>(
        new DistGeom::BoundsMatrix(nrows, sdata));
  }
  void setAdditionalChiralSets(const python::list &chiralSets) {
    additionalChiralSets.clear();
    unsigned int n = python::len(chiralSets);
    for (unsigned int i = 0; i < n; ++i) {
      additionalChiralSets.push_back(std::make_shared<DistGeom::ChiralSet>(
          python::extract<DistGeom::ChiralSet>(chiralSets[i])));
    }
  }

 private:
  std::unique_ptr<std::map<int, RDGeom::Point3D>> d_coordMap;
};
}  // namespace

namespace RDKit {
int EmbedMolecule(ROMol &mol, unsigned int maxAttempts, int seed,
                  bool clearConfs, bool useRandomCoords, double boxSizeMult,
                  bool randNegEig, unsigned int numZeroFail,
                  python::dict &coordMap, double forceTol,
                  bool ignoreSmoothingFailures, bool enforceChirality,
                  bool useExpTorsionAnglePrefs, bool useBasicKnowledge,
                  bool printExpTorsionAngles, bool useSmallRingTorsions,
                  bool useMacrocycleTorsions, unsigned int ETversion,
                  bool useMacrocycle14config) {
  std::map<int, RDGeom::Point3D> pMap;
  python::list ks = coordMap.keys();
  unsigned int nKeys = python::len(ks);
  for (unsigned int i = 0; i < nKeys; ++i) {
    unsigned int id = python::extract<unsigned int>(ks[i]);
    pMap[id] = python::extract<RDGeom::Point3D>(coordMap[id]);
  }
  std::map<int, RDGeom::Point3D> *pMapPtr = nullptr;
  if (nKeys) {
    pMapPtr = &pMap;
  }

  DGeomHelpers::EmbedParameters params{
      .maxIterations = maxAttempts,
      .randomSeed = seed,
      .clearConfs = clearConfs,
      .useRandomCoords = useRandomCoords,
      .boxSizeMult = boxSizeMult,
      .randNegEig = randNegEig,
      .numZeroFail = numZeroFail,
      .coordMap = pMapPtr,
      .optimizerForceTol = forceTol,
      .ignoreSmoothingFailures = ignoreSmoothingFailures,
      .enforceChirality = enforceChirality,
      .useExpTorsionAnglePrefs = useExpTorsionAnglePrefs,
      .useBasicKnowledge = useBasicKnowledge,
      .verbose = printExpTorsionAngles,
      .ETversion = ETversion,
      .useSmallRingTorsions = useSmallRingTorsions,
      .useMacrocycleTorsions = useMacrocycleTorsions,
      .useMacrocycle14config = useMacrocycle14config};

  int res;
  // keeps the interrupted flag set until it's checked below
  ControlCHandler hdlr;
  {
    NOGIL gil;
    res = DGeomHelpers::EmbedMolecule(mol, params);
  }
  if (ControlCHandler::getGotSignal()) {
    PyErr_SetString(PyExc_KeyboardInterrupt, "Embedding cancelled");
    boost::python::throw_error_already_set();
  }
  return res;
}

int EmbedMolecule2(ROMol &mol, DGeomHelpers::EmbedParameters &params) {
  int res;
  // keeps the interrupted flag set until it's checked below
  ControlCHandler hdlr;
  {
    NOGIL gil;
    res = DGeomHelpers::EmbedMolecule(mol, params);
  }
  if (ControlCHandler::getGotSignal()) {
    PyErr_SetString(PyExc_KeyboardInterrupt, "Embedding cancelled");
    boost::python::throw_error_already_set();
  }
  return res;
}

INT_VECT EmbedMultipleConfs(
    ROMol &mol, unsigned int numConfs, unsigned int maxAttempts, int seed,
    bool clearConfs, bool useRandomCoords, double boxSizeMult, bool randNegEig,
    unsigned int numZeroFail, double pruneRmsThresh, python::dict &coordMap,
    double forceTol, bool ignoreSmoothingFailures, bool enforceChirality,
    int numThreads, bool useExpTorsionAnglePrefs, bool useBasicKnowledge,
    bool printExpTorsionAngles, bool useSmallRingTorsions,
    bool useMacrocycleTorsions, unsigned int ETversion,
    bool useMacrocycle14config) {
  std::map<int, RDGeom::Point3D> pMap;
  python::list ks = coordMap.keys();
  unsigned int nKeys = python::len(ks);
  for (unsigned int i = 0; i < nKeys; ++i) {
    unsigned int id = python::extract<unsigned int>(ks[i]);
    pMap[id] = python::extract<RDGeom::Point3D>(coordMap[id]);
  }
  std::map<int, RDGeom::Point3D> *pMapPtr = nullptr;
  if (nKeys) {
    pMapPtr = &pMap;
  }
  bool onlyHeavyAtomsForRMS = false;
  DGeomHelpers::EmbedParameters params{
      .maxIterations = maxAttempts,
      .numThreads = numThreads,
      .randomSeed = seed,
      .clearConfs = clearConfs,
      .useRandomCoords = useRandomCoords,
      .boxSizeMult = boxSizeMult,
      .randNegEig = randNegEig,
      .numZeroFail = numZeroFail,
      .coordMap = pMapPtr,
      .optimizerForceTol = forceTol,
      .ignoreSmoothingFailures = ignoreSmoothingFailures,
      .enforceChirality = enforceChirality,
      .useExpTorsionAnglePrefs = useExpTorsionAnglePrefs,
      .useBasicKnowledge = useBasicKnowledge,
      .verbose = printExpTorsionAngles,
      .pruneRmsThresh = pruneRmsThresh,
      .onlyHeavyAtomsForRMS = onlyHeavyAtomsForRMS,
      .ETversion = ETversion,
      .useSmallRingTorsions = useSmallRingTorsions,
      .useMacrocycleTorsions = useMacrocycleTorsions,
      .useMacrocycle14config = useMacrocycle14config};

  INT_VECT res;
  // keeps the interrupted flag set until it's checked below
  ControlCHandler hdlr;
  {
    NOGIL gil;
    DGeomHelpers::EmbedMultipleConfs(mol, res, numConfs, params);
  }

  if (ControlCHandler::getGotSignal()) {
    PyErr_SetString(PyExc_KeyboardInterrupt, "Embedding cancelled");
    boost::python::throw_error_already_set();
  }

  return res;
}

INT_VECT EmbedMultipleConfs2(ROMol &mol, unsigned int numConfs,
                             DGeomHelpers::EmbedParameters &params) {
  INT_VECT res;
  // keeps the interrupted flag set until it's checked below
  ControlCHandler hdlr;
  {
    NOGIL gil;
    DGeomHelpers::EmbedMultipleConfs(mol, res, numConfs, params);
  }
  if (ControlCHandler::getGotSignal()) {
    PyErr_SetString(PyExc_KeyboardInterrupt, "Embedding cancelled");
    boost::python::throw_error_already_set();
  }
  return res;
}

PyObject *getMolBoundsMatrix2(ROMol &mol,
                              const DGeomHelpers::EmbedParameters &params,
                              bool doTriangleSmoothing = true,
                              bool scaleVDW = false, bool set15bounds = true,
                              bool set14bounds = true,
                              bool set13bounds = true) {
  unsigned int nats = mol.getNumAtoms();
  npy_intp dims[2];
  dims[0] = nats;
  dims[1] = nats;

  DistGeom::BoundsMatPtr mat(new DistGeom::BoundsMatrix(nats));
  DGeomHelpers::initBoundsMat(mat);
  DGeomHelpers::setTopolBounds(mol, mat, params, scaleVDW, set15bounds,
                               set14bounds, set13bounds);
  if (doTriangleSmoothing) {
    DistGeom::triangleSmoothBounds(mat);
  }
  auto *res = (PyArrayObject *)PyArray_SimpleNew(2, dims, NPY_DOUBLE);
  memcpy(static_cast<void *>(PyArray_DATA(res)),
         static_cast<void *>(mat->getData()), nats * nats * sizeof(double));

  return PyArray_Return(res);
}

PyObject *getMolBoundsMatrix(ROMol &mol, bool set15bounds = true,
                             bool scaleVDW = false,
                             bool doTriangleSmoothing = true,
                             bool useMacrocycle14config = false,
                             bool forceTransAmides = true,
                             bool set14bounds = true, bool set13bounds = true) {
  DGeomHelpers::EmbedParameters params{
      .useMacrocycle14config = useMacrocycle14config,
      .forceTransAmides = forceTransAmides};
  return getMolBoundsMatrix2(mol, params, doTriangleSmoothing, scaleVDW,
                             set15bounds, set14bounds, set13bounds);
}

PyEmbedParameters *getETKDG() {  // ET version 1
  return new PyEmbedParameters(DGeomHelpers::ETKDG);
}
PyEmbedParameters *getETKDGv2() {  // ET version 2
  return new PyEmbedParameters(DGeomHelpers::ETKDGv2);
}
PyEmbedParameters *
getETKDGv3() {  //! Parameters corresponding improved ETKDG by Wang, Witek,
                //! Landrum and Riniker (10.1021/acs.jcim.0c00025) - the
                //! macrocycle part
  return new PyEmbedParameters(DGeomHelpers::ETKDGv3);
}
PyEmbedParameters *
getsrETKDGv3() {  //! Parameters corresponding improved ETKDG by Wang, Witek,
                  //! Landrum and Riniker (10.1021/acs.jcim.0c00025) - the
                  //! macrocycle part
  return new PyEmbedParameters(DGeomHelpers::srETKDGv3);
}
PyEmbedParameters *getKDG() { return new PyEmbedParameters(DGeomHelpers::KDG); }
PyEmbedParameters *getETDG() {
  return new PyEmbedParameters(DGeomHelpers::ETDG);
}
PyEmbedParameters *getETDGv2() {
  return new PyEmbedParameters(DGeomHelpers::ETDGv2);
}
PyEmbedParameters *getDG() { return new PyEmbedParameters(DGeomHelpers::DG); }
PyEmbedParameters *getETKDGv4() {
  return new PyEmbedParameters(DGeomHelpers::ETKDGv4);
}

python::tuple getExpTorsHelper(const RDKit::ROMol &mol,
                               const bool useExpTorsions,
                               const bool useSmallRingTorsions,
                               const bool useMacrocycleTorsions,
                               const bool useBasicKnowledge,
                               const unsigned int version, const bool verbose) {
  switch (version) {
    case 1:
      [[fallthrough]];
    case 2: {
      ForceFields::CrystalFF::CrystalFFDetails details;
      std::vector<std::tuple<unsigned int, std::vector<unsigned int>,
                             ForceFields::CrystalFF::TorsionAnglePtrVariant>>
          torsionBonds;
      ForceFields::CrystalFF::getExperimentalTorsions(
          mol, details, torsionBonds, useExpTorsions, useSmallRingTorsions,
          useMacrocycleTorsions, useBasicKnowledge, version, verbose);
      python::list result;
      for (const auto &pr : torsionBonds) {
        const auto *angle =
            std::get<const ForceFields::CrystalFF::ExpTorsionAngle *>(
                std::get<2>(pr));
        python::dict d;
        d["bondIndex"] = std::get<0>(pr);
        d["torsionIndex"] = angle->torsionIdx;
        d["smarts"] = angle->smarts;
        d["V"] = angle->V;
        d["signs"] = angle->signs;
        d["atomIndices"] = std::get<1>(pr);
        result.append(d);
      }
      return python::tuple(result);
    }
    case 4: {
      ForceFields::CrystalFF::CrystalFFDetails details;
      std::vector<std::tuple<unsigned int, std::vector<unsigned int>,
                             ForceFields::CrystalFF::TorsionAnglePtrVariant>>
          torsionBonds;
      ForceFields::CrystalFF::getExperimentalTorsions(
          mol, details, torsionBonds, useExpTorsions, useSmallRingTorsions,
          useMacrocycleTorsions, useBasicKnowledge, version, verbose);
      python::list result;
      for (const auto &pr : torsionBonds) {
        const auto *angle =
            std::get<const ForceFields::CrystalFF::GaussianExpTorsionAngle *>(
                std::get<2>(pr));
        python::dict d;
        d["bondIndex"] = std::get<0>(pr);
        d["torsionIndex"] = angle->torsionIdx;
        d["smarts"] = angle->smarts;
        d["positions"] = angle->positions;
        d["widths"] = angle->widths;
        d["heights"] = angle->heights;
        d["atomIndices"] = std::get<1>(pr);
        result.append(d);
      }
      return python::tuple(result);
    }
    default:
      throw std::invalid_argument("ETversion can only be 1, 2 or 4.");
  }
}

python::tuple getExpTorsHelperWithParams(
    const RDKit::ROMol &mol, const DGeomHelpers::EmbedParameters &ps) {
  return getExpTorsHelper(mol, ps.useExpTorsionAnglePrefs,
                          ps.useSmallRingTorsions, ps.useMacrocycleTorsions,
                          ps.useBasicKnowledge, ps.ETversion, ps.verbose);
}

python::str embedParametersToJSONHelper(
    const DGeomHelpers::EmbedParameters &ps) {
  return python::str(embedParametersToJSON(ps));
}
}  // namespace RDKit

BOOST_PYTHON_MODULE(rdDistGeom) {
  python::scope().attr("__doc__") =
      "Module containing functions to compute atomic coordinates in 3D using "
      "distance geometry";

  rdkit_import_array();

  // RegisterListConverter<RDKit::Atom*>();

  python::def(
      "GetExperimentalTorsions", RDKit::getExpTorsHelper,
      (python::arg("mol"), python::arg("useExpTorsionAnglePrefs") = true,
       python::arg("useSmallRingTorsions") = false,
       python::arg("useMacrocycleTorsions") = true,
       python::arg("useBasicKnowledge") = true, python::arg("ETversion") = 2,
       python::arg("printExpTorsionAngles") = false),
      "returns information about the bonds corresponding to experimental torsions");
  python::def(
      "GetExperimentalTorsions", RDKit::getExpTorsHelperWithParams,
      (python::arg("mol"), python::arg("embedParams")),
      "returns information about the bonds corresponding to experimental torsions");

  std::string docString =
      "Use distance geometry to obtain initial \n\
 coordinates for a molecule\n\n\
 \n\
 ARGUMENTS:\n\n\
    - mol : the molecule of interest\n\
    - maxAttempts : maximum number of embedding attempts to use for a single conformation \n\
    - randomSeed : provide a seed for the random number generator \n\
                   so that the same coordinates can be obtained \n\
                   for a molecule on multiple runs. If -1, the \n\
                   RNG will not be seeded. \n\
    - clearConfs : clear all existing conformations on the molecule\n\
    - useRandomCoords : Start the embedding from random coordinates instead of\n\
                        using eigenvalues of the distance matrix.\n\
    - boxSizeMult :  Determines the size of the box that is used for\n\
                     random coordinates. If this is a positive number, the \n\
                     side length will equal the largest element of the distance\n\
                     matrix times boxSizeMult. If this is a negative number,\n\
                     the side length will equal -boxSizeMult (i.e. independent\n\
                     of the elements of the distance matrix).\n\
    - randNegEig : If the embedding yields a negative eigenvalue, \n\
                   pick coordinates that correspond \n\
                   to this component at random \n\
    - numZeroFail : fail embedding if we have at least this many zero eigenvalues \n\
    - coordMap : a dictionary mapping atom IDs->coordinates. Use this to \n\
                 require some atoms to have fixed coordinates in the resulting \n\
                 conformation.\n\
    - forceTol : tolerance to be used during the force-field minimization with \n\
                 the distance geometry force field.\n\
    - ignoreSmoothingFailures : try to embed the molecule even if triangle smoothing\n\
                 of the bounds matrix fails.\n\
    - enforceChirality : enforce the correct chirality if chiral centers are present.\n\
    - useExpTorsionAnglePrefs : impose experimental torsion angle preferences\n\
    - useBasicKnowledge : impose basic knowledge such as flat rings\n\
    - printExpTorsionAngles : print the output from the experimental torsion angles\n\
    - useMacrocycleTorsions : use additional torsion profiles for macrocycles\n\
    - ETversion : version of the standard torsion definitions to use. NOTE for both\n\
                  ETKDGv2 and ETKDGv3 this should be 2 since ETKDGv3 uses the ETKDGv2\n\
                  definitions for standard torsions\n\
    - useMacrocycle14config : This forces amides and esters to be trans in macrocycles.\n\
                              This does not affect chain amides / esters!\n\
\n\
 RETURNS:\n\n\
    ID of the new conformation added to the molecule or -1 if the embedding fails.\n\
\n";
  python::def(
      "EmbedMolecule", RDKit::EmbedMolecule,
      (python::arg("mol"), python::arg("maxAttempts") = 0,
       python::arg("randomSeed") = -1, python::arg("clearConfs") = true,
       python::arg("useRandomCoords") = false, python::arg("boxSizeMult") = 2.0,
       python::arg("randNegEig") = true, python::arg("numZeroFail") = 1,
       python::arg("coordMap") = python::dict(), python::arg("forceTol") = 1e-3,
       python::arg("ignoreSmoothingFailures") = false,
       python::arg("enforceChirality") = true,
       python::arg("useExpTorsionAnglePrefs") = true,
       python::arg("useBasicKnowledge") = true,
       python::arg("printExpTorsionAngles") = false,
       python::arg("useSmallRingTorsions") = false,
       python::arg("useMacrocycleTorsions") = true,
       python::arg("ETversion") = 2,
       python::arg("useMacrocycle14config") = true),
      docString.c_str());

  docString =
      "Use distance geometry to obtain multiple sets of \n\
 coordinates for a molecule\n\
 \n\
 ARGUMENTS:\n\n\
  - mol : the molecule of interest\n\
  - numConfs : the number of conformers to generate \n\
  - maxAttempts : maximum number of embedding attempts to use for a single conformation \n\
  - randomSeed : provide a seed for the random number generator \n\
                 so that the same coordinates can be obtained \n\
                 for a molecule on multiple runs. If -1, the \n\
                 RNG will not be seeded. \n\
  - clearConfs : clear all existing conformations on the molecule\n\
  - useRandomCoords : Start the embedding from random coordinates instead of\n\
                      using eigenvalues of the distance matrix.\n\
  - boxSizeMult    Determines the size of the box that is used for\n\
                   random coordinates. If this is a positive number, the \n\
                   side length will equal the largest element of the distance\n\
                   matrix times boxSizeMult. If this is a negative number,\n\
                   the side length will equal -boxSizeMult (i.e. independent\n\
                   of the elements of the distance matrix).\n\
  - randNegEig : If the embedding yields a negative eigenvalue, \n\
                 pick coordinates that correspond \n\
                 to this component at random \n\
  - numZeroFail : fail embedding if we have at least this many zero eigenvalues \n\
  - pruneRmsThresh : Retain only the conformations out of 'numConfs' \n\
                    after embedding that are at least \n\
                    this far apart from each other. \n\
                    RMSD is computed on the heavy atoms. \n\
                    Pruning is greedy; i.e. the first embedded conformation\n\
                    is retained and from then on only those that are at\n\
                    least pruneRmsThresh away from all retained conformations\n\
                    are kept. The pruning is done after embedding and \n\
                    bounds violation minimization. No pruning by default.\n\
  - coordMap : a dictionary mapping atom IDs->coordinates. Use this to \n\
               require some atoms to have fixed coordinates in the resulting \n\
               conformation.\n\
  - forceTol : tolerance to be used during the force-field minimization with \n\
               the distance geometry force field.\n\
  - ignoreSmoothingFailures : try to embed the molecule even if triangle smoothing\n\
               of the bounds matrix fails.\n\
  - enforceChirality : enforce the correct chirality if chiral centers are present.\n\
  - numThreads : number of threads to use while embedding. This only has an effect if the RDKit\n\
               was built with multi-thread support.\n\
              If set to zero, the max supported by the system will be used.\n\
  - useExpTorsionAnglePrefs : impose experimental torsion angle preferences\n\
  - useBasicKnowledge : impose basic knowledge such as flat rings\n\
  - printExpTorsionAngles : print the output from the experimental torsion angles\n\
 RETURNS:\n\n\
    Iterator which yields new conformation IDs \n\
\n";
  python::def(
      "EmbedMultipleConfs", RDKit::EmbedMultipleConfs,
      (python::arg("mol"), python::arg("numConfs") = 10,
       python::arg("maxAttempts") = 0, python::arg("randomSeed") = -1,
       python::arg("clearConfs") = true, python::arg("useRandomCoords") = false,
       python::arg("boxSizeMult") = 2.0, python::arg("randNegEig") = true,
       python::arg("numZeroFail") = 1, python::arg("pruneRmsThresh") = -1.0,
       python::arg("coordMap") = python::dict(), python::arg("forceTol") = 1e-3,
       python::arg("ignoreSmoothingFailures") = false,
       python::arg("enforceChirality") = true, python::arg("numThreads") = 1,
       python::arg("useExpTorsionAnglePrefs") = true,
       python::arg("useBasicKnowledge") = true,
       python::arg("printExpTorsionAngles") = false,
       python::arg("useSmallRingTorsions") = false,
       python::arg("useMacrocycleTorsions") = true,
       python::arg("ETversion") = 2,
       python::arg("useMacrocycle14config") = true),
      docString.c_str());

  python::enum_<RDKit::DGeomHelpers::InitialEmbeddingMode>(
      "InitialEmbeddingMode")
      .value("DG_EMBEDDING",
             RDKit::DGeomHelpers::InitialEmbeddingMode::DG_EMBEDDING)
      .value("INTERNAL_COORDINATE_EMBEDDING",
             RDKit::DGeomHelpers::InitialEmbeddingMode::
                 INTERNAL_COORDINATE_EMBEDDING)
      .value("RANDOM_COORDINATE_EMBEDDING",
             RDKit::DGeomHelpers::InitialEmbeddingMode::
                 RANDOM_COORDINATE_EMBEDDING)
      .export_values();

  python::enum_<RDKit::DGeomHelpers::EmbedFailureCauses>("EmbedFailureCauses")
      .value("INITIAL_COORDS",
             RDKit::DGeomHelpers::EmbedFailureCauses::INITIAL_COORDS)
      .value("FIRST_MINIMIZATION",
             RDKit::DGeomHelpers::EmbedFailureCauses::FIRST_MINIMIZATION)
      .value("CHECK_TETRAHEDRAL_CENTERS",
             RDKit::DGeomHelpers::EmbedFailureCauses::CHECK_TETRAHEDRAL_CENTERS)
      .value("CHECK_CHIRAL_CENTERS",
             RDKit::DGeomHelpers::EmbedFailureCauses::CHECK_CHIRAL_CENTERS)
      .value("MINIMIZE_FOURTH_DIMENSION",
             RDKit::DGeomHelpers::EmbedFailureCauses::MINIMIZE_FOURTH_DIMENSION)
      .value("ETK_MINIMIZATION",
             RDKit::DGeomHelpers::EmbedFailureCauses::ETK_MINIMIZATION)
      .value("FINAL_CHIRAL_BOUNDS",
             RDKit::DGeomHelpers::EmbedFailureCauses::FINAL_CHIRAL_BOUNDS)
      .value("FINAL_CENTER_IN_VOLUME",
             RDKit::DGeomHelpers::EmbedFailureCauses::FINAL_CENTER_IN_VOLUME)
      .value("LINEAR_DOUBLE_BOND",
             RDKit::DGeomHelpers::EmbedFailureCauses::LINEAR_DOUBLE_BOND)
      .value("BAD_DOUBLE_BOND_STEREO",
             RDKit::DGeomHelpers::EmbedFailureCauses::BAD_DOUBLE_BOND_STEREO)
      .value("CHECK_CHIRAL_CENTERS2",
             RDKit::DGeomHelpers::EmbedFailureCauses::CHECK_CHIRAL_CENTERS2)
      .value("EXCEEDED_TIMEOUT",
             RDKit::DGeomHelpers::EmbedFailureCauses::EXCEEDED_TIMEOUT)
      .value("MINIMIZATION",
             RDKit::DGeomHelpers::EmbedFailureCauses::MINIMIZATION)
      .value("KTERM_VIOLATION",
             RDKit::DGeomHelpers::EmbedFailureCauses::KTERM_VIOLATION)
      .value("CLASH", RDKit::DGeomHelpers::EmbedFailureCauses::CLASH)
      .export_values();

  python::def(
      "OrderedEmbedFailureCauses",
      +[](const bool legacyImplementation = true) {
        using E = RDKit::DGeomHelpers::EmbedFailureCauses;
        using Ret_T = std::vector<std::pair<E, std::size_t>>;
        python::list result;
        Ret_T causes = legacyImplementation
                           ? Ret_T{{E::INITIAL_COORDS, 0},
                                   {E::FIRST_MINIMIZATION, 1},
                                   {E::CHECK_TETRAHEDRAL_CENTERS, 2},
                                   {E::CHECK_CHIRAL_CENTERS, 3},
                                   {E::MINIMIZE_FOURTH_DIMENSION, 4},
                                   {E::ETK_MINIMIZATION, 5},
                                   {E::LINEAR_DOUBLE_BOND, 8},
                                   {E::CHECK_CHIRAL_CENTERS2, 10},
                                   {E::FINAL_CHIRAL_BOUNDS, 6},
                                   {E::FINAL_CENTER_IN_VOLUME, 7},
                                   {E::BAD_DOUBLE_BOND_STEREO, 9},
                                   {E::EXCEEDED_TIMEOUT, 11}}
                           : Ret_T{{E::INITIAL_COORDS, 0},
                                   {E::MINIMIZATION, 12},
                                   {E::KTERM_VIOLATION, 13},
                                   {E::CHECK_TETRAHEDRAL_CENTERS, 2},
                                   {E::CHECK_CHIRAL_CENTERS, 3},
                                   {E::FINAL_CHIRAL_BOUNDS, 6},
                                   {E::FINAL_CENTER_IN_VOLUME, 7},
                                   {E::BAD_DOUBLE_BOND_STEREO, 9},
                                   {E::CLASH, 14},
                                   {E::LINEAR_DOUBLE_BOND, 9},
                                   {E::EXCEEDED_TIMEOUT, 11}};
        for (const auto &c : causes) {
          result.append(python::make_tuple(c.first, c.second));
        }
        return result;
      },
      python::arg("legacyImplementation") = true);

  python::enum_<RDKit::DGeomHelpers::EmbedFF>("EmbedFF")
      .value("UFF", RDKit::DGeomHelpers::EmbedFF::UFF)
      .value("MMFF", RDKit::DGeomHelpers::EmbedFF::MMFF)
      .export_values();

  python::class_<DistGeom::ChiralSet>(
      "ChiralSet",
      R"DOC(Captures a set of atoms defining a chiral volume in a molecule. 
  The chiral volume is calculated using points 1-4. 
  Point 0 is considered to be the centroid; if the chiral set does not have a centroid, set it to the same value as d_idx4.)DOC",
      python::init<int, int, int, int, int, double, double>())
      .def_readwrite("idx0", &DistGeom::ChiralSet::d_idx0)
      .def_readwrite("idx1", &DistGeom::ChiralSet::d_idx1)
      .def_readwrite("idx2", &DistGeom::ChiralSet::d_idx2)
      .def_readwrite("idx3", &DistGeom::ChiralSet::d_idx3)
      .def_readwrite("idx4", &DistGeom::ChiralSet::d_idx4)
      .def_readwrite("volumeLowerBound",
                     &DistGeom::ChiralSet::d_volumeLowerBound)
      .def_readwrite("volumeUpperBound",
                     &DistGeom::ChiralSet::d_volumeUpperBound)
      .def_readwrite("structureFlags", &DistGeom::ChiralSet::d_structureFlags);

  python::class_<PyEmbedParameters, boost::noncopyable>(
      "EmbedParameters", "Parameters controlling embedding")
      .def_readwrite("maxIterations", &PyEmbedParameters::maxIterations,
                     "maximum number of embedding attempts to use for a "
                     "single conformation")
      .def_readwrite(
          "numThreads", &PyEmbedParameters::numThreads,
          "number of threads to use when embedding multiple conformations")
      .def_readwrite("timeout", &RDKit::DGeomHelpers::EmbedParameters::timeout,
                     "maximum time in seconds to generate a conformer for a "
                     "single molecule fragment. If set to 0, no timeout is set")
      .def_readwrite("randomSeed", &PyEmbedParameters::randomSeed,
                     "seed for the random number generator")
      .def_readwrite("clearConfs", &PyEmbedParameters::clearConfs,
                     "clear all existing conformations on the molecule")
      .def_readwrite("useRandomCoords", &PyEmbedParameters::useRandomCoords,
                     "start the embedding from random coordinates instead of "
                     "using eigenvalues of the distance matrix")
      .def_readwrite(
          "boxSizeMult", &PyEmbedParameters::boxSizeMult,
          "determines the size of the box used for random coordinates")
      .def_readwrite("randNegEig", &PyEmbedParameters::randNegEig,
                     "if the embedding yields a negative eigenvalue, pick "
                     "coordinates that correspond to this component at random")
      .def_readwrite(
          "numZeroFail", &PyEmbedParameters::numZeroFail,
          "fail embedding if we have at least this many zero eigenvalues")
      .def_readwrite("optimizerForceTol", &PyEmbedParameters::optimizerForceTol,
                     "the tolerance to be used during the distance-geometry "
                     "force field minimization")
      .def_readwrite("basinThresh", &PyEmbedParameters::basinThresh,
                     "set the basin threshold for the DGeom force field.")
      .def_readwrite("ignoreSmoothingFailures",
                     &PyEmbedParameters::ignoreSmoothingFailures,
                     "try and embed the molecule if if triangle smoothing of "
                     "the bounds matrix fails")
      .def_readwrite("enforceChirality", &PyEmbedParameters::enforceChirality,
                     "enforce correct chirilaty if chiral centers are present")
      .def_readwrite("useExpTorsionAnglePrefs",
                     &PyEmbedParameters::useExpTorsionAnglePrefs,
                     "impose experimental torsion angle preferences")
      .def_readwrite("useBasicKnowledge", &PyEmbedParameters::useBasicKnowledge,
                     "impose basic-knowledge constraints such as flat rings")
      .def_readwrite("ETversion", &PyEmbedParameters::ETversion,
                     "version of the experimental torsion-angle preferences")
      .def_readwrite("verbose", &PyEmbedParameters::verbose,
                     "be verbose about configuration")
      .def_readwrite("pruneRmsThresh", &PyEmbedParameters::pruneRmsThresh,
                     "used to filter multiple conformations: keep only "
                     "conformations that are at least this far apart from each "
                     "other")
      .def_readwrite("onlyHeavyAtomsForRMS",
                     &PyEmbedParameters::onlyHeavyAtomsForRMS,
                     "Only consider heavy atoms when doing RMS filtering")
      .def_readwrite(
          "embedFragmentsSeparately",
          &PyEmbedParameters::embedFragmentsSeparately,
          "split the molecule into fragments and embed them separately")
      .def_readwrite("useSmallRingTorsions",
                     &PyEmbedParameters::useSmallRingTorsions,
                     "impose small ring torsion angle preferences")
      .def_readwrite("useMacrocycleTorsions",
                     &PyEmbedParameters::useMacrocycleTorsions,
                     "impose macrocycle torsion angle preferences")
      .def_readwrite(
          "useMacrocycle14config", &PyEmbedParameters::useMacrocycle14config,
          "This forces amides and esters to be trans in macrocycles. This does not affect chain amides / esters!")
      .def_readwrite("useLegacyImplementation",
                     &PyEmbedParameters::useLegacyImplementation,
                     "Whether to use the combined minimization approach")
      .def_readwrite(
          "boundsMatForceScaling", &PyEmbedParameters::boundsMatForceScaling,
          "scale the weights of the atom pair distance restraints relative to "
          "the other types of restraints")
      .def_readwrite(
          "useSymmetryForPruning", &PyEmbedParameters::useSymmetryForPruning,
          "use molecule symmetry when doing the RMSD pruning. Note that this "
          "option automatically also sets onlyHeavyAtomsForRMS to true.")
      .def("SetBoundsMat", &PyEmbedParameters::setBoundsMatrix,
           python::args("self", "boundsMatArg"),
           "set the distance-bounds matrix to be used (no triangle smoothing "
           "will be done on this) from a Numpy array")
      .def("SetCPCI", &PyEmbedParameters::setCPCI,
           python::args("self", "CPCIdict"),
           "set the customised pairwise Columb-like interaction to atom pairs."
           "used during structural minimisation stage")
      .def_readwrite("forceTransAmides", &PyEmbedParameters::forceTransAmides,
                     "This forces chain amides and esters to be trans. "
                     "This does not affect amides / esters in macrocycles!")
      .def_readwrite(
          "trackFailures", &PyEmbedParameters::trackFailures,
          "keep track of which checks during the embedding process fail")
      .def("GetFailureCounts", &PyEmbedParameters::getFailureCounts,
           python::args("self"), "returns the counts of each failure type")
      .def_readwrite(
          "enableSequentialRandomSeeds",
          &PyEmbedParameters::enableSequentialRandomSeeds,
          "handle random number seeds so that conformer generation can be restarted")
      .def_readwrite(
          "symmetrizeConjugatedTerminalGroupsForPruning",
          &PyEmbedParameters::symmetrizeConjugatedTerminalGroupsForPruning,
          "symmetrize terminal conjugated groups for RMSD pruning")
      .def_readwrite(
          "initialEmbeddingMode", &PyEmbedParameters::initialEmbeddingMode,
          "Mode for initial embedding: DG_EMBEDDING, INTERNAL_CORRDINATE_EMBEDDING, RANDOM_COORDINATE_EMBEDDING")
      .def_readwrite("onlyInitialEmbedding",
                     &PyEmbedParameters::onlyInitialEmbedding,
                     "Only generates the initial 3D embedding")
      .def("SetCoordMap", &PyEmbedParameters::setCoordMap, python::args("self"),
           "sets the coordmap to be used")
      .add_property(
          "optimizeConfWithId",
          +[](const PyEmbedParameters &s) -> python::object {
            return s.optimizeConfWithId ? python::object(*s.optimizeConfWithId)
                                        : python::object();
          },
          +[](PyEmbedParameters &s, python::object v) {
            s.optimizeConfWithId =
                v.is_none() ? std::nullopt
                            : std::optional(python::extract<unsigned int>(v)());
          },
          "If provided, the Conformer with this ID in the molecule (if present) is optimized with the ETKDG force field in place.")
      .def_readwrite("embedForceField", &PyEmbedParameters::embedForceField,
                     "Force Field to use for ideal 1-2 and 1-3 distances.")
      .def("SetAdditionalChiralSets",
           &PyEmbedParameters::setAdditionalChiralSets, python::args("self"),
           "sets the additional chiral sets to be used")
      .def("__setattr__", &safeSetattr);

  docString =
      "Use distance geometry to obtain multiple sets of \n\
 coordinates for a molecule\n\
 Be aware that this function can alter the EmbedParameters object, caution \n\
 is advised when reusing EmbedParameters objects for different embedding runs.\n\
 \n\
 ARGUMENTS:\n\n\
  - mol : the molecule of interest\n\
  - numConfs : the number of conformers to generate \n\
  - params : an EmbedParameters object \n\
 RETURNS:\n\n\
    Iterator which yields new conformation IDs \n\
\n";
  python::def(
      "EmbedMultipleConfs", RDKit::EmbedMultipleConfs2,
      (python::arg("mol"), python::arg("numConfs"), python::arg("params")),
      docString.c_str());

  docString =
      "Use distance geometry to obtain intial \n\
 coordinates for a molecule\n\n\
 Be aware that this function can alter the EmbedParameters object, caution \n\
 is advised when reusing EmbedParameters objects for different embedding runs.\n\
 \n\
 ARGUMENTS:\n\n\
    - mol : the molecule of interest\n\
    - params : an EmbedParameters object \n\
\n\
 RETURNS:\n\n\
    ID of the new conformation added to the molecule or -1 if the embedding fails. \n\
\n";
  python::def("EmbedMolecule", RDKit::EmbedMolecule2,
              (python::arg("mol"), python::arg("params")), docString.c_str());
  python::def(
      "ETKDG", RDKit::getETKDG,
      "Returns an EmbedParameters object for the ETKDG method - version 1.",
      python::return_value_policy<python::manage_new_object>());
  python::def(
      "ETKDGv2", RDKit::getETKDGv2,
      "Returns an EmbedParameters object for the ETKDG method - version 2.",
      python::return_value_policy<python::manage_new_object>());
  python::def("srETKDGv3", RDKit::getsrETKDGv3,
              "Returns an EmbedParameters object for the ETKDG method - "
              "version 3 (small rings).",
              python::return_value_policy<python::manage_new_object>());
  python::def("ETKDGv3", RDKit::getETKDGv3,
              "Returns an EmbedParameters object for the ETKDG method - "
              "version 3 (macrocycles).",
              python::return_value_policy<python::manage_new_object>());
  python::def("ETDG", RDKit::getETDG,
              "Returns an EmbedParameters object for the ETDG method.",
              python::return_value_policy<python::manage_new_object>());
  python::def(
      "ETDGv2", RDKit::getETDGv2,
      "Returns an EmbedParameters object for the ETDG method - version 2.",
      python::return_value_policy<python::manage_new_object>());
  python::def("KDG", RDKit::getKDG,
              "Returns an EmbedParameters object for the KDG method.",
              python::return_value_policy<python::manage_new_object>());
  python::def("DG", RDKit::getDG,
              "Returns an EmbedParameters object for plain distance geometry.",
              python::return_value_policy<python::manage_new_object>());

  python::def("ETKDGv4", RDKit::getETKDGv4,
              "Returns an EmbedParameters object for the ETKDG method - "
              "version 4.",
              python::return_value_policy<python::manage_new_object>());
  docString =
      "Returns the distance bounds matrix for a molecule\n\
 \n\
 ARGUMENTS:\n\n\
    - mol : the molecule of interest\n\
    - set15bounds : set bounds for 1-5 atom distances based on \n\
                    topology (otherwise stop at 1-4s)\n\
    - scaleVDW : ignored \n\
    - doTriangleSmoothing : run triangle smoothing on the bounds \n\
                 matrix before returning it \n\
    - useMacrocycle14config : use 1-4 distance bound heuristics for macrocycles\n\
    - forceTransAmides : constrain amide bonds to be trans\n\
    - set14bounds : set bounds for 1-4 atom distances based on \n\
                    topology\n\
    - set13bounds : set bounds for 1-3 atom distances based on \n\
                    topology\n\
 RETURNS:\n\n\
    the bounds matrix as a Numeric array with lower bounds in \n\
    the lower triangle and upper bounds in the upper triangle\n\
\n";
  python::def(
      "GetMoleculeBoundsMatrix", RDKit::getMolBoundsMatrix,
      (python::arg("mol"), python::arg("set15bounds") = true,
       python::arg("scaleVDW") = false,
       python::arg("doTriangleSmoothing") = true,
       python::arg("useMacrocycle14config") = false,
       python::arg("forceTransAmides") = true,
       python::arg("set14bounds") = true, python::arg("set13bounds") = true),
      docString.c_str());
  python::def(
      "GetMoleculeBoundsMatrix", RDKit::getMolBoundsMatrix2,
      (python::arg("mol"), python::arg("embedParams"),
       python::arg("doTriangleSmoothing") = true,
       python::arg("scaleVDW") = false, python::arg("set15bounds") = true,
       python::arg("set14bounds") = true, python::arg("set13bounds") = true),
      docString.c_str());

  docString =
      "Returns json string containing embedParameters attributes\n\
  \n\
  ARGUMENTS:\n\n\
    - embedParameters : the Params object you want serialized\n\
  RETURNS:\n\n\
    The Params object as json string\n\
  \n";
  python::def("EmbedParametersToJSON", RDKit::embedParametersToJSONHelper,
              (python::arg("embedParameters")), docString.c_str());
}
