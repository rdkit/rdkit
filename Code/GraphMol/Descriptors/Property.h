//
//  Copyright (c) 2016, Novartis Institutes for BioMedical Research Inc.
//  All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are
// met:
//
//     * Redistributions of source code must retain the above copyright
//       notice, this list of conditions and the following disclaimer.
//     * Redistributions in binary form must reproduce the above
//       copyright notice, this list of conditions and the following
//       disclaimer in the documentation and/or other materials provided
//       with the distribution.
//     * Neither the name of Novartis Institutes for BioMedical Research Inc.
//       nor the names of its contributors may be used to endorse or promote
//       products derived from this software without specific prior written
//       permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
// "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
// LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
// A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
// OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
// SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
// LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
// DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
// THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
// (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
// OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
#include <RDGeneral/export.h>
#ifndef RDKIT_PROPERTIES_H
#define RDKIT_PROPERTIES_H

#include <GraphMol/RDKitBase.h>
#include <limits>
#include <string>
#include <utility>
#include <RDGeneral/BoostStartInclude.h>
#include <boost/shared_ptr.hpp>
#include <RDGeneral/BoostEndInclude.h>
#include <Query/Query.h>
#include <RDGeneral/Exceptions.h>

namespace RDKit {
namespace Descriptors {
//! What computeProperties() does when a PropertyFunctor calculation
//! throws a std::exception (std::bad_alloc is always rethrown)
enum class PropertyFailureMode {
  THROW,         //!< rethrow to the caller once all workers have finished
  DEFAULT_ZERO,  //!< use 0.0 for that value
  DEFAULT_NAN    //!< use NaN for that value
};

struct RDKIT_DESCRIPTORS_EXPORT PropertyFunctor {
  // Registry of property functions
  //  See REGISTER_DESCRIPTOR
  std::string propName;
  std::string propVersion;
  double (*d_dataFunc)(const ROMol &);

  PropertyFunctor(std::string name, std::string version,
                  double (*func)(const ROMol &) = nullptr)
      : propName(std::move(name)),
        propVersion(std::move(version)),
        d_dataFunc(func) {}
  virtual ~PropertyFunctor() {}

  //! Compute the value of the property
  virtual double operator()(const RDKit::ROMol &mol) const {
    if (d_dataFunc == nullptr) {
      throw ValueErrorException("PropertyFunctor has no data function");
    }
    return (*d_dataFunc)(mol);
  }

  //! Return the name of the property
  const std::string getName() const { return propName; }
  //! Return the properties version
  const std::string getVersion() const { return propVersion; }

  //! What computeProperties() and computePropertiesForMols() do if this
  //! property throws a std::exception. DEFAULT_NAN gives the Properties
  //! object's failure value (see Properties::setFailureValue(), NaN by
  //! default). The answer must not change for the lifetime of the functor.
  virtual PropertyFailureMode failureMode() const {
    return PropertyFailureMode::DEFAULT_NAN;
  }
};

//! A property that is one element of a descriptor vector (e.g. one bin of
//! PEOE_VSA, or one BCUT2D value).
/*!
  Used on its own it computes the whole vector and returns its element,
  but caches the result so they can be flattened without recomputation.
*/
struct RDKIT_DESCRIPTORS_EXPORT VectorElementPropertyFunctor
    : public PropertyFunctor {
  using VectorFunc = std::vector<double> (*)(const ROMol &);
  VectorFunc d_vectorFunc;
  unsigned int d_index;

  //! elementFunc, if not null, must return element index of
  //! vectorFunc;
  VectorElementPropertyFunctor(std::string name, std::string version,
                               VectorFunc vectorFunc, unsigned int index,
                               double (*elementFunc)(const ROMol &))
      : PropertyFunctor(std::move(name), std::move(version), elementFunc),
        d_vectorFunc(vectorFunc),
        d_index(index) {}

  double operator()(const RDKit::ROMol &mol) const override {
    if (d_dataFunc != nullptr) {
      return (*d_dataFunc)(mol);
    }
    return d_vectorFunc(mol).at(d_index);
  }
};

//! Holds a collection of properties for computation purposes
class RDKIT_DESCRIPTORS_EXPORT Properties {
 protected:
  std::vector<boost::shared_ptr<PropertyFunctor>> m_properties;
  double d_timeout = -1.0;  // seconds; negative means no time limit

  //! computes the properties for \c mol
  std::vector<double> computeValues(const RDKit::ROMol &mol) const;

 public:
  Properties();
  Properties(const std::vector<std::string> &propNames);
  virtual ~Properties() = default;

  virtual std::vector<std::string> getPropertyNames() const;
  //! computes the properties for \c mol
  /*!
    If a property's calculation throws a std::exception, its failureMode()
    decides the result: 0.0, the failure value (see setFailureValue()), or
    the exception is rethrown. std::bad_alloc is always rethrown.
  */
  virtual std::vector<double> computeProperties(const RDKit::ROMol &mol,
                                                bool annotate = false) const;
  //! Computes the properties for each molecule in \c mols, optionally in
  //! parallel
  /*!
    \param mols        the molecules. Null pointers are allowed; the
                       corresponding rows are filled with NaN.
    \param numThreads  the number of threads to use. If this is <= 0, the
                       number of hardware threads plus this value is used (see
                       getNumThreadsToUse()). Has no effect if the RDKit was
                       built without thread support.

    \return one row per molecule; row \c i contains the values
            computeProperties(*mols[i]) returns, in getPropertyNames() order.

    Notes:
      - if calculating a value throws a std::exception, the property's
        failureMode() decides the result, as for computeProperties().
        Rethrown exceptions reach the caller once all worker threads have
        finished.
      - properties that must run on the calling thread (e.g. Python
        callbacks) need \c numThreads = 1; the Python wrappers arrange this.
      - each distinct molecule is processed only once, by a single thread, so
        molecules may appear more than once in \c mols
      - property calculators may cache results on the molecules, so the
        molecules must not be modified or used by other threads while this
        function is running
  */
  std::vector<std::vector<double>> computePropertiesForMols(
      const std::vector<const RDKit::ROMol *> &mols, int numThreads = 1) const;
  //! The functors this instance computes, in getPropertyNames() order
  const std::vector<boost::shared_ptr<PropertyFunctor>> &getProperties() const {
    return m_properties;
  }

  //! Sets a time limit, in seconds, for computing one molecule's
  //!  full set of properties.
  /*!
    The time is checked after each property is computed which means a runaway
    calculation could still hang.  When triggered, all properties are set to NaN
    
    \param seconds  must be >= 0. With 0 every molecule times out once its
                    first property has been computed.
  */
  void setTimeout(double seconds);
  //! Removes the time limit set by setTimeout()
  void clearTimeout() { d_timeout = -1.0; }
  //! Returns whether a time limit is set
  bool hasTimeout() const { return d_timeout >= 0.0; }
  //! Returns the time limit in seconds, or a negative value if there is none
  double getTimeout() const { return d_timeout; }
  
  void annotateProperties(RDKit::ROMol &mol) const;

  //! Register a property function - takes ownership
  static int registerProperty(PropertyFunctor *ptr);
  static int registerProperty(boost::shared_ptr<PropertyFunctor> prop);
  static boost::shared_ptr<PropertyFunctor> getProperty(
      const std::string &name);
  static std::vector<std::string> getAvailableProperties();
  static std::vector<boost::shared_ptr<PropertyFunctor>> registry;
};

typedef Queries::Query<bool, const ROMol &, true> PROP_BOOL_QUERY;
typedef Queries::AndQuery<int, const ROMol &, true> PROP_AND_QUERY;
typedef Queries::OrQuery<int, const ROMol &, true> PROP_OR_QUERY;
typedef Queries::XOrQuery<int, const ROMol &, true> PROP_XOR_QUERY;

typedef Queries::EqualityQuery<double, const ROMol &, true> PROP_EQUALS_QUERY;

typedef Queries::GreaterQuery<double, const ROMol &, true> PROP_GREATER_QUERY;

typedef Queries::GreaterEqualQuery<double, const ROMol &, true>
    PROP_GREATEREQUAL_QUERY;

typedef Queries::LessQuery<double, const ROMol &, true> PROP_LESS_QUERY;

typedef Queries::LessEqualQuery<double, const ROMol &, true>
    PROP_LESSEQUAL_QUERY;

typedef Queries::RangeQuery<double, const ROMol &, true> PROP_RANGE_QUERY;

template <class T>
T *makePropertyQuery(const std::string &name, double what) {
  auto func = Properties::getProperty(name)->d_dataFunc;
  if (func == nullptr) {
    throw ValueErrorException("property " + name +
                              " cannot be used in a property query");
  }
  T *t = new T(what);
  t->setDataFunc(func);
  return t;
}

RDKIT_DESCRIPTORS_EXPORT PROP_RANGE_QUERY *makePropertyRangeQuery(
    const std::string &name, double min, double max);

}  // namespace Descriptors
}  // namespace RDKit
#endif
