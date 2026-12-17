

#if SWIG_VERSION >= 0x040101                 
%include <std_unique_ptr.i>
%unique_ptr(ExplicitBitVect)
#endif

%{
#include <GraphMol/GeneralizedSubstruct/XQMol.h>
%}
// %include "std_unique_ptr.i"
// %unique_ptr(ExtendedQueryMol)

#if SWIG_VERSION < 0x040101                 
%ignore patternFingerprintTargetMol(const ROMol &mol, unsigned int fpSize = 2048U);
%ignore patternFingerprintQuery(unsigned int fpSize = 2048U) const;
#endif

// The unique_ptr constructors can't be wrapped (SWIG copies by-value
// arguments).
%ignore ExtendedQueryMol(std::unique_ptr<RWMol> mol);
%ignore ExtendedQueryMol(std::unique_ptr<MolBundle> mol);
%ignore ExtendedQueryMol(std::unique_ptr<TautomerQuery> mol);
%ignore ExtendedQueryMol(
      std::unique_ptr<std::vector<std::unique_ptr<TautomerQuery>>> tqs);
%ignore xqmol;

// createDefaultExtendedQueryMol returns the query and the parameters it was
// built with; search using getSecond().getSubstructParams().
// ExtendedQueryMol has no default constructor, so neither can the pair:
// don't wrap it, and have SWIG hold returned pairs in a SwigValueWrapper
// instead of a default-constructed local.
%ignore std::pair<RDKit::GeneralizedSubstruct::ExtendedQueryMol,
                  RDKit::GeneralizedSubstruct::ExtendedQueryMolParams>::pair();
%feature("valuewrapper")
    std::pair<RDKit::GeneralizedSubstruct::ExtendedQueryMol,
              RDKit::GeneralizedSubstruct::ExtendedQueryMolParams>;

%include "GraphMol/GeneralizedSubstruct/XQMol.h";

%template(ExtendedQueryMolAndParams)
    std::pair<RDKit::GeneralizedSubstruct::ExtendedQueryMol,
              RDKit::GeneralizedSubstruct::ExtendedQueryMolParams>;

%extend RDKit::GeneralizedSubstruct::ExtendedQueryMol  {
  std::vector< std::vector<std::pair<int, int> > > getSubstructMatches(RDKit::ROMol &target,RDKit::SubstructMatchParameters ps = RDKit::SubstructMatchParameters()){
    std::vector<RDKit::MatchVectType> mvs = SubstructMatch(target, *($self),ps);
    return mvs;
  };
}
