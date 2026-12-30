//
//  Copyright (C) 2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

/*
  Java and C# do not have type aliases, so the deprecated QueryAtom and
  QueryBond are minimal subclasses of Atom and Bond which only exist in the
  wrappers. The functions in Queries.i return them so that existing code which
  stores the results in a QueryAtom or QueryBond continues to work.
*/
%{
#include <GraphMol/Atom.h>
#include <GraphMol/Bond.h>
#include <GraphMol/QueryOps.h>

namespace RDKit {
class SWIGQueryAtom : public Atom {
 public:
  SWIGQueryAtom() : Atom() {}
  explicit SWIGQueryAtom(int num) : Atom(makeQueryAtom(num)) {}
  explicit SWIGQueryAtom(const Atom &other) : Atom(other) {
    QueryOps::ensureAtomHasQuery(*this);
  }
};
class SWIGQueryBond : public Bond {
 public:
  SWIGQueryBond() : Bond() {}
  explicit SWIGQueryBond(Bond::BondType bT) : Bond(makeQueryBond(bT)) {}
  explicit SWIGQueryBond(const Bond &other) : Bond(other) {
    QueryOps::ensureBondHasQuery(*this);
  }
};
}  // namespace RDKit
%}

%rename(QueryAtom) RDKit::SWIGQueryAtom;
%rename(QueryBond) RDKit::SWIGQueryBond;

%typemap(javaclassmodifiers) RDKit::SWIGQueryAtom "/** @deprecated please use {@link Atom} instead */\n@Deprecated\npublic class"
%typemap(javaclassmodifiers) RDKit::SWIGQueryBond "/** @deprecated please use {@link Bond} instead */\n@Deprecated\npublic class"
%typemap(csclassmodifiers) RDKit::SWIGQueryAtom "[global::System.Obsolete(\"please use Atom instead\")]\npublic class"
%typemap(csclassmodifiers) RDKit::SWIGQueryBond "[global::System.Obsolete(\"please use Bond instead\")]\npublic class"

namespace RDKit {
class SWIGQueryAtom : public Atom {
 public:
  SWIGQueryAtom();
  explicit SWIGQueryAtom(int num);
  explicit SWIGQueryAtom(const Atom &other);
};
class SWIGQueryBond : public Bond {
 public:
  SWIGQueryBond();
  explicit SWIGQueryBond(Bond::BondType bT);
  explicit SWIGQueryBond(const Bond &other);
};
}  // namespace RDKit
