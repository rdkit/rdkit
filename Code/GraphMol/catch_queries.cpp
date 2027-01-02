//
//  Copyright (C) 2023 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//

#include <type_traits>

#include <catch2/catch_all.hpp>

#include <GraphMol/RDKitBase.h>
#include <GraphMol/QueryAtom.h>
#include <GraphMol/QueryBond.h>
#include <GraphMol/QueryOps.h>
#include <GraphMol/SmilesParse/SmilesParse.h>

using namespace RDKit;

TEST_CASE(
    "github #6106: Dummy atoms should not be considered to be metals for M and MH queries") {
  const auto m = "C*[Fe]"_smiles;
  REQUIRE(m);

  SECTION("M") {
    std::unique_ptr<ATOM_OR_QUERY> q(makeMAtomQuery());
    REQUIRE(q);
    CHECK(!q->Match(m->getAtomWithIdx(0)));
    CHECK(!q->Match(m->getAtomWithIdx(1)));
    CHECK(q->Match(m->getAtomWithIdx(2)));
  }
  SECTION("MH") {
    std::unique_ptr<ATOM_OR_QUERY> q(makeMHAtomQuery());
    REQUIRE(q);
    CHECK(!q->Match(m->getAtomWithIdx(0)));
    CHECK(!q->Match(m->getAtomWithIdx(1)));
    CHECK(q->Match(m->getAtomWithIdx(2)));
  }
}

TEST_CASE("range queries for atom ring membership") {
  auto m = "C1C2C1CC2C"_smiles;
  REQUIRE(m);
  SECTION("as range queries") {
    {
      std::unique_ptr<ATOM_RANGE_QUERY> q(makeAtomInRingOfSizeQuery(3, 4));
      REQUIRE(q);
      CHECK(q->Match(m->getAtomWithIdx(0)));
      CHECK(q->Match(m->getAtomWithIdx(1)));
      CHECK(q->Match(m->getAtomWithIdx(3)));
      CHECK(!q->Match(m->getAtomWithIdx(5)));
    }
    {
      std::unique_ptr<ATOM_RANGE_QUERY> q(makeAtomInRingOfSizeQuery(4, 6));
      REQUIRE(q);
      CHECK(!q->Match(m->getAtomWithIdx(0)));
      CHECK(q->Match(m->getAtomWithIdx(1)));
      CHECK(q->Match(m->getAtomWithIdx(3)));
      CHECK(!q->Match(m->getAtomWithIdx(5)));
    }
    {
      // this is how we use the queries in the SMARTS parser
      std::unique_ptr<ATOM_LESSEQUAL_QUERY> q(
          makeAtomSimpleQuery<ATOM_LESSEQUAL_QUERY>(3, [](Atom const *at) {
            return queryAtomIsInRingOfSize(at, 3, -1);
          }));
      REQUIRE(q);
      CHECK(q->Match(m->getAtomWithIdx(0)));
      CHECK(q->Match(m->getAtomWithIdx(1)));
      CHECK(q->Match(m->getAtomWithIdx(3)));
      CHECK(!q->Match(m->getAtomWithIdx(5)));
    }
    {  // this is how we use the queries in the SMARTS parser
      std::unique_ptr<ATOM_GREATEREQUAL_QUERY> q(
          makeAtomSimpleQuery<ATOM_GREATEREQUAL_QUERY>(3, [](Atom const *at) {
            return queryAtomIsInRingOfSize(at, -1, 3);
          }));
      REQUIRE(q);
      CHECK(q->Match(m->getAtomWithIdx(0)));
      CHECK(q->Match(m->getAtomWithIdx(1)));
      CHECK(!q->Match(m->getAtomWithIdx(3)));
      CHECK(!q->Match(m->getAtomWithIdx(5)));
    }
  }
  SECTION("query function") {
    CHECK(queryAtomIsInRingOfSize(m->getAtomWithIdx(0), 3, -1) == 3);
    CHECK(queryAtomIsInRingOfSize(m->getAtomWithIdx(1), 3, -1) == 3);
    CHECK(queryAtomIsInRingOfSize(m->getAtomWithIdx(3), 3, -1) == 4);
    CHECK(queryAtomIsInRingOfSize(m->getAtomWithIdx(5), 3, -1) == -1);

    CHECK(queryAtomIsInRingOfSize(m->getAtomWithIdx(0), -1, 3) == 3);
    CHECK(queryAtomIsInRingOfSize(m->getAtomWithIdx(1), -1, 3) == 3);
    CHECK(queryAtomIsInRingOfSize(m->getAtomWithIdx(3), -1, 3) ==
          std::numeric_limits<int>::max());
    CHECK(queryAtomIsInRingOfSize(m->getAtomWithIdx(5), -1, 3) ==
          std::numeric_limits<int>::max());

    CHECK(queryAtomIsInRingOfSize(m->getAtomWithIdx(0), 3, 4) == 3);
    CHECK(queryAtomIsInRingOfSize(m->getAtomWithIdx(1), 3, 4) == 3);
    CHECK(queryAtomIsInRingOfSize(m->getAtomWithIdx(3), 3, 4) == 4);
    CHECK(queryAtomIsInRingOfSize(m->getAtomWithIdx(5), 3, 4) == -1);

    CHECK(queryAtomIsInRingOfSize(m->getAtomWithIdx(3), 0, 4) == 4);
    CHECK(queryAtomIsInRingOfSize(m->getAtomWithIdx(5), 0, 4) == -1);
  }
}

TEST_CASE("hasRecursiveQuery") {
  auto q = v2::SmilesParse::AtomFromSmarts("[C;!$(C=C)]");
  REQUIRE(q);
  CHECK(hasRecursiveQuery(*q));
  auto q2 = v2::SmilesParse::AtomFromSmarts("[C;CH3]");
  REQUIRE(q2);
  CHECK(!hasRecursiveQuery(*q2));
}

TEST_CASE("copying atom queries") {
  auto q = v2::SmilesParse::AtomFromSmarts("[C;!$(C=C)]");
  REQUIRE(q);
  CHECK(hasRecursiveQuery(*q));
  Atom q2(*q);
  CHECK(hasRecursiveQuery(q2));
}

TEST_CASE("recursive queries should fail with QueryAtomIterator") {
  auto m = "CC=C"_smiles;
  REQUIRE(m);
  auto q = v2::SmilesParse::AtomFromSmarts("[C;!$(C=C)]");
  REQUIRE(q);
  CHECK(hasRecursiveQuery(*q));
  CHECK_THROWS_AS(m->beginQueryAtoms(q.get()), ValueErrorException);
}

TEST_CASE("Atom and Bond are not polymorphic") {
  STATIC_REQUIRE(!std::is_polymorphic_v<Atom>);
  STATIC_REQUIRE(!std::is_polymorphic_v<Bond>);
}

TEST_CASE("queries on Atoms") {
  Atom carbon(6);
  Atom nitrogen(7);
  SECTION("no query by default") {
    CHECK(!carbon.hasQuery());
    CHECK(carbon.getQuery() == nullptr);
    CHECK(carbon.Match(&carbon));
    CHECK(!carbon.Match(&nitrogen));
    std::unique_ptr<ATOM_EQUALS_QUERY> query(makeAtomNumQuery(7));
    CHECK_THROWS_AS(carbon.expandQuery(query.get()), Invar::Invariant);
  }
  SECTION("adding and removing a query") {
    carbon.setQuery(makeAtomNumQuery(7));
    CHECK(carbon.hasQuery());
    CHECK(carbon.Match(&nitrogen));
    carbon.setQuery(nullptr);
    CHECK(!carbon.hasQuery());
    CHECK(!carbon.Match(&nitrogen));
  }
  SECTION("makeQueryAtom and expandQuery") {
    auto qa = makeQueryAtom(6);
    REQUIRE(qa.hasQuery());
    CHECK(qa.getAtomicNum() == 6);
    CHECK(!qa.Match(&nitrogen));
    qa.expandQuery(makeAtomNumQuery(7), Queries::COMPOSITE_OR);
    CHECK(qa.Match(&carbon));
    CHECK(qa.Match(&nitrogen));
  }
  SECTION("copies own their query") {
    auto qa = makeQueryAtom(6);
    Atom constructed(qa);
    Atom assigned;
    assigned = qa;
    std::unique_ptr<Atom> copied(qa.copy());
    for (const auto *at : {&constructed, &assigned, copied.get()}) {
      REQUIRE(at->hasQuery());
      CHECK(at->getQuery() != qa.getQuery());
      CHECK(at->Match(&carbon));
      CHECK(!at->Match(&nitrogen));
    }
    // assigning an atom without a query removes the query
    assigned = nitrogen;
    CHECK(!assigned.hasQuery());
  }
  SECTION("ensureAtomHasQuery") {
    QueryOps::ensureAtomHasQuery(carbon);
    REQUIRE(carbon.hasQuery());
    CHECK(carbon.Match(&carbon));
    CHECK(!carbon.Match(&nitrogen));
    const auto *query = carbon.getQuery();
    QueryOps::ensureAtomHasQuery(carbon);
    CHECK(carbon.getQuery() == query);
  }
}

TEST_CASE("queries on Bonds") {
  Bond single(Bond::SINGLE);
  Bond dbl(Bond::DOUBLE);
  SECTION("no query by default") {
    CHECK(!single.hasQuery());
    CHECK(single.getQuery() == nullptr);
    CHECK(!single.Match(&dbl));
    std::unique_ptr<BOND_EQUALS_QUERY> query(
        makeBondOrderEqualsQuery(Bond::DOUBLE));
    CHECK_THROWS_AS(single.expandQuery(query.get()), Invar::Invariant);
  }
  SECTION("adding and removing a query") {
    single.setQuery(makeBondOrderEqualsQuery(Bond::DOUBLE));
    CHECK(single.hasQuery());
    CHECK(single.Match(&dbl));
    single.setQuery(nullptr);
    CHECK(!single.hasQuery());
    CHECK(!single.Match(&dbl));
  }
  SECTION("setBondType does not change the query") {
    auto qb = makeQueryBond(Bond::SINGLE);
    REQUIRE(qb.hasQuery());
    qb.setBondType(Bond::DOUBLE);
    CHECK(qb.Match(&single));
    CHECK(!qb.Match(&dbl));
  }
  SECTION("copies own their query") {
    auto qb = makeQueryBond(Bond::SINGLE);
    Bond constructed(qb);
    Bond assigned;
    assigned = qb;
    std::unique_ptr<Bond> copied(qb.copy());
    for (const auto *bnd : {&constructed, &assigned, copied.get()}) {
      REQUIRE(bnd->hasQuery());
      CHECK(bnd->getQuery() != qb.getQuery());
      CHECK(bnd->Match(&single));
      CHECK(!bnd->Match(&dbl));
    }
    assigned = dbl;
    CHECK(!assigned.hasQuery());
  }
}

TEST_CASE("dative bonds in SMARTS match dative bonds") {
  auto m = "[NH3]->[Fe]"_smiles;
  REQUIRE(m);
  auto single = "N[Fe]"_smiles;
  REQUIRE(single);
  for (const auto *sma : {"N->[Fe]", "[Fe]<-N"}) {
    INFO(sma);
    auto q = v2::SmilesParse::MolFromSmarts(sma);
    REQUIRE(q);
    CHECK(q->getBondWithIdx(0)->hasQuery());
    CHECK(q->getBondWithIdx(0)->Match(m->getBondWithIdx(0)));
    CHECK(!q->getBondWithIdx(0)->Match(single->getBondWithIdx(0)));
  }
}

TEST_CASE("replaceAtomWithQueryAtom works in place") {
  auto m = "CO"_smiles;
  REQUIRE(m);
  auto *at = m->getAtomWithIdx(1);
  REQUIRE(!at->hasQuery());
  CHECK(QueryOps::replaceAtomWithQueryAtom(m.get(), at) == at);
  CHECK(m->getAtomWithIdx(1) == at);
  CHECK(at->hasQuery());
  CHECK(at->getAtomicNum() == 8);
}

#if defined(_MSC_VER)
#pragma warning(push)
#pragma warning(disable : 4996)
#elif defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif
TEST_CASE("deprecated QueryAtom and QueryBond aliases") {
  static_assert(std::is_same_v<QueryAtom, Atom>);
  static_assert(std::is_same_v<QueryBond, Bond>);
  auto m = "CC=N"_smiles;
  REQUIRE(m);

  QueryAtom qa(makeQueryAtom(6));
  const QueryAtom::QUERYATOM_QUERY *aq = qa.getQuery();
  REQUIRE(aq);
  qa.expandQuery(makeAtomNumQuery(7), Queries::COMPOSITE_OR);
  CHECK(static_cast<const QueryAtom &>(qa).Match(m->getAtomWithIdx(2)));

  std::unique_ptr<QueryBond> qb(new QueryBond(Bond::DOUBLE));
  // the constructor does not add a query
  CHECK(!qb->hasQuery());
  qb->setQuery(makeBondOrderEqualsQuery(Bond::DOUBLE));
  const QueryBond::QUERYBOND_QUERY *bq = qb->getQuery();
  REQUIRE(bq);
  CHECK(qb->Match(m->getBondWithIdx(1)));
  CHECK(!qb->Match(m->getBondWithIdx(0)));
}
#if defined(_MSC_VER)
#pragma warning(pop)
#elif defined(__GNUC__)
#pragma GCC diagnostic pop
#endif
