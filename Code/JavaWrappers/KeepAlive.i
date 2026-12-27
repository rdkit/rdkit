/*
 * Atoms, bonds, conformers, ... point into the C++ memory of the molecule which
 * holds them, but the Java proxies for them do not own that memory. Without a
 * reference from the proxy to the object it came from, the garbage collector is
 * free to destroy the molecule while its members are still being used.
 *
 * Here every such proxy gets a swigKeepAlive member which refers to the object
 * owning the memory, normally the molecule. A proxy obtained from another proxy
 * takes over the reference of that proxy instead of referring to the proxy itself,
 * otherwise walking through a molecule would build an ever growing chain.
 *
 * A class with a method returning one of these types needs KEEP_ALIVE_MEMBER too.
 *
 * This has to be included after the %shared_ptr declarations (whose typemaps it
 * replaces) and before the classes being wrapped.
 */

%define KEEP_ALIVE_MEMBER(TYPE...)
%typemap(javacode) TYPE %{
  Object swigKeepAlive;
%}
%enddef

// for pointers to types wrapped with %shared_ptr
%define KEEP_ALIVE_SHARED_PTR(JTYPE, SIG...)
%typemap(javaout) SIG {
    long cPtr = $jnicall;
    if (cPtr == 0) {
      return null;
    }
    JTYPE res = new JTYPE(cPtr, true);
    res.swigKeepAlive = (swigKeepAlive != null) ? swigKeepAlive : this;
    return res;
  }
%enddef

// for references and values of types wrapped with %shared_ptr
%define KEEP_ALIVE_SHARED_REF(JTYPE, SIG...)
%typemap(javaout) SIG {
    JTYPE res = new JTYPE($jnicall, true);
    res.swigKeepAlive = (swigKeepAlive != null) ? swigKeepAlive : this;
    return res;
  }
%enddef

// for pointers to other types
%define KEEP_ALIVE_POINTER(SIG...)
%typemap(javaout) SIG {
    long cPtr = $jnicall;
    if (cPtr == 0) {
      return null;
    }
    $javaclassname res = new $javaclassname(cPtr, $owner);
    res.swigKeepAlive = (swigKeepAlive != null) ? swigKeepAlive : this;
    return res;
  }
%enddef

// for references to other types
%define KEEP_ALIVE_REF(SIG...)
%typemap(javaout) SIG {
    $javaclassname res = new $javaclassname($jnicall, $owner);
    res.swigKeepAlive = (swigKeepAlive != null) ? swigKeepAlive : this;
    return res;
  }
%enddef

// Conformer and ROMol declare the member in their own javacode,
// StereoGroup, SubstanceGroup and the vectors of pointers do it below
KEEP_ALIVE_MEMBER(RDKit::Atom)
KEEP_ALIVE_MEMBER(RDKit::Bond)
KEEP_ALIVE_MEMBER(RDKit::RingInfo)
KEEP_ALIVE_MEMBER(RDKit::AtomMonomerInfo)
KEEP_ALIVE_MEMBER(RDGeom::Point3D)
KEEP_ALIVE_MEMBER(std::vector<RDKit::StereoGroup>)
KEEP_ALIVE_MEMBER(std::vector<int>)
KEEP_ALIVE_MEMBER(std::map<int,RDGeom::Point3D>)
KEEP_ALIVE_MEMBER(RDKit::Canon::MolStackUnion)
KEEP_ALIVE_MEMBER(RDKit::SubstanceGroup::CState)
KEEP_ALIVE_MEMBER(RDKit::SubstanceGroup::AttachPoint)

KEEP_ALIVE_SHARED_PTR(Atom, RDKit::Atom *, const RDKit::Atom *)
KEEP_ALIVE_SHARED_PTR(Bond, RDKit::Bond *, const RDKit::Bond *)
KEEP_ALIVE_SHARED_PTR(RingInfo, RDKit::RingInfo *, const RDKit::RingInfo *)
KEEP_ALIVE_SHARED_REF(Conformer, RDKit::Conformer &, const RDKit::Conformer &)

KEEP_ALIVE_POINTER(RDKit::AtomMonomerInfo *, const RDKit::AtomMonomerInfo *)
KEEP_ALIVE_POINTER(std::vector<RDKit::Atom*> *, std::vector<RDKit::Bond*> *)
KEEP_ALIVE_REF(const std::vector<RDKit::Atom*> &, const std::vector<RDKit::Bond*> &,
               const std::vector<RDKit::StereoGroup> &)
KEEP_ALIVE_POINTER(const RDKit::SubstanceGroup::CState *,
                   const RDKit::SubstanceGroup::AttachPoint *)
KEEP_ALIVE_REF(RDGeom::Point3D &, const RDGeom::Point3D &)

// only these return a molecule which belongs to another object
KEEP_ALIVE_SHARED_REF(ROMol, RDKit::ROMol &RDKit::Atom::getOwningMol,
                      RDKit::ROMol &RDKit::Bond::getOwningMol,
                      RDKit::ROMol &RDKit::Conformer::getOwningMol,
                      RDKit::ROMol &RDKit::SubstanceGroup::getOwningMol)

// the vector is a member of the bond
KEEP_ALIVE_REF(const std::vector<int> &RDKit::Bond::getStereoAtoms,
               std::vector<int> &RDKit::Bond::getStereoAtoms)

// Objects created from Java can point into a molecule too.
// The javaconstruct typemap is shared by all constructors of a class. The names
// it uses ("mol", "other", ...) are the parameters of the C++ constructors, and in
// those without such a parameter they are the constants declared in the javacode.

// Copies refer to the same molecule as the original, but own their members. So the
// members refer to the object they came from, which refers to the molecule.
%define KEEP_ALIVE_OWNED_POINTER(SIG...)
%typemap(javaout) SIG {
    long cPtr = $jnicall;
    if (cPtr == 0) {
      return null;
    }
    $javaclassname res = new $javaclassname(cPtr, $owner);
    res.swigKeepAlive = this;
    return res;
  }
%enddef
%define KEEP_ALIVE_OWNED_REF(SIG...)
%typemap(javaout) SIG {
    $javaclassname res = new $javaclassname($jnicall, $owner);
    res.swigKeepAlive = this;
    return res;
  }
%enddef
KEEP_ALIVE_OWNED_REF(RDGeom::Point3D &RDKit::Conformer::getAtomPos,
                     const RDGeom::Point3D &RDKit::Conformer::getAtomPos)
KEEP_ALIVE_OWNED_POINTER(
    const RDKit::SubstanceGroup::CState *RDKit::SubstanceGroup::getCState,
    const RDKit::SubstanceGroup::AttachPoint *RDKit::SubstanceGroup::getAttachPoint)

// Atoms and bonds lead back to the molecule, so to avoid a chain only the vectors
// of a group which owns its memory refer to the group. The same goes for the groups
// in a vector
%typemap(javaout) const std::vector<RDKit::Atom*> &RDKit::StereoGroup::getAtoms,
                  const std::vector<RDKit::Bond*> &RDKit::StereoGroup::getBonds,
                  const RDKit::StereoGroup & {
    $javaclassname res = new $javaclassname($jnicall, $owner);
    res.swigKeepAlive = (swigKeepAlive != null && !swigCMemOwn) ? swigKeepAlive : this;
    return res;
  }

// The members of Conformer are declared in Conformer.i
%typemap(javaconstruct) RDKit::Conformer {
    this($imcall, true);
    if (other != null) {
      swigKeepAlive = other.swigKeepAlive;
    }
  }

%typemap(javacode) RDKit::StereoGroup %{
  Object swigKeepAlive;
  private static final StereoGroup other = null;
  private static final Atom_Vect atoms = null;
  private static final Bond_Vect bonds = null;
%}
%typemap(javaconstruct) RDKit::StereoGroup {
    this($imcall, true);
    if (other != null) {
      swigKeepAlive = other.swigKeepAlive;
    } else if (atoms != null && bonds != null) {
      swigKeepAlive = $module.mergeKeepAlive(atoms.swigAllOwners(), bonds.swigAllOwners());
    }
  }

%typemap(javacode) RDKit::SubstanceGroup %{
  Object swigKeepAlive;
  private static final SubstanceGroup other = null;
  private static final ROMol owning_mol = null;
%}
%typemap(javaconstruct) RDKit::SubstanceGroup {
    this($imcall, true);
    if (other != null) {
      swigKeepAlive = other.swigKeepAlive;
    } else if (owning_mol != null) {
      swigKeepAlive = (owning_mol.swigKeepAlive != null) ? owning_mol.swigKeepAlive : owning_mol;
    }
  }

// Pointers can also be set from Java, and then an object may have to keep more than
// one other object alive
%pragma(java) modulecode=%{
  private static class KeepAliveSet {
    private final java.util.Set<Object> objects =
        java.util.Collections.newSetFromMap(new java.util.IdentityHashMap<Object, Boolean>());
    synchronized void add(Object obj) {
      if (obj != this) {
        objects.add(obj);
      }
    }
  }

  // returns an object which keeps both arguments alive, either of them can be null
  static Object mergeKeepAlive(Object current, Object added) {
    if (added == null || added == current) {
      return current;
    }
    if (current == null) {
      return added;
    }
    KeepAliveSet res;
    if (current instanceof KeepAliveSet) {
      res = (KeepAliveSet) current;
    } else {
      res = new KeepAliveSet();
      res.add(current);
    }
    res.add(added);
    return res;
  }
%}

// An object which owns its memory is added too, because its members and the vectors
// it is added to only take over swigKeepAlive
%define KEEP_ALIVE_SET_OWNING_MOL(MOL, SIG...)
%typemap(javaout) SIG {
    $jnicall;
    if (MOL != null) {
      swigKeepAlive = $module.mergeKeepAlive((swigKeepAlive != null) ? swigKeepAlive : this,
          (MOL.swigKeepAlive != null) ? MOL.swigKeepAlive : MOL);
    }
  }
%enddef
KEEP_ALIVE_SET_OWNING_MOL(other, void RDKit::Bond::setOwningMol)
KEEP_ALIVE_SET_OWNING_MOL(mol, void RDKit::SubstanceGroup::setOwningMol)

// Vectors of pointers remember the owner of each element which was put into them, so
// that it can be released when the element is replaced or removed. swigKeepAlive is
// the owner of the other elements. An element refers to its own owner, not to those of
// the whole vector, so it stays valid when the vector is changed.
// push_back() is add() in Java, "i", "x" and "val" are the parameters in std_vector.i
%define KEEP_ALIVE_POINTER_VECTOR(JTYPE, ELEMENT, TYPE...)
%typemap(javacode) TYPE %{
  Object swigKeepAlive;
  private final java.util.ArrayList<Object> swigOwners = new java.util.ArrayList<Object>();

  private Object swigGetOwner(int i) {
    Object res = (i < swigOwners.size()) ? swigOwners.get(i) : null;
    if (res == null) {
      res = swigKeepAlive;
    }
    return (res != null) ? res : this;
  }

  private void swigSetOwner(int i, JTYPE element) {
    while (swigOwners.size() <= i) {
      swigOwners.add(null);
    }
    Object owner = null;
    if (element != null) {
      owner = (element.swigKeepAlive != null) ? element.swigKeepAlive : element;
    }
    swigOwners.set(i, owner);
  }

  // a snapshot, later changes of the vector don't affect it
  Object swigAllOwners() {
    return swigOwners.isEmpty() ? swigKeepAlive
                                : new Object[] {swigKeepAlive, swigOwners.toArray()};
  }
%}
%typemap(javaout) ELEMENT *const & {
    long cPtr = $jnicall;
    if (cPtr == 0) {
      return null;
    }
    JTYPE res = new JTYPE(cPtr, true);
    res.swigKeepAlive = swigGetOwner(i);
    return res;
  }
%typemap(javaout) void TYPE::push_back {
    $jnicall;
    swigSetOwner((int) size() - 1, x);
  }
%typemap(javaout) void TYPE::set {
    $jnicall;
    swigSetOwner(i, val);
  }
// the memory of a vector which is a member of another object still needs its owner
%typemap(javaout) void TYPE::clear {
    $jnicall;
    swigOwners.clear();
    if (swigCMemOwn) {
      swigKeepAlive = null;
    }
  }
%enddef
KEEP_ALIVE_POINTER_VECTOR(Atom, RDKit::Atom, std::vector<RDKit::Atom*>)
KEEP_ALIVE_POINTER_VECTOR(Bond, RDKit::Bond, std::vector<RDKit::Bond*>)
KEEP_ALIVE_POINTER_VECTOR(Bond, const RDKit::Bond, std::vector<const RDKit::Bond*>)

// The elements of this vector are objects, and what get() returns is a view of them:
// it changes with the vector, and atoms obtained from it only refer to the vector. So
// the vector has to keep the owners of replaced and removed elements.
%typemap(javaout) void std::vector<RDKit::StereoGroup>::push_back {
    $jnicall;
    if (x != null) {
      swigKeepAlive = $module.mergeKeepAlive(swigKeepAlive, x.swigKeepAlive);
    }
  }
%typemap(javaout) void std::vector<RDKit::StereoGroup>::set {
    $jnicall;
    if (val != null) {
      swigKeepAlive = $module.mergeKeepAlive(swigKeepAlive, val.swigKeepAlive);
    }
  }

%define KEEP_ALIVE_ITERATOR(TYPE...)
%typemap(javacode) TYPE %{
  Object swigKeepAlive;
  private static final ROMol mol = null;
  private static final $javaclassname other = null;
%}
%typemap(javaconstruct) TYPE {
    this($imcall, true);
    if (mol != null) {
      swigKeepAlive = (mol.swigKeepAlive != null) ? mol.swigKeepAlive : mol;
    } else if (other != null) {
      swigKeepAlive = other.swigKeepAlive;
    }
  }
// returned by value, so the proxy owns the copy
%typemap(javaout) TYPE {
    $javaclassname res = new $javaclassname($jnicall, true);
    res.swigKeepAlive = (swigKeepAlive != null) ? swigKeepAlive : this;
    return res;
  }
// the pre-increment and pre-decrement operators return the iterator itself
%typemap(javaout) TYPE & {
    $jnicall;
    return this;
  }
%enddef
KEEP_ALIVE_ITERATOR(RDKit::AtomIterator_<RDKit::Atom,RDKit::ROMol>)
KEEP_ALIVE_ITERATOR(RDKit::HeteroatomIterator_<RDKit::Atom,RDKit::ROMol>)
KEEP_ALIVE_ITERATOR(RDKit::AromaticAtomIterator_<RDKit::Atom,RDKit::ROMol>)
KEEP_ALIVE_ITERATOR(RDKit::QueryAtomIterator_<RDKit::Atom,RDKit::ROMol>)
KEEP_ALIVE_ITERATOR(RDKit::BondIterator_)
KEEP_ALIVE_ITERATOR(RDKit::ConstBondIterator_)

// static functions have no "this". These create a new atom or bond
%typemap(javaout) RDKit::Atom *RDKit::v1::SmilesToAtom,
    RDKit::Atom *RDKit::v1::SmartsToAtom {
    long cPtr = $jnicall;
    return (cPtr == 0) ? null : new Atom(cPtr, true);
  }
%typemap(javaout) RDKit::Bond *RDKit::v1::SmilesToBond,
    RDKit::Bond *RDKit::v1::SmartsToBond {
    long cPtr = $jnicall;
    return (cPtr == 0) ? null : new Bond(cPtr, true);
  }
// and these return a member of their argument
%typemap(javaout) RDKit::Atom *RDKit::replaceAtomWithQueryAtom,
    RDKit::Atom *RDKit::QueryOps::replaceAtomWithQueryAtom {
    long cPtr = $jnicall;
    if (cPtr == 0) {
      return null;
    }
    Atom res = new Atom(cPtr, true);
    res.swigKeepAlive = (mol.swigKeepAlive != null) ? mol.swigKeepAlive : mol;
    return res;
  }
%typemap(javaout) RDKit::SubstanceGroup *getSubstanceGroupWithIdx {
    long cPtr = $jnicall;
    if (cPtr == 0) {
      return null;
    }
    SubstanceGroup res = new SubstanceGroup(cPtr, true);
    res.swigKeepAlive = (mol.swigKeepAlive != null) ? mol.swigKeepAlive : mol;
    return res;
  }
