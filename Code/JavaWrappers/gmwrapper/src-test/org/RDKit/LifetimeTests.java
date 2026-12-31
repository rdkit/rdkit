package org.RDKit;

import static org.junit.Assert.*;

import java.lang.ref.WeakReference;
import java.util.function.Function;

import org.junit.Test;

/*
 * Objects which point into a molecule have to keep the Java molecule alive,
 * otherwise the garbage collector frees the C++ memory they are reading.
 */
public class LifetimeTests extends GraphMolTest {

	private static final String SGROUP_MOL = String.join("\n",
			"", "  test", "",
			"  0  0  0  0  0  0  0  0  0  0999 V3000",
			"M  V30 BEGIN CTAB",
			"M  V30 COUNTS 3 2 1 0 0",
			"M  V30 BEGIN ATOM",
			"M  V30 1 C 0 0 0 0",
			"M  V30 2 C 1 0 0 0",
			"M  V30 3 O 2 0 0 0",
			"M  V30 END ATOM",
			"M  V30 BEGIN BOND",
			"M  V30 1 1 1 2",
			"M  V30 2 1 2 3",
			"M  V30 END BOND",
			"M  V30 BEGIN SGROUP",
			"M  V30 1 SUP 0 ATOMS=(2 2 3) XBONDS=(1 1) LABEL=X CSTATE=(4 1 1 0 0) SAP=(3 2 1 1)",
			"M  V30 END SGROUP",
			"M  V30 END CTAB",
			"M  END", "");

	private interface Accessor {
		Object get(RWMol mol);
	}

	private static class Held {
		Object child;
		WeakReference<RWMol> mol;
	}

	// The molecule goes out of scope here, only the child is returned
	private static Held take(Accessor accessor) {
		RWMol mol = RWMol.MolFromSmiles("C[C@H](F)Cl |&1:1|");
		mol.addConformer(new Conformer(mol.getNumAtoms()), true);
		return take(mol, accessor);
	}

	private static Held take(RWMol mol, Accessor accessor) {
		Held res = new Held();
		res.child = accessor.get(mol);
		res.mol = new WeakReference<RWMol>(mol);
		return res;
	}

	private static void collectGarbage() throws InterruptedException {
		WeakReference<Object> canary = new WeakReference<Object>(new Object());
		for (int i = 0; i < 10 && (i < 3 || canary.get() != null); i++) {
			System.gc();
			System.runFinalization();
			Thread.sleep(10);
		}
		assertNull("the garbage collector did not run", canary.get());
	}

	private static void check(String name, Accessor accessor) throws InterruptedException {
		check(name, take(accessor));
	}

	private static void check(String name, Held held) throws InterruptedException {
		collectGarbage();
		assertNotNull(name + " does not keep the molecule alive", held.mol.get());
		assertNotNull(held.child);
	}

	@Test
	public void testMoleculeIsReleased() throws Exception {
		Held held = take(mol -> Long.valueOf(mol.getNumAtoms()));
		collectGarbage();
		assertNull(held.mol.get());
	}

	@Test
	public void testAtomsAndBonds() throws Exception {
		check("getAtomWithIdx", mol -> mol.getAtomWithIdx(0));
		check("getBondWithIdx", mol -> mol.getBondWithIdx(0));
		check("getBondBetweenAtoms", mol -> mol.getBondBetweenAtoms(0, 1));
		check("getAtoms", mol -> mol.getAtoms());
		check("getAtoms.get", mol -> mol.getAtoms().get(0));
		check("getBonds", mol -> mol.getBonds());
		check("getBonds.get", mol -> mol.getBonds().get(0));
		check("getAtomNeighbors", mol -> mol.getAtomNeighbors(mol.getAtomWithIdx(1)).get(0));
		check("getAtomBonds", mol -> mol.getAtomBonds(mol.getAtomWithIdx(1)).get(0));
		check("Atom.getBonds", mol -> mol.getAtomWithIdx(1).getBonds().get(0));
		check("Bond.getBeginAtom", mol -> mol.getBondWithIdx(0).getBeginAtom());
		check("Bond.getEndAtom", mol -> mol.getBondWithIdx(0).getEndAtom());
		check("Bond.getOtherAtom", mol -> mol.getBondWithIdx(0).getOtherAtom(mol.getAtomWithIdx(0)));
		check("Bond.getStereoAtoms", mol -> mol.getBondWithIdx(0).getStereoAtoms());
		check("Atom.getOwningMol", mol -> mol.getAtomWithIdx(0).getOwningMol());
		check("Bond.getOwningMol", mol -> mol.getBondWithIdx(0).getOwningMol());
	}

	@Test
	public void testIterators() throws Exception {
		check("beginAtoms", mol -> mol.beginAtoms());
		check("AtomIterator.getAtom", mol -> mol.beginAtoms().getAtom());
		check("AtomIterator.next", mol -> mol.beginAtoms().next().getAtom());
		check("beginBonds", mol -> mol.beginBonds());
		check("BondIterator.getBond", mol -> mol.beginBonds().getBond());
		check("beginHeteros", mol -> mol.beginHeteros());
		check("endHeteros", mol -> mol.endHeteros());
		check("HeteroatomIterator.getAtom", mol -> mol.beginHeteros().getAtom());
		check("HeteroatomIterator.next", mol -> mol.beginHeteros().next().getAtom());
		check("beginQueryAtoms",
				mol -> mol.beginQueryAtoms(RDKFuncs.AtomNumEqualsQueryAtom(9)));
		check("QueryAtomIterator.getAtom",
				mol -> mol.beginQueryAtoms(RDKFuncs.AtomNumEqualsQueryAtom(9)).getAtom());
		check("endQueryAtoms", mol -> mol.endQueryAtoms());
		check("beginAromaticAtoms", takeBenzene(mol -> mol.beginAromaticAtoms()));
		check("endAromaticAtoms", takeBenzene(mol -> mol.endAromaticAtoms()));
		check("AromaticAtomIterator.getAtom",
				takeBenzene(mol -> mol.beginAromaticAtoms().getAtom()));
	}

	private static Held takeBenzene(Accessor accessor) {
		return take(RWMol.MolFromSmiles("c1ccccc1"), accessor);
	}

	private static Held takeSubstanceGroup(Accessor accessor) {
		return take(RWMol.MolFromMolBlock(SGROUP_MOL), accessor);
	}

	@Test
	public void testConstructedIterators() throws Exception {
		check("new AtomIterator", mol -> new AtomIterator(mol));
		check("new AtomIterator(pos)", mol -> new AtomIterator(mol, 1));
		check("copied AtomIterator", mol -> new AtomIterator(new AtomIterator(mol)));
		check("new BondIterator", mol -> new BondIterator(mol));
		check("new ConstBondIterator", mol -> new ConstBondIterator(mol));
		check("new HeteroatomIterator", mol -> new HeteroatomIterator(mol));
		check("new AromaticAtomIterator", mol -> new AromaticAtomIterator(mol));
		check("new QueryAtomIterator",
				mol -> new QueryAtomIterator(mol, RDKFuncs.AtomNumEqualsQueryAtom(9)));
		assertNull(new AtomIterator().swigKeepAlive);
	}

	@Test
	public void testIncrement() {
		RWMol mol = RWMol.MolFromSmiles("CNO");
		AtomIterator it = mol.beginAtoms();
		assertSame(it, it.next());
		assertEquals(7, it.getAtom().getAtomicNum());
		// the post-increment returns a copy with the old position
		AtomIterator old = it.next(0);
		assertNotSame(it, old);
		assertEquals(7, old.getAtom().getAtomicNum());
		assertEquals(8, it.getAtom().getAtomicNum());
		assertSame(it, it.prev());
		assertEquals(7, it.getAtom().getAtomicNum());
	}

	// Iterators returned by value are copies, which leak if the proxy doesn't own them
	@Test
	public void testIteratorsAreOwned() {
		RWMol mol = RWMol.MolFromSmiles("c1ccccc1O");
		assertTrue(mol.beginAtoms().swigCMemOwn);
		assertTrue(mol.endAtoms().swigCMemOwn);
		assertTrue(mol.beginAtoms().next(0).swigCMemOwn);
		assertTrue(mol.beginBonds().swigCMemOwn);
		assertTrue(mol.beginHeteros().swigCMemOwn);
		assertTrue(mol.beginAromaticAtoms().swigCMemOwn);
		assertTrue(mol.beginQueryAtoms(RDKFuncs.AtomNumEqualsQueryAtom(8)).swigCMemOwn);
	}

	// Objects refer to the molecule itself, not to all the objects on the way to it
	@Test
	public void testReferencesAreNotChained() {
		RWMol mol = RWMol.MolFromSmiles("C[C@H](F)Cl |&1:1|");
		Atom atom = mol.getAtomWithIdx(0);
		for (int i = 0; i < 10; i++) {
			atom = atom.getBonds().get(0).getOtherAtom(atom);
			assertSame(mol, atom.swigKeepAlive);
		}
		assertSame(mol, atom.getOwningMol().getAtomWithIdx(0).swigKeepAlive);
		assertSame(mol, mol.beginAtoms().next(0).next().getAtom().swigKeepAlive);
		assertSame(mol, mol.getStereoGroups().get(0).getAtoms().get(0).swigKeepAlive);
	}

	@Test
	public void testSubstanceGroups() throws Exception {
		check("getSubstanceGroupWithIdx",
				takeSubstanceGroup(mol -> RDKFuncs.getSubstanceGroupWithIdx(mol, 0)));
		check("SubstanceGroup.getOwningMol",
				takeSubstanceGroup(mol -> RDKFuncs.getSubstanceGroupWithIdx(mol, 0).getOwningMol()));
		check("SubstanceGroup.getAttachPoint",
				takeSubstanceGroup(mol -> RDKFuncs.getSubstanceGroupWithIdx(mol, 0).getAttachPoint(0)));
		check("SubstanceGroup.getCState",
				takeSubstanceGroup(mol -> RDKFuncs.getSubstanceGroupWithIdx(mol, 0).getCState(0)));
	}

	// Copies point into the same molecule as the original
	@Test
	public void testCopies() throws Exception {
		check("copied StereoGroup", mol -> new StereoGroup(mol.getStereoGroups().get(0)));
		check("copied StereoGroup.getAtoms",
				mol -> new StereoGroup(mol.getStereoGroups().get(0)).getAtoms().get(0));
		check("copied Conformer", mol -> new Conformer(mol.getConformer()));
		check("copied Conformer.getOwningMol",
				mol -> new Conformer(mol.getConformer()).getOwningMol());
		check("copied SubstanceGroup", takeSubstanceGroup(
				mol -> new SubstanceGroup(RDKFuncs.getSubstanceGroupWithIdx(mol, 0))));
		check("new StereoGroup", mol -> new StereoGroup(StereoGroupType.STEREO_OR,
				mol.getAtoms(), mol.getBonds()));
		check("new SubstanceGroup", mol -> new SubstanceGroup(mol, "SUP"));
	}

	// Copies own their members, so those have to keep the copy alive, not only the molecule
	private static <T> void checkMember(String name, RWMol mol, Function<RWMol, T> maker,
			Function<T, Object> accessor) throws InterruptedException {
		Object[] member = new Object[1];
		WeakReference<T> owner = takeMember(mol, maker, accessor, member);
		collectGarbage();
		assertNotNull(name + " does not keep its owner alive", owner.get());
		assertNotNull(member[0]);
	}

	private static <T> WeakReference<T> takeMember(RWMol mol, Function<RWMol, T> maker,
			Function<T, Object> accessor, Object[] member) {
		T owner = maker.apply(mol);
		member[0] = accessor.apply(owner);
		return new WeakReference<T>(owner);
	}

	@Test
	public void testMembersOfCopiedConformer() throws Exception {
		RWMol mol = RWMol.MolFromSmiles("CC");
		mol.addConformer(new Conformer(mol.getNumAtoms()), true);
		checkMember("Conformer.getAtomPos", mol, m -> new Conformer(m.getConformer()),
				conf -> conf.getAtomPos(0));
	}

	@Test
	public void testMembersOfConstructedStereoGroup() throws Exception {
		RWMol mol = RWMol.MolFromSmiles("C[C@H](F)Cl |&1:1|");
		checkMember("StereoGroup.getAtoms", mol,
				m -> new StereoGroup(m.getStereoGroups().get(0)), group -> group.getAtoms());
		checkMember("StereoGroup.getBonds", mol,
				m -> new StereoGroup(m.getStereoGroups().get(0)), group -> group.getBonds());
		checkMember("constructed StereoGroup.getAtoms", mol,
				m -> new StereoGroup(StereoGroupType.STEREO_OR, m.getAtoms(), m.getBonds()),
				group -> group.getAtoms());
	}

	@Test
	public void testMembersOfCopiedSubstanceGroup() throws Exception {
		RWMol mol = RWMol.MolFromMolBlock(SGROUP_MOL);
		checkMember("SubstanceGroup.getCState", mol,
				m -> new SubstanceGroup(RDKFuncs.getSubstanceGroupWithIdx(m, 0)),
				group -> group.getCState(0));
		checkMember("SubstanceGroup.getAttachPoint", mol,
				m -> new SubstanceGroup(RDKFuncs.getSubstanceGroupWithIdx(m, 0)),
				group -> group.getAttachPoint(0));
	}

	// A conformer added to a molecule belongs to it, so it has to refer to the molecule
	@Test
	public void testMembersOfAddedConformer() {
		RWMol mol = RWMol.MolFromSmiles("CC");
		Conformer conf = new Conformer(mol.getNumAtoms());
		assertSame(conf, conf.getAtomPos(0).swigKeepAlive);
		mol.addConformer(conf, true);
		assertSame(conf, conf.getAtomPos(0).swigKeepAlive);
		assertSame(mol, conf.swigKeepAlive);
	}

	private static Bond ownedBond(RWMol mol) {
		Bond bond = new Bond(Bond.BondType.DOUBLE);
		bond.setOwningMol(mol);
		return bond;
	}

	private static SubstanceGroup movedSubstanceGroup(RWMol mol) {
		SubstanceGroup group = new SubstanceGroup(RWMol.MolFromSmiles("CC"), "SUP");
		group.setOwningMol(mol);
		return group;
	}

	@Test
	public void testSetOwningMolOfBond() throws Exception {
		check("Bond.setOwningMol", mol -> ownedBond(mol));
		check("Bond.setOwningMol.getOwningMol", mol -> ownedBond(mol).getOwningMol());
		RWMol mol = RWMol.MolFromSmiles("CC");
		checkMember("Bond.getStereoAtoms", mol, m -> ownedBond(m), bond -> bond.getStereoAtoms());
		checkMember("Bond in a vector", mol, m -> ownedBond(m), bond -> {
			Bond_Vect bonds = new Bond_Vect();
			bonds.add(bond);
			return bonds;
		});
		// setting the same molecule again changes nothing
		Bond bond = mol.getBondWithIdx(0);
		bond.setOwningMol(mol);
		assertSame(mol, bond.swigKeepAlive);
	}

	@Test
	public void testSetOwningMolOfSubstanceGroup() throws Exception {
		check("SubstanceGroup.setOwningMol", mol -> movedSubstanceGroup(mol));
		check("SubstanceGroup.setOwningMol.getOwningMol",
				mol -> movedSubstanceGroup(mol).getOwningMol());
	}

	private static Atom_Vect atomVector(RWMol mol) {
		Atom_Vect res = new Atom_Vect();
		res.add(mol.getAtomWithIdx(0));
		return res;
	}

	private static Bond_Vect bondVector(RWMol mol) {
		Bond_Vect res = new Bond_Vect();
		res.add(mol.getBondWithIdx(0));
		return res;
	}

	private static StereoGroup_Vect stereoGroupVector(RWMol mol) {
		StereoGroup_Vect res = new StereoGroup_Vect();
		res.add(mol.getStereoGroups().get(0));
		return res;
	}

	@Test
	public void testAtomAndBondVectors() throws Exception {
		check("Atom_Vect.add", mol -> atomVector(mol));
		check("Atom_Vect.add.get", mol -> atomVector(mol).get(0));
		check("Atom_Vect.set", mol -> {
			Atom_Vect atoms = new Atom_Vect(1);
			atoms.set(0, mol.getAtomWithIdx(0));
			return atoms;
		});
		check("Bond_Vect.add", mol -> bondVector(mol));
		check("Bond_Vect.add.get", mol -> bondVector(mol).get(0));
		check("Const_Bond_Vect.add", mol -> {
			Const_Bond_Vect bonds = new Const_Bond_Vect();
			bonds.add(mol.getBondWithIdx(0));
			return bonds;
		});
		check("StereoGroup of an Atom_Vect", mol -> new StereoGroup(StereoGroupType.STEREO_OR,
				atomVector(mol), new Bond_Vect()));
		check("StereoGroup of a Bond_Vect", mol -> new StereoGroup(StereoGroupType.STEREO_OR,
				atomVector(RWMol.MolFromSmiles("CC")), bondVector(mol)));
	}

	@Test
	public void testStereoGroupVector() throws Exception {
		check("StereoGroup_Vect.add", mol -> stereoGroupVector(mol));
		check("StereoGroup_Vect.add.get", mol -> stereoGroupVector(mol).get(0));
		check("StereoGroup_Vect.add.get.getAtoms",
				mol -> stereoGroupVector(mol).get(0).getAtoms().get(0));
		check("StereoGroup_Vect.set", mol -> {
			StereoGroup_Vect groups = new StereoGroup_Vect(1);
			groups.set(0, mol.getStereoGroups().get(0));
			return groups;
		});
		// the vector contains copies
		checkMember("StereoGroup_Vect.get", RWMol.MolFromSmiles("C[C@H](F)Cl |&1:1|"),
				m -> stereoGroupVector(m), groups -> groups.get(0));
	}

	@Test
	public void testVectorOfSeveralOwners() throws Exception {
		Atom_Vect atoms = new Atom_Vect();
		Held[] held = new Held[3];
		for (int i = 0; i < held.length; i++) {
			held[i] = take(mol -> {
				atoms.add(mol.getAtomWithIdx(0));
				return "";
			});
		}
		Object[] member = new Object[1];
		WeakReference<Atom> atom = takeMember(null, m -> new Atom(7), a -> {
			atoms.add(a);
			return "";
		}, member);
		for (Held h : held) {
			check("Atom_Vect with several molecules", h);
		}
		assertNotNull("Atom_Vect does not keep a new atom alive", atom.get());
		assertEquals(7, atoms.get(3).getAtomicNum());
	}

	private static void checkReleased(String name, Held held) throws InterruptedException {
		collectGarbage();
		assertNull(name + " keeps the molecule alive", held.mol.get());
	}

	@Test
	public void testClearedVectorsReleaseMolecules() throws Exception {
		Atom_Vect atoms = new Atom_Vect();
		Bond_Vect bonds = new Bond_Vect();
		Const_Bond_Vect constBonds = new Const_Bond_Vect();
		Held added = take(mol -> {
			atoms.add(mol.getAtomWithIdx(0));
			bonds.add(mol.getBondWithIdx(0));
			constBonds.add(mol.getBondWithIdx(0));
			return "";
		});
		check("vectors", added);
		atoms.clear();
		bonds.clear();
		constBonds.clear();
		checkReleased("cleared vector", added);

		Held returned = take(mol -> {
			Atom_Vect res = mol.getAtoms();
			res.clear();
			return res;
		});
		checkReleased("cleared result of getAtoms", returned);

		// the vectors can be used again
		Held again = take(mol -> {
			atoms.add(mol.getAtomWithIdx(1));
			return "";
		});
		check("reused vector", again);
		assertEquals(1, atoms.get(0).getIdx());
	}

	@Test
	public void testReplacedElementsReleaseMolecules() throws Exception {
		Atom_Vect atoms = new Atom_Vect(2);
		Held kept = take(mol -> {
			atoms.set(1, mol.getAtomWithIdx(1));
			return "";
		});
		Held replaced = take(mol -> {
			atoms.set(0, mol.getAtomWithIdx(0));
			return "";
		});
		check("Atom_Vect.set", replaced);
		Held current = take(mol -> {
			atoms.set(0, mol.getAtomWithIdx(2));
			return "";
		});
		checkReleased("replaced element", replaced);
		check("other element", kept);
		check("new element", current);
		assertEquals(9, atoms.get(0).getAtomicNum());
		assertEquals(6, atoms.get(1).getAtomicNum());
	}

	// Elements which were taken from a vector don't depend on it any more
	@Test
	public void testElementsOutliveChangesOfVector() throws Exception {
		check("element of a cleared vector", mol -> {
			Atom_Vect atoms = atomVector(mol);
			Atom atom = atoms.get(0);
			atoms.clear();
			return atom;
		});
		check("replaced element", mol -> {
			Atom_Vect atoms = atomVector(mol);
			Atom atom = atoms.get(0);
			atoms.set(0, RWMol.MolFromSmiles("O").getAtomWithIdx(0));
			return atom;
		});
		check("element of a cleared result of getAtoms", mol -> {
			Atom_Vect atoms = mol.getAtoms();
			Atom atom = atoms.get(0);
			atoms.clear();
			return atom;
		});
		check("atom of a replaced StereoGroup", mol -> {
			StereoGroup_Vect groups = stereoGroupVector(mol);
			Atom atom = groups.get(0).getAtoms().get(0);
			groups.set(0, new StereoGroup());
			return atom;
		});
	}

	// A StereoGroup takes over the owners of the vectors it is constructed from. The vectors
	// can't be used after that, so this checks the owners without constructing a group
	@Test
	public void testOwnersOfVectorAreSnapshot() throws Exception {
		check("owners of a cleared vector", mol -> {
			Atom_Vect atoms = atomVector(mol);
			Object owners = atoms.swigAllOwners();
			atoms.clear();
			return owners;
		});
		check("owners of a vector with a replaced element", mol -> {
			Bond_Vect bonds = bondVector(mol);
			Object owners = bonds.swigAllOwners();
			bonds.set(0, RWMol.MolFromSmiles("CC").getBondWithIdx(0));
			return owners;
		});
	}

	// The references must not prevent the molecule from being released in the end
	@Test
	public void testSetOwnersAreReleased() throws Exception {
		Held bond = take(mol -> Boolean.valueOf(ownedBond(mol).hasOwningMol()));
		Held atoms = take(mol -> Long.valueOf(atomVector(mol).size()));
		collectGarbage();
		assertNull(bond.mol.get());
		assertNull(atoms.mol.get());
	}

	// Without a molecule there is nothing to keep alive
	@Test
	public void testCopiesWithoutMolecule() {
		Conformer conf = new Conformer(new Conformer(3));
		assertNull(conf.swigKeepAlive);
		assertFalse(conf.hasOwningMol());
		assertNull(new StereoGroup(new StereoGroup()).swigKeepAlive);
	}

	@Test
	public void testAddedConformer() throws Exception {
		check("addConformer", mol -> {
			Conformer conf = new Conformer(mol.getNumAtoms());
			mol.addConformer(conf, true);
			return conf;
		});
	}

	@Test
	public void testOtherMembers() throws Exception {
		check("replaceAtomWithQueryAtom",
				mol -> RDKFuncs.replaceAtomWithQueryAtom(mol, mol.getAtomWithIdx(0)));
		check("getConformer", mol -> mol.getConformer());
		check("Conformer.getAtomPos", mol -> mol.getConformer().getAtomPos(0));
		check("Conformer.getOwningMol", mol -> mol.getConformer().getOwningMol());
		check("getRingInfo", mol -> mol.getRingInfo());
		check("getStereoGroups", mol -> mol.getStereoGroups());
		check("getStereoGroups.get", mol -> mol.getStereoGroups().get(0));
		check("StereoGroup.getAtoms", mol -> mol.getStereoGroups().get(0).getAtoms().get(0));
	}

	public static void main(String args[]) {
		org.junit.runner.JUnitCore.main("org.RDKit.LifetimeTests");
	}
}
