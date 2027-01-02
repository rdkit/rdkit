//
//  Copyright (C) 2026 Greg Landrum and other RDKit contributors
//
//   @@ All Rights Reserved @@
//  This file is part of the RDKit.
//  The contents are covered by the terms of the BSD license
//  which is included in the file license.txt, found at the root
//  of the RDKit source tree.
//
package org.RDKit;

import static org.junit.Assert.*;
import org.junit.Test;

public class GeneralizedSubstructTests extends GraphMolTest {

    private boolean defaultSearch(RWMol query, String targetSmiles) {
        ExtendedQueryMol xqm = RDKFuncs.createExtendedQueryMol(query);
        RWMol target = RWMol.MolFromSmiles(targetSmiles);
        boolean matched = xqm.getSubstructMatches(target).size() > 0;
        xqm.delete();
        // the params overload has the same defaults
        ExtendedQueryMolParams params = new ExtendedQueryMolParams();
        xqm = RDKFuncs.createExtendedQueryMol(query, params);
        assertEquals(matched, xqm.getSubstructMatches(target).size() > 0);
        xqm.delete();
        params.delete();
        target.delete();
        return matched;
    }

    @Test
    public void testCreateExtendedQueryMolDefaults() {
        // query (CXSMILES), target, expected
        String[][] cases = {
            {"OC* |$;;ARY$|", "OCc1ccccc1", "true"},   // generic group
            {"OC* |$;;ARY$|", "OCc1ccccn1", "false"},
            {"* |$ALK$|", "CCCC", "true"},
            {"* |$ALK$|", "C1CCCC1", "false"},
            {"NCC=O |LN:1:1.3|", "NCCCC=O", "true"},   // link node
            {"NCC=O |LN:1:1.3|", "NCCCCCC=O", "false"},
            {"Cl*.c1ccccc1 |m:1:2.3.4.5.6.7|", "Clc1ccccc1", "true"},  // position variation
            {"Cl*.c1ccccc1 |m:1:2.3.4.5.6.7|", "Brc1ccccc1", "false"},
            {"C[C@H](O)CC |o1:1|", "C[C@H](O)CC |o1:1|", "true"},  // enhanced stereo
            {"C[C@H](O)CC |&1:1|", "C[C@@H](O)CC |o1:1|", "false"},
        };
        for (String[] c : cases) {
            boolean expected = Boolean.parseBoolean(c[2]);
            RWMol smilesQuery = RWMol.MolFromSmiles(c[0]);
            assertEquals(c[0] + " / " + c[1], expected, defaultSearch(smilesQuery, c[1]));
            smilesQuery.delete();
            RWMol smartsQuery = RWMol.MolFromSmarts(c[0]);
            assertEquals(c[0] + " / " + c[1] + " (SMARTS)", expected,
                         defaultSearch(smartsQuery, c[1]));
            smartsQuery.delete();
        }
    }

    @Test
    public void testExtendedQueryMolParams() {
        ExtendedQueryMolParams params = new ExtendedQueryMolParams();
        assertTrue(params.getDoEnumeration());
        assertTrue(params.getDoTautomers());
        assertTrue(params.getSetGenericQueriesFromProps());
        assertTrue(params.getAdjustQueryProperties());
        assertTrue(params.getAdjustQueryParameters().getMakeDummiesQueries());
        assertFalse(params.getAdjustQueryParameters().getAdjustDegree());

        // nested parameters are modified in place
        params.getAdjustQueryParameters().setMakeDummiesQueries(false);
        assertFalse(params.getAdjustQueryParameters().getMakeDummiesQueries());

        // the params control the conversion: the link node is only enumerated
        // when doEnumeration is set
        RWMol query = RWMol.MolFromSmiles("NCC=O |LN:1:1.3|");
        RWMol target = RWMol.MolFromSmiles("NCCCC=O");
        ExtendedQueryMolParams ps = new ExtendedQueryMolParams();
        ExtendedQueryMol xqm = RDKFuncs.createExtendedQueryMol(query, ps);
        assertEquals(1, xqm.getSubstructMatches(target).size());
        xqm.delete();
        ps.setDoEnumeration(false);
        xqm = RDKFuncs.createExtendedQueryMol(query, ps);
        assertEquals(0, xqm.getSubstructMatches(target).size());
        xqm.delete();
        // the same with the other overload
        xqm = RDKFuncs.createExtendedQueryMol(query, false);
        assertEquals(0, xqm.getSubstructMatches(target).size());
        xqm.delete();
        ps.delete();
        params.delete();
        query.delete();
        target.delete();
    }

    public static void main(String args[]) {
        org.junit.runner.JUnitCore.main("org.RDKit.GeneralizedSubstructTests");
    }
}
