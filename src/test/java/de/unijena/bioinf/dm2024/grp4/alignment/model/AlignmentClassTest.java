package de.unijena.bioinf.dm2024.grp4.alignment.model;

import org.junit.jupiter.api.Test;
import de.unijena.bioinf.dm2024.grp03.sequence.model.*;

import static org.junit.jupiter.api.Assertions.*;

class AlignmentClassTest {

    String alphabet = "ACGT";
    String aStr = "AGGCT";
    String bStr = "GCTA";
    String aStarStr = "AGGCT-";
    String bStarStr = "-G-CTA";



    @Test
    void testAlignmentConstructorCorrect()
    {
        Alignment alignment = new AlignmentClass(aStr, bStr, aStarStr, bStarStr, alphabet);
        assertEquals(aStr, alignment.getA());
    }


    @Test
    void testAlignmentConstructorAlignedGapsError()
    {
        assertThrows(InvalidSequenceException.class, () -> { Alignment alignment = new AlignmentClass(aStr, bStr, "AGGC-T-", "-G-C-TA", alphabet); },
            "Gap symbols must not be aligned.");
    }

    @Test
    void testAlignmentConstructorLengthError()
    {
        assertThrows(InvalidSequenceException.class, () -> { Alignment alignment = new AlignmentClass(aStr, bStr, "AGGC-T-", bStarStr, alphabet); },
                "aStar and bStar have to have the same lengths.");
    }

    /*
    @Test
    void testAlignmentConstructorProjectionError()
    {
        assertThrows(InvalidSequenceException.class, () -> { Alignment alignment = new AlignmentClass(aStr, bStr, "AAGCT-", bStarStr, alphabet); },
                "\"aStar\" without gap symbols has to equal \"a\".");
    }

     */
}