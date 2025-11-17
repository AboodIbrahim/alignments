package de.unijena.bioinf.dm2024.grp4.alignment.algo;

import de.unijena.bioinf.dm2024.grp03.sequence.model.AminoacidSequence;
import de.unijena.bioinf.dm2024.grp03.sequence.model.AsciiSequence;
import de.unijena.bioinf.dm2024.grp03.sequence.model.NucleotideSequence;
import de.unijena.bioinf.dm2024.grp03.sequence.model.Sequence;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.MethodSource;

import java.util.stream.Stream;

import static org.junit.jupiter.api.Assertions.*;

class NeedlemanWunschLinearTest {

    static Stream<Arguments> getScore() {
        return Stream.of(
                Arguments.of(new NucleotideSequence("",""), new NucleotideSequence("",""), true, 0),
                Arguments.of(new NucleotideSequence("",""), new NucleotideSequence("","AAAA"), true, -4),
                //Arguments.of(new NucleotideSequence("","AAAA"), new NucleotideSequence("",""), true, -4),
                Arguments.of(new NucleotideSequence("","AAAA"), new NucleotideSequence("","AAAA"), true, 4),
                Arguments.of(new NucleotideSequence("","AGGA"), new NucleotideSequence("","GG"), true, 0),
                Arguments.of(new NucleotideSequence("","AGGA"), new NucleotideSequence("","AA"), true, 0),
                Arguments.of(new NucleotideSequence("","AGTCCTGA"), new NucleotideSequence("","GTCT"), true, 0),
                Arguments.of(new NucleotideSequence("","CGGGGGGC"), new NucleotideSequence("","GCG"), true, 0),
                Arguments.of(new NucleotideSequence( "","GCG"), new NucleotideSequence("","CGGGGGGC"), true, -4),
                Arguments.of(new NucleotideSequence("","AGTC"), new NucleotideSequence("","AGTAGTCAGTAGTC"), true, -6),
                Arguments.of(new AsciiSequence("", "abcdefghijkalmnop"), new AsciiSequence("", "aefh1z"), false, -9),
                Arguments.of(new AminoacidSequence("", "ARSTHHHHHHHHHHPILEFG"), new AminoacidSequence("", "HPIEG"), false, -10)
        );
    }

    @ParameterizedTest
    @MethodSource
    void getScore(Sequence s1, Sequence s2, boolean matrix, int expected){
        NeedlemanWunschLinear nwl;
        if (matrix)
            nwl = new NeedlemanWunschLinear(s1, s2, "./dataAlignments/Matrices/GAPCOSTLOCAL1");
        else
            nwl = new NeedlemanWunschLinear(s1, s2);

        assertEquals(expected, nwl.getScore());
    }

}