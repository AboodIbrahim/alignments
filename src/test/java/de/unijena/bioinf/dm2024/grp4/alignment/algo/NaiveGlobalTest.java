package de.unijena.bioinf.dm2024.grp4.alignment.algo;

import org.junit.jupiter.api.Test;
import de.unijena.bioinf.dm2024.grp03.sequence.model.*;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.MethodSource;

import java.util.stream.Stream;

import static org.junit.jupiter.api.Assertions.assertEquals;

public class NaiveGlobalTest {

    static Stream<Arguments> getScorer() {
        return Stream.of(
                Arguments.of(new NucleotideSequence("",""), new NucleotideSequence("",""), true, 0),
                Arguments.of(new NucleotideSequence("",""), new NucleotideSequence("","AAAA"), true, 4),
                Arguments.of(new NucleotideSequence("","AAAA"), new NucleotideSequence("",""), true, 4),
                Arguments.of(new NucleotideSequence("","AAAA"), new NucleotideSequence("","AAAA"), true, 0),
                Arguments.of(new NucleotideSequence("","AGGA"), new NucleotideSequence("","GG"), true, 2),
                Arguments.of(new NucleotideSequence("","AGGA"), new NucleotideSequence("","AA"), true, 2),
                Arguments.of(new NucleotideSequence("","AGTCCTGA"), new NucleotideSequence("","GTCT"), true, 4),
                Arguments.of(new NucleotideSequence("","CGGGGGGC"), new NucleotideSequence("","GCG"), true, 6),
                Arguments.of(new NucleotideSequence( "","GCG"), new NucleotideSequence("","CGGGGGGC"), true, 6),
                Arguments.of(new NucleotideSequence("","AGTC"), new NucleotideSequence("","AGTAGTCAGTAGTC"), true, 10),
                Arguments.of(new AsciiSequence("", "abcdefghijkalmnop"), new AsciiSequence("", "aefh1z"), false, 13),
                Arguments.of(new AminoacidSequence("", "ARSTHHHHHHHHHHPILEFG"), new AminoacidSequence("", "HPIEG"), false, 15)
        );
    }

    @ParameterizedTest
    @MethodSource
    void getScorer(Sequence n1, Sequence n2, boolean matrix, int expected) {
        try {
            NaiveGlobal ng;
            if (matrix)
                ng = new NaiveGlobal(n1, n2, "./dataAlignments/Matrices/GAPCOST1");
            else
                ng = new NaiveGlobal(n1, n2);
            assertEquals(expected, ng.getScore());
            System.out.println(ng.Align().getAStar() + "\n" + ng.Align().getBStar());
        } catch (InvalidSequenceException e) {System.err.println(e.getMessage());}
    }

    @Test
    void reverse() {
        NaiveGlobal ng = new NaiveGlobal(new NucleotideSequence("tmp", "AAAA"), new NucleotideSequence("tmp", "AAAA"));
        System.out.println(ng.reverse("ABCD"));
    }
}
