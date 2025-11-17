package de.unijena.bioinf.dm2024.grp4.alignment.algo;

import de.unijena.bioinf.dm2024.grp03.sequence.model.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.MethodSource;

import java.util.stream.Stream;

import static de.unijena.bioinf.dm2024.grp4.alignment.algo.RandomSequence.Type.Nucleotide;
import static org.junit.jupiter.api.Assertions.assertEquals;

public class NaiveLocalTest {
    static Stream<Arguments> getDefaultScorer() {
        return Stream.of(
                Arguments.of(new NucleotideSequence("",""), new NucleotideSequence("",""), true, 0),
                Arguments.of(new NucleotideSequence("",""), new NucleotideSequence("","AAAA"), true, 0),
                Arguments.of(new NucleotideSequence("","AAAA"), new NucleotideSequence("",""), true, 0),
                Arguments.of(new NucleotideSequence("","AAAA"), new NucleotideSequence("","AAAA"), true, 4),
                Arguments.of(new NucleotideSequence("","AGGA"), new NucleotideSequence("","GG"), true, 2),
                Arguments.of(new NucleotideSequence("","AGGA"), new NucleotideSequence("","AA"), true, 1),
                Arguments.of(new NucleotideSequence("","AGTCCTGA"), new NucleotideSequence("","GTCT"), true, 3),
                Arguments.of(new NucleotideSequence("","CGGGGGGC"), new NucleotideSequence("","GCG"), true, 2),
                Arguments.of(new NucleotideSequence( "","GCG"), new NucleotideSequence("","CGGGGGGC"), true, 2),
                Arguments.of(new NucleotideSequence("","AGTC"), new NucleotideSequence("","AGTAGTCAGTAGTC"), true, 4),
                Arguments.of(new AsciiSequence("", "abcdefghijkalmnop"), new AsciiSequence("", "aefh1z"), false, 2),
                Arguments.of(new AminoacidSequence("", "ARSTHHHHHHHHHHPILEFG"), new AminoacidSequence("", "HPIEG"), false, 3)
        );
    }

    @ParameterizedTest
    @MethodSource
    void getDefaultScorer(Sequence n1, Sequence n2, boolean matrix, int expected) {
        try {
            NaiveLocal nl;
            if (matrix)
                nl = new NaiveLocal(n1, n2, "./dataAlignments/Matrices/GAPCOSTLOCAL1");
            else
                nl = new NaiveLocal(n1, n2);
            System.out.println(nl.Align().getAStar() + "\n" + nl.Align().getBStar());
            assertEquals(expected, nl.getScore());
        } catch (InvalidSequenceException e) {System.err.println(e.getMessage());}
    }

    @Test
    void forFun() {
        Sequence s1;
        Sequence s2;
        RandomSequence rS = new RandomSequence();
        s1 = rS.randomize(Nucleotide, 10);
        s2 = rS.randomize(Nucleotide, 10);
        try {
            NaiveLocal nl = new NaiveLocal(s1, s2);
            System.out.println(s1.getText());
            System.out.println(s2.getText());
            System.out.println("Score: " + nl.getScore());
            System.out.println(nl.Align().getAStar() + "\n" + nl.Align().getBStar());
        } catch (InvalidSequenceException e) {System.err.println(e.getMessage());}
    }
}
