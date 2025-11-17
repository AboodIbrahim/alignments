package de.unijena.bioinf.dm2024.grp4.alignment.algo.aufgaben;

import de.unijena.bioinf.dm2024.grp03.sequence.model.InvalidSequenceException;
import de.unijena.bioinf.dm2024.grp03.sequence.model.Sequence;
import de.unijena.bioinf.dm2024.grp4.alignment.algo.*;

import static de.unijena.bioinf.dm2024.grp4.alignment.algo.RandomSequence.Type.*;
import static org.junit.jupiter.api.Assertions.assertEquals;

import org.junit.jupiter.api.Test;

public class aufgabe2 {

    @Test
    void nr2(){
        RandomSequence rs1 = new RandomSequence();
        RandomSequence rs2 = new RandomSequence();
        Sequence s1 =rs1.randomize(RandomSequence.Type.Protein, 100);
        Sequence s2= rs2.randomize(RandomSequence.Type.Protein, 10);


        SmithWaterman sw = new SmithWaterman(s1, s2);
        SmithWaterman swl = new SmithWaterman(s1, s2, true);


        System.out.println(s1.getText());
        System.out.println(s2.getText());
        System.out.println(sw.Align().getAStar() + "\n" + sw.Align().getBStar()+ "\n" + sw.getScore());
        assertEquals(sw.getScore(), swl.getScore());
    }


    @Test
    void nr3() {
        RandomSequence rs = new RandomSequence();
        Sequence s1 = rs.randomize(Nucleotide, 10);
        Sequence s2 = rs.randomize(Nucleotide, 10);

        NaiveLocal nl = new NaiveLocal(s1, s2);
        System.out.println(nl.Align().getAStar() + "\n" + nl.Align().getBStar());

        SmithWaterman smw = new SmithWaterman(s1, s2);
        System.out.println(smw.Align().getAStar() + "\n" + smw.Align().getBStar());
    }


    @Test
    void nr4(){
        RandomSequence rs1 = new RandomSequence();
        RandomSequence rs2 = new RandomSequence();

        Sequence s1 =rs1.randomize(RandomSequence.Type.Protein, 100);
        Sequence s2= rs2.randomize(RandomSequence.Type.Protein, 10);

        NeedlemanWunsch nw = new NeedlemanWunsch(s1, s2);
        NeedlemanWunschLinear nwl = new NeedlemanWunschLinear(s1, s2);

        System.out.println(nw.Align().getAStar() + "\n" + nw.Align().getBStar()+ "\n" + nw.getScore());

        assertEquals(nw.getScore(), nwl.getScore());
    }


    @Test
    void nr5() {
        Sequence s1;
        Sequence s2;
        RandomSequence rS = new RandomSequence();
        s1 = rS.randomize(Nucleotide, 20);
        s2 = rS.randomize(Nucleotide, 8);
        try {
            NaiveGlobal ng = new NaiveGlobal(s1, s2);
            System.out.println("Score: " + ng.getScore());
            System.out.println(ng.Align().getAStar() + "\n" + ng.Align().getBStar());
        } catch (InvalidSequenceException e) {System.err.println(e.getMessage());}

        NeedlemanWunsch nw = new NeedlemanWunsch(s1, s2);
        System.out.println(nw.getScore());
        System.out.println(nw.Align().getAStar() + "\n" + nw.Align().getBStar());
    }
}
