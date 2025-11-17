package de.unijena.bioinf.dm2024.grp4.alignment.algo.aufgaben;

import de.unijena.bioinf.dm2024.grp03.exactsearch.io.Fasta;
import de.unijena.bioinf.dm2024.grp03.sequence.model.AminoacidSequence;
import de.unijena.bioinf.dm2024.grp03.sequence.model.Sequence;
import de.unijena.bioinf.dm2024.grp4.alignment.algo.NeedlemanWunsch;
import de.unijena.bioinf.dm2024.grp4.alignment.algo.RandomSequence;
import static de.unijena.bioinf.dm2024.grp4.alignment.algo.RandomSequence.Type.*;
import org.junit.jupiter.api.Test;

import java.io.File;

public class aufgabe3 {

    @Test
    public void createSequences() {
        RandomSequence rs = new RandomSequence();
        for (int i = 1; i <= 100; i++){
            Fasta fasta = new Fasta(">" + i + "", rs.randomize(Nucleotide, i).getText());
            fasta.saveAtPath("./RS/v1_" + i + ".fasta");
            fasta = new Fasta(">" + i + "", rs.randomize(Nucleotide, i).getText());
            fasta.saveAtPath("./RS/v2_" + i + ".fasta");

        }
    }
}
