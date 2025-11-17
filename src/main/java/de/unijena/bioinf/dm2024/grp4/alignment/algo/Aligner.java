package de.unijena.bioinf.dm2024.grp4.alignment.algo;
import de.unijena.bioinf.dm2024.grp4.alignment.model.Alignment;

/**
 * Definiert Funktionen für Aligner.
 *
 * @author Jonas Eichelkraut
 */
public interface Aligner {

    /**
     * Align() muss laut Aufgabenstellung jeder Aligner haben.
     * @return AlignmentClass, definiert in alignment.algo.model.AlignmentClass
     */
    Alignment Align();

    /**
     * getScore() muss laut Aufgabenstellung jeder Aligner haben.
     * @return gibt die Wertung eines Alignments aus.
     * Im Falle von lokalen Alignments ist das die Ähnlichkeit,
     * bei globalen Alignments die Distanz.
     */
    double getScore();
}
