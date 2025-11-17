package de.unijena.bioinf.dm2024.grp4.alignment.algo;
import de.unijena.bioinf.dm2024.grp03.sequence.model.InvalidSequenceException;
import de.unijena.bioinf.dm2024.grp03.sequence.model.Sequence;
import de.unijena.bioinf.dm2024.grp4.alignment.model.Alignment;

/**
 * Vorlage für Aligner-Algorithmen.
 *
 * @author Jonas Eichelkraut
 */

public abstract class AlignerClass implements Aligner{

    private final Sequence a;
    private final Sequence b;
    private Alignment alignment;

    /**
     * Konstruiert einen Aligner, wenn keine der Sequenzen a oder b null ist und sie die gleiche Klasse haben.
     * @param a ist eine Sequenz
     * @param b ist auch eine Sequenz
     */
    public AlignerClass(Sequence a, Sequence b) {
        if (a == null || b == null) {
            throw new InvalidSequenceException("Sequences must not be null!");
        } else if (a.getClass().equals(b.getClass())) {
            this.a = a;
            this.b = b;
        } else throw new InvalidSequenceException("Sequences are not of the same class!");
    }

    public Sequence getASeq() { return a; }
    public Sequence getBSeq() { return b; }
    public void setAlignment(Alignment alignment) { this.alignment = alignment; }
    public Alignment Align() { return alignment; }
    public abstract double getScore();
}
