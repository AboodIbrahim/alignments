package de.unijena.bioinf.dm2024.grp4.alignment.model;
import de.unijena.bioinf.dm2024.grp03.sequence.model.*;

/**
 * Definiert Funktionen, die ein Alignment aus zwei Sequenzen haben muss.
 *
 * @author Jonas Eichelkraut
 */
public interface Alignment {
    String getA();
    String getB();
    String getAStar();
    String getBStar();
    Sequence getASeq();
    Sequence getBSeq();
    Sequence getAStarSeq();
    Sequence getBStarSeq();
    //double getCosts();

}
