package de.unijena.bioinf.dm2024.grp4.alignment.algo;

import de.unijena.bioinf.dm2024.grp03.sequence.model.InvalidSequenceException;
import de.unijena.bioinf.dm2024.grp03.sequence.model.Sequence;
import de.unijena.bioinf.dm2024.grp4.alignment.model.AlignmentClass;

/**
 * Führt einen Needleman-Wunsch Aligner-Algorithmus mit quadratischem Speicher durch.
 *
 * @author Abdalla Abdalla
 */


public class NeedlemanWunsch extends AlignerClass {

    private boolean defaulting = false;
    private final int gapCost = -1;
    private final int match = 1;
    private final int mismatch = -1;
    private char gap = '-';

    private int score;
    private Scorer scorer;

    /**
     * Konstruiert einen Needleman-Wunsch Alignment, der s1 und s2 aligniert
     * und statt einer Scoringmatrix die Werte gapCost, match und mismatch nutzt.
     * @param s1 ist erste Sequenz
     * @param s2 ist zweite Sequenz
     * @throws InvalidSequenceException wird geworfen, wenn s1 oder s2 null ist,
     * oder sie nicht vom gleichen Typ sind.
     */
    public NeedlemanWunsch(Sequence s1, Sequence s2) throws InvalidSequenceException {
        super(s1,s2);
        defaulting = true;
        calculateAlignment(s1, s2);
    }

    /**
     * Konstruiert einen Needleman-Wunsch Alignment, der s1 und s2 aligniert
     * und als Scoringmatrix eine gegebene Scoringmatrix nutzt.
     * @param s1 ist eine Sequenz
     * @param s2 ist auch eine Sequenz
     * @param path Pfad der vorgegebenen Scoringmatrix
     * @throws InvalidSequenceException wird geworfen, wenn s1 oder s2 null ist,
     * oder sie nicht vom gleichen Typ sind.
     */

    public NeedlemanWunsch(Sequence s1, Sequence s2, String path) throws InvalidSequenceException {
        super(s1,s2);
        scorer = new Scorer(path);
        this.gap = scorer.matrix.getAlphabet().charAt(scorer.matrix.getAlphabet().length()-1);
        calculateAlignment(s1, s2);
    }

    private int[][] fillMatrix(Sequence s1, Sequence s2){
        int[][] matrix = new int[s1.getText().length()+1][s2.getText().length()+1];
        matrix[0][0] = 0;

        for (int i = 1; i <= s1.getText().length(); i++)
            if (defaulting)
                matrix[i][0] = gapCost * i;
            else
                matrix[i][0] = scorer(s1.getText().charAt(i-1), gap) + matrix[i-1][0];
        for (int i = 1; i <= s2.getText().length(); i++)
            if (defaulting)
                matrix[0][i] = gapCost * i;
            else
                matrix[0][i] = scorer(s2.getText().charAt(i-1), gap) + matrix[0][i-1];

        for (int i = 1; i <= s1.getText().length(); i++) {
            for (int j = 1; j <= s2.getText().length(); j++) {
                matrix[i][j] = Math.max(matrix[i-1][j-1] + scorer(s1.getText().charAt(i-1), s2.getText().charAt(j-1)),
                                        Math.max(matrix[i-1][j] + gapCost,
                                                 matrix[i][j-1] + gapCost));
            }
        }
        setScore(matrix[s1.getText().length()][s2.getText().length()]);
        return matrix;
    }

    private void calculateAlignment(Sequence s1, Sequence s2){
        int[][] matrix= fillMatrix(s1, s2);
        StringBuilder s1Star= new StringBuilder();
        StringBuilder s2Star= new StringBuilder();

        int i = s1.getText().length();
        int j = s2.getText().length();
        while (i>=0 || j>=0){
            if (i>0 && j>0 && matrix[i][j]==matrix[i-1][j-1] + scorer(s1.getText().charAt(i-1), s2.getText().charAt(j-1))){
                s1Star.append(s1.getText().charAt(i-1));
                s2Star.append(s2.getText().charAt(j-1));
                i--;
                j--;
            }
            else if (i>0 && matrix[i][j]==matrix[i-1][j] + gapCost){
                s1Star.append(s1.getText().charAt(i-1));
                s2Star.append(gap);
                i--;
            }
            else if (j > 0) {
                s2Star.append(s2.getText().charAt(j-1));
                s1Star.append(gap);
                j--;
            }
            else break;
        }
        while (i>0){
            s1Star.append(s1.getText().charAt(i-1));
            s2Star.append(gap);
            i--;
        }

        while (j>0){
            s2Star.append(s2.getText().charAt(j-1));
            s1Star.append(gap);
            j--;
        }

        s2Star.reverse();
        s1Star.reverse();

        setAlignment(new AlignmentClass(s1.getText(), s2.getText(), s1Star.toString(), s2Star.toString(), s1.getAlphabetString()));
    }

    private int scorer(char c1, char c2) {
        if (!defaulting)
            return scorer.score(c1, c2);
        else
            if (c1 == gap || c2 == gap) return gapCost;
            else if (c1 == c2) return match;
            else return mismatch;
    }


    public void setScore(int score){
        this.score= score;
    }
    public double getScore() {
        return this.score;
    }
}