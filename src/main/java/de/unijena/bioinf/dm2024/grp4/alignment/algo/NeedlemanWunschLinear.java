package de.unijena.bioinf.dm2024.grp4.alignment.algo;

import de.unijena.bioinf.dm2024.grp03.sequence.model.InvalidSequenceException;
import de.unijena.bioinf.dm2024.grp03.sequence.model.Sequence;

/**
 * Führt einen Needleman-Wunsch Aligner-Algorithmus mit linearem Speicher durch.
 *
 * @author Abdalla Abdalla
 */
public class NeedlemanWunschLinear extends AlignerClass{

    private boolean defaulting = false;
    private final int penalty = -1;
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

    public NeedlemanWunschLinear(Sequence s1, Sequence s2) throws InvalidSequenceException{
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

    public NeedlemanWunschLinear(Sequence s1, Sequence s2, String path) throws InvalidSequenceException {
        super(s1, s2);
        scorer = new Scorer(path);
        this.gap = scorer.matrix.getAlphabet().charAt(scorer.matrix.getAlphabet().length()-1);
        calculateAlignment(s1, s2);
    }


    private int calculateAlignment(Sequence a, Sequence b) {
        int m = a.getText().length();
        int n = b.getText().length();

        int[] dp = new int[n + 1];
        dp[0] = 0;
        for (int j = 1; j <= n; j++) {
            if (defaulting)
                dp[j] = j * penalty;
            else
                dp[j] = dp[j-1] + scorer.score(gap, b.getText().charAt(j-1));
        }

        for (int i = 1; i <= m; i++) {
            int previous = dp[0];
            if (defaulting)
                dp[0] = i * penalty;
            else
                dp[0] = scorer.score(a.getText().charAt(i-1), gap);

            for (int j = 1; j <= n; j++) {
                int temp = dp[j];
                int scoreDiagonal;
                int scoreUp;
                int scoreLeft;

                if (defaulting) {
                    scoreDiagonal = previous + ((a.charAt(i - 1) == b.charAt(j - 1)) ? 1 : penalty);
                    scoreUp = dp[j] + penalty;     // Einfügen
                    scoreLeft = dp[j - 1] + penalty; // Löschen
                }
                else {
                    scoreDiagonal = previous + scorer.score(a.getText().charAt(i-1), b.getText().charAt(j-1));
                    scoreUp = dp[j] + scorer.score(gap, b.getText().charAt(j-1));     // Einfügen
                    scoreLeft = dp[j - 1] + scorer.score(a.getText().charAt(i-1), gap); // Löschen
                }

                dp[j] = Math.max(scoreDiagonal, Math.max(scoreUp, scoreLeft));


                previous = temp;
            }
        }
        /*
        for (int i = 0; i <= n; i++) {
            System.out.print(dp[i]+"  ");
        }
        System.out.println();

         */
        setScore(dp[n]);
        return dp[n];
    }

    public void setScore(int score){
        this.score= score;
    }

    public double getScore(){
        return this.score;
    }

}
