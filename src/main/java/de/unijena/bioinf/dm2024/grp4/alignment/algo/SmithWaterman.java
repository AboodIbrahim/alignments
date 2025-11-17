package de.unijena.bioinf.dm2024.grp4.alignment.algo;

import de.unijena.bioinf.dm2024.grp03.sequence.model.InvalidSequenceException;
import de.unijena.bioinf.dm2024.grp03.sequence.model.Sequence;
import de.unijena.bioinf.dm2024.grp4.alignment.model.AlignmentClass;

/**
 * Führt einen Smith-Waterman Aligner-Algorithmus mit quadratischem und linearem Speicher durch.
 *
 * @author Abdalla Abdalla
 */


public class SmithWaterman extends AlignerClass {
    private int score;
    private Scorer scorer;

    private boolean defaulting = false;
    private final int match = 1;
    private final int mismatch = -1;
    private final int gapCost = -1;

    private char gap = '-';

    private final int stop = 0;
    private final int left = 1;
    private final int up = 2;
    private final int diagonal = 3;


    /**
     * Konstruiert einen Smith-Waterman Alignment mit quadratischem speicher, der a und b aligniert
     * und statt einer Scoringmatrix die Werte gapCost, match und mismatch nutzt.
     * @param a ist erste Sequenz
     * @param b ist zweite Sequenz
     * @throws InvalidSequenceException wird geworfen, wenn a oder b null ist,
     * oder sie nicht vom gleichen Typ sind.
     */

    public SmithWaterman(Sequence a, Sequence b) throws InvalidSequenceException{
        super(a, b);
        defaulting = true;
        calculateAlignment(a, b);
    }

    /**
     * Konstruiert einen Smith-Waterman Alignment mit quadratischem speicher, der a und b aligniert
     * und als Scoringmatrix eine gegebene Scoringmatrix nutzt.
     * @param a ist eine Sequenz
     * @param b ist auch eine Sequenz
     * @param path Pfad der vorgegebenen Scoringmatrix
     * @throws InvalidSequenceException wird geworfen, wenn a oder b null ist,
     * oder sie nicht vom gleichen Typ sind.
     */
    public SmithWaterman(Sequence a, Sequence b, String path) throws InvalidSequenceException{
        super(a, b);
        scorer = new Scorer(path);
        this.gap = scorer.matrix.getAlphabet().charAt(scorer.matrix.getAlphabet().length()-1);
        calculateAlignment(a, b);
    }


    /**
     * Konstruiert einen Needleman-Wunsch Alignment mit linearem Speicher, der a und b aligniert
     * und statt einer Scoringmatrix die Werte gapCost, match und mismatch nutzt.
     * @param a ist erste Sequenz
     * @param b ist zweite Sequenz
     * @param linear für linearem Speichergebrauch
     * @throws InvalidSequenceException wird geworfen, wenn a oder b null ist,
     * oder sie nicht vom gleichen Typ sind.
     */

    public SmithWaterman(Sequence a, Sequence b, boolean linear) throws InvalidSequenceException{
        super(a,b);
        defaulting = true;
        setScore(calculateAlignmentLinear(a, b));
    }


    /**
     * Konstruiert einen Needleman-Wunsch Alignment mit linearem Speicher, der a und b aligniert
     * und als Scoringmatrix eine gegebene Scoringmatrix nutzt.
     * @param a ist eine Sequenz
     * @param b ist auch eine Sequenz
     * @param linear für linearem Speichergebrauch
     * @param path Pfad der vorgegebenen Scoringmatrix
     * @throws InvalidSequenceException wird geworfen, wenn a oder b null ist,
     * oder sie nicht vom gleichen Typ sind.
     */

    public SmithWaterman(Sequence a, Sequence b, boolean linear, String path) throws InvalidSequenceException{
        super(a,b);
        scorer = new Scorer(path);
        this.gap = scorer.matrix.getAlphabet().charAt(scorer.matrix.getAlphabet().length()-1);
        setScore(calculateAlignmentLinear(a,b));
    }


    private void calculateAlignment(Sequence a, Sequence b) {
        int row = a.getText().length() + 1;
        int col = b.getText().length() + 1;

        int[][] matrix = new int[row][col];
        int[][] tracingMatrix = new int[row][col];

        int maxScore = -1;
        int[] maxIndex = new int[]{-1, -1};

        for (int i = 1; i < row; i++) {
            for (int j = 1; j < col; j++) {
                int matchValue;
                int diagonalScore;
                int horizontalScore;
                int verticalScore;
                if (defaulting) {
                    matchValue = (a.charAt(i - 1) == b.charAt(j - 1)) ? match : mismatch;
                    verticalScore = matrix[i - 1][j] + gapCost;
                    horizontalScore = matrix[i][j - 1] + gapCost;
                } else {
                    matchValue = scorer.score(a.charAt(i - 1), b.charAt(j - 1));
                    verticalScore = matrix[i - 1][j] + scorer.score(a.charAt(i - 1), gap);
                    horizontalScore = matrix[i][j - 1] + scorer.score(gap, b.charAt(j - 1));
                }
                diagonalScore = matrix[i - 1][j - 1] + matchValue;


                matrix[i][j] = Math.max(0, Math.max(diagonalScore, Math.max(verticalScore, horizontalScore)));

                if (matrix[i][j] == 0) {
                    tracingMatrix[i][j] = stop;
                } else if (matrix[i][j] == horizontalScore) {
                    tracingMatrix[i][j] = left;
                } else if (matrix[i][j] == verticalScore) {
                    tracingMatrix[i][j] = up;
                } else if (matrix[i][j] == diagonalScore) {
                    tracingMatrix[i][j] = diagonal;
                }

                // Track the max score
                if (matrix[i][j] >= maxScore) {
                    maxIndex[0] = i;
                    maxIndex[1] = j;
                    maxScore = matrix[i][j];
                    setScore(maxScore);
                }
            }
        }


        StringBuilder aStar = new StringBuilder();
        StringBuilder bStar = new StringBuilder();
        int maxI = maxIndex[0];
        int maxJ = maxIndex[1];


        while (tracingMatrix[maxI][maxJ] != stop) {
            if (tracingMatrix[maxI][maxJ] == diagonal) {
                aStar.append(a.charAt(maxI - 1));
                bStar.append(b.charAt(maxJ - 1));
                maxI--;
                maxJ--;
            } else if (tracingMatrix[maxI][maxJ] == up) {
                aStar.append(a.charAt(maxI - 1));
                bStar.append(gap);
                maxI--;
            } else if (tracingMatrix[maxI][maxJ] == left) {
                aStar.append(gap);
                bStar.append(b.charAt(maxJ - 1));
                maxJ--;
            }
        }

        aStar.reverse();
        bStar.reverse();

        setAlignment(new AlignmentClass(a.getText(), b.getText(), aStar.toString(), bStar.toString(), a.getAlphabetString()));
    }


    private int calculateAlignmentLinear(Sequence s1, Sequence s2) {
        int n = s1.getText().length();
        int m = s2.getText().length();

        // Zwei Zeilen für die dynamische Programmierung
        int[] prevRow = new int[m + 1];
        int[] currentRow = new int[m + 1];

        int maxScore = -1;

        for (int i = 1; i <= n; i++) {
            int diagonal = 0; // Hilfsvariable für schräg oben
            for (int j = 1; j <= m; j++) {
                int checkMatch = (s1.charAt(i - 1) == s2.charAt(j - 1)) ? match : mismatch;

                int diagonalScore = diagonal + checkMatch;
                int upScore = prevRow[j] + gapCost;
                int leftScore = currentRow[j - 1] + gapCost;

                diagonal = prevRow[j];

                currentRow[j] = Math.max(0, Math.max(diagonalScore, Math.max(upScore, leftScore)));

                maxScore = Math.max(maxScore, currentRow[j]);
            }

            int[] temp = prevRow;
            prevRow = currentRow;
            currentRow = temp;
        }

        return maxScore;
    }


    public void setScore(int score) {
        this.score = score;
    }

    public double getScore() {
        return score;
    }
}

