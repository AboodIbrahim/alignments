package de.unijena.bioinf.dm2024.grp4.alignment.algo;
import de.unijena.bioinf.dm2024.grp03.sequence.model.InvalidSequenceException;
import de.unijena.bioinf.dm2024.grp03.sequence.model.Sequence;
import de.unijena.bioinf.dm2024.grp4.alignment.model.AlignmentClass;

/**
 * Führt einen naiven, lokalen Aligner-Algorithmus aus.
 */
public class NaiveLocal extends AlignerClass {
    private int score = Integer.MIN_VALUE;
    private Scorer scorer;

    private boolean defaulting = false;
    private final int gapCost = -1;
    private final int match = 1;
    private final int mismatch = -1;
    private char gap = '-';

    /**
     * Konstruiert einen naiven lokalen Aligner, der a und b aligniert
     * und statt einer Scoringmatrix die Werte gapCost, match und mismatch nutzt.
     * @param a ist eine Sequenz
     * @param b ist auch eine Sequenz
     * @throws InvalidSequenceException wird geworfen, wenn a oder b null ist,
     * oder sie nicht die gleiche Klasse sind.
     */
    public NaiveLocal(Sequence a, Sequence b) throws InvalidSequenceException {
        super(a, b);
        defaulting = true;
        int tmp = calculateAlignment(getASeq().getText().length()-1, getBSeq().getText().length()-1, "", "");
    }

    /**
     * Konstruiert einen naiven, lokalen Aligner, der a und b aligniert
     * und als Scoringmatrix eine vorgegebene Datei nutzt.
     * @param a ist eine Sequenz
     * @param b ist auch eine Sequenz
     * @param path Pfad der vorgegebenen Scoringmatrix
     * @throws InvalidSequenceException wird geworfen, wenn a oder b null ist,
     * oder sie nicht die gleiche Klasse sind.
     */
    public NaiveLocal(Sequence a, Sequence b, String path) throws InvalidSequenceException {
        super(a, b);
        scorer = new Scorer(path);
        this.gap = scorer.matrix.getAlphabet().charAt(scorer.matrix.getAlphabet().length()-1);
        int tmp = calculateAlignment(getASeq().getText().length()-1, getBSeq().getText().length()-1, "", "");
    }


    private int calculateAlignment(int i, int j, String a, String b) {
        if (i == -1 && j == -1) {
            int sum = 0;
            if (sum > score) {
                score = sum;
                setAlignment(new AlignmentClass(getASeq().getText(), getBSeq().getText(), a, b, getASeq().getAlphabetString()));
            }
            for (int l=0;l<a.length();l++) {
                sum = 0;
                for (int k=l;k<a.length();k++) {
                    if (defaulting)
                        sum += scorer(a.charAt(k), b.charAt(k));
                    else
                        sum += scorer(a.charAt(k), b.charAt(k));
                    if (sum > score) {
                        score = sum;
                        setAlignment(new AlignmentClass(getASeq().getText(), getBSeq().getText(), reverse(a.substring(l,k+1)), reverse(b.substring(l,k+1)), getASeq().getAlphabetString()));
                    }
                }
            }
            return 0;
        }
        else if (i == -1) {
            if (defaulting)
                return gapCost + calculateAlignment(i, j-1, a+gap, b+getBSeq().getText().charAt(j));
            else
                return scorer(gap, getBSeq().getText().charAt(j)) + calculateAlignment(i, j-1, a+gap, b+getBSeq().getText().charAt(j));
        }
        else if (j == -1) {
            if (defaulting)
                return gapCost + calculateAlignment(i-1, j, a+getASeq().getText().charAt(i), b+gap);
            else
                return scorer(getASeq().getText().charAt(i), gap) + calculateAlignment(i-1, j, a+getASeq().getText().charAt(i), b+gap);
        }
        else
            return maxThree(scorer(getASeq().getText().charAt(i), getBSeq().getText().charAt(j)) + calculateAlignment(i-1, j-1, a+getASeq().getText().charAt(i), b+getBSeq().getText().charAt(j)),
                    scorer(getASeq().getText().charAt(i), gap) + calculateAlignment(i-1, j, a+getASeq().getText().charAt(i), b+gap),
                    scorer(gap, getBSeq().getText().charAt(j)) + calculateAlignment(i, j-1, a+gap, b+getBSeq().getText().charAt(j)));
    }


    private int scorer(char c1, char c2) {
        if (!defaulting)
            return scorer.score(c1, c2);
        else
            if (c1 == c2) return match;
            else if (c1 == gap || c2 == gap) return gapCost;
            else return mismatch;
    }

    private int maxThree(int a, int b, int c) {
        if (a >= b && a >= c) return a;
        else if (b >= a && b >= c) return b;
        else return c;
    }

    /**
     * Reversiert einen gegebenen String. Diese Funktion ist nötig, da 'calculateAlignment()' (der naiven Algorithmen)
     * mit den letzten Buchstaben in a und b anfängt und sich zum Anfang vorarbeitet. Dadurch sind die Strings aStar
     * und bStar (die Sequenzen mit eingefügten Gaps) verkehrt herum und müssen reversiert werden.
     * @param s ist String, der reversiert werden soll
     * @return der reversierte String von s
     */
    public String reverse(String s) {
        StringBuilder reversed = new StringBuilder();
        for (int i=1;i<=s.length();i++) {
            reversed.append(s.charAt(s.length() - i));
        }
        return reversed.toString();
    }

    public double getScore() { return score;}
}

