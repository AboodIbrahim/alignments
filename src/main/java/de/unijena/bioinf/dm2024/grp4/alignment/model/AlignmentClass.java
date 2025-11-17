package de.unijena.bioinf.dm2024.grp4.alignment.model;
import de.unijena.bioinf.dm2024.grp03.sequence.model.*;

/**
 * Die AlignmentClass speichert alle wichtigen Komponenten eines Alignments
 * und prüft, dass keine Alignment-Axiome verletzt werden.
 *
 * @author Tomy Kufner
 */
public class AlignmentClass implements Alignment{
    private Sequence a;
    private Sequence b;
    private SequenceClass aStar;
    private SequenceClass bStar;
    //char gap;
    //char defaultGap = '-';
    /*
    public AlignmentClass(Sequence a, Sequence b, Sequence aStar, Sequence bStar)
    {
        init(a, b, aStar, bStar);
    }

    public AlignmentClass(Sequence a, Sequence b, Sequence aStar, Sequence bStar, char gap) { init(a, b, aStar, bStar, gap); }

    public AlignmentClass(String a, String b, String aStar, String bStar, char gap, String alphabet) { init(a, b, aStar, bStar, gap, alphabet); }


     */

    /**
     * Konstruiert das Alignment.
     * @param a Sequenz a als String
     * @param b Sequenz b als String
     * @param aStar Sequenz a mit eingefügten Gaps als String
     * @param bStar Sequenz b mit eingefügten Gaps als String
     * @param alphabet der AlphabetString von Sequenz a oder Sequenz b
     */
    public AlignmentClass(String a, String b, String aStar, String bStar, String alphabet) { init(a, b, aStar, bStar, alphabet); }

    /*
    public AlignmentClass(String a, String b, String aStar, String bStar) { init(a, b, aStar, bStar); }

    protected void init(String a, String b, String aStar, String bStar, char gap) { init(a, b, aStar, bStar, gap, ""); }

    protected void init(String a, String b, String aStar, String bStar) { init(a, b, aStar, bStar, defaultGap, ""); }

    */
    protected void init(String a, String b, String aStar, String bStar, String alphabet)
    {
        Sequence aSeq;
        Sequence bSeq;
        SequenceClass aStarSeq;
        SequenceClass bStarSeq;
        switch (alphabet) {
            case "AGTC":
                aSeq = new NucleotideSequence("a", a);
                bSeq = new NucleotideSequence("b", b);
                break;
            case "AGUC":
                aSeq = new NucleotideSequence("a", a, true);
                bSeq = new NucleotideSequence("b", b, true);
                break;
            case "ARNDCQEGHILKMFPSTWYV":
                aSeq = new AminoacidSequence("a", a);
                bSeq = new AminoacidSequence("b", b);
                break;
            case "":
                aSeq = new SequenceClass("a", a);
                bSeq = new SequenceClass("b", b);
                break;
            default:
                aSeq = new SequenceClass("a", a, alphabet);
                bSeq = new SequenceClass("b", b, alphabet);
        }
        aStarSeq = new SequenceClass("aStar", aStar, aSeq.getAlphabetString()+'-'+'*');
        bStarSeq = new SequenceClass("bStar", bStar, aSeq.getAlphabetString()+'-'+'*');
        init(aSeq, bSeq, aStarSeq, bStarSeq);
    }

    /*
    protected void init(String a, String b, String aStar, String bStar, String alphabet) { init(a, b, aStar, bStar, alphabet); }


    protected void init(Sequence a, Sequence b, Sequence aStar, Sequence bStar)
    {
        init(a, b, aStar, bStar, defaultGap);
    }

    */

    protected void init(Sequence a, Sequence b, SequenceClass aStar, SequenceClass bStar)
    {
        this.a = a;
        this.b = b;
        this.aStar = aStar;
        this.bStar = bStar;
        //this.gap = gap;
        /*
        String message = checkAlignmentAxioms();
        if (!message.equals("Success"))
            throw new InvalidSequenceException(message);
        */
    }

    private String checkAlignmentAxioms()
    {
        // equal lengths
        if (aStar.getText().length() != bStar.getText().length())
            return "aStar and bStar have to have the same lengths.";
        // alphabets
        if (!a.getAlphabetString().equals(b.getAlphabetString()))
            return "a and b have to have the same alphabets.";
        if (!(a.getAlphabetString()+'-').equals(aStar.getAlphabetString()))
            return "The alphabet of \"a\" must equal the alphabet of \"aStar\" + gap symbol.";
        if (!(b.getAlphabetString()+'-').equals(bStar.getAlphabetString()))
            return "The alphabet of \"b\" must equal the alphabet of \"bStar\" + gap symbol.";

        /*
        // remove all gaps

        if (!a.getText().equals(aStar.getText().replace(Character.toString(gap), "")) )
            return "\"aStar\" without gap symbols has to equal \"a\".";
        if (!b.getText().equals(bStar.getText().replace(Character.toString(gap), "")) )
            return "\"bStar\" without gap symbols has to equal \"b\".";
        */
        //check no gaps aligned
        for (int i = 0; i < aStar.getText().length(); i++) {
            if (aStar.charAt(i) == '-' && bStar.charAt(i) == '-')
                return "Gap symbols must not be aligned.";
        }

        return "Success";
    }


    public String getA() { return a.getText(); }
    public String getB() { return b.getText(); }
    public String getAStar() { return aStar.getText(); }
    public String getBStar() { return bStar.getText(); }
    public Sequence getASeq() { return a; }
    public Sequence getBSeq() { return b; }
    public Sequence getAStarSeq() { return aStar; }
    public Sequence getBStarSeq() { return bStar; }

    /*
    public double getCosts()
    {
        double costs = 0;
        for (int i = 0; i < aStar.getText().length(); i++)
        {
            costs += Metric(aStar.charAt(i), bStar.charAt(i));
        }
        return costs;
    }

    protected double Metric(char c1, char c2) {
        if (c1 == c2)
            return 0;
        else
            return 1;
    }
    */

}
