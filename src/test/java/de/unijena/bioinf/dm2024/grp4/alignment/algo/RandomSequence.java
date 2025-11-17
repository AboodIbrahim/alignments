package de.unijena.bioinf.dm2024.grp4.alignment.algo;
import de.unijena.bioinf.dm2024.grp03.sequence.model.*;


public class RandomSequence {

    public enum Type {
        Ascii,
        Nucleotide,
        Protein
    }

    public RandomSequence() {}

    public Sequence randomize(Type t, int length) {
        return switch (t) {
            case Ascii -> {
                AsciiSequence aS = new AsciiSequence("tmp", "");
                yield new AsciiSequence("tmp", calculate(aS.getAlphabetString(), length));
            }
            case Nucleotide -> {
                NucleotideSequence nS = new NucleotideSequence("tmp", "");
                yield new NucleotideSequence("tmp", calculate(nS.getAlphabetString(), length));
            }
            case Protein -> {
                AminoacidSequence pS = new AminoacidSequence("tmp", "");
                yield new AminoacidSequence("tmp", calculate(pS.getAlphabetString(), length));
            }
        };
    }

    private String calculate(String alphabet, int length) {
        String s = "";
        for (int i=0;i<length;i++)
            s += alphabet.charAt((int) (alphabet.length() * Math.random()));
        return s;
    }
}
