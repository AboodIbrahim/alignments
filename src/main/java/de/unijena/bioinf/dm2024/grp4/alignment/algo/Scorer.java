package de.unijena.bioinf.dm2024.grp4.alignment.algo;
import de.unijena.bioinf.dm2024.grp4.alignment.io.Matrix;
import java.util.HashMap;

/**
 * Die Scorer Klasse nutzt eine Matrix und eine Hashmap, um zwei Character miteinander zu vergleichen.
 *
 * @author Jonas Eichelkraut
 */
public class Scorer {
    public Matrix matrix;
    HashMap<Character, Integer> index = new HashMap<>();

    /**
     * Konstruiert einen Scorer, der zuerst eine Matrixdatei ausliest.
     * Danach indexed er das Matrix-Alphabet und speichert es in einer HashMap.
     * @param path ist der Pfad zu der Matrixdatei
     */
    public Scorer(String path){
        matrix = new Matrix(path);
        fillIndex();
    }

    private void fillIndex(){
        for (int i = 0; i < matrix.getAlphabet().length(); i++)
            index.put(matrix.getAlphabet().charAt(i), i);
    }

    /**
     * Sucht nach den Keys zu Character a und b in der HashMap und gibt den
     * dazugehörigen Score aus der Matrixdatei aus.
     * @param a ist ein Character
     * @param b ist auch ein Character
     * @return Score aus der Matrixdatei, wenn a und b aligned werden
     */
    public int score(char a, char b) {
        return matrix.getScore(index.get(a),index.get(b));
    }
}
