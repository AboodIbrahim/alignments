package de.unijena.bioinf.dm2024.grp4.alignment.io;
import java.io.*;
import java.util.ArrayList;
import java.util.Scanner;

/**
 * Die Matrix Klasse ermöglicht das Ein-/ und Auslesen von Matrixdateien die den gleichen Normen unterliegen
 * wie PAM und BLOSUM Matrixdateien:
 * Zuerst beliebig viele Kommentare, beginnend mit '#'
 * Danach das Alphabet horizontal mit etwas Abstand.
 * Danach das Alphabet vertikal, gefolgt von allen Scores, wenn diese Charaktere aligned werden.
 * zB.:
 *
 *      # Testing file to use simple GapCost with Nucleotide Alignments
 *        A G T C -
 *      A 0 1 1 1 1
 *      G 1 0 1 1 1
 *      T 1 1 0 1 1
 *      C 1 1 1 0 1
 *      - 1 1 1 1 9
 *
 * @author Jonas Eichelkraut
 */
public class Matrix {
    private int [][] matrix = null;
    private final ArrayList<String> comments = new ArrayList<>();
    private int longestString = Integer.MIN_VALUE;
    private String alphabet;

    /**
     * Konstruiert eine Matrix, die in einer Matrixdatei gespeichert ist.
     * @param path der Pfad zur Matrixdatei
     */
    public Matrix(String path) {
        try {
            File file = new File(path);
            Scanner scanner = new Scanner(file);
            int i = 0;
            int j = 0;

            while (scanner.hasNextLine()) {
                String line = scanner.nextLine();
                if (line.charAt(0) == '#') {
                    comments.add(line);
                } else {
                    alphabet = line.replaceAll(" ", "");
                    matrix = new int[alphabet.length()][alphabet.length()];
                    break;
                }
            }

            while (scanner.hasNextLine()){
                String line = scanner.nextLine();
                String[] tmp = line.replaceAll("[^-?0-9]+", " ").trim().split(" ");
                for (var t:tmp) {
                    if (!t.isEmpty()) {
                        try {
                            if (t.length() > longestString)
                                longestString = t.length();
                            matrix[i][j] = Integer.parseInt(t);
                            j++;
                        } catch (NumberFormatException e) {}
                    }
                }
                j = 0;
                i++;
            }
            scanner.close();
        } catch (FileNotFoundException e) {System.err.println(e.getMessage());}
    }

    /**
     * Zwischen allen Einträgen der Matrixdatei sind unregelmäßige Abstände. Vor dem Speichern dieser Matrix muss
     * der String, der diese enthält, etwas aufgeräumt werden.
     * @return die Matrix als String in einer leserlichen Formatierung
     */
    public String prettyMatrix(){
        try {
            String tmp = " ";
            for (int l = 0; l < alphabet.length(); l++) {
                for (int n = 0; n < longestString; n++)
                    tmp += " ";
                tmp += alphabet.charAt(l);
            }
            tmp += "\n";
            for (int i = 0; i < alphabet.length(); i++) {
                tmp += alphabet.charAt(i);
                for (int j = 0; j < alphabet.length(); j++) {
                    String helper = matrix[i][j] + "";
                    for (int k = 0; k <= longestString-helper.length(); k++) tmp += " ";
                    tmp += matrix[i][j];
                }
                tmp += "\n";
            }
            return tmp;
        } catch (NullPointerException e) {System.err.println(e.getMessage());}
        return "";
    }

    /**
     * Speichert die angepasste Matrix in einer Matrixdatei am gegebenen Pfad
     * @param path Pfad der Matrixdatei
     */
    public void saveAtPath(String path) {
        File file = new File(path);
        try {
            if (file.createNewFile()) {
                FileWriter fw = new FileWriter(file, true);
                if (file.canWrite()) {
                    try {
                      for (var c:comments) {
                          fw.write(c + "\n");
                      }
                      fw.write(prettyMatrix());
                      fw.close();
                    } catch (NullPointerException e) {System.err.println(e.getMessage()); file.delete();}
                }
            }
        } catch (IOException e) {System.err.println(e.getMessage());}
    }

    public String getAlphabet() { return alphabet; }
    public int getScore(int a, int b) { return matrix[a][b]; }
}
