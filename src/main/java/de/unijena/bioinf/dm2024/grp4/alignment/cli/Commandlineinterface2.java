package de.unijena.bioinf.dm2024.grp4.alignment.cli;

import de.unijena.bioinf.dm2024.grp03.sequence.model.AminoacidSequence;
import de.unijena.bioinf.dm2024.grp03.sequence.model.AsciiSequence;
import de.unijena.bioinf.dm2024.grp03.sequence.model.NucleotideSequence;
import de.unijena.bioinf.dm2024.grp03.sequence.model.Sequence;
import de.unijena.bioinf.dm2024.grp4.alignment.algo.*;

import picocli.CommandLine;

import picocli.CommandLine;
import picocli.CommandLine.Command;
import picocli.CommandLine.ArgGroup;
import picocli.CommandLine.Option;
import picocli.CommandLine.Parameters;

import java.io.*;
import java.util.Arrays;
import java.util.concurrent.Callable;

import static java.lang.String.valueOf;
@Command(name = "alignment", mixinStandardHelpOptions = true, version = "1.0",
        description = "alignments")
public class Commandlineinterface2 implements Callable<String> {


    @ArgGroup(exclusive = true, multiplicity = "1")
    private ArgU u;

    static class ArgU {
        @Option(names = "-ut", required = true, description = "u text")
        String utext;
        @Option(names = "-up", required = true, description = "u path")
        String upath;
    }

    @ArgGroup(exclusive = true, multiplicity = "1")
    private ArgV v;

    static class ArgV {
        @Option(names = "-vt", required = true, description = "u text")
        String vtext;
        @Option(names = "-vp", required = true, description = "u path")
        String vpath;
    }


    @ArgGroup(exclusive = true, multiplicity = "1")
    private Sequencetype seq;

    static class Sequencetype {
        @Option(names = "-dna", required = true, description = "u text")
        boolean dna;
        @Option(names = "-rna", required = true, description = "u path")
        boolean rna;
        @Option(names = "-ascii", required = true, description = "u path")
        boolean ascii;
    }

    @ArgGroup(exclusive = true, multiplicity = "1")
    private ArgAl al;

    static class ArgAl {
        @Option(names = "-nw", required = true, description = "needlemann-wunsch")
        boolean nw;
        @Option(names = "-sw", required = true, description = "smith-waterman")
        boolean sw;
        @Option(names = "-ng", required = true, description = "naive global")
        boolean ng;
        @Option(names = "-nl", required = true, description = "naive local")
        boolean nl;

    }



    @Option(names = "-ot", description = "terminaloutput")
    boolean ot;


    @Option(names = "-op", description = "filepathoutput")
    String op;


    @Option(names = "-m", description = "substitionmatrix path")
    private String m;



    public String call() throws Exception {

        String textu = "";
        String textv = "";
        Sequence s1;
        Sequence s2;


try {
    if (u != null) {
        if (u.utext != null) {
            textu = u.utext;
        } else if (u.upath != null) {
            textu = read(u.upath);
        }
    } else {
        throw new Exception("String u error");
    }
    if (v != null) {
        if (v.vtext != null) {
            textv = v.vtext;
        } else if (v.vpath != null) {
            textv = read(v.vpath);
        }
    } else {
        throw new Exception("String v error");
    }
}catch(Exception e){
    System.err.println(e.getMessage());
}

        if(seq.dna){
            s1 = new NucleotideSequence("", textu);
            s2 = new NucleotideSequence("", textv);
        } else if (seq.rna) {
            s1 = new AminoacidSequence("", textu);
            s2 = new AminoacidSequence("", textv);
        } else if (seq.ascii) {
            s1 = new AsciiSequence("", textu);
            s2 = new AsciiSequence("", textv);
        }else {
            s1 = new AsciiSequence("", textu);
            s2 = new AsciiSequence("", textv);
        }
        AlignerClass align = null;

        try {
    if (m != null) {
        if (al.nw) {
            align = new NeedlemanWunsch(s1, s2, m);
        } else if (al.sw) {
     //       align = new SmithWaterman(s1, s2, m);
        } else if (al.ng) {
            align = new NaiveGlobal(s1, s2, m);
        } else if (al.nl) {
            align = new NaiveLocal(s1, s2, m);

        } else {
            throw new Exception("argument error");
        }
    } else {
        if (al.nw) {
            align = new NeedlemanWunsch(s1, s2);
        } else if (al.sw) {
            align = new SmithWaterman(s1, s2);
        } else if (al.ng) {
            align = new NaiveGlobal(s1, s2);
        } else if (al.nl) {
            align = new NaiveLocal(s1, s2);
        } else {
            throw new Exception("argument error");
        }
    }
}catch (Exception e){
    System.err.println(e.getMessage());
}
        if(ot){
            System.out.println(align.Align().getAStar() + "\n" + align.Align().getBStar() + "\n" + "Score: " + align.getScore());
        }
        if(op != null){
            write(op, align);
        }




        return "";
    }

    protected static String read(String s) throws IOException {
        File f = new File(s);
        String text ="";
        if (f.isFile() && !f.isDirectory()) {

            FileReader fileReader = new FileReader(f);
            BufferedReader reader = new BufferedReader(fileReader);
            String line = reader.readLine();

            if (checkHeader(line)) {
                line = reader.readLine();
            }

            boolean check = true;
            while (check) {
                //check
                if (line.charAt(0) == ';') {
                    line = reader.readLine();
                } else {
                    check = false;
                }
            }
            //sequence
            while( line != null ) {
                text = text.concat(line.toUpperCase().replace(" ", ""));
                line = reader.readLine();
            }

            reader.close();


            return text;
        }
        return text;
    }

    protected static void write(String path, AlignerClass align) throws Exception {
       try {
           File f = new File(path);
           if (f.exists() && !f.isDirectory()) {
               throw new Exception("File already exists");
           } else {
               BufferedWriter writer = new BufferedWriter(new FileWriter(f));

               //sequence
               int i = 0;
               while(align.getASeq().getText().length() > i*80) {
                   if(align.getASeq().getText().length() <= (i+1)*80) {
                       writer.write(align.getASeq().getText(),80*i,align.getASeq().getText().length()-80*i);
                       writer.newLine();
                   }else {
                       writer.write(align.getASeq().getText(),80*i, 80);
                       writer.newLine();
                   }
                   i++;
               }

               writer.newLine();
               writer.newLine();
               i = 0;
               while(align.getBSeq().getText().length() > i*80) {
                   if(align.getBSeq().getText().length() <= (i+1)*80) {
                       writer.write(align.getBSeq().getText(),80*i,align.getBSeq().getText().length()-80*i);
                       writer.newLine();
                   }else {
                       writer.write(align.getBSeq().getText(),80*i, 80);
                       writer.newLine();
                   }
                   i++;
               }

               writer.newLine();
               writer.newLine();

               writer.write(align.Align().getAStar());
               writer.newLine();
               writer.write(align.Align().getBStar());
               writer.newLine();
               writer.write((int) align.getScore());
               writer.newLine();

               writer.close();
           }
       }catch(Exception e) {
           System.err.println(e.getMessage());
       }


    }

    public static boolean checkHeader(String header) {
        if(header.charAt(0) == '>'){
            return true;
        }
        return false;
    }

    public static void main(String[] args) {
        int exitCode = new CommandLine(new Commandlineinterface2()).execute(args);
        System.exit(exitCode);
    }}