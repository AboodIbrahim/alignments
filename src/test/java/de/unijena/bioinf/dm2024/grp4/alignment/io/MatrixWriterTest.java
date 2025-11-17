package de.unijena.bioinf.dm2024.grp4.alignment.io;

import org.junit.jupiter.api.Test;

public class MatrixWriterTest {
    @Test
    void testWriting() {
        Matrix matrix = new Matrix("./dataAlignments/Matrices/GAPCOST1");
        matrix.saveAtPath("./dataAlignments/Matrices/test");
    }
}
