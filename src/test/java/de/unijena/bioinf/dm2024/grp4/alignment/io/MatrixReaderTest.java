package de.unijena.bioinf.dm2024.grp4.alignment.io;

import org.junit.jupiter.api.Test;

public class MatrixReaderTest {
    @Test
    void testReading() {
        Matrix matrix = new Matrix("./dataAlignments/Matrices/GAPCOST1");
        System.out.println(matrix.prettyMatrix());
    }
}
