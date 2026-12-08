package gov.nih.ncats.molvec.internal.algo;

import gov.nih.ncats.molvec.internal.util.ConnectionTable;
import org.junit.Test;

import java.io.File;
import java.nio.file.Files;

import static org.junit.Assert.assertTrue;

public class ThiopheneRegressionTest {
    private File image() throws Exception {
        return new File(getClass().getResource("/moleculeTest/WW7M25GYY4.png").toURI());
    }

    @Test
    public void preservesThiopheneFromFile() throws Exception {
        assertThiophene(new StructureImageExtractor(image()).getCtab());
    }

    @Test
    public void preservesThiopheneFromBytes() throws Exception {
        assertThiophene(new StructureImageExtractor(Files.readAllBytes(image().toPath())).getCtab());
    }

    private void assertThiophene(ConnectionTable table) {
        assertTrue("Expected a five-membered thiophene with two double bonds and one side chain",
                table.getRings().stream().anyMatch(r -> r.size() == 5
                        && r.getNodes().stream().filter(n -> "S".equals(n.getSymbol())).count() == 1
                        && r.getNodes().stream().filter(n -> "C".equals(n.getSymbol())).count() == 4
                        && r.getEdges().stream().filter(e -> e.getOrder() == 2).count() == 2
                        && r.getEdges().stream().filter(e -> e.getOrder() == 1).count() == 3
                        && r.getNodes().stream().filter(n -> n.getEdgeCount() == 2).count() == 4
                        && r.getNodes().stream().filter(n -> "C".equals(n.getSymbol())
                                && n.getEdgeCount() == 3).count() == 1));
    }
}
