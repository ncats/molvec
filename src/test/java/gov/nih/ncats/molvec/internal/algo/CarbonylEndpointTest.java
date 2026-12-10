package gov.nih.ncats.molvec.internal.algo;

import gov.nih.ncats.molvec.internal.util.ConnectionTable;
import org.junit.Test;

import java.awt.geom.Point2D;

import static org.junit.Assert.*;

public class CarbonylEndpointTest {
    private ConnectionTable carbonylWithExtraEndpoint(double x, double y, boolean charged) {
        ConnectionTable table = new ConnectionTable();
        table.addNode(new Point2D.Double(0, 0));
        table.addNode(new Point2D.Double(0, -30)).setSymbol("O").setCharge(charged ? 1 : 0);
        table.addNode(new Point2D.Double(-26, 15));
        table.addNode(new Point2D.Double(26, 15));
        table.addNode(new Point2D.Double(x, y));
        table.addEdge(0, 1, 2);
        table.addEdge(0, 2, 1);
        table.addEdge(0, 3, 1);
        table.addEdge(1, 4, 1);
        return table;
    }

    @Test
    public void removesOnlyTheDanglingDuplicate() {
        ConnectionTable table = carbonylWithExtraEndpoint(2, 1, false);
        ConnectionTable.Node carbonyl = table.getNodes().get(0);
        StructureImageExtractor.removeDuplicateCarbonylEndpoints(table);
        assertEquals(4, table.getNodes().size());
        assertEquals(3, table.getEdges().size());
        assertSame(carbonyl, table.getNodes().get(0));
        assertEquals(2, table.getNodes().get(1).getValanceTotal());
    }

    @Test
    public void preservesChargedOxygen() {
        ConnectionTable table = carbonylWithExtraEndpoint(2, 1, true);
        StructureImageExtractor.removeDuplicateCarbonylEndpoints(table);
        assertEquals(5, table.getNodes().size());
        assertEquals(4, table.getEdges().size());
    }

    @Test
    public void preservesDistinctEndpoints() {
        ConnectionTable table = carbonylWithExtraEndpoint(26, -45, false);
        StructureImageExtractor.removeDuplicateCarbonylEndpoints(table);
        assertEquals(5, table.getNodes().size());
        assertEquals(4, table.getEdges().size());
    }

    @Test
    public void preservesConnectedCarbon() {
        ConnectionTable table = carbonylWithExtraEndpoint(2, 1, false);
        table.addNode(new Point2D.Double(30, 0));
        table.addEdge(4, 5, 1);
        StructureImageExtractor.removeDuplicateCarbonylEndpoints(table);
        assertEquals(6, table.getNodes().size());
        assertEquals(5, table.getEdges().size());
    }
}
