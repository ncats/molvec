package gov.nih.ncats.molvec.internal.algo;

import gov.nih.ncats.molvec.internal.util.ConnectionTable;
import gov.nih.ncats.molvec.internal.util.GeomUtil.ShapeWrapper;
import org.junit.Test;

import java.awt.geom.Point2D;
import java.awt.geom.Rectangle2D;
import java.util.Collections;
import java.util.List;

import static org.junit.Assert.*;

public class HashMarkTriangleTest {
    private ConnectionTable fragment(boolean dashed) {
        ConnectionTable table=new ConnectionTable();
        for(double[] p:new double[][]{{0,0},{36,21},{20,18},{26,8},{-36,-21},{0,-50},{36,63}})
            table.addNode(new Point2D.Double(p[0],p[1]));
        table.getNodes().get(1).setSymbol("O");
        table.addEdge(0,1,1).setDashed(dashed);
        table.addEdge(0,2,1);
        table.addEdge(0,3,1);
        table.addEdge(0,4,1);
        table.addEdge(0,5,1);
        table.addEdge(2,3,1);
        table.addEdge(2,1,1); // A hash endpoint was also attached to oxygen.
        table.addEdge(1,6,1);
        return table;
    }

    private List<ShapeWrapper> strokes() {
        return Collections.singletonList(ShapeWrapper.of(new Rectangle2D.Double(17,5,12,16)));
    }

    @Test
    public void removesHashTriangleIncludingItsExtraOxygenAttachment() {
        ConnectionTable table=fragment(true);
        StructureImageExtractor.removeHashMarkTriangles(table,strokes());
        assertEquals(5,table.getNodes().size());
        assertEquals(4,table.getEdges().size());
        assertEquals(2,table.getNodes().stream().filter(n->"O".equals(n.getSymbol())).findFirst().get().getEdgeCount());
        assertEquals(1,table.getEdges().stream().filter(ConnectionTable.Edge::getDashed).count());
    }

    @Test
    public void preservesASeparateBranchOutsideTheDashedBond() {
        ConnectionTable table=fragment(true);
        table.addNode(new Point2D.Double(60,8));
        table.addEdge(3,7,1);
        StructureImageExtractor.removeHashMarkTriangles(table,strokes());
        assertEquals(8,table.getNodes().size());
    }

    @Test
    public void requiresIndependentlyRecognizedHashStrokes() {
        ConnectionTable table=fragment(true);
        StructureImageExtractor.removeHashMarkTriangles(table,Collections.emptyList());
        assertEquals(7,table.getNodes().size());
    }

    @Test
    public void preservesTriangleWithoutADashedBond() {
        ConnectionTable table=fragment(false);
        StructureImageExtractor.removeHashMarkTriangles(table,strokes());
        assertEquals(7,table.getNodes().size());
    }
}
