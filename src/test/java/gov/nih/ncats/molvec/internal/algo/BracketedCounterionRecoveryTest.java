package gov.nih.ncats.molvec.internal.algo;

import gov.nih.ncats.molvec.internal.image.Bitmap;
import gov.nih.ncats.molvec.internal.util.ConnectionTable;
import gov.nih.ncats.molvec.internal.util.GeomUtil.ShapeWrapper;
import org.junit.Test;

import java.awt.geom.Point2D;
import java.awt.geom.Rectangle2D;
import java.util.*;

import static org.junit.Assert.*;

public class BracketedCounterionRecoveryTest {
    private ConnectionTable recognize(char count, boolean bracket, boolean plus) {
        ConnectionTable table=new ConnectionTable();
        table.addNode(new Point2D.Double(100,100));
        table.addNode(new Point2D.Double(130,100));
        table.addEdge(0,1,1);
        ShapeWrapper sodium=ShapeWrapper.of(new Rectangle2D.Double(10,10,24,30));
        ShapeWrapper digit=ShapeWrapper.of(new Rectangle2D.Double(50,34,8,12));
        ShapeWrapper close=ShapeWrapper.of(new Rectangle2D.Double(40,10,8,30));
        Bitmap bitmap=new Bitmap(160,160);
        if(bracket) {
            for(int y=10;y<40;y++)bitmap.set(47,y,true);
            for(int x=40;x<=47;x++) {
                bitmap.set(x,10,true);
                bitmap.set(x,39,true);
            }
        }
        if(plus)for(int d=-3;d<=3;d++) {
            bitmap.set(38+d,20,true);
            bitmap.set(38,20+d,true);
        }
        BracketedCounterionRecovery.restore(table,Collections.singletonMap(sodium,"Na"),
                Collections.singletonMap(digit,Collections.singletonList(Tuple.of(count,(Number)0.95))),
                bracket?Collections.singletonList(close):Collections.emptyList(),bitmap);
        return table;
    }

    @Test
    public void usesTheWrittenCountAndPositiveCharge() {
        for(char digit:new char[]{'3','7'}) {
            ConnectionTable table=recognize(digit,true,true);
            assertEquals(digit-'0',table.getNodes().stream().filter(n->"Na".equals(n.getSymbol())).count());
            assertEquals(digit-'0',table.getSumCharge());
        }
    }

    @Test
    public void nearbyNumberWithoutBracketDoesNotMultiplyAtoms() {
        assertEquals(2,recognize('7',false,true).getNodes().size());
    }

    @Test
    public void requiresTheDrawnPlusSign() {
        assertEquals(2,recognize('7',true,false).getNodes().size());
    }
}
