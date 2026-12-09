package gov.nih.ncats.molvec.internal.algo;

import gov.nih.ncats.molvec.internal.image.Bitmap;
import gov.nih.ncats.molvec.internal.util.ConnectionTable;
import gov.nih.ncats.molvec.internal.util.GeomUtil.ShapeWrapper;
import org.junit.Test;

import java.awt.geom.Rectangle2D;
import java.util.*;

import static org.junit.Assert.*;

public class SulfateGroupRecoveryTest {
    private final Map<ShapeWrapper,List<Tuple<Character,Number>>> letters=new LinkedHashMap<>();

    public SulfateGroupRecoveryTest() {
        for(int[] p:new int[][]{{100,60},{140,100},{100,140},{60,100}})
            letters.put(ShapeWrapper.of(new Rectangle2D.Double(p[0]-9,p[1]-10,18,20)),reading('O'));
    }

    private static List<Tuple<Character,Number>> reading(char c) {
        return Collections.singletonList(Tuple.of(c,(Number)0.95));
    }

    private Bitmap bonds(boolean doubles) {
        Bitmap bitmap=new Bitmap(200,200);
        for(int d=15;d<=25;d++)for(int thickness=-1;thickness<=1;thickness++) {
            bitmap.set(100-d,100+thickness,true);
            bitmap.set(100+d,100+thickness,true);
            for(int offset:doubles?new int[]{-6,6}:new int[]{0}) {
                bitmap.set(100+offset+thickness,100-d,true);
                bitmap.set(100+offset+thickness,100+d,true);
            }
        }
        return bitmap;
    }

    @Test
    public void nearbyOxygenLettersWithoutBondsAreNotSulfate() {
        assertTrue(SulfateGroupRecovery.find(letters,new Bitmap(200,200),Collections.emptyList(),s->reading('S')).isEmpty());
    }

    @Test
    public void requiresSulfurRecognition() {
        assertTrue(SulfateGroupRecovery.find(letters,bonds(true),Collections.emptyList(),s->reading('C')).isEmpty());
    }

    @Test
    public void retainsAnAlreadyRecognizedSulfurWhenRecroppingIsAmbiguous() {
        letters.put(ShapeWrapper.of(new Rectangle2D.Double(93,90,14,20)),reading('S'));
        assertEquals(1,SulfateGroupRecovery.find(letters,bonds(true),Collections.emptyList(),s->reading('C')).size());
    }

    @Test
    public void doesNotInventDoubleBonds() {
        assertTrue(SulfateGroupRecovery.find(letters,bonds(false),Collections.emptyList(),s->reading('S')).isEmpty());
    }

    @Test
    public void unmarkedTerminalOxygenIsNotAutomaticallyCharged() {
        Bitmap bitmap=bonds(true);
        List<SulfateGroupRecovery.Group> groups=SulfateGroupRecovery.find(letters,bitmap,Collections.emptyList(),s->reading('S'));
        assertEquals(1,groups.size());
        ConnectionTable table=new ConnectionTable();
        SulfateGroupRecovery.repair(table,groups,bitmap);
        assertEquals(5,table.getNodes().size());
        assertEquals(2,table.getEdges().stream().filter(e->e.getOrder()==2).count());
        assertEquals(0,table.getSumCharge());
    }
}
