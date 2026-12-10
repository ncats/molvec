package gov.nih.ncats.molvec.internal.algo;

import gov.nih.ncats.molvec.internal.image.Bitmap;
import gov.nih.ncats.molvec.internal.util.ConnectionTable;
import gov.nih.ncats.molvec.internal.util.GeomUtil.ShapeWrapper;

import java.awt.geom.Point2D;
import java.awt.geom.Rectangle2D;
import java.util.*;

/** Expand a bracketed alkali counterion with a single-digit subscript. */
final class BracketedCounterionRecovery {
    private static final double MIN_DIGIT_CONFIDENCE = 0.75;
    private static final double MIN_SUBSCRIPT_HEIGHT_RATIO = 0.25;
    private static final double MAX_SUBSCRIPT_HEIGHT_RATIO = 0.6;
    private static final double MIN_SUBSCRIPT_TOP_RATIO = 0.5;
    private static final double MAX_SUBSCRIPT_TOP_RATIO = 1.2;
    private static final double MAX_BRACKET_GAP_HEIGHT_RATIO = 0.5;
    private static final double MIN_BRACKET_HEIGHT_RATIO = 0.8;
    private static final double MAX_BRACKET_HEIGHT_RATIO = 1.3;
    private static final double MAX_BRACKET_WIDTH_HEIGHT_RATIO = 0.5;
    private static final double MIN_BRACKET_VERTICAL_COVERAGE = 0.7;
    private static final double BRACKET_CAP_HEIGHT_RATIO = 0.15;
    private static final double PLUS_ARM_HEIGHT_RATIO = 0.08;
    private static final double PLUS_CORNER_CLEARANCE_HEIGHT_RATIO = 0.08;
    private static final int MIN_CLEAR_PLUS_CORNERS = 3;
    private static final double ION_SPACING_BOND_RATIO = 0.9;
    private static final int IONS_PER_ROW = 3;

    static void restore(ConnectionTable table, Map<ShapeWrapper,String> labels,
                        Map<ShapeWrapper,List<Tuple<Character,Number>>> attempts,
                        List<ShapeWrapper> polygons, Bitmap bitmap) {
        double spacing=table.getAverageBondLength()*ION_SPACING_BOND_RATIO;
        labels.forEach((label,symbol) -> {
            if(!Arrays.asList("Li","Na","K","Rb","Cs").contains(symbol))return;
            Rectangle2D bounds=label.getBounds();
            double height=bounds.getHeight();
            for(Map.Entry<ShapeWrapper,List<Tuple<Character,Number>>> entry:attempts.entrySet()) {
                if(entry.getValue().isEmpty())continue;
                Tuple<Character,Number> reading=entry.getValue().get(0);
                if(reading.k()<'2' || reading.k()>'9' || reading.v().doubleValue()<MIN_DIGIT_CONFIDENCE)continue;
                Rectangle2D digit=entry.getKey().getBounds();
                double top=(digit.getMinY()-bounds.getMinY())/height;
                if(digit.getHeight()<height*MIN_SUBSCRIPT_HEIGHT_RATIO || digit.getHeight()>height*MAX_SUBSCRIPT_HEIGHT_RATIO
                        || top<MIN_SUBSCRIPT_TOP_RATIO || top>MAX_SUBSCRIPT_TOP_RATIO)continue;
                boolean bracket=polygons.stream().anyMatch(p -> {
                    Rectangle2D b=p.getBounds();
                    return b.getMinX()>=bounds.getMaxX() && b.getMaxX()<digit.getMinX()
                            && b.getMinX()-bounds.getMaxX()<height*MAX_BRACKET_GAP_HEIGHT_RATIO
                            && digit.getMinX()-b.getMaxX()<height*MAX_BRACKET_GAP_HEIGHT_RATIO
                            && Math.abs(b.getMinY()-bounds.getMinY())<height*(1-MIN_BRACKET_HEIGHT_RATIO)
                            && b.getHeight()>height*MIN_BRACKET_HEIGHT_RATIO && b.getHeight()<height*MAX_BRACKET_HEIGHT_RATIO
                            && b.getWidth()<height*MAX_BRACKET_WIDTH_HEIGHT_RATIO && isRightBracket(b,bitmap);
                });
                if(!bracket || !hasPlus(bounds,digit,bitmap))continue;
                new ArrayList<>(table.getNodes()).stream()
                        .filter(n -> symbol.equals(n.getSymbol()) && n.getEdgeCount()==0 && bounds.contains(n.getPoint()))
                        .forEach(table::removeNodeAndEdges);
                int count=reading.k()-'0';
                for(int i=0;i<count;i++) {
                    Point2D point=new Point2D.Double(bounds.getCenterX()+spacing*(i%IONS_PER_ROW),
                            bounds.getCenterY()+spacing*(i/IONS_PER_ROW));
                    table.addNode(point).setSymbol(symbol).setCharge(1);
                }
                break;
            }
        });
    }

    private static boolean hasPlus(Rectangle2D label, Rectangle2D digit, Bitmap bitmap) {
        int arm=Math.max(1,(int)Math.round(label.getHeight()*PLUS_ARM_HEIGHT_RATIO));
        int corner=Math.max(1,(int)Math.round(label.getHeight()*PLUS_CORNER_CLEARANCE_HEIGHT_RATIO));
        for(int x=(int)label.getMaxX();x<digit.getMinX();x++)
            for(int y=(int)label.getMinY()+arm;y<label.getCenterY();y++) {
                boolean cross=true;
                for(int d=-arm;d<=arm;d++)if(!bitmap.get(x+d,y) || !bitmap.get(x,y+d))cross=false;
                int clearCorners=0;
                for(int dx:new int[]{-corner,corner})for(int dy:new int[]{-corner,corner})
                    if(!bitmap.get(x+dx,y+dy))clearCorners++;
                // Compression can join one corner to the adjacent bracket.
                if(cross && clearCorners>=MIN_CLEAR_PLUS_CORNERS)return true;
            }
        return false;
    }

    private static boolean isRightBracket(Rectangle2D bounds, Bitmap bitmap) {
        int top=(int)Math.round(bounds.getMinY()),bottom=(int)Math.round(bounds.getMaxY());
        int cap=(int)Math.ceil(bounds.getHeight()*BRACKET_CAP_HEIGHT_RATIO);
        for(int x=(int)bounds.getCenterX();x<=bounds.getMaxX();x++) {
            int hits=0;
            for(int y=top;y<bottom;y++)if(bitmap.get(x,y))hits++;
            if(hits<bounds.getHeight()*MIN_BRACKET_VERTICAL_COVERAGE)continue;
            boolean upper=false,lower=false;
            for(int y=top;y<=top+cap;y++)if(bitmap.get(x-cap,y))upper=true;
            for(int y=bottom-cap;y<=bottom;y++)if(bitmap.get(x-cap,y))lower=true;
            if(upper && lower)return true;
        }
        return false;
    }
}
