package gov.nih.ncats.molvec.internal.algo;

import gov.nih.ncats.molvec.internal.util.ConnectionTable;
import gov.nih.ncats.molvec.internal.util.ConnectionTable.Edge;
import gov.nih.ncats.molvec.internal.util.ConnectionTable.Node;
import gov.nih.ncats.molvec.internal.util.GeomUtil.ShapeWrapper;
import gov.nih.ncats.molvec.internal.image.Bitmap;

import java.awt.geom.Line2D;
import java.awt.geom.Point2D;
import java.awt.geom.Rectangle2D;
import java.util.*;
import java.util.function.Function;
import java.util.stream.Collectors;

/** Recover sulfate arms whose short bond strokes were mistaken for atom vertices. */
final class SulfateGroupRecovery {
    private static final double MIN_OXYGEN_CONFIDENCE = 0.8;
    private static final double MIN_SULFUR_CONFIDENCE = 0.65;
    private static final double MIN_OXYGEN_ASPECT_RATIO = 0.6;
    private static final double MAX_OXYGEN_ASPECT_RATIO = 1.25;
    private static final double GLYPH_DEDUPLICATION_HEIGHT_RATIO = 0.4;
    private static final double MIN_ARM_GLYPH_HEIGHT_RATIO = 1.4;
    private static final double MAX_ARM_GLYPH_HEIGHT_RATIO = 2.6;
    private static final double MAX_ARM_LENGTH_RATIO = 1.25;
    private static final double MAX_PERPENDICULAR_COSINE = 0.3;
    private static final double MIN_OPPOSITE_COSINE = 0.9;
    private static final double SULFUR_WIDTH_HEIGHT_RATIO = 0.7;
    private static final int RECOVERY_CROP_PADDING_PX = 4;
    private static final int RECOVERY_CROP_SEARCH_PX = 1;
    private static final double GLYPH_NODE_PADDING_HEIGHT_RATIO = 0.15;
    private static final double ARM_CORRIDOR_LENGTH_RATIO = 0.22;
    private static final double MIN_ESTER_BOND_ARM_RATIO = 0.65;
    private static final double MAX_ESTER_BOND_ARM_RATIO = 1.15;
    private static final double MIN_ESTER_STROKE_COVERAGE = 0.25;
    private static final double INTERIOR_BOND_ENDPOINT_CLEARANCE_RATIO = 0.15;
    private static final double INTERIOR_BOND_AXIS_OFFSET_RATIO = 0.15;
    private static final double BOND_SAMPLE_START_RATIO = 0.35;
    private static final double BOND_SAMPLE_END_RATIO = 0.65;
    private static final double DOUBLE_STROKE_MIN_OFFSET_HEIGHT_RATIO = 0.2;
    private static final double DOUBLE_STROKE_MAX_OFFSET_HEIGHT_RATIO = 0.45;
    private static final double MIN_STROKE_COVERAGE = 0.6;
    private static final double MAX_DOUBLE_CENTER_COVERAGE = 0.3;
    private static final double MAX_MINUS_THICKNESS_HEIGHT_RATIO = 0.35;
    private static final double MIN_MINUS_ASPECT_RATIO = 2.0;
    private static final double MIN_MINUS_WIDTH_HEIGHT_RATIO = 0.25;
    private static final double MAX_MINUS_GAP_HEIGHT_RATIO = 1.0;
    private static final double MINUS_OVERLAP_HEIGHT_RATIO = 0.1;

    static final class Group {
        final ShapeWrapper sulfur;
        final List<ShapeWrapper> oxygens;
        final List<Tuple<Character,Number>> sulfurReading;
        final Set<ShapeWrapper> doubleOxygens = new HashSet<>();
        final Set<ShapeWrapper> negativeOxygens = new HashSet<>();

        Group(ShapeWrapper sulfur, List<ShapeWrapper> oxygens, List<Tuple<Character,Number>> reading) {
            this.sulfur = sulfur;
            this.oxygens = oxygens;
            this.sulfurReading = reading;
        }

        List<ShapeWrapper> glyphs() {
            List<ShapeWrapper> result = new ArrayList<>(oxygens);
            result.add(sulfur);
            return result;
        }

        boolean containsBondStroke(Point2D point) {
            Point2D center = sulfur.centerOfBounds();
            return oxygens.stream().anyMatch(o -> new Line2D.Double(center,o.centerOfBounds())
                    .ptSegDist(point) < center.distance(o.centerOfBounds()) * ARM_CORRIDOR_LENGTH_RATIO);
        }
    }

    static List<Group> find(Map<ShapeWrapper,List<Tuple<Character,Number>>> attempts, Bitmap bitmap,
                            List<ShapeWrapper> polygons,
                            Function<ShapeWrapper,List<Tuple<Character,Number>>> recognize) {
        List<ShapeWrapper> oxygens = attempts.entrySet().stream()
                .filter(e -> reading(e.getValue(),'O',MIN_OXYGEN_CONFIDENCE))
                .map(Map.Entry::getKey)
                .filter(s -> s.getWidth()>s.getHeight()*MIN_OXYGEN_ASPECT_RATIO
                        && s.getWidth()<s.getHeight()*MAX_OXYGEN_ASPECT_RATIO)
                .sorted(Comparator.comparingDouble((ShapeWrapper s) -> attempts.get(s).get(0).v().doubleValue()).reversed())
                .collect(Collectors.toList());
        List<ShapeWrapper> unique = new ArrayList<>();
        for(ShapeWrapper o:oxygens) {
            if(unique.stream().noneMatch(s -> s.centerOfBounds().distance(o.centerOfBounds())
                    < o.getHeight()*GLYPH_DEDUPLICATION_HEIGHT_RATIO)) unique.add(o);
        }
        if(unique.size()<4)return Collections.emptyList();
        double height = unique.stream().mapToDouble(ShapeWrapper::getHeight).average().getAsDouble();
        List<Point2D> centers = new ArrayList<>();
        attempts.forEach((shape,rs) -> {
            if(reading(rs,'S',MIN_SULFUR_CONFIDENCE))centers.add(shape.centerOfBounds());
        });
        for(int i=0;i<unique.size();i++)for(int j=i+1;j<unique.size();j++) {
            Point2D a=unique.get(i).centerOfBounds(), b=unique.get(j).centerOfBounds();
            double distance=a.distance(b);
            if(distance>2*height*MIN_ARM_GLYPH_HEIGHT_RATIO && distance<2*height*MAX_ARM_GLYPH_HEIGHT_RATIO)
                centers.add(new Point2D.Double((a.getX()+b.getX())/2,(a.getY()+b.getY())/2));
        }
        List<Group> groups = new ArrayList<>();
        for(Point2D center:centers) {
            if(groups.stream().anyMatch(g -> g.sulfur.centerOfBounds().distance(center)
                    < height*GLYPH_DEDUPLICATION_HEIGHT_RATIO))continue;
            List<ShapeWrapper> arms=unique.stream().sorted(Comparator.comparingDouble(s -> s.centerOfBounds().distanceSq(center)))
                    .limit(4).collect(Collectors.toList());
            double min=arms.stream().mapToDouble(s -> s.centerOfBounds().distance(center)).min().getAsDouble();
            double max=arms.stream().mapToDouble(s -> s.centerOfBounds().distance(center)).max().getAsDouble();
            if(min<height*MIN_ARM_GLYPH_HEIGHT_RATIO || max>height*MAX_ARM_GLYPH_HEIGHT_RATIO || max>min*MAX_ARM_LENGTH_RATIO)continue;
            boolean cross=true;
            for(ShapeWrapper arm:arms) {
                Point2D a=arm.centerOfBounds();
                int opposite=0, perpendicular=0;
                for(ShapeWrapper other:arms)if(other!=arm) {
                    Point2D b=other.centerOfBounds();
                    double cosine=((a.getX()-center.getX())*(b.getX()-center.getX())
                            +(a.getY()-center.getY())*(b.getY()-center.getY()))/(a.distance(center)*b.distance(center));
                    if(cosine < -MIN_OPPOSITE_COSINE)opposite++;
                    if(Math.abs(cosine)<MAX_PERPENDICULAR_COSINE)perpendicular++;
                }
                if(opposite!=1 || perpendicular!=2)cross=false;
            }
            if(!cross)continue;
            // Prefer an existing, tightly bounded S glyph. Re-cropping a
            // compressed image can include bond pixels and weaken recognition.
            ShapeWrapper best=attempts.entrySet().stream()
                    .filter(e -> reading(e.getValue(),'S',MIN_SULFUR_CONFIDENCE))
                    .filter(e -> e.getKey().centerOfBounds().distance(center)<height*GLYPH_DEDUPLICATION_HEIGHT_RATIO)
                    .max(Comparator.comparingDouble(e -> e.getValue().get(0).v().doubleValue()))
                    .map(Map.Entry::getKey).orElse(null);
            List<Tuple<Character,Number>> bestReading=best==null?null:attempts.get(best);
            for(int padding:new int[]{0,RECOVERY_CROP_PADDING_PX})
            for(int dx=-RECOVERY_CROP_SEARCH_PX;dx<=RECOVERY_CROP_SEARCH_PX;dx++)
                for(int dy=-RECOVERY_CROP_SEARCH_PX;dy<=RECOVERY_CROP_SEARCH_PX;dy++) {
                    double width=height*SULFUR_WIDTH_HEIGHT_RATIO+padding;
                    double h=height+padding;
                    ShapeWrapper crop=ShapeWrapper.of(new Rectangle2D.Double(center.getX()-width/2+dx,center.getY()-h/2+dy,width,h));
                    List<Tuple<Character,Number>> rs=recognize.apply(crop);
                    if(reading(rs,'S',MIN_SULFUR_CONFIDENCE) && (bestReading==null || rs.get(0).v().doubleValue()>bestReading.get(0).v().doubleValue())) {
                        best=crop;
                        bestReading=rs;
                    }
                }
            if(best!=null) {
                Group group=new Group(best,arms,bestReading);
                boolean supported=true;
                for(ShapeWrapper oxygen:arms) {
                    Point2D a=best.centerOfBounds(), b=oxygen.centerOfBounds();
                    double centerCoverage=strokeCoverage(bitmap,a,b,0);
                    double left=0,right=0;
                    for(int offset=(int)Math.ceil(height*DOUBLE_STROKE_MIN_OFFSET_HEIGHT_RATIO);
                            offset<=height*DOUBLE_STROKE_MAX_OFFSET_HEIGHT_RATIO;offset++) {
                        left=Math.max(left,strokeCoverage(bitmap,a,b,-offset));
                        right=Math.max(right,strokeCoverage(bitmap,a,b,offset));
                    }
                    if(centerCoverage<MAX_DOUBLE_CENTER_COVERAGE && left>MIN_STROKE_COVERAGE && right>MIN_STROKE_COVERAGE)
                        group.doubleOxygens.add(oxygen);
                    else if(centerCoverage<MIN_STROKE_COVERAGE)supported=false;
                    if(polygons.stream().anyMatch(p -> isMinus(oxygen,p)))group.negativeOxygens.add(oxygen);
                }
                // Require the two drawn S=O bonds, rather than inferring them
                // solely from the arrangement of letters.
                if(supported && group.doubleOxygens.size()==2)groups.add(group);
            }
        }
        return groups;
    }

    private static double strokeCoverage(Bitmap bitmap, Point2D a, Point2D b, double offset) {
        double dx=b.getX()-a.getX(),dy=b.getY()-a.getY(),length=a.distance(b);
        int hits=0,samples=0;
        for(int i=(int)Math.ceil(length*BOND_SAMPLE_START_RATIO);i<=length*BOND_SAMPLE_END_RATIO;i++) {
            int x=(int)Math.round(a.getX()+dx*i/length-dy*offset/length);
            int y=(int)Math.round(a.getY()+dy*i/length+dx*offset/length);
            if(bitmap.get(x,y))hits++;
            samples++;
        }
        return samples==0?0:(double)hits/samples;
    }

    private static boolean isMinus(ShapeWrapper oxygen, ShapeWrapper mark) {
        Rectangle2D o=oxygen.getBounds(),m=mark.getBounds();
        double height=o.getHeight();
        return m.getHeight()<=height*MAX_MINUS_THICKNESS_HEIGHT_RATIO
                && m.getWidth()>=m.getHeight()*MIN_MINUS_ASPECT_RATIO
                && m.getWidth()>=height*MIN_MINUS_WIDTH_HEIGHT_RATIO && m.getWidth()<=height
                && m.getMinX()>=o.getMaxX()-height*MINUS_OVERLAP_HEIGHT_RATIO
                && m.getMinX()<=o.getMaxX()+height*MAX_MINUS_GAP_HEIGHT_RATIO
                && m.getCenterY()>=o.getMinY() && m.getCenterY()<o.getCenterY();
    }

    private static boolean reading(List<Tuple<Character,Number>> reading, char symbol, double confidence) {
        return reading!=null && !reading.isEmpty() && Character.toUpperCase(reading.get(0).k())==symbol
                && reading.get(0).v().doubleValue()>=confidence;
    }

    static void repair(ConnectionTable table, List<Group> groups, Bitmap bitmap) {
        if(groups.isEmpty())return;
        Map<ShapeWrapper,Node> nodes=new LinkedHashMap<>();
        for(Group group:groups)for(ShapeWrapper glyph:group.glyphs()) {
            if(nodes.containsKey(glyph))continue;
            List<Node> inside=table.getAllNodesInsideShape(glyph.growShapeBounds(glyph.getHeight()*GLYPH_NODE_PADDING_HEIGHT_RATIO),0);
            if(inside.size()>1)table.mergeNodes(inside.stream().map(Node::getIndex).collect(Collectors.toList()), p -> glyph.centerOfBounds());
            Node node=inside.isEmpty()?table.addNode(glyph.centerOfBounds()):table.getClosestNodeToPoint(glyph.centerOfBounds());
            node.setPoint(glyph.centerOfBounds()).setSymbol(glyph==group.sulfur?"S":"O").setCharge(0);
            nodes.put(glyph,node);
        }
        Set<Node> atoms=new HashSet<>(nodes.values());
        new ArrayList<>(table.getNodes()).stream().filter(n -> !atoms.contains(n))
                .filter(n -> groups.stream().anyMatch(g -> g.containsBondStroke(n.getPoint())))
                .forEach(table::removeNodeAndEdges);
        for(Group group:groups) {
            Node sulfur=nodes.get(group.sulfur);
            new ArrayList<>(sulfur.getEdges()).forEach(table::removeEdge);
            double armLength=group.oxygens.stream().mapToDouble(o -> o.centerOfBounds().distance(sulfur.getPoint())).average().getAsDouble();
            for(ShapeWrapper glyph:group.oxygens) {
                Node oxygen=nodes.get(glyph);
                int order=group.doubleOxygens.contains(glyph)?2:1;
                boolean negative=order==1 && group.negativeOxygens.contains(glyph);
                boolean terminal=order==2 || negative;
                List<Edge> external=oxygen.getEdges().stream().filter(e -> !atoms.contains(e.getOtherNode(oxygen)))
                        .filter(e -> !terminal)
                        .filter(e -> "C".equals(e.getOtherNode(oxygen).getSymbol()))
                        .filter(e -> e.getEdgeLength()>armLength*MIN_ESTER_BOND_ARM_RATIO
                                && e.getEdgeLength()<armLength*MAX_ESTER_BOND_ARM_RATIO).collect(Collectors.toList());
                new ArrayList<>(oxygen.getEdges()).stream().filter(e -> !external.contains(e)).forEach(table::removeEdge);
                if(!terminal && external.isEmpty()) {
                    Node carbon=table.getNodes().stream().filter(n -> "C".equals(n.getSymbol()) && !atoms.contains(n))
                            .filter(n -> n.getNeighborNodes().stream().anyMatch(t -> "C".equals(t.k().getSymbol())))
                            .filter(n -> n.distanceTo(oxygen)>armLength*MIN_ESTER_BOND_ARM_RATIO && n.distanceTo(oxygen)<armLength*MAX_ESTER_BOND_ARM_RATIO)
                            .filter(n -> strokeCoverage(bitmap,oxygen.getPoint(),n.getPoint(),0)>=MIN_ESTER_STROKE_COVERAGE)
                            .min(Comparator.comparingDouble(n -> n.distanceTo(oxygen))).orElse(null);
                    if(carbon!=null)table.addEdge(oxygen.getIndex(),carbon.getIndex(),1);
                }
                table.addEdge(sulfur.getIndex(),oxygen.getIndex(),order);
                oxygen.setCharge(negative?-1:0);
            }
        }
        // A hash stroke can also create a vertex just outside the oxygen glyph,
        // lying on an already recovered O-C ester bond.
        Set<Node> interior=new HashSet<>();
        for(Group group:groups)for(ShapeWrapper glyph:group.oxygens) {
            Node oxygen=nodes.get(glyph);
            for(Edge edge:oxygen.getEdges()) {
                Node carbon=edge.getOtherNode(oxygen);
                if(!"C".equals(carbon.getSymbol()))continue;
                double length=edge.getEdgeLength();
                for(Node candidate:table.getNodes()) {
                    if(candidate==carbon || atoms.contains(candidate) || !"C".equals(candidate.getSymbol()) || candidate.getEdgeCount()>2)continue;
                    if(candidate.distanceTo(oxygen)>length*INTERIOR_BOND_ENDPOINT_CLEARANCE_RATIO
                            && candidate.distanceTo(carbon)>length*INTERIOR_BOND_ENDPOINT_CLEARANCE_RATIO
                            && edge.getLine().ptSegDist(candidate.getPoint())<length*INTERIOR_BOND_AXIS_OFFSET_RATIO)
                        interior.add(candidate);
                }
            }
        }
        if(!interior.isEmpty()) {
            interior.forEach(table::removeNodeAndEdges);
            repair(table,groups,bitmap);
        }
    }
}
