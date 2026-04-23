#include "straightvoronoi.h"

#include <CGAL/Simple_cartesian.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Polygon_2.h>
#include <CGAL/Iso_rectangle_2.h>
#include <CGAL/Point_2.h>
#include <CGAL/Ray_2.h>
#include <CGAL/Constrained_Delaunay_triangulation_2.h>
#include <CGAL/Voronoi_diagram_2.h>
#include <CGAL/Delaunay_triangulation_2.h>
#include <CGAL/Delaunay_triangulation_adaptation_traits_2.h>
#include <CGAL/Delaunay_triangulation_adaptation_policies_2.h>
#include <CGAL/Aff_transformation_2.h>
#include <CGAL/Search_traits_adapter.h>

#include <fstream>
#include <random>
#include <ranges>
 
#include <CGAL/Orthogonal_k_neighbor_search.h>
#include <CGAL/Orthogonal_incremental_neighbor_search.h>
#include <CGAL/Search_traits_2.h>

#include <QImage>
#include <QPainter>

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef CGAL::Point_2<K>                                    Point;
typedef CGAL::Iso_rectangle_2<K>                             Rectangle;
typedef CGAL::Point_3<K>                                    Point3;
typedef CGAL::Vector_2<K>                               Vector;
typedef CGAL::Segment_2<K>                                    Segment;
typedef CGAL::Ray_2<K>                                    Ray;
typedef CGAL::Aff_transformation_2<K>                    Transformation;
typedef CGAL::Line_2<K>                                    Line;

typedef CGAL::Triangulation_vertex_base_2<K>                      Vb;
typedef CGAL::Constrained_triangulation_face_base_2<K>            Fb;
typedef CGAL::Triangulation_data_structure_2<Vb,Fb>               TDS;
typedef CGAL::Exact_predicates_tag                                Itag;

typedef CGAL::Delaunay_triangulation_2<K>                                    DT;
typedef CGAL::Delaunay_triangulation_adaptation_traits_2<DT>                 AT;
typedef CGAL::Delaunay_triangulation_caching_degeneracy_removal_policy_2<DT> AP;
typedef CGAL::Voronoi_diagram_2<DT,AT,AP>                                    VD;

typedef CGAL::Search_traits_2<K> TreeTraits_base;
typedef boost::tuple<Point,int>                           Point_and_int;
typedef CGAL::Search_traits_adapter<Point_and_int,
  CGAL::Nth_of_tuple_property_map<0, Point_and_int>,
  TreeTraits_base>                                              TreeTraits;
typedef CGAL::Orthogonal_incremental_neighbor_search<TreeTraits> Neighbor_search;
typedef Neighbor_search::Tree Tree;



// the points should be scaled to fit the img width/height as expected
// maybe improved flood-fill only method
void computeVoronoiFF(std::vector<Point> &sites, std::vector<double> &weights, int imgWidth, int imgHeight, std::string voronoiFN, std::string edgesFN, std::vector<QColor> siteColors){

    /**
     * method here is to just draw the edges. then do a bfs flood fill from each initial site. 
     * note that this will like,, only work for multiplicative weights. additive weights don't have the guarantee that the site will be in its cell lol
     */

    // put everything in bounds
    for(int i = 0; i < sites.size(); i++){
        Point ps = sites[i];
        sites[i] = {
            std::clamp(ps.x(), 0.0, imgWidth-1.0),
            std::clamp(ps.y(), 0.0, imgHeight-1.0)};
    }

    Rectangle screenRect(Point(0,0), Point(imgWidth-1, imgHeight-1));

    QImage img(imgWidth, imgHeight, QImage::Format_ARGB32);
    QPainter imgPainter(&img);

    auto indices = std::views::iota(0, (int)(sites.size()));

    Tree tree(boost::make_zip_iterator(boost::make_tuple( sites.begin(), indices.begin())),
            boost::make_zip_iterator(boost::make_tuple( sites.end(), indices.end())));

    auto mkSPKey = [&sites](int i, int j){
        return i * sites.size() + j;
    };

    // make a standard voronoi to just get vague idea of neighbors. might not necessarily hold for the additive edges but whatevs
    VD vd;
    std::vector<VD::Face_handle> vdFaces;
    std::map<VD::Face, int> vdFaceToIdx; // is this stupid idk. curse of cgal.

    for(int si = 0; si < sites.size(); si++){
        auto f = vd.insert(sites[si]);
        vdFaces.push_back(f);
        vdFaceToIdx[*f] = si;
    }

    // to lookup by pairs. such that a*size + b gives the line with a maybe on the positive side. 
    // unless it's been translated a ton so that they're both on the same side
    std::unordered_map<long, Line> midlinesPLookup;
    // std::unordered_map<long, Segment> edgeSegsLookup;
    // so not like,, halfedge duplicates. basically just for drawing. who needs a memory optimized program anyhow
    std::vector<Segment> uniqueSegments;

    
    for(int i = 0; i < sites.size()-1; i++){
        Point si = sites[i];
        auto iFace = vdFaces[i];
        double wi = weights[i];
        for(int j = i+1; j < sites.size(); j++){
            auto jFace = vdFaces[j];
            
            if(!vd.dual().is_edge(iFace->dual(), jFace->dual())) continue;

            Point sj = sites[j];
            double wj = weights[j];
            Line ijbisector = CGAL::bisector(si, sj);
            Point ijmidpoint = CGAL::midpoint(si, sj);
            // wi == wj: no movement
            // 2 vs 1: should be 2/3?
            // 1 vs 2: should be 1/3
            double fracDist = wi / (wi + wj);
            auto midToI = Vector(ijmidpoint, si);
            // midToI /= midToI.squared_length();
            // midToI *= (wi - wj);
            // fracDist = 1 => vecOffset = 1 * midToI
            // fracDist = 0 => vecOffset = -1 * midToI
            // fracDist = 0.5 => vecOffset = 0 * midToI
            auto vecOffset = midToI * (fracDist - 0.5) * -2.0;
            Transformation t = Transformation(CGAL::TRANSLATION, vecOffset);
            Line offsetBisector = t(ijbisector);
            midlinesPLookup[mkSPKey(i,j)] = offsetBisector.opposite();
            midlinesPLookup[mkSPKey(j,i)] = offsetBisector;
        }
    }


    // calculate segments
    for(int si = 0; si < sites.size(); si++){   
        auto f = *vdFaces[si];
        auto heitr = f.ccb();
        do {
            int oppFIdx = vdFaceToIdx[*(heitr->twin()->face())];
            Line l = midlinesPLookup[mkSPKey(si, oppFIdx)];
            Segment seg;
            std::optional<Point> sourceInterPoint;
            std::optional<Point> targetInterPoint;
            if(heitr->has_source()){
                int prevOppFIdx = vdFaceToIdx[*(heitr->previous()->twin()->face())];
                Line prevL = midlinesPLookup[mkSPKey(si, prevOppFIdx)];
                auto interRes = CGAL::intersection(l, prevL);
                sourceInterPoint = interRes.transform([](auto _p){return std::get<Point>(_p); });
            }
            if(heitr->has_target()){
                int nextOppFIdx = vdFaceToIdx[*(heitr->next()->twin()->face())];
                Line nextL = midlinesPLookup[mkSPKey(si, nextOppFIdx)];
                auto interRes = CGAL::intersection(l, nextL);
                targetInterPoint = interRes.transform([](auto _p){return std::get<Point>(_p); });
            }
            if(!sourceInterPoint && !targetInterPoint){
                auto interRes = CGAL::intersection(screenRect, l);
                seg = std::get<Segment>(*(interRes));
            } else if(sourceInterPoint && targetInterPoint){
                seg = Segment(*sourceInterPoint, *targetInterPoint);
            } else if(sourceInterPoint && !targetInterPoint){
                auto interRes = CGAL::intersection(screenRect, Ray(*sourceInterPoint, l.opposite()));
                // idk why this fixes some issues. don't ask me. idk. seems like it shouldn't! whatever!
                if(interRes && std::holds_alternative<Segment>(*interRes)) seg = std::get<Segment>(*(interRes));
            } else if(!sourceInterPoint && targetInterPoint){
                auto interRes = CGAL::intersection(screenRect, Ray(*targetInterPoint, l));
                if(interRes && std::holds_alternative<Segment>(*interRes)) seg = std::get<Segment>(*(interRes));
            }
            uniqueSegments.push_back(seg);
            heitr++;
        } while(heitr != f.ccb());
    }

    for(int i = siteColors.size(); i < sites.size(); i++){
        QColor color = QColor::fromHsvF(((i * 157) % 360)/360.0, 1.0, 1.0, 1);
        siteColors.push_back(color);
    }

    // ?? idk what qt is doing that makes images share buffers between calls. weird!
    for(int x = 0; x < imgWidth; x++){
        for(int y = 0; y < imgHeight; y++){
            img.setPixel(x,y,0);
        }
    }

    // draw the edges

    imgPainter.setPen(Qt::white);
    for(Segment seg : uniqueSegments){
        imgPainter.drawLine(round(seg.source().x()), round(seg.source().y()), round(seg.target().x()), round(seg.target().y()));
    }

    auto checkInImgBounds = [&imgWidth, &imgHeight](int x, int y){
        return x >= 0 && y >= 0 && x < imgWidth && y < imgHeight;
    };

    // do a simple flood fill starting from each site. we shouldn't ever like,, have collisions really?
    // we have the usual 2-step processing, the first pass marks a pixel the color it's supposed to be and adds it to queue
    // the second pass grabs it and does the first pass on its neighbors if applicable
    std::queue<std::pair<int, int>> pixelQueue;

    for(int i = 0; i < sites.size(); i++){
        Point s = sites[i];
        img.setPixel(s.x(), s.y(), i+1);
        pixelQueue.push({s.x(), s.y()});
    }

    while(!pixelQueue.empty()){
        std::pair<int,int> px = pixelQueue.front();
        pixelQueue.pop();
        static std::vector<std::pair<int,int> > offsets = {{1,0}, {-1,0}, {0,1}, {0,-1}};
        for(auto ofst : offsets){
            int nX = px.first + ofst.first;
            int nY = px.second + ofst.second;
            if(!(nX >= 0 && nY >= 0 && nX < imgWidth && nY < imgHeight)) continue; // make sure it's in bounds
            if(img.pixel(nX, nY) != 0) continue;
            img.setPixel(nX, nY, img.pixel(px.first, px.second));
            pixelQueue.push({nX, nY});
        }
    }
    
    // output to image formats as desired (TODO: clean this up probably)

    QImage edgesImg(imgWidth, imgHeight, QImage::Format_ARGB32);
    for(int x = 0; x < imgWidth; x++){
        for(int y = 0; y < imgHeight; y++){
            edgesImg.setPixel(x,y, 0);
            int si = img.pixel(x, y);
            if(si == 0){ 
                img.setPixel(x,y, 0xFFFFFFFF); // fill in gaps
                edgesImg.setPixel(x,y, 0xFFFFFFFF);
            } else if(si == 0xFFFFFFFF){ // edge, write it into the edgesImg too
                edgesImg.setPixel(x,y, 0xFFFFFFFF);
            } else if(si > 0 && si <= siteColors.size()){
                img.setPixelColor(x,y,siteColors[si-1]);
            } else {
                std::cout << si << std::endl;
            }
        }
    }

    if(!voronoiFN.empty()) img.save(voronoiFN.c_str());
    if(!edgesFN.empty()) edgesImg.save(edgesFN.c_str());
}

// the points should be scaled to fit the img width/height as expected
// this is the hard-calc method. keeping it around because i kinda vibe with the jaggedness of the debug_hc output :3
void computeVoronoiHC(std::vector<Point> &sites, std::vector<double> &weights, bool addOrMult, int imgWidth, int imgHeight, std::string outFilename){
Rectangle screenRect(Point(0,0), Point(imgWidth-1, imgHeight-1));

    QImage img(imgWidth, imgHeight, QImage::Format_ARGB32);
    QPainter imgPainter(&img);

    auto indices = std::views::iota(0, (int)(sites.size()));

    Tree tree(boost::make_zip_iterator(boost::make_tuple( sites.begin(), indices.begin())),
            boost::make_zip_iterator(boost::make_tuple( sites.end(), indices.end())));

    auto mkSPKey = [&sites](int i, int j){
        return i * sites.size() + j;
    };

    // make a standard voronoi to just get vague idea of neighbors. might not necessarily hold for the additive edges but whatevs
    VD vd;
    std::vector<VD::Face_handle> vdFaces;
    std::map<VD::Face, int> vdFaceToIdx; // is this stupid idk. curse of cgal.


    for(int si = 0; si < sites.size(); si++){
        auto f = vd.insert(sites[si]);
        vdFaces.push_back(f);
        vdFaceToIdx[*f] = si;
    }

    std::vector<Line> midlines;
    std::unordered_multimap<int, Line> midlinesLookup;
    // to lookup by pairs. such that a*size + b gives the line with a maybe on the positive side. 
    // unless it's been translated a ton so that they're both on the same side
    std::unordered_map<long, Line> midlinesPLookup;
    std::unordered_map<long, Segment> edgeSegsLookup;
    // so not like,, halfedge duplicates. basically just for drawing. who needs a memory optimized program anyhow
    std::vector<Segment> uniqueSegments;

    for(int i = 0; i < sites.size()-1; i++){
        Point si = sites[i];
        double wi = weights[i];
        for(int j = i+1; j < sites.size(); j++){
            Point sj = sites[j];
            double wj = weights[j];
            Line ijbisector = CGAL::bisector(si, sj);
            Point ijmidpoint = CGAL::midpoint(si, sj);
            Transformation t;
            if(addOrMult){
                auto midToI = Vector(ijmidpoint, si);
                midToI /= sqrt(midToI.squared_length());
                
                t = Transformation(CGAL::TRANSLATION, midToI * (wj - wi));
            } else {
                // wi == wj: no movement
                // 2 vs 1: should be 2/3?
                // 1 vs 2: should be 1/3
                double fracDist = wi / (wi + wj);
                auto midToI = Vector(ijmidpoint, si);
                // midToI /= midToI.squared_length();
                // midToI *= (wi - wj);
                // fracDist = 1 => vecOffset = 1 * midToI
                // fracDist = 0 => vecOffset = -1 * midToI
                // fracDist = 0.5 => vecOffset = 0 * midToI
                auto vecOffset = midToI * (fracDist - 0.5) * -2.0;
                t = Transformation(CGAL::TRANSLATION, vecOffset);
            }
            Line offsetBisector = t(ijbisector);
            midlines.push_back(offsetBisector);
            midlinesLookup.insert({j, offsetBisector});
            midlinesLookup.insert({i, offsetBisector.opposite()});
            midlinesPLookup[mkSPKey(i,j)] = offsetBisector.opposite();
            midlinesPLookup[mkSPKey(j,i)] = offsetBisector;
        }
    }


    // calculate segments
    for(int si = 0; si < sites.size(); si++){   
        std::cout << "site " << si << std::endl;
        auto f = *vdFaces[si];
        auto heitr = f.ccb();
        do {
            int oppFIdx = vdFaceToIdx[*(heitr->twin()->face())];
            Line l = midlinesPLookup[mkSPKey(si, oppFIdx)];
            Segment seg;
            std::optional<Point> sourceInterPoint;
            std::optional<Point> targetInterPoint;
            if(heitr->has_source()){
                int prevOppFIdx = vdFaceToIdx[*(heitr->previous()->twin()->face())];
                Line prevL = midlinesPLookup[mkSPKey(si, prevOppFIdx)];
                auto interRes = CGAL::intersection(l, prevL);
                sourceInterPoint = interRes.transform([](auto _p){return std::get<Point>(_p); });
            }
            if(heitr->has_target()){
                int nextOppFIdx = vdFaceToIdx[*(heitr->next()->twin()->face())];
                Line nextL = midlinesPLookup[mkSPKey(si, nextOppFIdx)];
                auto interRes = CGAL::intersection(l, nextL);
                targetInterPoint = interRes.transform([](auto _p){return std::get<Point>(_p); });
            }
            if(!sourceInterPoint && !targetInterPoint){
                seg = std::get<Segment>(*(CGAL::intersection(screenRect, l)));
            } else if(sourceInterPoint && targetInterPoint){
                seg = Segment(*sourceInterPoint, *targetInterPoint);
            } else if(sourceInterPoint && !targetInterPoint){
                seg = std::get<Segment>(*(CGAL::intersection(screenRect, Ray(*sourceInterPoint, l.opposite()))));
            } else if(!sourceInterPoint && targetInterPoint){
                seg = std::get<Segment>(*(CGAL::intersection(screenRect, Ray(*targetInterPoint, l))));
            }
            edgeSegsLookup[mkSPKey(si, oppFIdx)] = seg;
            // if(si < oppFIdx) 
            uniqueSegments.push_back(seg);
            heitr++;
        } while(heitr != f.ccb());
    }

    

    std::vector<QColor> siteColors; 

    for(int i = 0; i < sites.size(); i++){
        QColor color = QColor::fromHsvF(((i * 157) % 360)/360.0, 1.0, 1.0, 1);
        siteColors.push_back(color);
    }
    
    /*
        plan is to do what i think that one jump flood paper is doing? i like skimmed it 3 weeks ago though so idk
        but basically the "check what thing we're in" is expensive. it's at least O(logn) to look up the nearest site.
        then we have to loop over the neighbor edges for each site we wanna check against. unideal.

        the way i'm doing the weighted cells seems to keep them convex! yay! it just leaves some gaps. oh well. 
        but this should mean that if a point is between two other points that share the same cell then this middle point
        will also be in that cell. 

        https://en.wikipedia.org/wiki/Jump_flooding_algorithm it's inspired by this but not quite

        wlog assume a square image with 2^i <= width < 2^{i+1}
        so a 256x256 image we have i=8. so we calculate the nearest site for pixels (x,y) st x = y = 0 mod 2^i
        so just coloring the top left pixel. 
        then we decrement i, so we end up coloring 3 more pixels, none of which can benefit from using prev information.
        decrementing again 
        
        actually idk maybe not quite that.

        try again. start with all (x,y) st x & y = 0 mod 2^i-1. so we're kinda making quadrants? 4 things should get colored
        max 9 get colored if w >= 1.5*2^(i-1) ig.

        then the next iteration we're filling in just the cells which are midpoints of the previous cells? sorta maybe?
        so like filling in (x,y) such that x,y = 0 mod 2^i and (x or y == 0 mod 2^(i+1)) so like one axis has to be on the
        previous iteration axis as well. but not both, since that's one we would've already filled out. 

        actually would it make sense to do it in the 1d case along the border i think maybe.
    */

    // where the color is 0 if unknown and siteIdx + 1 otherwise.
    QImage pxSites(imgWidth, imgHeight, QImage::Format_ARGB32);
    QImage edgesImg(imgWidth, imgHeight, QImage::Format_ARGB32);
    QPainter edgesImgPainter(&edgesImg);
    QImage debugHardCallsImg(imgWidth, imgHeight, QImage::Format_ARGB32);

    // function to check if a point is in a site or not.
    auto checkInSite = [&vdFaces, &mkSPKey, &vdFaceToIdx, &midlinesPLookup](Point p, int si){
        bool valid = true;
        auto heitr = vdFaces[si]->ccb();
        do {
            int faceIdx = vdFaceToIdx[*(heitr->twin()->face())];
            Line l = midlinesPLookup[mkSPKey(si, faceIdx)];
            if(l.has_on_positive_side(p)) valid = false;
            heitr++;
        } while(heitr != vdFaces[si]->ccb());
        return valid;
    };

    int hardCalcCalls = 0;
    int updatePxCalls = 0;

    auto hardCalcSite = [&tree, &checkInSite, &hardCalcCalls](Point p, bool findAll = false){
        hardCalcCalls++;
        Neighbor_search siteSearch(tree, p);
        std::vector<int> validSites;
        for(auto sitr = siteSearch.begin(); sitr != siteSearch.end(); sitr++){
            int si = boost::get<1>(sitr->first);
            if(checkInSite(p, si)){
                validSites.push_back(si);
                if(!findAll) break;
            }
        }
        return validSites;
    };

    auto checkInImgBounds = [&imgWidth, &imgHeight](Point p){
        return p.x() >= 0 && p.y() >= 0 && p.x() < imgWidth && p.y() < imgHeight;
    };

    auto forceIntoBounds = [&imgWidth, &imgHeight](Point p){
        return Point(std::clamp((int)p.x(), 0, imgWidth-1), std::clamp((int)p.y(), 0, imgHeight-1));
    };

    // given a pixel and some point pairs around it, figure out what site it should have and write that.
    // let's do a fun thing too where everything can be out of bounds and we just check for that here.
    auto updatePixel = [&pxSites, &checkInSite, &hardCalcSite, &checkInImgBounds, &forceIntoBounds, &updatePxCalls, &debugHardCallsImg](Point p, std::vector<std::pair<Point, Point>> pairs = {}){
        if(!checkInImgBounds(p)) return;
        updatePxCalls++;
        std::unordered_map<int, int> sitesSeen;
        for(auto pxPair : pairs){
            Point pp1 = forceIntoBounds(pxPair.first);
            Point pp2 = forceIntoBounds(pxPair.second);
            int s1 = pxSites.pixel(pp1.x(), pp1.y());
            int s2 = pxSites.pixel(pp2.x(), pp2.y());
            if(s1 == s2 && s1 != 0){
                pxSites.setPixel(p.x(), p.y(), s1);
                return;
            }
        }
        std::vector<int> foundSites = hardCalcSite(p);
        debugHardCallsImg.setPixel(p.x(), p.y(), 0xFFFF0000);
        if(foundSites.size() > 0){
            pxSites.setPixel(p.x(), p.y(), foundSites[0]+1);
        } else {
            // we're in the gap so just set it to max?
            pxSites.setPixel(p.x(), p.y(), 0xFFFFFFFF);
        }
    };

    
    // the initial power 
    int pStepMax = std::max(floor(log2(imgWidth)), floor(log2(imgHeight)));

    
    // do our corners
    updatePixel(Point(0,0));
    updatePixel(Point(0,imgHeight-1));
    updatePixel(Point(imgWidth-1,imgHeight-1));
    updatePixel(Point(imgWidth-1,0));
    
    
    // then around the border
    for(int pStep = pStepMax; pStep >= 0; pStep--){
        int step = 1 << pStep; 
        int prevStep = 1 << (pStep + 1);
        for(int xi = 0; xi < imgWidth; xi += step){
            if(xi % prevStep == 0) continue;
            updatePixel(Point(xi, 0), {{Point(xi-step, 0), Point(xi+step,0)}});
            updatePixel(Point(xi, imgHeight-1), {{Point(xi-step, imgHeight-1), Point(xi+step,imgHeight-1)}});
        }
        for(int yi = 0; yi < imgHeight; yi += step){
            if(yi % prevStep == 0) continue;
            updatePixel(Point(0, yi), {{Point(0, yi-step), Point(0, yi+step)}});
            updatePixel(Point(imgWidth -1, yi), {{Point(imgWidth -1, yi-step), Point(imgWidth -1, yi+step)}});
        }
    }

    // go over all the pixels
    for(int pStep = pStepMax; pStep >= 0; pStep--){
        // change this to be enumerative at some point. but not now
        int step = 1 << pStep; 
        int prevStep = 1 << (pStep+1);
        std::vector<Point> pointsToComeBackTo;
        for(int x = 0; x < imgWidth; x++){
            if(x % step != 0) continue;
            for(int y = 0; y < imgHeight; y++){
                if(y % step != 0) continue;
                if(img.pixel(x,y) != 0 && pStep != pStepMax) continue;
                if(x % prevStep != 0 && y % prevStep != 0){
                    // not ready yet! come back to it in this iteration so that we keep a solid grid throughout
                    // while still actually computing it nicely.
                    pointsToComeBackTo.push_back(Point(x,y));
                    continue; 
                }
                if(x % prevStep == 0 && y % prevStep == 0) continue; // already processed!
                
                // ok so we're looking at an unprocessed pixel
                
                Point p(x,y);
                updatePixel(p, {
                    {Point(x+step, y), Point(x-step, y)},
                    {Point(x, y+step), Point(x, y-step)}
                });
            }
        }
        for(Point p : pointsToComeBackTo){
            int x = p.x(), y = p.y();
            if(pxSites.pixel(x,y) != 0) continue; // already processed!
            updatePixel(p, {
                {Point(x+step, y), Point(x-step, y)},
                {Point(x, y+step), Point(x, y-step)},
                // the points we're coming back to are our center points so they should have 
                // their diagonals instantiated. cut down on some hard calcs?
                {Point(x-step, y-step), Point(x+step, y+step)},
                {Point(x-step, y+step), Point(x+step, y-step)}
            });
        }
    }

    // write the site colors into the site image now

    for(int x = 0; x < imgWidth; x++){
        for(int y = 0; y < imgHeight; y++){
            int si = pxSites.pixel(x, y);
            if(si == 0) continue;
            if(si == 0xFFFFFFFF){
                img.setPixelColor(x,y,si);
                edgesImg.setPixelColor(x,y,si);
            } else {
                img.setPixelColor(x,y,siteColors[si-1]);
            }
        }
    }
    
    std::cout << "Hard calc calls: " << hardCalcCalls << std::endl;
    std::cout << "Update pixel calls: " << updatePxCalls << std::endl;
    
    imgPainter.setPen(Qt::white);
    for(Point s : sites){
        imgPainter.drawEllipse(s.x(), s.y(), 2, 2);
    }
    
    imgPainter.setPen(Qt::white);
    edgesImgPainter.setPen(Qt::white);
    for(Segment seg : uniqueSegments){
        imgPainter.drawLine(round(seg.source().x()), round(seg.source().y()), round(seg.target().x()), round(seg.target().y()));
        edgesImgPainter.drawLine(round(seg.source().x()), round(seg.source().y()), round(seg.target().x()), round(seg.target().y()));
    }
    
    std::string outputFolderName = outFilename;

    img.save((outputFolderName + "/voronoi.png").c_str());
    debugHardCallsImg.save((outputFolderName + "/debug_hcs.png").c_str());
    edgesImg.save((outputFolderName + "/edges.png").c_str());
}

