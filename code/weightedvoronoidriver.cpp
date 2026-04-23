#include <CGAL/Simple_cartesian.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Point_2.h>

#include "straightvoronoi.h"

#include <vector>
#include <fstream>
#include <random>
#include <ranges>

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef CGAL::Point_2<K>                                    Point;

double rerange(double x, double outLower, double outUpper, double inLower = 0, double inUpper = 1){
    double inRange = inUpper - inLower;
    double outRange = outUpper - inUpper;
    return ((x - inLower) / inRange) * outRange + outLower;
}

void makeGridAnimation(std::string outputFolder){
    int imgWidth = 1280;
    int imgHeight = 1024;
    int columns = 10;
    int rows = 8;
    double dx = imgWidth / (columns);
    double dy = imgHeight / (rows);

    int totalFrames = 60 * 1;


    std::vector<double> siteRands;

    for(int x = 0; x < columns; x++){
        for(int y = 0; y < rows; y++){
            siteRands.push_back(rand() * 1.0 / RAND_MAX);
        }
    }

    for(int frame = 0; frame < totalFrames; frame++){

        std::vector<Point> sites;
        std::vector<double> weights;

        double t = ((double) frame) / totalFrames;
        int i = 0;
        for(int x = 0; x < columns; x++){
            for(int y = 0; y < rows; y++){
    
                double stag = (y % 2) * 0.5 - 0.25;

                // if(y % 2 == 0) stag += 2*t;
                // if(y % 2 != 0) stag -= 2*t;

                double baseXPos = dx*(x+0.5 + stag);
                double baseYPos = dy*(y+0.5);

                // double yFlutter = dy * 0.7 * std::sin(M_PI * (2 * t + 2 * (baseXPos/imgWidth)));

                // baseYPos += yFlutter;
    
                Point p = {baseXPos, baseYPos};
                sites.push_back(p);
                // std::cout << p << std::endl;
                // cos domain is 0-2pi

                double xPhaseOffset = 0;
                double yPhaseOffset = 0;

                double xDir = y%2 == 0 ? 1 : -1;
                double yDir = p.y() >= imgHeight / 2.0 ? 1 : -1;

                if(x % 3 == 1) yPhaseOffset += M_PI_4;
                if(y % 4 == 1) xPhaseOffset += M_PI_2;

                double c = std::sin(M_PI * 8 * (xDir * t + 0.25 * p.x()/imgWidth) + xPhaseOffset);
                double cy = std::cos(M_PI * 4 * (0.5 * yDir * t - 0.5 * p.y()/imgHeight) + yPhaseOffset);
                
                double w = c*0.4 * rerange(siteRands[i], 0.75, 1.25) + 1 + cy * 0.8 * rerange(siteRands[i], 0.8, 1.2);
                // if(x % 3 == 0){
                //     w += cy;
                //     w *= 3;
                // }
                // if(y % 5 == 0){
                //     w += c;
                //     w *= 2;
                // }
                w += 0.5 * siteRands[i];
                weights.push_back(w);
                // weights.push_back((c+1)*(c+1));
                i++;
            }
        }
    
        computeVoronoiFF(sites, weights, imgWidth, imgHeight, outputFolder + "/voronoi/v_" + std::to_string(frame) + ".png", outputFolder + "/edges/e_" + std::to_string(frame) + ".png");
    }

}

/*
.88b  d88.  .d8b.  d888888b d8b   db
88'YbdP`88 d8' `8b   `88'   888o  88
88  88  88 88ooo88    88    88V8o 88
88  88  88 88~~~88    88    88 V8o88
88  88  88 88   88   .88.   88  V888
YP  YP  YP YP   YP Y888888P VP   V8P
*/


int main(int argc, char* argv[])
{
    std::srand(std::time({}));
    if(argc == 2){
        std::string outputFolder = argv[1];

        makeGridAnimation(outputFolder);
    } else {
        if(argc != 3){
            std::cerr << "Expected format: " << argv[0] << " <input sites and weights file> <output imgs folder>" << std::endl;
            return -1;
        }

        std::ifstream inputFile(argv[1]);

        bool addOrMult = false;

        std::vector<Point> sites;
        std::vector<double> weights;

        Point inP;
        double inW;
        while(inputFile >> inP && inputFile >> inW){
            sites.push_back(inP);
            weights.push_back(inW);
        }

        int imgWidth = 480; int imgHeight = 480;

        std::string outputFolder = argv[2];

        computeVoronoiFF(sites, weights, imgWidth, imgHeight, outputFolder + "/voronoi.png", outputFolder + "/edges.png");
    }
    return EXIT_SUCCESS;
}