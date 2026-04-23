#include <CGAL/Simple_cartesian.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Point_2.h>

#include <vector>
#include <fstream>
#include <random>
#include <ranges>

#include <QColor>

typedef CGAL::Exact_predicates_inexact_constructions_kernel K;
typedef CGAL::Point_2<K>                                    Point;

void computeVoronoiHC(std::vector<Point> &sites, std::vector<double> &weights, bool addOrMult, int imgWidth, int imgHeight, std::string outFilename);
void computeVoronoiFF(std::vector<Point> &sites, std::vector<double> &weights, int imgWidth, int imgHeight, std::string voronoiFN, std::string edgesFN, std::vector<QColor> siteColors = {});