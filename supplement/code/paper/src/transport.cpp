// Connect a transformed, continuously curved boundary to the same GRS80
// Fréchet solver as the main calculator. stdin carries native doubles from
// rotate.py in rows (longitude_deg, latitude_deg, east_m, north_m). The
// last two entries already include the boundary quadrature weight.

#include <exception>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

// Compile only the calculator's mathematics here. This adapter supplies
// its own boundary samples and entry point.
#define SRODEK_SOLVER_ONLY
#include "srodek.cpp"

int main(int argc, char **argv) {
    if (argc != 6) {
        std::cerr << "usage: transport nodes area_m2 initial_lon initial_lat refine < boundary.bin\n";
        return 2;
    }
    try {
        static_assert(sizeof(BoundaryNode) == 4 * sizeof(double), "unexpected node layout");
        const auto count = std::stoull(argv[1]);
        const double area = std::stod(argv[2]);
        const Point start{std::stod(argv[3]), std::stod(argv[4])};
        Boundary boundary(std::stoi(argv[5]) != 0);
        boundary.samples.resize(count);
        std::cin.read(reinterpret_cast<char *>(boundary.samples.data()), count * sizeof(BoundaryNode));
        if (!std::cin || std::cin.peek() != std::char_traits<char>::eof())
            throw std::runtime_error("incomplete or oversized boundary stream");
        const auto r = geodesicCentre(
            [&](Point) -> const Boundary& { return boundary; }, start, area, Centre::Frechet);
        std::cout << std::setprecision(17)
                  << r.point.lon << ' ' << r.point.lat << ' ' << r.shift << ' '
                  << r.areaError << ' ' << r.residual << ' ' << r.radius << ' '
                  << r.iterations << '\n';
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    return 0;
}
