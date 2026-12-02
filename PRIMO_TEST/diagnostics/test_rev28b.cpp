#include "../../SU2_CFD/include/solvers/CAxisymmetricGeometry.hpp"

#include <iostream>
#include <iomanip>

int main() {

  try {

    CAxisymmetricGeometry geo;

    geo.Load("PRIMO_TEST/diagnostics");

    std::cout << std::scientific
              << std::setprecision(16);

    std::cout << "Nodes = "
              << geo.GetNumberOfNodes() << '\n';

    std::cout << "Internal edges = "
              << geo.GetNumberOfEdges() << '\n';

    std::cout << "Unique marker-node pairs = "
              << geo.GetNumberOfBoundaryNodes() << '\n';

    std::cout << "Total physical volume [m3] = "
              << geo.GetTotalVolume() << '\n';

    std::cout << "Axis node 1 volume [m3] = "
              << geo.GetVolume(1) << '\n';

    const auto normal =
        geo.GetBoundaryNormal("INFLOW", 412);

    std::cout << "INFLOW node 412 Az [m2] = "
              << normal[0] << '\n';

    std::cout << "INFLOW node 412 Ar [m2] = "
              << normal[1] << '\n';

    const auto errors = geo.CheckClosure();

    std::cout << "Max axial closure error [m2] = "
              << errors[0] << '\n';

    std::cout << "Max radial closure error [m2] = "
              << errors[1] << '\n';

    if (errors[0] > 1.0e-12 ||
        errors[1] > 1.0e-12) {

      std::cerr << "REV28B GEOMETRY FAILED\n";
      return 2;
    }

    std::cout << "REV28B GEOMETRY PASSED\n";

  } catch (const std::exception& e) {

    std::cerr << e.what() << '\n';
    return 1;
  }

  return 0;
}
