/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Libraries
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

// On an inhomogeneous lattice, x, y and z in a term are the coordinates of the
// site or bond. A parameter of the same name used to replace them on every
// site without a message (#628).

#include <gtest/gtest.h>
#include <alps/lattice.h>
#include <alps/model.h>
#include <alps/model/hamiltonian_matrix.hpp>
#include <Eigen/Dense>
#include <alps/testing/temporary_directory.hpp>

#include <fstream>
#include <stdexcept>
#include <string>

namespace {
// Hard-core bosons on an open chain of four sites, that is, free fermions.
double ground_state(alps::Parameters p) {
  p["MODEL"] = "boson Hubbard";
  p["Nmax"] = 1;
  p["U"] = 0;
  Eigen::MatrixXd const h = alps::hamiltonian_matrix<Eigen::MatrixXd>(p).matrix();
  return Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd>(h, Eigen::EigenvaluesOnly).eigenvalues()(0);
}

// A chain whose bonds, not sites, are inhomogeneous: the library has none.
struct BondChainFile {
  alps::testing::TemporaryDirectory const directory;
  std::string const path = (directory.path() / "lattices.xml").string();
  BondChainFile() {
    std::ofstream(path) << R"(<LATTICES>
<LATTICEGRAPH name="bond chain">
  <FINITELATTICE>
    <LATTICE dimension="1"><BASIS><VECTOR>1</VECTOR></BASIS></LATTICE>
    <EXTENT dimension="1" size="4"/>
    <BOUNDARY type="open"/>
  </FINITELATTICE>
  <UNITCELL dimension="1">
    <VERTEX/>
    <EDGE><SOURCE vertex="1" offset="0"/><TARGET vertex="1" offset="1"/></EDGE>
  </UNITCELL>
  <INHOMOGENEOUS><EDGE/></INHOMOGENEOUS>
</LATTICEGRAPH>
</LATTICES>)";
  }
};
}

TEST(SiteCoordinates, ParameterCannotReplaceTheCoordinateOfASite) {
  alps::Parameters p;
  p["LATTICE"] = "inhomogeneous chain lattice";
  p["L"] = 4;
  p["t"] = 1;
  p["mu"] = "x";
  // The negative eigenvalues of the tridiagonal matrix with the diagonal
  // 0, -1, -2, -3 and -1 next to it add up to this energy.
  EXPECT_NEAR(ground_state(p), -6.745281240174139, 1e-12);
  // A chain has no y.
  p["y"] = 2;
  EXPECT_NEAR(ground_state(p), -6.745281240174139, 1e-12);
  p["x"] = 2;
  EXPECT_THROW(ground_state(p), std::runtime_error);
}

TEST(SiteCoordinates, ParameterCannotReplaceTheCoordinateOfABond) {
  BondChainFile const file;
  alps::Parameters p;
  p["LATTICE_LIBRARY"] = file.path;
  p["LATTICE"] = "bond chain";
  p["mu"] = 0;
  p["t"] = "x";
  // Hopping 1/2, 3/2, 5/2 at the bond centres: E = -sqrt(45/4).
  EXPECT_NEAR(ground_state(p), -3.3541019662496847, 1e-12);
  p["x"] = 2;
  EXPECT_THROW(ground_state(p), std::runtime_error);
}

TEST(SiteCoordinates, AnisotropicCubicLatticeHasCoordinates) {
  alps::Parameters p;
  p["LATTICE"] = "inhomogeneous anisotropic simple cubic lattice";
  p["L"] = 2;
  p["t"] = 0;
  p["mu"] = "x";
  // Four of the eight sites have x = 1, the others x = 0.
  EXPECT_NEAR(ground_state(p), -4, 1e-12);
  p["x"] = 2;
  EXPECT_THROW(ground_state(p), std::runtime_error);
}

// A default of the model is put into its terms like a parameter of the input.
TEST(SiteCoordinates, ModelDefaultCannotReplaceTheCoordinate) {
  alps::testing::TemporaryDirectory const directory;
  std::string const path = (directory.path() / "models.xml").string();
  for (std::string const name : {"w", "x"}) {
    std::ofstream(path) << R"(<MODELS>
<SITEBASIS name="particle">
  <QUANTUMNUMBER name="N" min="0" max="1"/>
  <OPERATOR name="n" matrixelement="N"/>
</SITEBASIS>
<BASIS name="particle"><SITEBASIS ref="particle"/></BASIS>
<HAMILTONIAN name="slope">
  <PARAMETER name=")" << name << R"(" default="2"/>
  <BASIS ref="particle"/>
  <SITETERM site="i">-x*n(i)</SITETERM>
</HAMILTONIAN>
</MODELS>)";
    alps::Parameters p;
    p["MODEL_LIBRARY"] = path;
    p["MODEL"] = "slope";
    p["LATTICE"] = "inhomogeneous chain lattice";
    p["L"] = 4;
    if (name == "x")
      EXPECT_THROW(alps::hamiltonian_matrix<Eigen::MatrixXd>(p).matrix(), std::runtime_error);
    else  // -(0 + 1 + 2 + 3)
      EXPECT_NEAR(Eigen::MatrixXd(alps::hamiltonian_matrix<Eigen::MatrixXd>(p).matrix()).diagonal().minCoeff(), -6, 1e-12);
  }
}
