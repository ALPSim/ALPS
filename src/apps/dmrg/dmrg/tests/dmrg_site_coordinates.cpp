// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT

// On an inhomogeneous lattice, x, y and z in a term are the coordinates of the
// site or bond. A parameter of the same name used to replace them on every
// site without a message (#628).

#include "dmrg_run.hpp"

#include <alps/testing/temporary_directory.hpp>
#include <gtest/gtest.h>

#include <string>

namespace {
using namespace dmrg_test;

// Four hard-core bosons on an open chain of eight sites: free fermions.
const std::string bosons = R"(MODEL="boson Hubbard"
L=8
Nmax=1
U=0
CONSERVED_QUANTUMNUMBERS="N"
N_total=4
SWEEPS=4
MAXSTATES=60
)";

// The run without the parameter x gives the exact energy, the one with it stops.
void check(const fs::path& dir, const std::string& terms, double exact)
{
  prepare(dir, "coordinate", bosons + terms + "{y=2}\n");  // a chain has no y
  const Outcome run = dmrg(dir, "coordinate");
  ASSERT_TRUE(run.ok()) << run.output;
  const std::string found = energy(dir / "coordinate.task1.out.xml");
  ASSERT_NE(found, "");
  EXPECT_NEAR(std::stod(found), exact, 1e-6);

  prepare(dir, "parameter", bosons + terms + "{x=2}\n");
  const Outcome refused = dmrg(dir, "parameter");
  EXPECT_FALSE(refused.ok());
  EXPECT_TRUE(refused.says("x, y or z is predefined as parameter and used as coordinate")) << refused.output;
}
}

// The exact energies are the sums of the four lowest eigenvalues of the
// one-particle matrix, with -mu on the diagonal and -t next to it.
TEST(DmrgSiteCoordinates, ParameterCannotReplaceTheCoordinateOfASite)
{
  alps::testing::TemporaryDirectory work;
  check(work.path(), "LATTICE=\"inhomogeneous chain lattice\"\nt=1\nmu=\"x\"\n", -22.999532965558);
}

TEST(DmrgSiteCoordinates, ParameterCannotReplaceTheCoordinateOfABond)
{
  alps::testing::TemporaryDirectory work;
  // The library has no lattice with inhomogeneous bonds.
  write(work.path() / "bonds.xml", R"(<LATTICES>
<LATTICEGRAPH name="bond chain">
  <FINITELATTICE>
    <LATTICE dimension="1"><BASIS><VECTOR>1</VECTOR></BASIS></LATTICE>
    <EXTENT dimension="1" size="L"/>
    <BOUNDARY type="open"/>
  </FINITELATTICE>
  <UNITCELL dimension="1">
    <VERTEX/>
    <EDGE><SOURCE vertex="1" offset="0"/><TARGET vertex="1" offset="1"/></EDGE>
  </UNITCELL>
  <INHOMOGENEOUS><EDGE/></INHOMOGENEOUS>
</LATTICEGRAPH>
</LATTICES>)");
  check(work.path(), "LATTICE_LIBRARY=\"bonds.xml\"\nLATTICE=\"bond chain\"\nt=\"x\"\nmu=0\n", -16.659945490690);
}
