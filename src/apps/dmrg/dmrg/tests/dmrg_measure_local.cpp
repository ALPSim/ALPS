// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT
#include <gtest/gtest.h>

#include "alps/testing/temporary_directory.hpp"
#include "dmrg_run.hpp"

using namespace dmrg_test;

// MEASURE_LOCAL, MEASURE_CORRELATIONS and MEASURE_AVERAGE of operators with
// several terms or a coefficient (issue #304). Sx(i)*Sx(i) and Sx:Sx on the
// spin-1 chain have terms that change Sz, such as S+S+.
// The reference values are sparsediag of the same input; each value has to
// lie within 0.001 of it.
TEST(DmrgMeasurements, CompositeOperatorsMatchSparsediag)
{
  alps::testing::TemporaryDirectory work;
  const fs::path dir = work.path();
  prepare(dir, "parameters", R"x(LATTICE="open chain lattice"
NUMBER_EIGENVALUES=1
SWEEPS=6
MAXSTATES=100
{
  MODEL="spin"
  local_S=1/2
  L=6
  Jz=0.7
  Jxy=1
  h=0.3
  CONSERVED_QUANTUMNUMBERS="Sz"
  Sz_total=1
  MEASURE_LOCAL[ex]="exchange"
  MEASURE_LOCAL[exy]="exchange_xy"
  MEASURE_LOCAL[twoSz]="2*Sz"
}
{
  MODEL="boson Hubbard"
  Nmax=2
  L=4
  t=1
  U=1.5
  CONSERVED_QUANTUMNUMBERS="N"
  N_total=4
  MEASURE_LOCAL[docc]="double_occupancy"
}
{
  MODEL="spin"
  local_S=1
  L=5
  Jz=1
  Jxy=0.6
  D=0.4
  h=0.2
  CONSERVED_QUANTUMNUMBERS="Sz"
  Sz_total=1
  MEASURE_LOCAL[sx2]="Sx(i)*Sx(i)"
  MEASURE_AVERAGE[sx2sum]="Sx(i)*Sx(i)"
  MEASURE_CORRELATIONS[sxsx]="Sx:Sx"
}
)x");
  const Outcome run = dmrg(dir, "parameters");
  ASSERT_TRUE(run.ok()) << run.output;

  // Sx:Sx, rows i = 0..4 over j = 0..4; Sx(i)*Sx(i) is its diagonal, which
  // adds up to 3.144179.
  const struct {
    int task;
    const char* name;
    std::vector<double> sparsediag;
  } measurements[] = {
    {1, "ex", {-0.386488, -0.520837, -0.181568, -0.520837, -0.386488}},
    {1, "exy", {-0.290123, -0.369372, -0.168166, -0.369372, -0.290123}},
    {1, "twoSz", {0.676394, -0.064401, 0.388007, 0.388007, -0.064401, 0.676394}},
    {2, "docc", {0.140755, 0.230531, 0.230531, 0.140755}},
    {3, "sx2", {0.627272, 0.640855, 0.607925, 0.640855, 0.627272}},
    {3, "sxsx", { 0.627272, -0.473753,  0.181733, -0.131753,  0.094694,
                 -0.473753,  0.640855, -0.353629,  0.155503, -0.131753,
                  0.181733, -0.353629,  0.607925, -0.353629,  0.181733,
                 -0.131753,  0.155503, -0.353629,  0.640855, -0.473753,
                  0.094694, -0.131753,  0.181733, -0.473753,  0.627272}},
  };
  for (const auto& m : measurements) {
    SCOPED_TRACE(m.name);
    const std::vector<double> dmrg =
        vector_means(dir / ("parameters.task" + std::to_string(m.task) + ".out.xml"), m.name);
    ASSERT_EQ(dmrg.size(), m.sparsediag.size());
    for (std::size_t i = 0; i < dmrg.size(); ++i)
      EXPECT_NEAR(dmrg[i], m.sparsediag[i], 1e-3) << "index " << i;
  }

  static const std::regex average("<SCALAR_AVERAGE name=\"sx2sum\"><MEAN>([^<]+)</MEAN>");
  const std::string xml = read(dir / "parameters.task3.out.xml");
  std::smatch match;
  ASSERT_TRUE(std::regex_search(xml, match, average)) << "sx2sum: no measurement in the result";
  EXPECT_NEAR(std::stod(match[1].str()), 3.144179, 1e-3);
}
