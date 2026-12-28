// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT
#include <gtest/gtest.h>

#include "alps/testing/temporary_directory.hpp"
#include "dmrg_run.hpp"

using namespace dmrg_test;

// n-site <NSITETERM>s in dmrg: Hubbard ladders with a 4-site pair-hopping
// term and a constant. The reference energies are exact diagonalization
// (fulldiag) of the same input, see
// src/alps/model/docs/n_body_terms/benchmarks/alps_checks/t7_dmrg.py.
class DmrgNsiteTerms : public ::testing::Test {
protected:
  void SetUp() override
  {
    write(dir() / "lattices.xml", R"(<LATTICES>
  <LATTICE name="chain lattice" dimension="1">
    <PARAMETER name="a" default="1"/>
    <BASIS><VECTOR>a</VECTOR></BASIS>
  </LATTICE>
  <UNITCELL name="ladder cell" dimension="1" vertices="2">
    <VERTEX id="1"><COORDINATE>0</COORDINATE></VERTEX>
    <VERTEX id="2"><COORDINATE>0.5</COORDINATE></VERTEX>
    <EDGE type="1"><SOURCE vertex="1" offset="0"/><TARGET vertex="2" offset="0"/></EDGE>
    <EDGE type="0"><SOURCE vertex="1" offset="0"/><TARGET vertex="1" offset="1"/></EDGE>
    <EDGE type="0"><SOURCE vertex="2" offset="0"/><TARGET vertex="2" offset="1"/></EDGE>
    <NSITE type="0">
      <SITE vertex="1" offset="0"/>
      <SITE vertex="2" offset="0"/>
      <SITE vertex="2" offset="1"/>
      <SITE vertex="1" offset="1"/>
    </NSITE>
  </UNITCELL>
  <LATTICEGRAPH name="plaquette ladder">
    <FINITELATTICE>
      <LATTICE ref="chain lattice"/>
      <EXTENT dimension="1" size="L"/>
      <BOUNDARY type="open"/>
    </FINITELATTICE>
    <UNITCELL ref="ladder cell"/>
  </LATTICEGRAPH>
</LATTICES>
)");
    write(dir() / "models.xml", models_with(R"(<HAMILTONIAN name="pair hopping ladder">
  <PARAMETER name="t" default="1"/><PARAMETER name="U" default="0"/><PARAMETER name="K" default="0"/>
  <PARAMETER name="C" default="0"/>
  <BASIS ref="fermion"/>
  <SITETERM site="i">U*n_up(i)*n_down(i)</SITETERM>
  <BONDTERM source="i" target="j">
    -t*(cdag_up(i)*c_up(j) + cdag_up(j)*c_up(i) + cdag_down(i)*c_down(j) + cdag_down(j)*c_down(i))
  </BONDTERM>
  <NSITETERM sites="i j k l">
    -K*( (cdag_up(l)*cdag_down(k) - cdag_down(l)*cdag_up(k)) * (c_down(j)*c_up(i) - c_up(j)*c_down(i))
       + (cdag_up(i)*cdag_down(j) - cdag_down(i)*cdag_up(j)) * (c_down(k)*c_up(l) - c_up(k)*c_down(l)) )
    + C
  </NSITETERM>
</HAMILTONIAN>
<HAMILTONIAN name="squared ladder">
  <PARAMETER name="t" default="1"/><PARAMETER name="U" default="0"/><PARAMETER name="W" default="0"/>
  <BASIS ref="fermion"/>
  <SITETERM site="i">U*n_up(i)*n_down(i)</SITETERM>
  <BONDTERM source="i" target="j">
    -t*(cdag_up(i)*c_up(j) + cdag_up(j)*c_up(i) + cdag_down(i)*c_down(j) + cdag_down(j)*c_down(i))
  </BONDTERM>
  <NSITETERM sites="i j k l">W*(cdag_up(i)*c_up(l) + cdag_up(l)*c_up(i) + n_down(j)*n(k))^2</NSITETERM>
</HAMILTONIAN>
<HAMILTONIAN name="divided ladder">
  <BASIS ref="fermion"/>
  <NSITETERM sites="i j k l">n(j)/n(i)</NSITETERM>
</HAMILTONIAN>
<HAMILTONIAN name="spin flip ladder">
  <PARAMETER name="K" default="0"/>
  <BASIS ref="spin"/>
  <BONDTERM source="i" target="j">Sz(i)*Sz(j) + 0.5*(Splus(i)*Sminus(j) + Sminus(i)*Splus(j))</BONDTERM>
  <NSITETERM sites="i j k l">
    K*(Splus(i)*Splus(j)*Splus(k)*Splus(l) + Sminus(i)*Sminus(j)*Sminus(k)*Sminus(l))
  </NSITETERM>
</HAMILTONIAN>
)"));
  }

  const fs::path& dir() const { return work_.path(); }

  void expect_refusal(const std::string& parameters, const std::string& message)
  {
    prepare(dir(), "parameters", parameters);
    const Outcome run = dmrg(dir(), "parameters");
    EXPECT_FALSE(run.ok()) << run.output;
    EXPECT_TRUE(run.says(message)) << run.output;
  }

  // The energy of a task; the references agree to 1e-5.
  void expect_energy(int task, double expected)
  {
    const std::string e0 = energy(dir() / ("parameters.task" + std::to_string(task) + ".out.xml"));
    ASSERT_FALSE(e0.empty()) << "task " << task << ": no energy in the result";
    EXPECT_NEAR(std::stod(e0), expected, 1e-5) << "task " << task;
  }

private:
  alps::testing::TemporaryDirectory work_;
};

TEST_F(DmrgNsiteTerms, PairHoppingMatchesFulldiag)
{
  prepare(dir(), "parameters", R"(LATTICE_LIBRARY="lattices.xml"
MODEL_LIBRARY="models.xml"
LATTICE="plaquette ladder"
MODEL="pair hopping ladder"
CONSERVED_QUANTUMNUMBERS="Nup,Ndown"
U=8
SWEEPS=4
MAXSTATES=200
NUMBER_EIGENVALUES=1
{ L=3; K=0.7; C=0.3; Nup_total=2; Ndown_total=2; }
{ L=4; K=1.1; C=0.3; Nup_total=3; Ndown_total=2; }
)");
  const Outcome run = dmrg(dir(), "parameters");
  ASSERT_TRUE(run.ok()) << run.output;
  expect_energy(1, -4.766960604357);
  expect_energy(2, -6.958608645633);
}

// A term that changes a quantum number is refused, also when that quantum
// number is not conserved
TEST_F(DmrgNsiteTerms, TermChangingSzIsRefused)
{
  expect_refusal(R"(LATTICE_LIBRARY="lattices.xml"
MODEL_LIBRARY="models.xml"
LATTICE="plaquette ladder"
MODEL="spin flip ladder"
L=3
K=0.5
SWEEPS=2
MAXSTATES=50
{}
)", "changes the total Sz");
}

// A power of site operators is expanded into the product, as in ED. fulldiag
// of the term written out, W*X*X: -4.031852504667
TEST_F(DmrgNsiteTerms, PowerIsExpanded)
{
  prepare(dir(), "parameters", R"(LATTICE_LIBRARY="lattices.xml"
MODEL_LIBRARY="models.xml"
LATTICE="plaquette ladder"
MODEL="squared ladder"
CONSERVED_QUANTUMNUMBERS="Nup,Ndown"
U=8
W=0.6
SWEEPS=4
MAXSTATES=200
NUMBER_EIGENVALUES=1
{ L=3; Nup_total=2; Ndown_total=2; }
)");
  const Outcome run = dmrg(dir(), "parameters");
  ASSERT_TRUE(run.ok()) << run.output;
  expect_energy(1, -4.031852504667);
}

TEST_F(DmrgNsiteTerms, DivisionBySiteOperatorIsRefused)
{
  expect_refusal(R"(LATTICE_LIBRARY="lattices.xml"
MODEL_LIBRARY="models.xml"
LATTICE="plaquette ladder"
MODEL="divided ladder"
CONSERVED_QUANTUMNUMBERS="Nup,Ndown"
SWEEPS=2
MAXSTATES=50
{ L=3; Nup_total=2; Ndown_total=2; }
)", "Cannot divide by a site operator");
}
