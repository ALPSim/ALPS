// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT
#include <gtest/gtest.h>

#include "alps/testing/temporary_directory.hpp"
#include "dmrg_run.hpp"

using namespace dmrg_test;

// Site and bond terms that change a quantum number of the site basis are
// refused (issue #296): dmtk dropped them without a message.
class DmrgQuantumNumbers : public ::testing::Test {
protected:
  void SetUp() override
  {
    write(dir() / "models.xml", models_with(R"(<HAMILTONIAN name="x Ising">
  <PARAMETER name="J" default="1"/>
  <BASIS ref="spin"/>
  <BONDTERM source="i" target="j">-J*Sx(i)*Sx(j)</BONDTERM>
</HAMILTONIAN>
<HAMILTONIAN name="pair field">
  <PARAMETER name="t" default="1"/><PARAMETER name="D" default="0"/>
  <BASIS ref="fermion"/>
  <SITETERM site="i">-D*(cdag_up(i)*cdag_down(i) + c_down(i)*c_up(i))</SITETERM>
  <BONDTERM source="i" target="j">
    -t*(cdag_up(i)*c_up(j) + cdag_up(j)*c_up(i) + cdag_down(i)*c_down(j) + cdag_down(j)*c_down(i))
  </BONDTERM>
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

private:
  alps::testing::TemporaryDirectory work_;
};

// Transverse field -Gamma*Sx(i), as in the issue
TEST_F(DmrgQuantumNumbers, TransverseFieldIsRefused)
{
  expect_refusal(R"(LATTICE="open chain lattice"
MODEL="spin"
local_S=1/2
L=8
SWEEPS=2
MAXSTATES=20
{ Jz=1; Jxy=1; Gamma=0.5; }
)", "A <SITETERM> changes Sz");
}

TEST_F(DmrgQuantumNumbers, TransverseFieldIsRefusedWithSzConserved)
{
  expect_refusal(R"(LATTICE="open chain lattice"
MODEL="spin"
local_S=1/2
L=8
SWEEPS=2
MAXSTATES=20
CONSERVED_QUANTUMNUMBERS="Sz"
Sz_total=0
{ Jz=1; Jxy=1; Gamma=0.5; }
)", "A <SITETERM> changes Sz");
}

// A bond term that changes Sz by 2
TEST_F(DmrgQuantumNumbers, BondTermChangingSzIsRefused)
{
  expect_refusal(R"(MODEL_LIBRARY="models.xml"
LATTICE="open chain lattice"
MODEL="x Ising"
local_S=1/2
L=8
SWEEPS=2
MAXSTATES=20
{}
)", "A <BONDTERM> changes Sz");
}

// A pair field changes Nup and Ndown
TEST_F(DmrgQuantumNumbers, PairFieldIsRefused)
{
  expect_refusal(R"(MODEL_LIBRARY="models.xml"
LATTICE="open chain lattice"
MODEL="pair field"
L=4
D=0.5
SWEEPS=2
MAXSTATES=20
{}
)", "A <SITETERM> changes N");
}

// A field along z conserves Sz and is kept. The field lowers the Sz=1
// sector by h, below Sz=0 once h exceeds the triplet gap, 0.3927. The
// lowest energy in each sector at h=0.6 (sparsediag):
//   Sz=0  -3.3749325987  (the same as at h=0)
//   Sz=1  -3.5822404878  ground state
//   Sz=2  -3.0316134998
// For h below 0.3927 the ground state is the Sz=0 one, whose energy doesn't
// depend on h, so the test could not tell whether the field was kept.
TEST_F(DmrgQuantumNumbers, FieldAlongZIsKept)
{
  prepare(dir(), "parameters", R"(LATTICE="open chain lattice"
MODEL="spin"
local_S=1/2
L=8
SWEEPS=4
MAXSTATES=60
NUMBER_EIGENVALUES=1
{ Jz=1; Jxy=1; h=0.6; }
)");
  const Outcome run = dmrg(dir(), "parameters");
  ASSERT_TRUE(run.ok()) << run.output;
  const std::string e0 = energy(dir() / "parameters.task1.out.xml");
  ASSERT_FALSE(e0.empty());
  EXPECT_NEAR(std::stod(e0), -3.5822404878, 1e-5);
}
