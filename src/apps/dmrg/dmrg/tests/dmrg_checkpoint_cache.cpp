// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT
#include <gtest/gtest.h>

#include <algorithm>

#include "alps/testing/temporary_directory.hpp"
#include "dmrg_run.hpp"

using namespace dmrg_test;

// Failed runs keep a checkpoint next to their task files that a rerun with
// RESUME=1 resumes from; a rerun without it refuses to start.
// ALPS_DMRG_CHECKPOINT_TEST simulates failures at a given commit.
// An 8-site chain with 2 sweeps commits 16 times (8 iterations per sweep).
// With the same SEED, a resumed run gives the same energy as an uninterrupted
// one to the last digit.
namespace {
const std::string physics = R"(LATTICE="open chain lattice"
MODEL="spin"
CONSERVED_QUANTUMNUMBERS="N,Sz"
Sz_total=0
L=8
J=1
SWEEPS=2
NUMBER_EIGENVALUES=1
MAXSTATES=20
SEED=12345
)";

// kill-staged:5 -> kill_staged_5
std::string directory_name(std::string hook)
{
  std::replace(hook.begin(), hook.end(), ':', '_');
  std::replace(hook.begin(), hook.end(), '-', '_');
  return hook;
}
} // namespace

class DmrgCheckpoint : public ::testing::Test {
protected:
  // Each run has a directory of its own.
  fs::path dir(const std::string& name) const { return work_.path() / name; }
  fs::path checkpoint(const std::string& name) const { return dir(name) / "parameters.task1.checkpoint"; }
  std::string energy_of(const std::string& name) const { return energy(dir(name) / "parameters.task1.out.xml"); }

  // Writes the parameters of a run and regenerates its input.
  void parameters(const std::string& name, const std::string& text)
  {
    fs::create_directories(dir(name));
    fs::remove(dir(name) / "parameters.in.xml");
    prepare(dir(name), "parameters", text + "\n");
  }

  // Runs dmrg in the run's directory. The first run of a name writes its
  // parameters, physics with the extra lines.
  Outcome run(const std::string& name, const std::string& extra = "", const std::string& hook = "")
  {
    if (!fs::exists(dir(name) / "parameters.in.xml"))
      parameters(name, physics + extra);
    return dmrg(dir(name), "parameters", hook);
  }

  // The parameters of a run, with RESUME=1 and the extra lines.
  void resume(const std::string& name, const std::string& extra = "")
  {
    parameters(name, physics + "RESUME=1\n" + extra);
  }

  // The energy of a run without checkpoints.
  std::string reference()
  {
    const Outcome reference = run("reference", "CHECKPOINT=0");
    const std::string e0 = energy_of("reference");
    if (!reference.ok() || e0.empty())
      throw std::runtime_error("reference run failed:\n" + reference.output);
    return e0;
  }

  // RESUME=1 never starts over: a checkpoint it cannot resume fails the run
  // and is left for the user to delete.
  static void expect_refused(const Outcome& run, const std::string& message)
  {
    EXPECT_FALSE(run.ok()) << "the run started:\n" << run.output;
    EXPECT_TRUE(run.says(message)) << "wrong message:\n" << run.output;
    EXPECT_FALSE(run.says("resuming")) << "resumed:\n" << run.output;
  }

private:
  alps::testing::TemporaryDirectory work_;
};

TEST_F(DmrgCheckpoint, RunWithoutCheckpointsWritesNone)
{
  const Outcome run = this->run("reference", "CHECKPOINT=0");
  ASSERT_TRUE(run.ok()) << run.output;
  EXPECT_FALSE(energy_of("reference").empty());
  EXPECT_FALSE(fs::exists(checkpoint("reference")));
}

TEST_F(DmrgCheckpoint, SuccessfulRunRemovesItsCheckpoint)
{
  const std::string e0 = reference();
  const Outcome run = this->run("success");
  ASSERT_TRUE(run.ok()) << run.output;
  EXPECT_TRUE(run.says("parameters.task1.checkpoint")) << "checkpoint not next to the task files:\n" << run.output;
  EXPECT_FALSE(fs::exists(checkpoint("success")));
  EXPECT_EQ(energy_of("success"), e0);
}

// Each failure leaves a checkpoint. A rerun without RESUME refuses to start and
// leaves it alone; one with RESUME=1 resumes from it and then removes it.
// kill-staged dies with uncommitted files, kill:16 after the last commit.
TEST_F(DmrgCheckpoint, FailedRunResumesOnlyWithResume)
{
  const std::string e0 = reference();
  for (const std::string hook : {"throw:3", "kill:6", "kill-staged:5", "term:10", "kill:16"}) {
    SCOPED_TRACE(hook);
    const std::string name = directory_name(hook);
    const Outcome failed = run(name, "", hook);
    EXPECT_FALSE(failed.ok()) << "the failing run succeeded";
    ASSERT_TRUE(fs::exists(checkpoint(name) / "progress")) << "no checkpoint kept";
    if (hook.rfind("throw", 0) == 0 || hook.rfind("term", 0) == 0)
      EXPECT_TRUE(failed.says("Checkpoint kept in")) << failed.output;
    const std::string progress = read(checkpoint(name) / "progress");

    const Outcome refused = run(name);
    EXPECT_FALSE(refused.ok()) << "rerun without RESUME started";
    EXPECT_TRUE(refused.says("Set RESUME=1")) << refused.output;
    EXPECT_EQ(read(checkpoint(name) / "progress"), progress) << "rerun without RESUME changed the checkpoint";

    resume(name);
    const Outcome resumed = run(name);
    EXPECT_TRUE(resumed.ok()) << resumed.output;
    EXPECT_TRUE(resumed.says("resuming from checkpoint"));
    EXPECT_EQ(energy_of(name), e0);
    EXPECT_FALSE(fs::exists(checkpoint(name))) << "resumed run left its checkpoint";
  }
}

// SIGUSR1 and SIGUSR2 ask ALPS programs for a checkpoint; the run goes on,
// also after a second one (the ALPS handlers are one-shot).
TEST_F(DmrgCheckpoint, CheckpointSignalsDoNotEndTheRun)
{
  const std::string e0 = reference();
  for (const std::string hook : {"usr1:5", "usr1-twice:5"}) {
    SCOPED_TRACE(hook);
    const Outcome run = this->run(directory_name(hook), "", hook);
    EXPECT_TRUE(run.ok()) << run.output;
    EXPECT_EQ(energy_of(directory_name(hook)), e0);
  }
}

// Fail twice in a row: the second run resumes and fails again, the third finishes.
TEST_F(DmrgCheckpoint, ResumedRunThatFailsResumesAgain)
{
  const std::string e0 = reference();
  run("twice", "", "kill:6");
  resume("twice");
  EXPECT_TRUE(run("twice", "", "kill:3").says("resuming from checkpoint"));
  const Outcome third = run("twice");
  EXPECT_TRUE(third.ok()) << third.output;
  EXPECT_TRUE(third.says("resuming from checkpoint after sweep 2/2")) << third.output;
  EXPECT_EQ(energy_of("twice"), e0);
}

// A regenerated input with a new SEED, as parameter2xml and pyalps.writeInputFiles
// write it, still resumes. The run continues with the SEED it started with,
// so it gives the reference results and its output lists that SEED.
TEST_F(DmrgCheckpoint, NewSeedResumesWithTheOriginalOne)
{
  const std::string e0 = reference();
  run("reseed", "", "kill:6");
  parameters("reseed", replaced(physics, "SEED=12345", "SEED=777") + "RESUME=1");
  const Outcome run = this->run("reseed");
  EXPECT_TRUE(run.ok()) << run.output;
  EXPECT_TRUE(run.says("resuming from checkpoint"));
  EXPECT_TRUE(run.says("started with SEED=12345")) << run.output;
  EXPECT_EQ(energy_of("reseed"), e0);
  EXPECT_NE(read(dir("reseed") / "parameters.task1.out.xml").find("name=\"SEED\">12345<"), std::string::npos)
      << "output does not list the SEED the results follow";
}

// RESUME=1 can stay in the parameters: a task without a checkpoint starts.
TEST_F(DmrgCheckpoint, ResumeWithoutCheckpointStarts)
{
  const std::string e0 = reference();
  const Outcome run = this->run("nothing", "RESUME=1");
  EXPECT_TRUE(run.ok()) << run.output;
  EXPECT_TRUE(run.says("it starts from the beginning"));
  EXPECT_EQ(energy_of("nothing"), e0);
  EXPECT_FALSE(fs::exists(checkpoint("nothing")));
}

// A job of several tasks killed in task 2 finishes with RESUME=1 set once for
// the job: tasks without a checkpoint start, task 2 resumes.
TEST_F(DmrgCheckpoint, JobResumesItsKilledTask)
{
  const std::string job = replaced(physics, "L=8\n", "");
  const std::string tasks = "{ L=6 }\n{ L=8 }\n{ L=6, J=0.5 }\n";
  parameters("multitask", job + tasks);
  run("multitask", "", "kill:12");
  EXPECT_TRUE(fs::exists(dir("multitask") / "parameters.task2.checkpoint" / "progress"));
  // parameter2xml does not overwrite the inputs of a finished job
  fs::remove(dir("multitask") / "parameters.out.xml");
  // a parameter after the task blocks would apply to no task
  parameters("multitask", job + "RESUME=1\n" + tasks);
  const Outcome run = this->run("multitask");
  EXPECT_TRUE(run.ok()) << run.output;
  EXPECT_TRUE(run.says("resuming from checkpoint"));
  for (const std::string task : {"1", "2", "3"})
    EXPECT_TRUE(fs::exists(dir("multitask") / ("parameters.task" + task + ".out.xml"))) << "task " << task;
}

TEST_F(DmrgCheckpoint, CheckpointOfOtherParametersIsKept)
{
  run("params", "", "kill:4");
  parameters("params", physics + "h=0.1");
  expect_refused(run("params"), "Set RESUME=1");
  parameters("params", physics + "h=0.1\nRESUME=1");
  expect_refused(run("params"), "belongs to other parameters");
  EXPECT_TRUE(fs::exists(checkpoint("params") / "progress"));
}

// Version 1 is the format before BMatrix files lost their unused hash members.
TEST_F(DmrgCheckpoint, CheckpointOfOtherVersionIsKept)
{
  run("version", "", "kill:4");
  const fs::path meta = checkpoint("version") / "meta";
  write(meta, replaced(read(meta), "ALPS DMRG checkpoint 2", "ALPS DMRG checkpoint 1"));
  resume("version");
  expect_refused(run("version"), "unreadable or from another version");
  EXPECT_TRUE(fs::exists(checkpoint("version") / "progress"));
}

// A checkpoint file that is missing or truncated is never resumed from: DMTK
// would go on with an empty block and give wrong results.
TEST_F(DmrgCheckpoint, DamagedCheckpointIsKept)
{
  for (const std::string damage : {"missing", "truncated"}) {
    SCOPED_TRACE(damage);
    run(damage, "", "kill:6");
    std::vector<fs::path> blocks;
    for (const auto& entry : fs::directory_iterator(checkpoint(damage)))
      if (entry.path().filename().string().rfind("block_", 0) == 0)
        blocks.push_back(entry.path());
    ASSERT_FALSE(blocks.empty());
    if (damage == "missing")
      fs::remove(blocks.front());
    else
      write(blocks.front(), "short");
    resume(damage);
    expect_refused(run(damage), "it is damaged");
    EXPECT_TRUE(fs::exists(checkpoint(damage) / "progress"));
  }
}

// A checkpoint that every resumed run fails on before completing an iteration
// is refused after two attempts.
TEST_F(DmrgCheckpoint, CheckpointIsRefusedAfterTwoFailedResumes)
{
  run("attempts", "", "kill:6");
  resume("attempts");
  for (int attempt = 1; attempt <= 2; ++attempt)
    EXPECT_TRUE(run("attempts", "", "kill-iter:1").says("resuming")) << "attempt " << attempt;
  expect_refused(run("attempts"), "failed before completing an iteration");
}

// Runs killed after completing an iteration are not counted (#371): three
// kills in the final sweep, which is never checkpointed, still resume.
TEST_F(DmrgCheckpoint, KillsAfterAnIterationAreNotCounted)
{
  const std::string e0 = reference();
  run("final_kills", "", "kill:16");
  resume("final_kills");
  for (int attempt = 1; attempt <= 3; ++attempt)
    EXPECT_FALSE(run("final_kills", "", "kill-iter:2").ok()) << "kill " << attempt << " did not happen";
  const Outcome run = this->run("final_kills");
  EXPECT_TRUE(run.ok()) << run.output;
  EXPECT_EQ(energy_of("final_kills"), e0);
}

// A checkpoint in a sweep beyond SWEEPS is refused, not run to the final sweep
// (#495). That is not counted as a failed attempt: it resumes with enough sweeps.
TEST_F(DmrgCheckpoint, CheckpointBeyondSweepsIsRefused)
{
  const std::string e0 = reference();
  run("fewer", "", "kill:12");
  parameters("fewer", replaced(physics, "SWEEPS=2", "SWEEPS=1") + "RESUME=1");
  for (int attempt = 1; attempt <= 3; ++attempt) {
    SCOPED_TRACE(attempt);
    expect_refused(run("fewer"), "in sweep 2, beyond SWEEPS = 1");
  }
  EXPECT_TRUE(fs::exists(checkpoint("fewer") / "progress"));
  resume("fewer");
  const Outcome run = this->run("fewer");
  EXPECT_TRUE(run.ok()) << run.output;
  EXPECT_TRUE(run.says("resuming from checkpoint")) << run.output;
  EXPECT_EQ(energy_of("fewer"), e0);
}

// RESUME needs checkpoints and excludes START_SWEEP.
TEST_F(DmrgCheckpoint, ResumeNeedsCheckpointsAndExcludesStartSweep)
{
  expect_refused(run("resume_off", "RESUME=1\nCHECKPOINT=0"), "RESUME=1 needs checkpoints");
  expect_refused(run("resume_start", "RESUME=1\nSTART_SWEEP=1"),
                 "RESUME and START_SWEEP cannot be used together");
}

// SCRATCH_IN_MEMORY keeps the files in memory and writes them to the checkpoint
// only on SIGTERM, SIGINT, SIGQUIT (and then ends the run), SIGUSR1 or SIGUSR2.
TEST_F(DmrgCheckpoint, InMemoryRunWritesItsCheckpointOnSigterm)
{
  const std::string e0 = reference();
  EXPECT_FALSE(run("memory", "SCRATCH_IN_MEMORY=1", "memory-term:5").ok());
  EXPECT_TRUE(fs::exists(checkpoint("memory") / "progress"));
  for (const std::string lanczos : {"iter_ALPS.dat", "vectors_ALPS.dat"})
    EXPECT_FALSE(fs::exists(checkpoint("memory") / lanczos)) << lanczos;
  resume("memory", "SCRATCH_IN_MEMORY=1");
  const Outcome run = this->run("memory");
  EXPECT_TRUE(run.ok()) << run.output;
  EXPECT_TRUE(run.says("resuming from checkpoint"));
  EXPECT_EQ(energy_of("memory"), e0);
  EXPECT_FALSE(fs::exists(checkpoint("memory")));
}

TEST_F(DmrgCheckpoint, InMemoryRunWritesItsCheckpointOnlyWhenAsked)
{
  const std::string e0 = reference();
  const Outcome quiet = run("memory_quiet", "SCRATCH_IN_MEMORY=1");
  EXPECT_TRUE(quiet.ok()) << quiet.output;
  EXPECT_FALSE(quiet.says("changed in-memory files to the checkpoint"));
  const Outcome usr1 = run("memory_usr1", "SCRATCH_IN_MEMORY=1", "memory-usr1:3");
  EXPECT_TRUE(usr1.ok()) << usr1.output;
  EXPECT_TRUE(usr1.says("changed in-memory files to the checkpoint"));
  EXPECT_EQ(energy_of("memory_usr1"), e0);
}

// The checkpoint of an in-memory run resumes on disk, and the other way round.
TEST_F(DmrgCheckpoint, CheckpointsMoveBetweenMemoryAndDisk)
{
  const std::string e0 = reference();
  run("memory_to_disk", "SCRATCH_IN_MEMORY=1", "memory-term:5");
  resume("memory_to_disk");
  run("memory_to_disk");
  EXPECT_EQ(energy_of("memory_to_disk"), e0);
  run("disk_to_memory", "", "throw:5");
  resume("disk_to_memory", "SCRATCH_IN_MEMORY=1");
  run("disk_to_memory");
  EXPECT_EQ(energy_of("disk_to_memory"), e0);
}

// A run given TEMP_DIRECTORY keeps its files there, unless CHECKPOINT is set.
TEST_F(DmrgCheckpoint, TempDirectoryRunKeepsNoCheckpointUnlessAsked)
{
  const fs::path scratch = dir("scratch");
  fs::create_directories(scratch);
  const std::string temp = "TEMP_DIRECTORY=\"" + scratch.string() + "\"";
  run("temp", temp, "kill:4");
  EXPECT_FALSE(fs::exists(checkpoint("temp")));
  run("temp_on", temp + "\nCHECKPOINT=1", "kill:4");
  EXPECT_TRUE(fs::exists(checkpoint("temp_on") / "progress"));
}

// A checkpoint location that cannot be used never fails the run.
TEST_F(DmrgCheckpoint, UnusableLocationDoesNotFailTheRun)
{
  const std::string e0 = reference();
  fs::create_directories(dir("blocked"));
  write(checkpoint("blocked"), "a file in the way\n");
  const Outcome run = this->run("blocked");
  EXPECT_TRUE(run.ok()) << run.output;
  EXPECT_TRUE(run.says("continues without checkpoints")) << run.output;
  EXPECT_EQ(energy_of("blocked"), e0);
}

// A directory that is in the way but is not a checkpoint is left alone.
TEST_F(DmrgCheckpoint, ForeignDirectoryIsLeftAlone)
{
  const std::string e0 = reference();
  fs::create_directories(checkpoint("foreign"));
  write(checkpoint("foreign") / "notes.txt", "keep me\n");
  const Outcome run = this->run("foreign");
  EXPECT_TRUE(run.ok()) << run.output;
  EXPECT_TRUE(run.says("is not a DMRG checkpoint")) << run.output;
  EXPECT_TRUE(fs::exists(checkpoint("foreign") / "notes.txt"));
  EXPECT_EQ(energy_of("foreign"), e0);
  // parameter2xml does not overwrite the inputs of a finished job
  fs::remove(dir("foreign") / "parameters.out.xml");
  resume("foreign");
  const Outcome resumed = this->run("foreign");
  EXPECT_TRUE(resumed.ok()) << resumed.output;
  EXPECT_TRUE(resumed.says("is not a DMRG checkpoint"));
  EXPECT_TRUE(fs::exists(checkpoint("foreign") / "notes.txt"));
}

// Two runs of the same task at once: the one that does not hold the
// checkpoint goes on without it. The holder keeps it for 3 seconds at its
// first commit.
TEST_F(DmrgCheckpoint, ConcurrentRunsDoNotShareTheCheckpoint)
{
  parameters("concurrent", physics);
  const std::string dmrg = quoted(DMRG_EXECUTABLE) + " parameters.in.xml";
  const Outcome both = shell(dir("concurrent"),
                         "export ALPS_DMRG_CHECKPOINT_TEST=sleep:1\n" + dmrg + " &\n" + dmrg + "\nwait");
  EXPECT_TRUE(both.says("another run of this task is using")) << both.output;
}

// KEEP_CHECKPOINT keeps the checkpoint of a successful run, and RESUME=1 with a
// larger SWEEPS continues it. With a constant number of states, one sweep
// continued by a second gives the energy of a two-sweep run.
TEST_F(DmrgCheckpoint, KeptCheckpointContinuesWithMoreSweeps)
{
  const std::string constant = replaced(physics, "MAXSTATES=20", "NUMSTATES=20");
  const std::string one_sweep = replaced(constant, "SWEEPS=2", "SWEEPS=1");
  parameters("keep_reference", constant + "CHECKPOINT=0");
  const Outcome reference = run("keep_reference");
  ASSERT_TRUE(reference.ok()) << reference.output;
  ASSERT_FALSE(energy_of("keep_reference").empty());
  for (const std::string mode : {"disk", "memory"}) {
    SCOPED_TRACE(mode);
    const std::string scratch = mode == "memory" ? "SCRATCH_IN_MEMORY=1\n" : "";
    const std::string name = "keep_" + mode;
    parameters(name, one_sweep + scratch + "KEEP_CHECKPOINT=1");
    const Outcome kept = run(name);
    EXPECT_TRUE(kept.ok()) << kept.output;
    EXPECT_TRUE(kept.says("checkpoint kept in"));
    EXPECT_TRUE(fs::exists(checkpoint(name) / "progress"));
    fs::remove(dir(name) / "parameters.out.xml");
    parameters(name, constant + scratch + "RESUME=1");
    const Outcome continued = run(name);
    EXPECT_TRUE(continued.ok()) << continued.output;
    EXPECT_TRUE(continued.says("resuming from checkpoint after sweep 1/1,")) << continued.output;
    EXPECT_EQ(energy_of(name), energy_of("keep_reference"));
    EXPECT_FALSE(fs::exists(checkpoint(name)));
  }
}
