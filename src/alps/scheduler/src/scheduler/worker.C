/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Libraries
*
* Copyright (C) 1994-2005 by Matthias Troyer <troyer@comp-phys.org>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

/* $Id$ */

#include <alps/random.h>
#include <alps/hdf5/vector.hpp>
#include <alps/scheduler/scheduler.h>
#include <alps/expression.h>
#include <alps/osiris/std/string.h>
#include <alps/osiris/comm.h>
#include <alps/osiris/xdrdump.h>
#include <alps/osiris/mpdump.h>

#include <boost/lexical_cast.hpp>
#include <filesystem>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <random>

namespace alps {
namespace scheduler {

namespace {
// Run 0 of a task seeds its engine with SEED. The run with stream
// SEED_STREAM = k > 0 (set by WorkerTask) seeds it from
// std::seed_seq{lo(SEED), hi(SEED), lo(k), hi(k)}, the same words as
// alps::mcbase, so it does not repeat run 0 of the task with SEED + k.
void seed_engine(buffered_rng_base& engine, const alps::Parameters& parms)
{
  int32_t stream = static_cast<int32_t>(parms.value_or_default("SEED_STREAM", 0));
  if (stream == 0) {
    engine.seed(parms["SEED"]);
    return;
  }
  uint64_t const seed = static_cast<uint64_t>(static_cast<int64_t>(static_cast<int32_t>(parms["SEED"])));
  std::seed_seq seq{static_cast<uint32_t>(seed), static_cast<uint32_t>(seed >> 32),
                    static_cast<uint32_t>(stream), 0u};
  engine.seed(seq);
}
}

//=======================================================================
// Worker
//
// base class for the actual run class which will be implemented by the
// user.
//-----------------------------------------------------------------------

Worker::Worker(const ProcessList& w,const alps::Parameters&  myparms,int32_t n)
  : AbstractWorker(),
    version(MCDump_worker_version),
    node(n),
    parms(myparms),
    where(w),
    engine_ptr(rng_factory.create(rng_name())),
    random(*engine_ptr, boost::uniform_real<>()),
    random_01(*engine_ptr, boost::uniform_real<>()),
    started(false),
    done_(false)
{
  if( node<0||(node>=(int32_t)where.size()&&where.size()!=0))
    throw std::logic_error("illegal node number " + boost::lexical_cast<std::string,int>(n)+" in Worker::Worker");
  
  // TODO: create slave runs

  if (where.size()) seed_engine(*engine_ptr, parms);

  Disorder::seed(parms.value_or_default("DISORDERSEED",0));
}

Worker::Worker(const alps::Parameters&  myparms,int32_t n)
  : AbstractWorker(),
    version(MCDump_worker_version),
    node(n),
    parms(myparms),
    where(1),
    engine_ptr(rng_factory.create(rng_name())),
    random(*engine_ptr, boost::uniform_real<>()),
    random_01(*engine_ptr, boost::uniform_real<>()),
    started(false),
    done_(false)
{
  if( node<0||(node>=(int32_t)where.size()&&where.size()!=0))
    throw std::logic_error("illegal node number " + boost::lexical_cast<std::string,int>(n)+" in Worker::Worker");
  
  // TODO: create slave runs

  if (where.size()) seed_engine(*engine_ptr, parms);

  Disorder::seed(parms.value_or_default("DISORDERSEED",0));
}


Worker::~Worker()
{
  // TODO: delete slave runs!!!
}


void Worker::load_worker(IDump& dump)
{
  int32_t l(dump);
  if(l!=MCDump_run)
    throw std::runtime_error("dump does not contain a run");
  int32_t u;
  dump >> u >> version;
  dump.set_version(version);

  if(version>MCDump_worker_version) {
    std::string msg = "The run on dump is version " 
        + boost::lexical_cast<std::string,int32_t>(version) + 
        + " but this program can read only up to version "
        + boost::lexical_cast<std::string,int32_t>(MCDump_worker_version);
    throw std::runtime_error(msg);
  }

  if (version < 400) {
    dump >> parms;
    std::string state;
    dump >> state;
    std::stringstream rngstream(state);

    if (version < 304 && !parms.defined("RNG"))
      std::clog << "Re-seeding the random number generator since its type has changed from the old version. Please define RNG to the old value of \"lagged_fibonacci607\" to continue with the old generator." << std::endl;
    else
      engine_ptr->read(rngstream);

    if(node==0) {
      int32_t dummy;
      info.load(dump,version);
      if(version<200) 
        dump >> dummy >> dummy >> dummy;
    }
    Disorder::seed(parms.value_or_default("DISORDERSEED",0));
  }
}

void Worker::save_worker(ODump& dump) const
{
  dump << int32_t(MCDump_run) << int32_t(0) << int32_t(MCDump_worker_version);
  if (MCDump_worker_version < 400) {
    dump << parms;
    std::ostringstream rngstream;

    rngstream << *engine_ptr;

    dump << rngstream.str();
    if(node==0)
      dump << info;
  }
 }
 
void Worker::load(hdf5::archive & ar) 
{
  std::string state;
  std::string rngname;
  ar["/parameters"] >> parms;
  ar["/rng"] >> state;
  ar["/rng/@name"] >> rngname;

  std::stringstream rngstream(state);
  if (rngname != rng_name())
    throw std::runtime_error("Created RNG " + rng_name() + " but attenprint to load " + rngname);
  engine_ptr->read(rngstream);
  if (ar.is_data("/rng_buffer")) {
    buffered_rng_base::buffer_type words;
    ar["/rng_buffer"] >> words;
    engine_ptr->restore_unread_words(words);
  }
  if(node == 0)
      ar["/log/alps"] >> info;
  Disorder::seed(parms.value_or_default("DISORDERSEED",0));
}

void Worker::save(hdf5::archive & ar) const 
{
  std::ostringstream rngstream;
  rngstream << *engine_ptr;
  ar["/parameters"] << parms;
  ar["/rng"] << rngstream.str();
  ar["/rng/@name"] << rng_name();
  ar["/rng_buffer"] << engine_ptr->unread_words();
  if(node == 0)
      ar["/log/alps"] << info;
}

TaskInfo Worker::get_info() const
{
  return info;
}


void Worker::halt_worker()
{
  halt(); // user halt
  if(node==0)
    info.halt(); // store info about halting
}


void Worker::change_phase(const std::string& p)
{
  if(node==0) {
    info.halt(); // store info about halting
    info.start(p); // new phase
  }
}


// start/restart the run
void Worker::start_worker()
{
  if(node==0) 
    info.start(work_phase()); // store info about starting
  started=true;
  done_=false;
  start(); // user start
  // TODO: start all slaves
  // TODO: start thread
}

                
// do some work
// A run stops stepping once its work is done, so it performs the same number
// of steps however often the scheduler asks whether the task is finished. It
// resumes only if it is started again or its parameters change.
void Worker::run()
{
  if (!started || done_)
    return;
  if (work_done() >= 1.)
    done_ = true;
  else
    dostep();
}


void Worker::write_xml(const std::filesystem::path&) const
{
  throw std::runtime_error("XML output not implemented for the worker");
}

void Worker::load_from_file(const std::filesystem::path& fn,const std::filesystem::path& hdf5path)
{
#ifdef ALPS_HAVE_HDF5
  if (std::filesystem::exists(hdf5path)) {
      hdf5::archive ar(hdf5path.string());
      ar["/"] >> *this;
  }
#endif
  IXDRFileDump dump(fn);
  load_worker(dump);
}

void Worker::save_to_file(const std::filesystem::path& fnpath, const std::filesystem::path& hdf5path) const
{
  std::filesystem::path bakpath=fnpath.parent_path()/(fnpath.filename().string()+".bak");
  bool backup=std::filesystem::exists(fnpath);
  
#ifdef ALPS_HAVE_HDF5
  std::filesystem::path hdf5bakpath =  fnpath.parent_path()/(hdf5path.filename().string()+".bak");
  backup =  backup || std::filesystem::exists(fnpath);
  {
    std::filesystem::path p = backup ? hdf5bakpath : hdf5path;
    if (std::filesystem::exists(p))
      std::filesystem::remove(p);
    hdf5::archive worker_ar(p.string(), "a");
    worker_ar["/"] << *this;
  } // close file
  if (backup) {
    if (std::filesystem::exists(hdf5path))
      std::filesystem::remove(hdf5path);
    std::filesystem::rename(hdf5bakpath,hdf5path);
  }
#endif

  {
    OXDRFileDump dump(backup ? bakpath : fnpath);
    save_worker(dump);
  } // close file
  if (backup) {
    if (std::filesystem::exists(fnpath))
      std::filesystem::remove(fnpath);
    std::filesystem::rename(bakpath,fnpath);
  }
}

bool Worker::handle_message(const Process& master,int32_t tag) {
  IMPDump message;
  OMPDump dump;
  std::string name1, name2;
  alps::Parameters parms;
  ResultType res;
  switch (tag) {
    case MCMP_startRun:
      message.receive(master,MCMP_startRun);
      start_worker();
      return true;

    case MCMP_haltRun:
      message.receive(master,MCMP_haltRun);
      halt();
      return true;

    case MCMP_load_run_from_file:
      message.receive(master,MCMP_load_run_from_file);
      message >> name1 >> name2;
      load_from_file(std::filesystem::path(name1),std::filesystem::path(name2));
      break;
          
    case MCMP_save_run_to_file:
      message.receive(master,MCMP_save_run_to_file);
      message >> file_name1 >> file_name2;
      save_to_file(std::filesystem::path(file_name1),std::filesystem::path(file_name2));
      return true;

    case MCMP_get_run_work:
      message.receive(master,MCMP_get_run_work);
      dump << work_done();
      dump.send(master,MCMP_run_work);
      return true;

    case MCMP_get_summary:
      // return the summary of this task to the master
      message.receive(master,MCMP_get_summary);
      res = get_summary();
      dump << res.T << res.mean << res.error << res.count;
      dump.send(master,MCMP_summary);
      return true;

    case MCMP_get_run_info:
      message.receive(master,MCMP_get_run_info);
      dump << get_info() << file_name1 << file_name2;
      dump.send(master,MCMP_run_info);
      return true;
      
    case MCMP_set_parameters:
      message.receive(master,MCMP_set_parameters);
      message >> parms;
      set_parameters(parms);
      return true;
      
    default:
      break;
  }
  return false;
}

std::string Worker::work_phase()
{
  return "";
}

void Worker::set_parameters(const alps::Parameters& p)
{
  done_=false; // more work may have been asked for, for example a larger SWEEPS
  for (Parameters::const_iterator it = p.begin(); it != p.end(); ++it) {
    if(it->key() != "SEED" && 
      !same_values(simplify_value(parms[it->key()],parms),simplify_value(it->value(),p),1e-6)) {
      if(!(change_parameter(it->key(), it->value()) ||
          Worker::change_parameter(it->key(), it->value()))) {
        std::cerr << "parameters do not match: " << it->key() << ", value: " 
        << parms[it->key()] << " [= " << simplify_value(parms[it->key()],parms)
        << "], value2: " 
        << it->value() << " [= " << simplify_value(it->value(),p) << "]" << std::endl;
        throw std::runtime_error("Cannot change parameter " + it->key());
      }
      parms[it->key()]=it->value();
    }    
  }
}

bool Worker::change_parameter(const std::string& p, const alps::StringValue&)
{
  return p=="SEED";
}

void Worker::dostep()
{
}

double Worker::work_done() const
{
  return 0.;
}

ResultType Worker::get_summary() const
{
  std::cerr << "\nWorker:;get_summary() called - this should not happen!!\n";
  return ResultType();
}
} // namespace scheduler
} // namespace alps

