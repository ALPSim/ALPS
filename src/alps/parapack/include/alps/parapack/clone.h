/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Libraries
*
* Copyright (C) 1997-2011 by Synge Todo <wistaria@comp-phys.org>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

#ifndef PARAPACK_CLONE_H
#define PARAPACK_CLONE_H

#include <alps/export.h>
#include "clone_info.h"
#include "clone_timer.h"
#include "option.h"
#include "types.h"
#include "worker_factory.h"

#include <alps/alea/observables.hpp>
#include <alps/hdf5.hpp>
#include <alps/osiris.h>
#include <alps/parameter.h>
#include <alps/scheduler/info.h>
#include <stdexcept>

namespace alps {

// The measurements of a clone in its HDF5 file: the results for reading, and
// what is needed to continue measuring. Several sets, as of the replicas of an
// exchange Monte Carlo simulation, are written as sections. With `rank`, they
// are those of one process of a parallel clone.
ALPS_DECL void save_observable(hdf5::archive & ar, cid_t cid,
  std::vector<alps::alea::observable_set> const& obs);
ALPS_DECL void save_observable(hdf5::archive& ar, cid_t cid, int rank,
  std::vector<alps::alea::observable_set> const& obs);

/// A clone written by an earlier version of ALPS, whose measurements this one cannot read
struct earlier_clone_error : std::runtime_error {
  using std::runtime_error::runtime_error;
};

// Returns false if the file holds no measurements of a clone. Measurements
// written by an earlier version of ALPS are refused with earlier_clone_error.
ALPS_DECL bool load_observable(hdf5::archive & ar, cid_t cid,
  std::vector<alps::alea::observable_set>& obs);
ALPS_DECL bool load_observable(hdf5::archive & ar, cid_t cid, int rank,
  std::vector<alps::alea::observable_set>& obs);

class abstract_clone {
public:
  abstract_clone() = default;
  abstract_clone(abstract_clone const&) = delete;
  abstract_clone& operator=(abstract_clone const&) = delete;
  virtual ~abstract_clone() {}
  virtual void run() = 0;
  virtual bool halted() const = 0;
  virtual clone_info const& info() const = 0;

  virtual void load() = 0;
  virtual void save() const = 0;
  virtual void load(hdf5::archive &) = 0;
  virtual void save(hdf5::archive &) const = 0;

  virtual void checkpoint() = 0;
  virtual void suspend() = 0;
};

class ALPS_DECL clone : public abstract_clone {
public:
  clone(std::filesystem::path const& basedir, alps::parapack::option opt, tid_t tid, cid_t cid,
    Parameters const& params, std::string const& base, bool is_new);
  virtual ~clone();

  tid_t task_id() const { return task_id_; }
  cid_t clone_id() const { return clone_id_; }

  void run();
  bool halted() const;
  clone_info const& info() const;

  void load();
  void save() const;
  void load(hdf5::archive & ar);
  void save(hdf5::archive & ar) const;

  void checkpoint();
  void suspend();

  void output() const;

protected:
  void do_halt();

private:
  tid_t task_id_;
  cid_t clone_id_;

  Parameters params_;

  std::filesystem::path basedir_;
  clone_info info_;
  std::vector<alps::alea::observable_set> measurements_;

  dump_policy_t dump_policy_;
  clone_timer timer_;
  clone_timer::loops_t loops_;

  boost::shared_ptr<parapack::abstract_worker> worker_;
};

#ifdef ALPS_HAVE_MPI

struct clone_create_msg_t {
  clone_create_msg_t() {}
  clone_create_msg_t(tid_t tid, cid_t cid, gid_t gid, Parameters const& p, std::string const& bs,
    bool in) : task_id(tid), clone_id(cid), group_id(gid), params(p), base(bs), is_new(in) {}
  tid_t task_id;
  cid_t clone_id;
  gid_t group_id;
  Parameters params;
  std::string base;
  bool is_new;
  void save(ODump& dp) const { dp << task_id << clone_id << group_id << params << base << is_new; }
  void load(IDump& dp) { dp >> task_id >> clone_id >> group_id >> params >> base >> is_new; }
};

struct clone_info_msg_t {
  clone_info_msg_t() {}
  clone_info_msg_t(tid_t tid, cid_t cid, gid_t gid, clone_info const& f)
    : task_id(tid), clone_id(cid), group_id(gid), info(f) {}
  tid_t task_id;
  cid_t clone_id;
  gid_t group_id;
  clone_info info;
  void save(ODump& dp) const { dp << task_id << clone_id << group_id << info; }
  void load(IDump& dp) { dp >> task_id >> clone_id >> group_id >> info; }
};

struct clone_halt_msg_t {
  clone_halt_msg_t() {}
  clone_halt_msg_t(tid_t tid, cid_t cid, gid_t gid) : task_id(tid), clone_id(cid), group_id(gid) {}
  tid_t task_id;
  cid_t clone_id;
  gid_t group_id;
  void save(ODump& dp) const { dp << task_id << clone_id << group_id; }
  void load(IDump& dp) { dp >> task_id >> clone_id >> group_id; }
};

class ALPS_DECL clone_mpi : public abstract_clone {
public:
  clone_mpi(alps::mpi::communicator const& ctrl, alps::mpi::communicator const& work,
    std::filesystem::path const& basedir, alps::parapack::option opt,
    clone_create_msg_t const& msg);
  virtual ~clone_mpi();

  tid_t task_id() const { return task_id_; }
  cid_t clone_id() const { return clone_id_; }

  void run();
  bool halted() const;
  clone_info const& info() const;

  void load();
  void save() const;
  void load(hdf5::archive & ar);
  void save(hdf5::archive & ar) const;

  void checkpoint();
  void suspend();

  void output() const;

protected:
  void do_checkpoint();
  void do_suspend();
  void do_halt();

  void send_info(mcmp_tag_t tag);
  void send_halted();

private:
  alps::mpi::communicator ctrl_, work_;

  tid_t task_id_;
  cid_t clone_id_;
  gid_t group_id_;

  Parameters params_;

  std::filesystem::path basedir_;
  clone_info info_;
  std::vector<alps::alea::observable_set> measurements_;

  dump_policy_t dump_policy_;
  clone_timer timer_;
  clone_timer::loops_t loops_;

  boost::shared_ptr<parapack::abstract_worker> worker_;
};

#endif // ALPS_HAVE_MPI

} // end namespace alps

#endif // PARAPACK_CLONE_H
