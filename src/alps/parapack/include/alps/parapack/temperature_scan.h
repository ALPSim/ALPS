/*****************************************************************************
*
* ALPS Project: Algorithms and Libraries for Physics Simulations
*
* ALPS Libraries
*
* Copyright (C) 1997-2010 by Synge Todo <wistaria@comp-phys.org>
*
* ALPS Project: https://alps.comp-phys.org/
* SPDX-License-Identifier: MIT
*
*****************************************************************************/

#ifndef PARAPACK_TEMPERATURE_SCAN_H
#define PARAPACK_TEMPERATURE_SCAN_H

#include "mc_worker.h"
#include "montecarlo.h"
#include <alps/expression.h>
#include <alps/osiris.h>
#include <boost/shared_ptr.hpp>

namespace alps {
namespace parapack {

template<typename WORKER>
class temperature_scan_adaptor : public abstract_worker {
private:
  typedef WORKER worker_type;

public:
  static std::string version() { return worker_type::version(); }
  static void print_copyright(std::ostream& out) { worker_type::print_copyright(out); }

  temperature_scan_adaptor(alps::Parameters const& params)
    : temperature_scan_adaptor(params, input::read_mc_steps_parameters(params),
                               input::read_temperature_scan_parameters(params)) {}
  temperature_scan_adaptor(alps::Parameters const& params, input::mc_steps_parameters const& steps,
                           input::temperature_scan_parameters const& scan)
    : steps_(steps),
      num_temps_(scan.num_temperatures),
      temp_init_(scan.initial_temperature),
      temp_diff_(scan.diff_temperature),
      stage_(0), mcs_(steps) {
    if (scan.initial_thermalization)
      mcs_.set_thermalization(*scan.initial_thermalization);
    worker_.reset(new worker_type(params));
    std::cout << "TEMPSCAN: number of temperatures = " << num_temps_ << std::endl;
    std::cout << "TEMPSCAN: initial temperature = " << temp_init_ << std::endl;
    std::cout << "TEMPSCAN: final temperature = " << temp_init_ + (num_temps_ - 1) * temp_diff_
              << std::endl;
  }
  virtual ~temperature_scan_adaptor() {}

  void init_observables(alps::Parameters const& params, std::vector<alps::alea::observable_set>& obs) {
    obs.resize(num_temps_);
    for (int p = 0; p < num_temps_; ++p) {
      worker_->init_observables(params, obs[p]);
    }
  }

  void run(std::vector<alps::alea::observable_set>& obs) {
    bool is_thermalized = mcs_.is_thermalized();
    double progress = mcs_.progress();
    if (stage_ < num_temps_ && progress < 1) {
      ++mcs_;
      worker_->set_beta(1.0 / (temp_init_ + stage_ * temp_diff_));
      worker_->run(obs[stage_]);
      if (!is_thermalized && mcs_.is_thermalized()) obs[stage_].reset();
      if (progress < 1 && mcs_.progress() >= 1) {
        ++stage_;
        mcs_ = steps_; // reinitialize mcs_
      }
    }
  }

  void save(alps::ODump& dp) const {
    dp << stage_ << mcs_;
    worker_->save(dp);
  }
  void load(alps::IDump& dp) {
    dp >> stage_ >> mcs_;
    worker_->load(dp);
  }

  bool is_thermalized() const { return stage_ > 0 || mcs_.is_thermalized(); }
  double progress() const { return (stage_ + mcs_.progress()) / num_temps_; }

private:
  mc_steps steps_;
  int num_temps_;
  double temp_init_, temp_diff_;

  int stage_;
  mc_steps mcs_;

  boost::shared_ptr<worker_type> worker_;
};

} // end namespace parapack
} // end namespace alps

#endif // PARAPACK_TEMPERATURE_SCAN_H
