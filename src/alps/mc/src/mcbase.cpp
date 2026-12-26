/*
 * Copyright (C) 1998-2018 ALPS Collaboration. See COPYRIGHT.TXT
 * All rights reserved. Use is subject to license terms. See LICENSE.TXT
 */

#include <alps/utilities/signal.hpp>
#include <alps/mc/mcbase.hpp>

#include <cstdint>
#include <random>
#include <stdexcept>

namespace alps {

    mcbase::mcbase(parameters_type const & parms, std::size_t seed_offset)
        : parameters(parms)
        , random(static_cast<int>(parameters["SEED"].as<long>()))
    {
        // Stream 0 (rank 0) is the Mersenne twister seeded with SEED. Stream k > 0
        // is seeded from std::seed_seq{lo(SEED), hi(SEED), lo(k), hi(k)}, so it does
        // not repeat stream 0 of the job with SEED + k, as SEED + k did.
        if (seed_offset != 0) {
            std::uint64_t const seed = static_cast<std::uint64_t>(parameters["SEED"].as<long>());
            std::uint64_t const stream = seed_offset;
            std::seed_seq seq{static_cast<std::uint32_t>(seed), static_cast<std::uint32_t>(seed >> 32),
                              static_cast<std::uint32_t>(stream), static_cast<std::uint32_t>(stream >> 32)};
            random.engine().seed(seq);
        }
        alps::signal::listen();
    }

    mcbase::parameters_type& mcbase::define_parameters(parameters_type & parameters) {
        return parameters.define<long>("SEED", 42, "PRNG seed");
    }

  void mcbase::save(std::string const & filename) const {
        alps::hdf5::archive ar(filename, "w");
        ar["/simulation/realizations/0/clones/0"] << *this;
    }

    void mcbase::load(std::string const & filename) {
        alps::hdf5::archive ar(filename);
        ar["/simulation/realizations/0/clones/0"] >> *this;
    }

    bool mcbase::run(boost::function<bool ()> const & stop_callback) {
        bool stopped = false;
        while(!(stopped = stop_callback()) && fraction_completed() < 1.) {
            update();
            measure();
        }
        return !stopped;
    }

    // implement a nice keys(m) function
    mcbase::result_names_type mcbase::result_names() const {
        result_names_type names;
        for(observable_collection_type::const_iterator it = measurements.begin(); it != measurements.end(); ++it)
            names.push_back(it->first);
        return names;
    }

    mcbase::result_names_type mcbase::unsaved_result_names() const {
        return result_names_type(); 
    }

    mcbase::results_type mcbase::collect_results() const {
        return collect_results(result_names());
    }

    mcbase::results_type mcbase::collect_results(result_names_type const & names) const {
        results_type partial_results;
        for(result_names_type::const_iterator it = names.begin(); it != names.end(); ++it){
                partial_results.insert(*it, measurements[*it].result());
        }
        return partial_results;
    }

    void mcbase::save(alps::hdf5::archive & ar) const {
        ar["/parameters"] << parameters;
        ar["measurements"] << measurements;
        ar["checkpoint"] << random;
    }

    void mcbase::load(alps::hdf5::archive & ar) {
        // ALPS addition: ALPS's NGS mcbase stored the generator's state in a
        // group, at checkpoint/engine/engine.
        if (ar.is_group("checkpoint/engine"))
            throw std::runtime_error("the checkpoint was written by the NGS mcbase of an earlier ALPS"
                                     " and cannot be resumed; start a new run");
        ar["/parameters"] >> parameters;
        ar["measurements"] >> measurements;
        ar["checkpoint"] >> random;
    }

}
