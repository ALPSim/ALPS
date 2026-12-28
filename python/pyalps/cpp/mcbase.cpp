/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *
 *                                                                                 *
 * ALPS Project: Algorithms and Libraries for Physics Simulations                  *
 *                                                                                 *
 * ALPS Libraries                                                                  *
 *                                                                                 *
 * Copyright (C) 2010 - 2011 by Lukas Gamper <gamperl@gmail.com>                   *
 *                              Matthias Troyer <troyer@comp-phys.org>             *
 *               2026       by the ALPS collaboration                              *
 *                                                                                 *
 * Permission is hereby granted, free of charge, to any person obtaining           *
 * a copy of this software and associated documentation files (the "Software"),    *
 * to deal in the Software without restriction, including without limitation       *
 * the rights to use, copy, modify, merge, publish, distribute, sublicense,        *
 * and/or sell copies of the Software, and to permit persons to whom the           *
 * Software is furnished to do so, subject to the following conditions:            *
 *                                                                                 *
 * The above copyright notice and this permission notice shall be included         *
 * in all copies or substantial portions of the Software.                          *
 *                                                                                 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS         *
 * OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,     *
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE     *
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER          *
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING         *
 * FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER             *
 * DEALINGS IN THE SOFTWARE.                                                       *
 *                                                                                 *
 * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// pyngsbase_c — nanobind port.
//
// Trampoline (PyMCBase) forwards the three pure-virtual mcbase methods
// (update / measure / fraction_completed) back into the Python subclass
// through nanobind's trampoline support. Binding mcbase itself with
// PyMCBase as its alias preserves the public base class of downstream
// simulations, as in the Boost.Python bindings.
//
// Params ingestion: the public alps::mcbase ctor wants an alps::params
// defined by mcbase::define_parameters. We convert nb::dict → alps::params
// at the binding boundary through ../dict_to_params.hpp, so mcbase, params
// and the application modules ingest parameters identically.
#define PY_ARRAY_UNIQUE_SYMBOL pyngsbase_PyArrayHandle
#include <alps/mc/mcbase.hpp>
#include <alps/hdf5/archive.hpp>
#include <nanobind/nanobind.h>
#include "archive_savable.hpp"
#include <nanobind/make_iterator.h>
#include <nanobind/stl/function.h>
#include <nanobind/trampoline.h>
namespace nb = nanobind;
#include <cstddef>
#include <functional>
#include <sstream>
#include <type_traits>
#include <utility>
#include "dict_to_params.hpp"
namespace alps {
    static_assert(std::has_virtual_destructor<mcbase>::value,
                  "mcbase must safely destroy nanobind trampoline aliases");

    // mcbase's parameters, random number generator and measurements are
    // protected, and ALPSCore's mcbase has no accessors. Naming the members
    // through a derived class gives pointers to mcbase's own members, which
    // reach them in any simulation, whatever its class.
    struct mcbase_members : mcbase {
        using mcbase::parameters;
        using mcbase::random;
        using mcbase::measurements;
    };

    // Trampoline: holds Python overrides for pure-virtuals.
    class PyMCBase : public mcbase {
        public:
            // mcbase (src/alps/mc/include/alps/mc/mcbase.hpp) declares five virtuals:
            // update / measure / fraction_completed (pure) and
            // save(archive&) / load(archive&); all five must be
            // forwarded so Python overrides are seen by C++ callers.
            NB_TRAMPOLINE(mcbase);
            PyMCBase(nb::dict const & arg,
                     std::size_t seed_offset = 42,
                     nb::handle /*communicator*/ = nb::none())
                : mcbase(defined(arg), seed_offset)
            {}

            // The dict's values, supplied as text, with mcbase's definitions
            // (SEED); the Python simulation reads the rest as supplied.
            static parameters_type defined(nb::dict const & arg) {
                parameters_type parameters = pyalps::params_from_dict(arg);
                mcbase::define_parameters(parameters);
                std::ostringstream missing;
                if (parameters.has_missing(missing))
                    throw nb::value_error(missing.str().c_str());
                return parameters;
            }
            void update() override {
                NB_OVERRIDE_PURE(update);
            }
            void measure() override {
                NB_OVERRIDE_PURE(measure);
            }
            double fraction_completed() const override {
                NB_OVERRIDE_PURE(fraction_completed);
            }
            // Non-pure: fall through to the C++ implementation when the
            // Python subclass doesn't override (NB_OVERRIDE, not _PURE).
            void save(alps::hdf5::archive & ar) const override {
                NB_OVERRIDE(save, ar);
            }
            void load(alps::hdf5::archive & ar) override {
                NB_OVERRIDE(load, ar);
            }
    };
}
NB_MODULE(pyngsbase_c, m) {
    nb::class_<alps::mcbase, alps::PyMCBase>(m, "mcbase")
        // Retain the legacy third argument without binding Boost.MPI. The
        // Boost.Python-era constructor accepted a communicator but never
        // passed it to alps::mcbase (which has no communicator constructor),
        // so accepting and ignoring it is behaviorally faithful. Python-side
        // communication is provided by pyalps.mpi's mpi4py adapter.
        .def(nb::init<nb::dict const &, std::size_t, nb::handle>(),
             nb::arg("dict"),
             nb::arg("seed_offset") = 42,
             nb::arg("communicator") = nb::none())
        .def_prop_ro(
            "random",
            [](alps::mcbase & self) -> alps::random01 & {
                return self.*(&alps::mcbase_members::random);
            },
            nb::rv_policy::reference_internal)
        .def_prop_ro(
            "parameters",
            [](alps::mcbase & self) -> alps::mcbase::parameters_type & {
                return self.*(&alps::mcbase_members::parameters);
            },
            nb::rv_policy::reference_internal)
        .def_prop_ro(
            "measurements",
            [](alps::mcbase & self) -> alps::accumulators::accumulator_set & {
                return self.*(&alps::mcbase_members::measurements);
            },
            nb::rv_policy::reference_internal)
        .def("run",
             [](alps::mcbase & self, nb::object stop_callback) {
                 return self.run([stop_callback = std::move(stop_callback)]() -> bool {
                     nb::gil_scoped_acquire gil;
                     // Python is shutting down: stop instead of calling it.
                     if (!gil.is_valid()) return true;
                     return nb::cast<bool>(stop_callback());
                 });
             })
        // Pure-virtual methods are bound on the base class; the trampoline
        // forwards each call into the Python subclass.
        .def("update",             &alps::mcbase::update)
        .def("measure",            &alps::mcbase::measure)
        .def("fraction_completed", &alps::mcbase::fraction_completed)
        // Bind the BASE implementations with qualified calls so that they do
        // not dispatch virtually. Binding &alps::mcbase::save as a
        // pointer-to-member dispatches through the vtable, so a Python
        // subclass that overrode save() and then called
        // ngs.mcbase.save(self, ar) -- or super().save(ar) -- re-entered its
        // own override and ran the body twice. Overriding subclasses still
        // reach C++ through the trampoline's NB_OVERRIDE, which is unaffected.
        .def("save", [](alps::mcbase const & self, alps::hdf5::archive & ar) {
                         self.alps::mcbase::save(ar);
                     })
        .def("load", [](alps::mcbase & self, alps::hdf5::archive & ar) {
                         self.alps::mcbase::load(ar);
                     });
    pyalps::mark_archive_savable(m.attr("mcbase"));
}
