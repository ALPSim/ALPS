// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
//
// pyalea_c: the observables and results of <alps/alea/observables.hpp>, for
// the Python classes of pyalps.alea. pyalps.ngs binds alps::accumulators
// instead, see accumulator_handles.hpp.

#include <nanobind/nanobind.h>
#include "archive_savable.hpp"
#include <nanobind/ndarray.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <alps/alea/observables.hpp>
#include <alps/alea/observables_io.hpp>
#include <alps/hdf5/archive.hpp>

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace nb = nanobind;
namespace alea = alps::alea;

namespace pyalps {

/// A result of <alps/alea/observables.hpp>, or none.
struct alea_result {
    std::shared_ptr<alea::observable_result> value;

    alea::observable_result & get() const {
        if (!value)
            throw nb::value_error("result has no measurements");
        return *value;
    }
};

} // namespace pyalps

using result = pyalps::alea_result;

namespace {

result wrap(alea::observable_result const & value) {
    return result{std::make_shared<alea::observable_result>(value)};
}

// An observable with binning analysis and bins for jackknife. A bin number of
// 0 asks for the default, 128; bins come in pairs, so an odd number is
// rounded up.
alea::observable declare(std::string const & name, std::uint32_t binnum) {
    return alea::observable(name).bins(binnum ? binnum + binnum % 2 : 128);
}

// Appends a sample. One that does not fit the observable, such as a vector of
// another size, is a ValueError.
void append_sample(alea::accumulator & self, double const * values, std::size_t size) {
    try {
        self.add(values, size);
    } catch (std::exception const & error) {
        throw nb::value_error(error.what());
    }
}

void append(alea::accumulator & self, nb::object const & data) {
    if (nb::isinstance<nb::int_>(data) || nb::isinstance<nb::float_>(data)) {
        double const value = nb::cast<double>(data);
        append_sample(self, &value, 1);
        return;
    }
    try {
        auto array = nb::cast<nb::ndarray<double const, nb::c_contig>>(data);
        append_sample(self, array.data(), array.size());
    } catch (nb::cast_error const &) {
        throw nb::type_error("observable samples must be numeric scalars or contiguous float64 arrays");
    }
}

// Allocate a heap-owned 1-D numpy array of T and copy `n` elements from `src`.
template <typename T>
nb::ndarray<nb::numpy, T> make_1d(T const * src, std::size_t n) {
    T * buf = new T[n ? n : 1];
    if (n) std::memcpy(buf, src, n * sizeof(T));
    nb::capsule owner(buf, [](void * p) noexcept {
        delete[] static_cast<T *>(p);
    });
    std::size_t shape[1] = { n };
    return nb::ndarray<nb::numpy, T>(buf, 1, shape, owner);
}

nb::object vec_to_numpy(std::vector<double> const & v) {
    return nb::cast(make_1d<double>(v.data(), v.size()));
}

} // namespace

NB_MODULE(pyalea_c, m) {
    // Takes numbers only.
    m.def("createRealObservable", [](std::string const & name, std::uint32_t binnum) {
        return alea::accumulator(declare(name, binnum).components(1));
    }, nb::arg("name"), nb::arg("binnum") = 0);
    // Takes arrays, all of the size of the first.
    m.def("createRealVectorObservable", [](std::string const & name, std::uint32_t binnum) {
        return alea::accumulator(declare(name, binnum));
    }, nb::arg("name"), nb::arg("binnum") = 0);

    nb::class_<alea::accumulator>(m, "observable")
        .def("__lshift__",
             [](alea::accumulator & self, nb::object const & data) -> alea::accumulator & {
                 append(self, data);
                 return self;
             },
             nb::rv_policy::none)
        .def_prop_ro("count", [](alea::accumulator const & self) { return self.count(); })
        // Appends the measurements of an independent run.
        .def("merge", [](alea::accumulator & self, alea::accumulator const & other) {
            alea::observable_set mine, theirs;
            mine.insert(self.name(), self);
            theirs.insert(self.name(), other);
            mine.merge(theirs.results());
        });

    m.def("observable2result", [](alea::accumulator const & observable) {
        return wrap(observable.result());
    });

    // A function of results by jackknife: `f` takes the means of all
    // operands, one after the other, as one numpy array, and returns those of
    // the result. Every operand needs bins.
    m.def("transform", [](nb::callable f, std::vector<result> const & operands) {
        std::vector<alea::observable_result> values;
        for (result const & operand : operands)
            values.push_back(operand.get());
        auto function = [f](std::vector<double> const & x) {
            nb::gil_scoped_acquire gil;
            nb::object out = f(vec_to_numpy(x));
            std::vector<double> y;
            for (nb::handle item : out)
                y.push_back(nb::cast<double>(item));
            return y;
        };
        return wrap(alea::transform(function, values));
    }, nb::arg("f"), nb::arg("operands"));

    // Independent runs as one result; see alps::alea::join.
    m.def("join", [](std::vector<result> const & runs) {
        std::vector<alea::observable_result> values;
        for (result const & run : runs)
            values.push_back(run.get());
        return wrap(alea::join(values));
    }, nb::arg("runs"));

    // A result of these numbers, without bins: it scales and shifts by
    // numbers exactly, but cannot enter other functions of results.
    m.def("stored", [](std::vector<double> const & mean, std::vector<double> const & error,
                       std::uint64_t count, bool scalar, std::vector<double> const & variance,
                       std::vector<double> const & tau) {
        alea::stored_numbers numbers;
        numbers.count = count;
        numbers.scalar = scalar;
        numbers.mean = mean;
        numbers.error = error;
        numbers.variance = variance;
        numbers.tau = tau;
        try {
            return wrap(alea::stored_result("", numbers));
        } catch (std::invalid_argument const & e) {
            throw nb::value_error(e.what());
        }
    }, nb::arg("mean"), nb::arg("error"), nb::arg("count"), nb::arg("scalar"),
       nb::arg("variance") = std::vector<double>(), nb::arg("tau") = std::vector<double>());

    // The components `indices` of a result: its numbers for them, and its
    // bins if it has its own.
    m.def("select", [](result const & self, std::vector<std::size_t> const & indices, bool scalar) {
        alea::observable_result const & a = self.get();
        for (std::size_t i : indices)
            if (i >= a.size())
                throw nb::index_error("component out of range");
        if (a.is_histogram())
            throw nb::value_error("components of a histogram cannot be selected");
        // Measured bins come along when they hold every sample; otherwise,
        // as for a function of results, the components are a function.
        std::vector<std::vector<double> > bins;
        if (a.has_bins()) {
            try {
                bins = a.bin_means();
            } catch (std::logic_error const &) {
                bins.clear();
            }
            if (!a.sign().empty() || bins.empty() || bins.size() * a.bin_size() != a.count()) {
                auto pick = [indices](std::vector<double> const & x) {
                    std::vector<double> y;
                    for (std::size_t i : indices)
                        y.push_back(x[i]);
                    return y;
                };
                return wrap(alea::transform(pick, {a}));
            }
        }
        alea::stored_numbers numbers;
        if (!bins.empty()) {
            numbers.bin_size = a.bin_size();
            for (std::vector<double> const & bin : bins) {
                std::vector<double> picked;
                for (std::size_t i : indices)
                    picked.push_back(bin[i]);
                numbers.bins.push_back(picked);
            }
        }
        numbers.count = a.count();
        numbers.scalar = scalar;
        std::vector<double> const mean = a.mean_vector(), error = a.error_vector(),
            variance = a.variance_vector(), tau = a.tau_vector();
        std::vector<alea::error_convergence> const converged = a.converged_vector();
        for (std::size_t i : indices) {
            numbers.mean.push_back(mean[i]);
            numbers.error.push_back(error[i]);
            numbers.variance.push_back(variance[i]);
            numbers.tau.push_back(tau[i]);
            numbers.converged.push_back(converged[i]);
            numbers.binning_errors.push_back(a.binning_errors(i));
            if (!a.labels().empty())
                numbers.labels.push_back(a.labels()[i]);
        }
        return wrap(alea::stored_result("", numbers));
    }, nb::arg("result"), nb::arg("indices"), nb::arg("scalar"));

    using R = result;
    nb::class_<R>(m, "result")
        .def(nb::init<>())
        .def_prop_ro("count", [](R const & self) -> std::size_t {
            return self.value ? self.value->count() : 0;
        })
        .def_prop_ro("size", [](R const & self) -> std::size_t { return self.value ? self.value->size() : 0; })
        .def_prop_ro("has_bins", [](R const & self) { return self.value && self.value->has_bins(); })
        .def_prop_ro("mean_vector", [](R const & self) { return vec_to_numpy(self.get().mean_vector()); })
        .def_prop_ro("error_vector", [](R const & self) { return vec_to_numpy(self.get().error_vector()); })
        .def_prop_ro("tau_vector", [](R const & self) { return vec_to_numpy(self.get().tau_vector()); })
        .def_prop_ro("variance_vector", [](R const & self) { return vec_to_numpy(self.get().variance_vector()); })
        .def_prop_ro("converged_vector", [](R const & self) {
            std::vector<int> flags;
            for (alea::error_convergence c : self.get().converged_vector())
                flags.push_back(static_cast<int>(c));
            return flags;
        })
        // The bin means, one row per bin, of a result with any number of components.
        .def_prop_ro("bin_matrix", [](R const & self) {
            std::vector<std::vector<double> > const bins = self.get().bin_means();
            std::size_t const n = bins.size(), size = self.get().size();
            double * buf = new double[n * size ? n * size : 1];
            for (std::size_t b = 0; b != n; ++b)
                for (std::size_t i = 0; i != size; ++i)
                    buf[b * size + i] = bins[b][i];
            nb::capsule owner(buf, [](void * p) noexcept { delete[] static_cast<double *>(p); });
            std::size_t shape[2] = { n, size };
            return nb::cast(nb::ndarray<nb::numpy, double>(buf, 2, shape, owner));
        })

        .def("__neg__", [](R const & self) { return wrap(-self.get()); })
        // nb::is_operator() returns NotImplemented for other operands.
        .def("__add__", [](R const & a, R const & b) { return wrap(a.get() + b.get()); }, nb::is_operator())
        .def("__add__", [](R const & a, double b) { return wrap(a.get() + b); }, nb::is_operator())
        .def("__radd__", [](R const & a, double b) { return wrap(b + a.get()); }, nb::is_operator())
        .def("__sub__", [](R const & a, R const & b) { return wrap(a.get() - b.get()); }, nb::is_operator())
        .def("__sub__", [](R const & a, double b) { return wrap(a.get() - b); }, nb::is_operator())
        .def("__rsub__", [](R const & a, double b) { return wrap(b - a.get()); }, nb::is_operator())
        .def("__mul__", [](R const & a, R const & b) { return wrap(a.get() * b.get()); }, nb::is_operator())
        .def("__mul__", [](R const & a, double b) { return wrap(a.get() * b); }, nb::is_operator())
        .def("__rmul__", [](R const & a, double b) { return wrap(b * a.get()); }, nb::is_operator())
        .def("__truediv__", [](R const & a, R const & b) { return wrap(a.get() / b.get()); }, nb::is_operator())
        .def("__truediv__", [](R const & a, double b) { return wrap(a.get() / b); }, nb::is_operator())
        .def("__rtruediv__", [](R const & a, double b) { return wrap(b / a.get()); }, nb::is_operator())

        .def("save", [](R const & self, alps::hdf5::archive & ar) {
            alea::save_result(ar, ar.get_context(), self.get());
        })
        // Loads the result at the archive's context. A failed load leaves
        // the result as it was.
        .def("load", [](R & self, alps::hdf5::archive & ar) {
            self.value = std::make_shared<alea::observable_result>(alea::load_result(ar, ar.get_context()));
        });
    pyalps::mark_archive_savable(m.attr("result"));
}
