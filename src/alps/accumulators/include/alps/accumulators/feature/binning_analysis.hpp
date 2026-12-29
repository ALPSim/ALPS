/*
 * Copyright (C) 1998-2018 ALPS Collaboration. See COPYRIGHT.TXT
 * All rights reserved. Use is subject to license terms. See LICENSE.TXT
 */

#pragma once

#include <alps/config.hpp>

#include <alps/accumulators/feature.hpp>
#include <alps/accumulators/parameter.hpp>
#include <alps/accumulators/feature/mean.hpp>
#include <alps/accumulators/feature/count.hpp>
// ALPS: binning analysis builds on the error feature; include it so that this
// header compiles on its own.
#include <alps/accumulators/feature/error.hpp>

#include <alps/hdf5/archive.hpp>
#include <alps/utilities/stacktrace.hpp>
#include <alps/utilities/short_print.hpp>

#include <alps/numeric/inf.hpp>
#include <alps/numeric/check_size.hpp>
#include <alps/numeric/vector_functions.hpp>
#include <alps/numeric/boost_array_functions.hpp>
#include <alps/numeric/set_negative_0.hpp>
#include <alps/numeric/rectangularize.hpp>
// TODO: make nicer way to use this
#include <alps/type_traits/slice.hpp>
#include <alps/type_traits/change_value_type.hpp>


#include <iomanip>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#include <algorithm> // for std::min
#include <type_traits>

namespace alps {
    namespace accumulators {
        // this should be called namespace tag { struct binning_analysis; }
        // but gcc <= 4.4 has lookup error, so name it different
        struct binning_analysis_tag;

        template<typename T> struct autocorrelation_type
            : public std::conditional<std::is_integral<typename value_type<T>::type>::value, double, typename value_type<T>::type>
        {};

        template<typename T> struct convergence_type {
            typedef typename change_value_type<typename value_type<T>::type, int>::type type;
        };

        template<typename T> struct has_feature<T, binning_analysis_tag> {
            template<typename R, typename C> static char helper(R(C::*)() const);
            template<typename C> static char check(std::integral_constant<std::size_t, sizeof(helper(&C::autocorrelation))>*);
            template<typename C> static double check(...);
            typedef std::integral_constant<bool, sizeof(char) == sizeof(check<T>(0))> type;
            constexpr static bool value = type::value;
        };

        template<typename T> typename autocorrelation_type<T>::type autocorrelation(T const & arg) {
            return arg.autocorrelation();
        }

        namespace detail {

            template<typename A> typename std::enable_if<
                  has_feature<A, binning_analysis_tag>::value
                , typename autocorrelation_type<A>::type
            >::type autocorrelation_impl(A const & acc) {
                return autocorrelation(acc);
            }

            template<typename A> typename std::enable_if<
                  !has_feature<A, binning_analysis_tag>::value
                , typename autocorrelation_type<A>::type
            >::type autocorrelation_impl(A const & /*acc*/) {
                throw std::runtime_error(std::string(typeid(A).name()) + " has no autocorrelation-method" + ALPS_STACKTRACE);
                return *static_cast<typename autocorrelation_type<A>::type *>(NULL);
            }

            // ALPS: whether the errors have stopped growing with the bin length.
            // Takes the errors at bin lengths 1, 2, 4, ..., the last being the one reported,
            // and returns an alps::error_convergence, for vectors one for each element. That
            // enum is in <alps/accumulators/convergence.hpp>, which cannot be included
            // together with <alps/alea.h>, which has the same one.
            int error_convergence(std::vector<long double> const & errors);

            // The same for an error from a jackknife over bins, which has no shorter bins to
            // compare with: whether neighbouring bins are still correlated.
            // Takes the leave-one-out values, in the order of the bins.
            int jackknife_convergence(std::vector<long double> const & left_out);

            // Applies one of these to each element
            template<typename T, typename Rule> int convergence_by_element(std::vector<T> const & values, Rule rule) {
                return rule(std::vector<long double>(values.begin(), values.end()));
            }
            template<typename T, typename Rule>
            std::vector<int> convergence_by_element(std::vector<std::vector<T> > const & values, Rule rule) {
                std::vector<int> converged(values.empty() ? 0 : values.back().size());
                for (std::size_t k = 0; k < converged.size(); ++k) {
                    std::vector<long double> element;
                    for (std::vector<T> const & value : values)
                        element.push_back(value.at(k));
                    converged[k] = rule(element);
                }
                return converged;
            }

            // The worse of two flags, element by element. An empty vector has no flags yet,
            // and a single flag holds for all elements.
            inline void worse_convergence(int & lhs, int rhs) { lhs = std::max(lhs, rhs); }
            inline void worse_convergence(std::vector<int> & lhs, std::vector<int> const & rhs) {
                lhs.resize(std::max(lhs.size(), rhs.size()));
                for (std::size_t k = 0; k < rhs.size(); ++k)
                    lhs[k] = std::max(lhs[k], rhs[k]);
            }
            inline void worse_convergence(std::vector<int> & lhs, int rhs) {
                for (int & flag : lhs)
                    flag = std::max(flag, rhs);
            }

            template<typename A> typename std::enable_if<
                  has_feature<A, binning_analysis_tag>::value
                , typename convergence_type<A>::type
            >::type converged_errors_impl(A const & acc) {
                return acc.converged_errors();
            }

            template<typename A> typename std::enable_if<
                  !has_feature<A, binning_analysis_tag>::value
                , typename convergence_type<A>::type
            >::type converged_errors_impl(A const & /*acc*/) {
                throw std::runtime_error(std::string(typeid(A).name()) + " has no converged_errors-method" + ALPS_STACKTRACE);
            }

            /// The warning printed after an error, empty if the error is converged
            std::string convergence_warning(int converged);
            std::string convergence_warning(std::vector<int> const & converged);
        }

        namespace impl {

            template<typename T, typename B> struct Accumulator<T, binning_analysis_tag, B> : public B {

                public:
                    typedef Result<T, binning_analysis_tag, typename B::result_type> result_type;

                    Accumulator();
                    Accumulator(Accumulator const & arg);

                    template<typename ArgumentPack> Accumulator(ArgumentPack const & args, typename std::enable_if<!is_accumulator<ArgumentPack>::value, int>::type = 0)
                        : B(args)
                        , m_ac_sum()
                        , m_ac_sum2()
                        , m_ac_partial()
                        , m_ac_count()
                        , m_ac_offset()
                    {}

                    typename alps::accumulators::convergence_type<B>::type converged_errors() const;

                    typename alps::accumulators::error_type<B>::type const error(std::size_t bin_level = std::numeric_limits<std::size_t>::max()) const;

                    /// Number of binning levels with an error: those with at least 128 bins, or one
                    uint32_t binning_depth() const {
                        uint32_t depth = 1;
                        while (depth < m_ac_count.size() && m_ac_count[depth] >= 128)
                            ++depth;
                        return depth;
                    }

                    typename autocorrelation_type<B>::type const autocorrelation() const;

                    using B::operator();
                    void operator()(T const & val);

                    template<typename S> void print(S & os, bool terse=false) const {
                        if (terse) {
                            os << alps::short_print(this->mean())
                               << " #" << this->count()
                               << " +/-" << alps::short_print(this->error())
                               << " Tau:" << alps::short_print(autocorrelation())
                               << " (warning: print result rather than accumulator)";
                        } else {
                            os << "DEBUG PRINTING of the accumulator object state (use mean(), error() and autocorrelation() methods instead)\n"
                               << "No-binning parent accumulator state:\n";
                            B::print(os, terse);
                            os << "\nLog-binning accumulator state:\n"
                               << " Error bar: " << alps::short_print(error())
                               << " Autocorrelation: " << alps::short_print(autocorrelation());
                            if (m_ac_sum2.size() > 0) {
                                for (std::size_t i = 0; i < binning_depth(); ++i)
                                    os << std::endl
                                       << "    bin #" << std::setw(3) <<  i + 1
                                       << " : " << std::setw(8) << m_ac_count[i]
                                       << " entries: error = " << alps::short_print(error(i));
                                os << std::endl;
                            } else
                                os << "No measurements" << std::endl;
                        }
                    }

                    void save(hdf5::archive & ar) const;
                    void load(hdf5::archive & ar);

                    static std::size_t rank() { return B::rank() + 1; }
                    static bool can_load(hdf5::archive & ar);

                    void reset();

                    /// Merge the bins of the given accumulator of type A into this accumulator @param rhs Accumulator to merge
                    template <typename A>
                    void merge(const A& rhs)
                    {
                        using alps::numeric::merge;
                        B::merge(rhs);

                        merge(m_ac_count,rhs.m_ac_count);
                        merge(m_ac_sum,rhs.m_ac_sum);
                        merge(m_ac_sum2,rhs.m_ac_sum2);
                        if (rhs.count()) { // unfinished bins are left out
                            m_ac_partial.clear();
                            m_ac_offset = B::count();
                        }
                    }

#ifdef ALPS_HAVE_MPI
                    void collective_merge(
                          alps::mpi::communicator const & comm
                        , int root
                    );
                    void collective_merge(
                          alps::mpi::communicator const & comm
                        , int root
                    ) const;
#endif

                private:

                    std::vector<T> m_ac_sum;
                    std::vector<T> m_ac_sum2;
                    std::vector<T> m_ac_partial;
                    std::vector<typename count_type<B>::type> m_ac_count;
                    typename count_type<B>::type m_ac_offset; ///< count at the last merge
            };

            // TODO: remove autocorrelation on any transform
            template<typename T, typename B> class Result<T, binning_analysis_tag, B> : public B {

                typedef Result<T, binning_analysis_tag, B> self_type;
                typedef typename alps::accumulators::error_type<B>::type error_type;
                typedef typename alps::numeric::scalar<error_type>::type error_scalar_type;
                typedef typename std::vector<error_type>::iterator error_iterator;
                typedef typename alps::accumulators::convergence_type<B>::type convergence_flags;

                public:
                    typedef typename detail::make_scalar_result_type<impl::Result,T,binning_analysis_tag,B>::type scalar_result_type;
                    typedef typename alps::accumulators::autocorrelation_type<B>::type autocorrelation_type;

                    Result();

                    template<typename A> Result(A const & acc)
                        : B(acc)
                        , m_ac_autocorrelation(detail::autocorrelation_impl(acc))
                        , m_ac_errors(acc.binning_depth())
                        , m_ac_operands_converged()
                    {
                        for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                            *it = acc.error(it - m_ac_errors.begin());
                    }

                    error_type const error(std::size_t bin_level = std::numeric_limits<std::size_t>::max()) const;

                    autocorrelation_type const autocorrelation() const {
                        return m_ac_autocorrelation;
                    }

                    /// ALPS: Whether the error has converged with the bin length, an alps::error_convergence for each element.
                    /// A result computed from others is not better converged than any of them.
                    convergence_flags converged_errors() const {
                        convergence_flags converged = detail::convergence_by_element(m_ac_errors, detail::error_convergence);
                        detail::worse_convergence(converged, m_ac_operands_converged);
                        return converged;
                    }

                    template<typename S> void print(S & os, bool terse=false) const {
                        if (terse) {
                            os << alps::short_print(this->mean())
                               << " #" << this->count()
                               << " +/-" << alps::short_print(this->error())
                               << " Tau:" << alps::short_print(autocorrelation())
                               << detail::convergence_warning(converged_errors());
                        } else {
                            os << " Error bar: " << alps::short_print(error());
                            os << " Autocorrelation: " << alps::short_print(autocorrelation());
                            os << detail::convergence_warning(converged_errors());
                            if (m_ac_errors.size() > 0) {
                                for (std::size_t i = 0; i < m_ac_errors.size(); ++i)
                                    os << std::endl
                                       << "    bin #" << std::setw(3) <<  i + 1
                                       << " entries: error = " << alps::short_print(m_ac_errors[i]);
                            } else {
                                os << "No bins";
                            }
                            os << std::endl;
                        }
                    }

                    void save(hdf5::archive & ar) const;
                    void load(hdf5::archive & ar);

                    static std::size_t rank() { return B::rank() + 1; }
                    static bool can_load(hdf5::archive & ar);

                    template<typename U> void operator+=(U const & arg) { augaddsub(arg); B::operator+=(arg); }
                    template<typename U> void operator-=(U const & arg) { augaddsub(arg); B::operator-=(arg); }
                    template<typename U> void operator*=(U const & arg) { augmul(arg); }
                    template<typename U> void operator/=(U const & arg) { augdiv(arg); }
                    void negate();
                    void inverse();

                    void sin();
                    void cos();
                    void tan();
                    void sinh();
                    void cosh();
                    void tanh();
                    void asin();
                    void acos();
                    void atan();

                    // abs does not change the error, so nothing has to be done ...

                    void sq();
                    void sqrt();
                    void cb();
                    void cbrt();
                    void exp();
                    void log();

                private:
                    typename mean_type<B>::type m_ac_autocorrelation;
                    std::vector<typename alps::accumulators::error_type<B>::type> m_ac_errors;
                    convergence_flags m_ac_operands_converged; ///< worst of the results this one was computed from

                protected:
                    // for a class on top whose flag depends on more than the errors here
                    void limit_convergence(convergence_flags const & converged) {
                        detail::worse_convergence(m_ac_operands_converged, converged);
                    }

                private:
                    template<typename R> void combine_convergence(R const & arg) {
                        convergence_flags converged = converged_errors();
                        detail::worse_convergence(converged, arg.converged_errors());
                        m_ac_operands_converged = converged;
                    }

                    /// Predicate metafunction: is U is related to self_type?
                    template <typename U> struct is_rel_type
                        : public std::integral_constant<bool, std::is_same<U,self_type>::value ||
                                                              std::is_base_of<U,self_type>::value ||
                                                              std::is_base_of<self_type,U>::value > {};

                    /// Predicate metafunction: is U is related to self_type or is a scalar?
                    template <typename U> struct is_rel_or_scalar_type
                        : public std::integral_constant<bool, std::is_scalar<U>::value || is_rel_type<U>::value> {};


                    template<typename U> void augaddsub (U const & arg, typename std::enable_if<is_rel_type<U>::value, int>::type = 0) {
                        combine_convergence(dynamic_cast<self_type const &>(arg));
                        using alps::numeric::operator+;
                        for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                            *it = *it + dynamic_cast<self_type const &>(arg).error(it - m_ac_errors.begin());
                    }
                    template<typename U> void augaddsub (U const & arg, typename std::enable_if<!is_rel_or_scalar_type<U>::value, int>::type = 0) {
                        combine_convergence(dynamic_cast<scalar_result_type const &>(arg));
                        using alps::numeric::operator+;
                        for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                            *it = *it + dynamic_cast<scalar_result_type const &>(arg).error(it - m_ac_errors.begin());
                    }
                    template<typename U> void augaddsub (U const & /*arg*/, typename std::enable_if<std::is_scalar<U>::value, int>::type = 0) {}

                    template<typename U> void augmul (U const & arg, typename std::enable_if<is_rel_type<U>::value, int>::type = 0) {
                        combine_convergence(dynamic_cast<self_type const &>(arg));
                        using alps::numeric::operator*;
                        using alps::numeric::operator+;
                        using std::abs;
                        using alps::numeric::abs;
                        for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                            *it = abs(arg.mean()) * *it + abs(this->mean()) * dynamic_cast<self_type const &>(arg).error(it - m_ac_errors.begin());
                        B::operator*=(arg);
                    }
                    template<typename U> void augmul (U const & arg, typename std::enable_if<!is_rel_or_scalar_type<U>::value, int>::type = 0) {
                        combine_convergence(dynamic_cast<scalar_result_type const &>(arg));
                        using alps::numeric::operator*;
                        using alps::numeric::operator+;
                        using std::abs;
                        using alps::numeric::abs;
                        for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                            *it = *it * abs(arg.mean()) + abs(this->mean()) * dynamic_cast<scalar_result_type const &>(arg).error(it - m_ac_errors.begin());
                        B::operator*=(arg);
                    }
                    template<typename U> void augmul (U const & arg, typename std::enable_if<std::is_scalar<U>::value, int>::type = 0) {
                        using alps::numeric::operator*;
                        using std::abs;
                        using alps::numeric::abs;
                        for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                            *it = *it * abs(static_cast<error_scalar_type>(arg));
                        B::operator*=(arg);
                    }

                    template<typename U> void augdiv (U const & arg, typename std::enable_if<is_rel_type<U>::value, int>::type = 0) {
                        combine_convergence(dynamic_cast<self_type const &>(arg));
                        using alps::numeric::operator*;
                        using alps::numeric::operator/;
                        using alps::numeric::operator+;
                        using std::abs;
                        using alps::numeric::abs;
                        for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                            *it = *it / abs(arg.mean()) + abs(this->mean()) * dynamic_cast<self_type const &>(arg).error(it - m_ac_errors.begin()) / (arg.mean() * arg.mean());
                        B::operator/=(arg);
                    }
                    template<typename U> void augdiv (U const & arg, typename std::enable_if<!is_rel_or_scalar_type<U>::value, int>::type = 0) {
                        combine_convergence(dynamic_cast<scalar_result_type const &>(arg));
                        using alps::numeric::operator*;
                        using alps::numeric::operator/;
                        using alps::numeric::operator+;
                        using std::abs;
                        using alps::numeric::abs;
                        for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                            *it = *it / abs(arg.mean()) + abs(this->mean()) * dynamic_cast<scalar_result_type const &>(arg).error(it - m_ac_errors.begin()) / (arg.mean() * arg.mean());
                        B::operator/=(arg);
                    }
                    template<typename U> void augdiv (U const & arg, typename std::enable_if<std::is_scalar<U>::value, int>::type = 0) {
                        using alps::numeric::operator/;
                        using std::abs;
                        using alps::numeric::abs;
                        for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                            *it = *it / abs(static_cast<error_scalar_type>(arg));
                        B::operator/=(arg);
                    }
            };

            template<typename T, typename B> class BaseWrapper<T, binning_analysis_tag, B> : public B {
                public:
                    virtual bool has_autocorrelation() const = 0;
                    virtual typename autocorrelation_type<B>::type autocorrelation() const = 0;
                    virtual typename convergence_type<B>::type converged_errors() const = 0;
            };

            template<typename T, typename B> class DerivedWrapper<T, binning_analysis_tag, B> : public B {
                public:
                    DerivedWrapper(): B() {}
                    DerivedWrapper(T const & arg): B(arg) {}

                    bool has_autocorrelation() const { return has_feature<T, binning_analysis_tag>::type::value; }

                    typename autocorrelation_type<B>::type autocorrelation() const { return detail::autocorrelation_impl(this->m_data); }
                    typename convergence_type<B>::type converged_errors() const { return detail::converged_errors_impl(this->m_data); }
            };

        }
    }
}
