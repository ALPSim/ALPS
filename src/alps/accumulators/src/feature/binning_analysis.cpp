/*
 * Copyright (C) 1998-2018 ALPS Collaboration. See COPYRIGHT.TXT
 * All rights reserved. Use is subject to license terms. See LICENSE.TXT
 */

#include <alps/accumulators/convergence.hpp>
#include <alps/accumulators/feature/error.hpp>
#include <alps/accumulators/feature/binning_analysis.hpp>
#include <alps/hdf5/vector.hpp>


#include <boost/preprocessor/tuple/to_seq.hpp>
#include <boost/preprocessor/seq/for_each.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#define ALPS_ACCUMULATOR_VALUE_TYPES_SEQ BOOST_PP_TUPLE_TO_SEQ(ALPS_ACCUMULATOR_VALUE_TYPES_SIZE, (ALPS_ACCUMULATOR_VALUE_TYPES))

namespace alps {
    namespace accumulators {
        namespace detail {

            /// Adds a full bin to the sums of its level and to the bin above, if there is one
            template<typename T> void add_full_bin(T const & bin, T & sum, T & sum2, T * above) {
                sum2 += bin * bin;
                sum += bin;
                if (above)
                    *above += bin;
            }
            // element by element, without temporary vectors
            template<typename T> void add_full_bin(std::vector<T> const & bin, std::vector<T> & sum, std::vector<T> & sum2, std::vector<T> * above) {
                for (std::size_t k = 0; k < bin.size(); ++k)
                    add_full_bin(bin[k], sum[k], sum2[k], above ? &(*above)[k] : nullptr);
            }

            template<typename T> void set_zero(T & bin) { bin = T(); }
            template<typename T> void set_zero(std::vector<T> & bin) { std::fill(bin.begin(), bin.end(), T()); }

            // The rule of ALEA. Of the errors at the three bin lengths before
            // the last, shortest first, one that is at least the last error
            // sets the answer to converged, one below 0.824 of it to not
            // converged, and one below 0.9 of it to maybe converged unless it
            // is already not converged.
            int error_convergence(std::vector<long double> const & errors) {
                const std::size_t range = 4;
                if (errors.size() < range) // too few bin lengths to tell
                    return MAYBE_CONVERGED;
                const long double last = std::abs(errors.back());
                if (!std::isfinite(last))
                    return NOT_CONVERGED;
                int converged = CONVERGED;
                for (std::size_t i = errors.size() - range; i < errors.size() - 1; ++i) {
                    const long double shorter = std::abs(errors[i]);
                    if (shorter >= last)
                        converged = CONVERGED;
                    else if (shorter < 0.824 * last)
                        converged = NOT_CONVERGED;
                    else if (shorter < 0.9 * last && converged != NOT_CONVERGED)
                        converged = MAYBE_CONVERGED;
                }
                return converged;
            }

            // The squared error is too small by a factor of about 1 + 2 r, with r the
            // correlation of neighbouring bins: r = 0.1 makes the error 9% too small,
            // r = 0.2 16%. With n bins r scatters by 1 / sqrt(n), so larger values
            // are needed if there are few bins.
            int jackknife_convergence(std::vector<long double> const & left_out) {
                const std::size_t n = left_out.size();
                if (n < 32) // too few bins to tell
                    return MAYBE_CONVERGED;
                long double mean = 0, square = 0, neighbours = 0;
                for (long double x : left_out)
                    mean += x / n;
                for (std::size_t i = 0; i < n; ++i) {
                    square += (left_out[i] - mean) * (left_out[i] - mean);
                    if (i)
                        neighbours += (left_out[i] - mean) * (left_out[i - 1] - mean);
                }
                if (!std::isfinite(square))
                    return NOT_CONVERGED;
                // only rounding errors, as for the square of a constant
                const long double rounding = n * std::numeric_limits<double>::epsilon() * mean;
                if (square <= rounding * rounding)
                    return CONVERGED;
                const long double r = neighbours / square + 1.0L / n, scatter = 1 / std::sqrt((long double)n);
                return r > std::max(0.2L, 2.5L * scatter) ? NOT_CONVERGED
                     : r > std::max(0.1L, 1.65L * scatter) ? MAYBE_CONVERGED : CONVERGED;
            }

            std::string convergence_warning(int converged) {
                return converged == NOT_CONVERGED ? " WARNING: ERROR NOT CONVERGED"
                     : converged == MAYBE_CONVERGED ? " WARNING: check error convergence" : "";
            }

            std::string convergence_warning(std::vector<int> const & converged) {
                for (int level : {NOT_CONVERGED, MAYBE_CONVERGED})
                    if (const auto n = std::count(converged.begin(), converged.end(), level))
                        return convergence_warning(level) + " (" + std::to_string(n) + " of "
                             + std::to_string(converged.size()) + " elements)";
                return "";
            }
        }

        namespace impl {

            //
            // Accumulator<T, binning_analysis_tag, B>
            //

            template<typename T, typename B>
            Accumulator<T, binning_analysis_tag, B>::Accumulator()
                : B()
                , m_ac_sum()
                , m_ac_sum2()
                , m_ac_partial()
                , m_ac_count()
                , m_ac_offset()
            {}

            template<typename T, typename B>
            Accumulator<T, binning_analysis_tag, B>::Accumulator(Accumulator const & arg)
                : B(arg)
                , m_ac_sum(arg.m_ac_sum)
                , m_ac_sum2(arg.m_ac_sum2)
                , m_ac_partial(arg.m_ac_partial)
                , m_ac_count(arg.m_ac_count)
                , m_ac_offset(arg.m_ac_offset)
            {}

            template<typename T, typename B>
            typename alps::accumulators::convergence_type<B>::type Accumulator<T, binning_analysis_tag, B>::converged_errors() const {
                std::vector<typename alps::accumulators::error_type<B>::type> errors;
                for (std::size_t i = 0; i < binning_depth(); ++i)
                    errors.push_back(error(i));
                return detail::convergence_by_element(errors, detail::error_convergence);
            }

            template<typename T, typename B>
            typename alps::accumulators::error_type<B>::type const
            Accumulator<T, binning_analysis_tag, B>::error(std::size_t bin_level) const {
                using alps::numeric::operator*;
                using alps::numeric::operator-;
                using alps::numeric::operator/;
                using std::sqrt;
                using alps::numeric::sqrt;

                // Basically, we try to estimate the integrated
                // autocorrelation time as
                //
                //           tau_int = s^2(n) / s^2(1),
                //
                // where s^2(n) is the sample variance when grouping
                // n measurements together in a bin.  In the above
                // approximation, there is a tradeoff to be had between
                //
                //  (1) formal validity, which improves with n,
                //  (2) statistical uncertainty, which improves with N/n,
                //
                // where N is the total number of steps, of all runs if they
                // were merged. We use the longest bins of which there are at
                // least 128, so 128 to 255 bins. From the \chi^2 distribution,
                // the error is then within 10% with a probability of about
                // 90% for 128 bins and 98% for 255.
                // ALPS: ALPSCore chooses the bins from the longest single run,
                // so its bins are too short for many short runs.
                bin_level = std::min<std::size_t>(bin_level, binning_depth() - 1);

                typedef typename alps::accumulators::error_type<B>::type error_type;
                typedef typename alps::numeric::scalar<error_type>::type error_scalar_type;

                // if not enough bins are available, return infinity
                if (m_ac_sum2.size() < 2)
                    return alps::numeric::inf<error_type>(B::error()); // FIXME: we call error() only to know the data size

                // TODO: make library for scalar type
                error_scalar_type one = 1;

                error_scalar_type binlen = 1ll << bin_level;
                if (!(bin_level<m_ac_count.size())) throw std::logic_error("bin_level within the range of m_ac_count");
                error_scalar_type N_i = m_ac_count[bin_level];
                if (!(bin_level<m_ac_sum.size())) throw std::logic_error("bin_level within the range of m_ac_sum");
                error_type sum_i = m_ac_sum[bin_level];
                if (!(bin_level<m_ac_sum2.size())) throw std::logic_error("bin_level within the range of m_ac_sum2");
                error_type sum2_i = m_ac_sum2[bin_level];
                error_type var_i = (sum2_i / binlen - sum_i * sum_i / (N_i * binlen)) / (N_i * binlen);
                // This is the squared error of the mean of the full bins. The
                // mean also has the samples after the last full bin of each run.
                error_scalar_type full = N_i * binlen / static_cast<error_scalar_type>(B::count());
                return sqrt(var_i / (N_i - one) * full);
            }

            template<typename T, typename B>
            typename autocorrelation_type<B>::type const Accumulator<T, binning_analysis_tag, B>::autocorrelation() const {
                using alps::numeric::operator*;
                using alps::numeric::operator-;
                using alps::numeric::operator/;

                typedef typename mean_type<B>::type mean_type;

                // TODO: make library for scalar type
                typedef typename alps::numeric::scalar<mean_type>::type mean_scalar_type;

                mean_type err = error();

                // if not enoght bins are available, return infinity
                if (m_ac_sum2.size() < 2)
                    return alps::numeric::inf<mean_type>(err);

                mean_scalar_type one = 1;
                mean_scalar_type two = 2;

                mean_scalar_type N_0 = m_ac_count[0];
                mean_type sum_0 = m_ac_sum[0];
                mean_type sum2_0 = m_ac_sum2[0];
                mean_type var_0 = (sum2_0 - sum_0 * sum_0 / N_0) / N_0;
                alps::numeric::set_negative_0(var_0);
                mean_scalar_type fac = B::count() - 1;
                return (err * err * fac / var_0 - one) / two;
            }

            template<typename T, typename B>
            void Accumulator<T, binning_analysis_tag, B>::operator()(T const & val) {
                using alps::numeric::check_size;

                B::operator()(val);
                // ALPS: after a merge all levels start new bins, so that every bin has its full length
                const typename count_type<B>::type since = B::count() - m_ac_offset;
                while (m_ac_partial.size() < m_ac_sum2.size()) {
                    m_ac_partial.push_back(T());
                    check_size(m_ac_partial.back(), val);
                }
                while (B::count() >= (1UL << m_ac_sum2.size())) {
                    // Without a merge the first bin of a new level has all samples so far;
                    // after one it waits for the start of a bin.
                    const bool first = !m_ac_offset && B::count() == (1UL << m_ac_sum2.size());
                    if (!first && ((since - 1) & ((1UL << m_ac_sum2.size()) - 1)))
                        break;
                    m_ac_sum2.push_back(T());
                    check_size(m_ac_sum2.back(), val);
                    m_ac_sum.push_back(T());
                    check_size(m_ac_sum.back(), val);
                    // the lower half of that bin; the upper half is carried up below
                    m_ac_partial.push_back(first && m_ac_sum.size() > 1 ? m_ac_sum[m_ac_sum.size() - 2] : T());
                    check_size(m_ac_partial.back(), val);
                    m_ac_count.push_back(typename count_type<B>::type());
                }
                if (!(m_ac_partial.size() >= m_ac_sum2.size())) throw std::logic_error("m_ac_partial is as large as m_ac_sum2");
                if (!(m_ac_count.size() >= m_ac_sum2.size())) throw std::logic_error("m_ac_count is as large as m_ac_sum2");
                if (!(m_ac_sum.size() >= m_ac_sum2.size())) throw std::logic_error("m_ac_sum is as large as m_ac_sum2");
                // A full bin is carried up as one half of a bin of the next level, so that a
                // sample costs two levels on average, however many there are.
                // The bins of level 0 are the samples: m_ac_partial[0] stays zero.
                for (std::size_t i = 0; i < m_ac_sum2.size() && !(since & ((1ll << i) - 1)); ++i) {
                    detail::add_full_bin(i ? m_ac_partial[i] : val, m_ac_sum[i], m_ac_sum2[i],
                                         i + 1 < m_ac_sum2.size() ? &m_ac_partial[i + 1] : nullptr);
                    if (i)
                        detail::set_zero(m_ac_partial[i]);
                    m_ac_count[i]++;
                }
            }

            template<typename T, typename B>
            void Accumulator<T, binning_analysis_tag, B>::save(hdf5::archive & ar) const {
                using alps::numeric::operator+=;
                B::save(ar);
                if (B::count())
                    ar["tau/partialbin"] = m_ac_sum;
                ar["tau/data"] = m_ac_sum2;
                ar["tau/ac_count"] = m_ac_count; // FIXME: proper dataset name? to be saved always?
                // The file has the sum of all samples in the unfinished bin of each level,
                // m_ac_partial only the part that is not in the unfinished bins below.
                std::vector<T> partial(m_ac_partial);
                for (std::size_t i = 1; i < partial.size(); ++i)
                    partial[i] += partial[i - 1];
                ar["tau/ac_partial"] = partial;  // FIXME: proper dataset name? to be saved always?
                ar["tau/ac_offset"] = m_ac_offset;
            }

            template<typename T, typename B>
            void Accumulator<T, binning_analysis_tag, B>::load(hdf5::archive & ar) { // TODO: make archive const
                using alps::numeric::operator-=;
                B::load(ar);
                if (ar.is_data("tau/partialbin"))
                    ar["tau/partialbin"] >> m_ac_sum;
                ar["tau/data"] >> m_ac_sum2;
                if (ar.is_data("tau/ac_count"))
                    ar["tau/ac_count"] >> m_ac_count; // FIXME: proper dataset name?
                if (ar.is_data("tau/ac_partial"))
                    ar["tau/ac_partial"] >> m_ac_partial;  // FIXME: proper dataset name?
                for (std::size_t i = m_ac_partial.size(); i-- > 1; ) // see save()
                    m_ac_partial[i] -= m_ac_partial[i - 1];
                m_ac_offset = 0;
                if (ar.is_data("tau/ac_offset"))
                    ar["tau/ac_offset"] >> m_ac_offset;
            }

            template<typename T, typename B>
            bool Accumulator<T, binning_analysis_tag, B>::can_load(hdf5::archive & ar) { // TODO: make archive const
                using alps::hdf5::get_extent;
                const char name[]="tau/data";
                const std::size_t ndim=get_extent(T()).size()+1;
                return B::can_load(ar) &&
                        detail::archive_trait<T>::can_load(ar, name, ndim); // FIXME: `T` should rather be `error_type`, defined at class level
            }

            template<typename T, typename B>
            void Accumulator<T, binning_analysis_tag, B>::reset() {
                B::reset();
                m_ac_sum = std::vector<T>();
                m_ac_sum2 = std::vector<T>();
                m_ac_partial = std::vector<T>();
                m_ac_count = std::vector<typename count_type<B>::type>();
                m_ac_offset = 0;
            }

#ifdef ALPS_HAVE_MPI
            template<typename T, typename B>
            void Accumulator<T, binning_analysis_tag, B>::collective_merge(
                  alps::mpi::communicator const & comm
                , int root
            ) {

                if (comm.rank() == root) {
                    B::collective_merge(comm, root);
                    typedef typename alps::hdf5::scalar_type<typename mean_type<B>::type>::type mean_scalar_type;
                    std::size_t size = alps::mpi::all_reduce(comm, m_ac_count.size(), alps::mpi::maximum<std::size_t>());

                    m_ac_count.resize(size);
                    B::reduce_if(comm, std::vector<typename count_type<B>::type>(m_ac_count), m_ac_count, std::plus<typename count_type<B>::type>(), root);

                    m_ac_sum.resize(size);
                    alps::numeric::rectangularize(m_ac_sum);
                    B::reduce_if(comm, std::vector<T>(m_ac_sum), m_ac_sum, std::plus<mean_scalar_type>(), root);

                    m_ac_sum2.resize(size);
                    alps::numeric::rectangularize(m_ac_sum2);
                    B::reduce_if(comm, std::vector<T>(m_ac_sum2), m_ac_sum2, std::plus<mean_scalar_type>(), root);

                    m_ac_partial.clear();
                    m_ac_offset = B::count();
                } else
                    const_cast<Accumulator<T, binning_analysis_tag, B> const *>(this)->collective_merge(comm, root);
            }

            template<typename T, typename B>
            void Accumulator<T, binning_analysis_tag, B>::collective_merge(
                  alps::mpi::communicator const & comm
                , int root
            ) const {
                B::collective_merge(comm, root);
                if (comm.rank() == root)
                    throw std::runtime_error("A const object cannot be root" + ALPS_STACKTRACE);
                else {
                    typedef typename alps::hdf5::scalar_type<typename mean_type<B>::type>::type mean_scalar_type;

                    std::size_t size = alps::mpi::all_reduce(comm, m_ac_count.size(), alps::mpi::maximum<std::size_t>());
                    {
                        std::vector<typename count_type<B>::type> count(m_ac_count);
                        count.resize(size);
                        B::reduce_if(comm, count, std::plus<typename count_type<B>::type>(), root);
                    }
                    {
                        std::vector<T> sum(m_ac_sum);
                        sum.resize(size);
                        alps::numeric::rectangularize(sum);
                        B::reduce_if(comm, sum, std::plus<mean_scalar_type>(), root);
                    }
                    {
                        std::vector<T> sum2(m_ac_sum2);
                        sum2.resize(size);
                        alps::numeric::rectangularize(sum2);
                        B::reduce_if(comm, sum2, std::plus<mean_scalar_type>(), root);
                    }
                }
            }
#endif

            #define ALPS_ACCUMULATOR_INST_BINNING_ANALYSIS_ACC(r, data, T)                         \
                template class Accumulator<T, binning_analysis_tag,                                \
                                           Accumulator<T, error_tag,                               \
                                           Accumulator<T, mean_tag,                                \
                                           Accumulator<T, count_tag,                               \
                                           AccumulatorBase<T>>>>>;

            BOOST_PP_SEQ_FOR_EACH(ALPS_ACCUMULATOR_INST_BINNING_ANALYSIS_ACC, ~, ALPS_ACCUMULATOR_VALUE_TYPES_SEQ)

            //
            // Result<T, binning_analysis_tag, B>
            //

            template<typename T, typename B>
            Result<T, binning_analysis_tag, B>::Result()
                : B()
                , m_ac_autocorrelation()
                , m_ac_errors()
                , m_ac_operands_converged()
            {}

            template<typename T, typename B>
            auto Result<T, binning_analysis_tag, B>::error(std::size_t bin_level) const -> error_type const {
                if (m_ac_errors.size() < 2)
                    return alps::numeric::inf<error_type>(B::error()); // FIXME: we call error() only to know the data size
                // AG: Seems to be wrong? (see [https://github.com/ALPSCore/ALPSCore/issues/184])
                // return m_ac_errors[bin_level >= m_ac_errors.size() ? 0 : bin_level];
                return m_ac_errors[std::min(m_ac_errors.size()-1, bin_level)];
            }

            template<typename T, typename B>
            void Result<T, binning_analysis_tag, B>::save(hdf5::archive & ar) const {
                B::save(ar);
                ar["mean/error_convergence"] = converged_errors();
                ar["error_bins"]=m_ac_errors;
                ar["tau"] = m_ac_autocorrelation;
            }

            template<typename T, typename B>
            void Result<T, binning_analysis_tag, B>::load(hdf5::archive & ar) {
                B::load(ar);
                ar["error_bins"] >> m_ac_errors;
                ar["tau"] >> m_ac_autocorrelation;
                m_ac_operands_converged = convergence_flags();
                if (ar.is_data("mean/error_convergence"))
                    ar["mean/error_convergence"] >> m_ac_operands_converged;
            }

            template<typename T, typename B>
            bool Result<T, binning_analysis_tag, B>::can_load(hdf5::archive & ar) { // TODO: make archive const
                using alps::hdf5::get_extent;
                const char name[]="tau";
                const std::size_t ndim=get_extent(T()).size();
                return B::can_load(ar) &&
                        detail::archive_trait<T>::can_load(ar, name, ndim); // FIXME: `T` should rather be `error_type`, defined at class level
            }

            template<typename T, typename B>
            void Result<T, binning_analysis_tag, B>::negate() {
                // using alps::numeric::operator-;
                // for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                //     *it = -*it;
                B::negate();
            }

            template<typename T, typename B>
            void Result<T, binning_analysis_tag, B>::inverse() {
                using alps::numeric::operator*;
                using alps::numeric::operator/;
                for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                    *it = dynamic_cast<self_type &>(*this).error(it - m_ac_errors.begin()) / (this->mean() * this->mean());
                B::inverse();
            }

            #define NUMERIC_FUNCTION_USING                                  \
                using alps::numeric::sq;                                    \
                using alps::numeric::cbrt;                                  \
                using alps::numeric::cb;                                    \
                using std::sqrt;                                            \
                using alps::numeric::sqrt;                                  \
                using std::exp;                                             \
                using alps::numeric::exp;                                   \
                using std::log;                                             \
                using alps::numeric::log;                                   \
                using std::abs;                                             \
                using alps::numeric::abs;                                   \
                using std::pow;                                             \
                using alps::numeric::pow;                                   \
                using std::sin;                                             \
                using alps::numeric::sin;                                   \
                using std::cos;                                             \
                using alps::numeric::cos;                                   \
                using std::tan;                                             \
                using alps::numeric::tan;                                   \
                using std::sinh;                                            \
                using alps::numeric::sinh;                                  \
                using std::cosh;                                            \
                using alps::numeric::cosh;                                  \
                using std::tanh;                                            \
                using alps::numeric::tanh;                                  \
                using std::asin;                                            \
                using alps::numeric::asin;                                  \
                using std::acos;                                            \
                using alps::numeric::acos;                                  \
                using std::atan;                                            \
                using alps::numeric::atan;                                  \
                using alps::numeric::operator+;                             \
                using alps::numeric::operator-;                             \
                using alps::numeric::operator*;                             \
                using alps::numeric::operator/;

            #define NUMERIC_FUNCTION_DECL(FUNCTION_NAME)                    \
                template<typename T, typename B>                            \
                void Result<T, binning_analysis_tag, B>:: FUNCTION_NAME()

            // ALPS: the error needs the mean before the function is applied, so B comes last
            NUMERIC_FUNCTION_DECL(sin) {
                NUMERIC_FUNCTION_USING
                for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                    *it = abs(cos(this->mean()) * *it);
                B::sin();
            }

            NUMERIC_FUNCTION_DECL(cos) {
                NUMERIC_FUNCTION_USING
                for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                    *it = abs(-sin(this->mean()) * *it);
                B::cos();
            }

            NUMERIC_FUNCTION_DECL(tan) {
                NUMERIC_FUNCTION_USING
                for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                    *it = abs(error_scalar_type(1) / (cos(this->mean()) * cos(this->mean())) * *it);
                B::tan();
            }

            NUMERIC_FUNCTION_DECL(sinh) {
                NUMERIC_FUNCTION_USING
                for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                    *it = abs(cosh(this->mean()) * *it);
                B::sinh();
            }

            NUMERIC_FUNCTION_DECL(cosh) {
                NUMERIC_FUNCTION_USING
                for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                    *it = abs(sinh(this->mean()) * *it);
                B::cosh();
            }

            NUMERIC_FUNCTION_DECL(tanh) {
                NUMERIC_FUNCTION_USING
                for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                    *it = abs(error_scalar_type(1) / (cosh(this->mean()) * cosh(this->mean())) * *it);
                B::tanh();
            }

            NUMERIC_FUNCTION_DECL(asin) {
                NUMERIC_FUNCTION_USING
                for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                    *it = abs(error_scalar_type(1) / sqrt( -this->mean() * this->mean() + error_scalar_type(1) ) * *it);
                B::asin();
            }

            NUMERIC_FUNCTION_DECL(acos) {
                NUMERIC_FUNCTION_USING
                for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                    *it = abs(error_scalar_type(-1) / sqrt( -this->mean() * this->mean() + error_scalar_type(1) ) * *it);
                B::acos();
            }

            NUMERIC_FUNCTION_DECL(atan) {
                NUMERIC_FUNCTION_USING
                for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                    *it = abs(error_scalar_type(1) / (this->mean() * this->mean() + error_scalar_type(1)) * *it);
                B::atan();
            }

            // abs does not change the error, so nothing has to be done ...

            NUMERIC_FUNCTION_DECL(sq) {
                NUMERIC_FUNCTION_USING
                for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                    *it = abs( this->mean() * (*it) * error_scalar_type(2) );
                B::sq();
            }

            NUMERIC_FUNCTION_DECL(sqrt) {
                NUMERIC_FUNCTION_USING
                for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                    *it = abs(*it / ( sqrt(this->mean()) * error_scalar_type(2) ));
                B::sqrt();
            }

            NUMERIC_FUNCTION_DECL(cb) {
                NUMERIC_FUNCTION_USING
                for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                    *it = abs( sq(this->mean()) * (*it) * error_scalar_type(3) );
                B::cb();
            }

            NUMERIC_FUNCTION_DECL(cbrt) {
                NUMERIC_FUNCTION_USING
                for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                    *it = abs(*it / ( sq(cbrt(this->mean())) * error_scalar_type(3) ));
                B::cbrt();
            }

            NUMERIC_FUNCTION_DECL(exp) {
                NUMERIC_FUNCTION_USING
                for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                    *it = exp(this->mean()) * *it;
                B::exp();
            }

            NUMERIC_FUNCTION_DECL(log) {
                NUMERIC_FUNCTION_USING
                for (error_iterator it = m_ac_errors.begin(); it != m_ac_errors.end(); ++it)
                    *it = abs(*it / this->mean());
                B::log();
            }

            #define ALPS_ACCUMULATOR_INST_BINNING_ANALYSIS_RESULT(r, data, T)                         \
                template class Result<T, binning_analysis_tag,                                \
                                           Result<T, error_tag,                               \
                                           Result<T, mean_tag,                                \
                                           Result<T, count_tag,                               \
                                           ResultBase<T>>>>>;

            BOOST_PP_SEQ_FOR_EACH(ALPS_ACCUMULATOR_INST_BINNING_ANALYSIS_RESULT, ~, ALPS_ACCUMULATOR_VALUE_TYPES_SEQ)
        }
    }
}
