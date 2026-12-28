// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#include <alps/input/ct_hyb_segment.hpp>

#include <stdexcept>

namespace alps { namespace input {

    namespace {

        template <typename T>
        std::optional<T> if_given(params const & parms, std::string const & key) {
            if (!parms.exists(key)) return std::nullopt;
            return parms[key].as<T>();
        }

        // false also for a value that is not a Boolean
        bool flag(params const & parms, std::string const & key) {
            return parms.exists(key) && parms[key].as<bool>();
        }

    }

    void define_ct_hyb_segment_parameters(params & parameters) {
        parameters
            .description("hybridization expansion simulation")
            .define<bool>("cthyb.ACCURATE_COVARIANCE", false, "TODO: UNDERSTAND WHAT THIS DOES")
            .define<std::string>("cthyb.BASEPATH","", "path in hdf5 file to which results are stored")
            .define<double>("BETA", "inverse temperature")
            .define<bool>("cthyb.COMPUTE_VERTEX", false, "whether to compute the vertex functions or not.")
            .define<std::string>("cthyb.DELTA","path for hybridization function file")
            .define<bool>("cthyb.DELTA_IN_HDF5",false,"true if hybridization function file is in hdf5 format")
            .define<bool>("cthyb.DMFT_FRAMEWORK",false,"true if we need to tie into a dmft framework")
            .define<bool>("cthyb.GLOBALFLIP", false, "TODO: UNDERSTAND WHAT THIS DOES.")
            .define<double>("cthyb.J",0,"interaction value for density-density Hund's coupling term J.")
            .define<bool>("cthyb.K_IN_HDF5",false,"set to true if retarded interaction K is stored in hdf5.")
            .define<bool>("cthyb.MEASURE_freq",true, "measure in frequency domain")
            .define<bool>("cthyb.MEASURE_g2w",false, "measure two-particle Green's function in frequency space")
            .define<bool>("cthyb.MEASURE_h2w",false, "measure two-particle H Green's function in frequency space")
            .define<bool>("cthyb.MEASURE_legendre",false, "measure legendre Green's function coefficients")
            .define<bool>("cthyb.MEASURE_nn",false, "measure static density-density correlation functions")
            .define<bool>("cthyb.MEASURE_nnt",false, "measure density-density correlation functions <n(0) n(t)>")
            .define<bool>("cthyb.MEASURE_nnw",false, "measure density-density correlation functions in frequency domain")
            .define<bool>("cthyb.MEASURE_sector_statistics",false, "measure sector statistics")
            .define<bool>("cthyb.MEASURE_time",false, "measure in the time domain")
            .define<double>("MU", "chemical potential / orbital energy values") //!TODO: document the shift by U/2
            .define<std::string>("MU_VECTOR", "file name for file with chemical potential / orbital energy values")
            .define<bool>("MU_IN_HDF5", false,"true if the file MU_VECTOR points to a hdf5 file")
            .define<int >("cthyb.N_HISTOGRAM_ORDERS",200, "orders for the histograms of probability per order")
            .define<int >("cthyb.N_LEGENDRE",0,"number of legendre coefficients")
            .define<int >("NMATSUBARA",40,"number of matsubara coefficients")
            .define<int >("cthyb.N_MEAS","number of updates per measurement")
            .define<int >("FLAVORS","number of spin-orbitals (sometimes called flavors)")
            .define<int >("N","number of imaginary time discretization points")
            .define<int >("cthyb.N_W",0,"number of bosonic Matsubara frequencies for the two-particle measurement (0 ... N_W)")
            .define<int >("cthyb.N_nn",0,"number of points for the measurement of the density density correlator")
            .define<int >("cthyb.N_w2",0,"number of fermionic frequencies for the two-particle measurement (-N_w2 ... N_w2-1)")
            .define<std::string>("cthyb.RET_INT_K","file with the retarted interaction information. See doc for format.")
            .define<bool>("cthyb.SPINFLIP",false,"TODO: UNDERSTAND THIS PARAMETER")
            .define<unsigned long>("cthyb.SWEEPS","total number of Monte Carlo sweeps to be done")
            .define<bool>("cthyb.TEXT_OUTPUT",false,"if this is enabled, we write text files in addition to hdf5 files")
            .define<unsigned long>("cthyb.THERMALIZATION","thermalization steps")
            .define<double>("U","interaction value. Only specify if you are not reading an U matrix")
            .define<double>("Uprime",0,"interaction value Uprime. Only specify if you are not reading an U matrix")
            .define<std::string>("U_MATRIX","file name for file that contains the interaction matrix")
            .define<bool>("UMATRIX_IN_HDF5",false,"true if we store the U_matrix as /Umatrix in a hdf5 file")
            .define<bool>("VERBOSE",false,"how verbose the code is. true = more output")
            .define<std::size_t>("MAX_TIME", "maximum solver runtime")
            // No defaults: with cthyb.DMFT_FRAMEWORK, the h5gf files are used only when given.
            .define<std::string>("solver.OUTFILE_H5GF", "H5GF Green's function output file receiving G(omega,k) at /G_omega and G(ij, tau) at /G_tau")
            .define<std::string>("solver.INFILE_H5GF", "H5GF Green's function input file containing G0(omega,k) at /G0 and G0(ij, tau) at /G0_tau_rs")
            .define<int >("L", 200, "Number of Brillouin Zone points")
            .define<double>("t", 1.0, "Hopping element: nearest neighbor")
            .define<double>("tprime", 0.0, "Hopping element: next-nearest neighbor")
        ;
    }

    // Alternative inputs (U or U_MATRIX, MU or MU_VECTOR, ...) have no defaults,
    // so what is required is checked here and not by params::has_missing().
    // The checks are likely not to be complete: passing all of them does not
    // guarantee that all parameters are meaningful.
    ct_hyb_segment_parameters read_ct_hyb_segment_parameters(params const & parms) {
        ct_hyb_segment_parameters p;
        p.max_time = parms["MAX_TIME"].as<std::size_t>();
        p.n_orbitals = parms["FLAVORS"].as<std::size_t>();

        // interaction: U, Uprime and J, or a matrix from the file U_MATRIX
        p.u_matrix = if_given<std::string>(parms, "U_MATRIX");
        p.umatrix_in_hdf5 = flag(parms, "UMATRIX_IN_HDF5");
        p.U = p.u_matrix ? if_given<double>(parms, "U") : parms["U"].as<double>();
        p.J = p.u_matrix ? 0. : parms["cthyb.J"].as<double>();
        p.U_prime = p.u_matrix ? 0. : parms["Uprime"].as<double>();

        // chemical potential: MU, or a vector from the file MU_VECTOR
        p.mu = if_given<double>(parms, "MU");
        if (p.mu && !p.U) throw std::runtime_error("Parameter U must exist when MU is set! Or use MU_VECTOR instead.");
        p.mu_vector = if_given<std::string>(parms, "MU_VECTOR");
        p.mu_in_hdf5 = flag(parms, "MU_IN_HDF5");
        if (!p.mu && !p.mu_vector) throw std::invalid_argument("please either define MU or MU_VECTOR in your parameters");

        p.n_tau = parms["N"].as<std::size_t>();
        p.ret_int_k = if_given<std::string>(parms, "cthyb.RET_INT_K");
        p.k_in_hdf5 = flag(parms, "cthyb.K_IN_HDF5");
        p.beta = parms["BETA"].as<double>();

        // hybridization function: DELTA, or G0 from the file solver.INFILE_H5GF
        p.delta = if_given<std::string>(parms, "cthyb.DELTA");
        p.delta_in_hdf5 = flag(parms, "cthyb.DELTA_IN_HDF5");
        p.dmft_framework = flag(parms, "cthyb.DMFT_FRAMEWORK");
        p.infile_h5gf = if_given<std::string>(parms, "solver.INFILE_H5GF");
        p.outfile_h5gf = if_given<std::string>(parms, "solver.OUTFILE_H5GF");
        if (!p.delta) {
            if (!p.dmft_framework || !p.infile_h5gf)
                throw std::invalid_argument("Parameter DELTA missing, filename for hybridization function not specified.");
            p.mu = parms["MU"].as<double>(); // required to compute Delta from G0
        }

        if (!parms.exists("cthyb.N_MEAS")) throw std::invalid_argument("please specify parameter N_MEAS for measurement interval");
        p.n_meas = parms["cthyb.N_MEAS"].as<std::size_t>();
        if (!parms.exists("cthyb.THERMALIZATION") || !parms.exists("cthyb.SWEEPS"))
            throw std::invalid_argument("please specify parameters THERMALIZATION, SWEEPS, and FLAVORS");
        p.thermalization = parms["cthyb.THERMALIZATION"].as<unsigned long>();
        p.sweeps = parms["cthyb.SWEEPS"].as<unsigned long>();

        p.measure_freq = parms["cthyb.MEASURE_freq"].as<bool>();
        p.measure_legendre = parms["cthyb.MEASURE_legendre"].as<bool>();
        p.measure_nn = parms["cthyb.MEASURE_nn"].as<bool>();
        p.measure_nnt = parms["cthyb.MEASURE_nnt"].as<bool>();
        p.measure_nnw = parms["cthyb.MEASURE_nnw"].as<bool>();
        p.measure_g2w = parms["cthyb.MEASURE_g2w"].as<bool>();
        p.measure_h2w = parms["cthyb.MEASURE_h2w"].as<bool>();
        p.measure_sector_statistics = parms["cthyb.MEASURE_sector_statistics"].as<bool>();
        p.compute_vertex = parms["cthyb.COMPUTE_VERTEX"].as<bool>();

        // sizes that are conditionally required
        if (p.measure_freq && !parms.exists("NMATSUBARA")) throw std::invalid_argument("please specify parameter NMATSUBARA for # of Matsubara frequencies to be measured");
        if (p.measure_legendre && !parms.exists("cthyb.N_LEGENDRE")) throw std::invalid_argument("please specify parameter N_LEGENDRE for # of Legendre coefficients to be measured");
        if (p.measure_legendre && !parms.exists("NMATSUBARA")) throw std::invalid_argument("please specify parameter NMATSUBARA for # of Matsubara frequencies");
        if (p.measure_nnt && !parms.exists("cthyb.N_nn")) throw std::invalid_argument("please specify the parameter N_nn for # of imaginary time points for the density-density correlator");
        if (p.measure_nnw && !parms.exists("cthyb.N_W")) throw std::invalid_argument("please specify the parameter N_W for # of bosonic frequencies for the density-density correlator");
        if (p.measure_g2w || p.measure_h2w) {
            if (!parms.exists("cthyb.N_w2")) throw std::invalid_argument("please specify the parameter N_w2 for # of fermionic Matsubara frequencies for two-particle functions");
            if (!parms.exists("cthyb.N_W")) throw std::invalid_argument("please specify the parameter N_W for # of bosonic Matsubara frequencies for two-particle functions");
//          if (p.n_w2 % 2 != 0) throw std::invalid_argument("parameter N_w2 must be even");
        }
        p.n_matsubara = parms["NMATSUBARA"].as<std::size_t>();
        p.n_legendre = parms["cthyb.N_LEGENDRE"].as<std::size_t>();
        p.n_nn = parms["cthyb.N_nn"].as<std::size_t>();
        p.n_w2 = parms["cthyb.N_w2"].as<int>();
        p.n_W = parms["cthyb.N_W"].as<std::size_t>();
        if (p.compute_vertex) {
            if (!p.measure_freq) throw std::invalid_argument("frequency measurement is required for computing the vertex, please set MEASURE_freq=1");
            if (!(p.measure_g2w || p.measure_h2w)) throw std::invalid_argument("at least one two-particle quantity is required for computing the vertex, set MEASURE_g2w=1 or MEASURE_h2w=1");
            if (static_cast<int>(p.n_matsubara) < p.n_w2 + static_cast<int>(p.n_W) - 1) throw std::invalid_argument("for computing the vertex, NMATSUBARA must be at least N_w2/2+N_W-1");
        }

        p.verbose = parms["VERBOSE"].as<bool>();
        p.n_histogram_orders = parms["cthyb.N_HISTOGRAM_ORDERS"].as<std::size_t>();
        p.spinflip = parms["cthyb.SPINFLIP"].as<bool>();
        p.basepath = parms["cthyb.BASEPATH"].as<std::string>();
        p.text_output = parms["cthyb.TEXT_OUTPUT"].as<bool>();

        // G(omega) for the DMFT framework is computed from G0 and shifted by U/2
        if (p.dmft_framework && p.outfile_h5gf && p.measure_freq) {
            p.infile_h5gf = parms["solver.INFILE_H5GF"].as<std::string>();
            p.U = parms["U"].as<double>();
        }
        return p;
    }

} }
