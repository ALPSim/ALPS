/*****************************************************************************
 *
 * ALPS DMFT Project: OpenDF
 *
 * Copyright (C) 2026 by the ALPS collaboration
 *
 * ALPS Project: https://alps.comp-phys.org/
 * SPDX-License-Identifier: MIT
 *
 *****************************************************************************/

// Runs the executables: what is written, and what the exit code says.
#include <gtest/gtest.h>

#include <alps/hdf5/archive.hpp>
#include <alps/hdf5/complex.hpp>
#include <alps/hdf5/vector.hpp>
#include <alps/params.hpp>

#include <opendf/atomic_limit.hpp>
#include <opendf/io.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>
#include <sys/wait.h>
#include <vector>

#include "test_utils.hpp"

using namespace opendf;

namespace {

int run(std::string const& command)
{
    const int status = std::system((command + " > /dev/null 2>&1").c_str());
    return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
}

std::string atomic_file(std::string const& name, double U, double beta)
{
    const std::string file = opendf_test::temp_file(name);
    EXPECT_EQ(run(std::string(OPENDF_ATOMIC_EXECUTABLE) + " --U=" + std::to_string(U) + " --beta=" +
                  std::to_string(beta) + " --nfermionic=8 --nbosonic=1 --output=" + file),
              0);
    return file;
}

const std::string opendf_exe = OPENDF_EXECUTABLE;

} // namespace

// A valid run, into the input file, then a resumed one.
TEST(cli, run_and_resume)
{
    const std::string file = atomic_file("cli_valid.h5", 4.0, 1.0);
    const std::string common = " --lattice=square --kpts=4 --input=" + file + " --inp_section=atomic --output=" + file;
    ASSERT_EQ(run(opendf_exe + common), 0);
    int iterations = 0;
    {
        alps::hdf5::archive ar(file, "r");
        bool valid = false, converged = false;
        ar["/df/status/ladder_valid"] >> valid;
        ar["/df/status/converged"] >> converged;
        ar["/df/status/iterations"] >> iterations;
        EXPECT_TRUE(valid);
        EXPECT_TRUE(converged);
        EXPECT_GT(iterations, 1);
        EXPECT_TRUE(ar.is_group("/df/glat"));
        EXPECT_TRUE(ar.is_group("/atomic/F00")); // the input is still there
    }
    // Starting from the converged solution takes one iteration.
    ASSERT_EQ(run(opendf_exe + common + " --resume=1"), 0);
    {
        alps::hdf5::archive ar(file, "r");
        int resumed = 0;
        ar["/df/status/iterations"] >> resumed;
        EXPECT_EQ(resumed, 1);
    }
    // ... but not for another lattice.
    EXPECT_NE(run(opendf_exe + common + " --resume=1 --t=2"), 0);
}

// The ladder of the Hubbard atom at U = 16, beta = 8 diverges, and with only two terms of its
// series the iterations converge without returning below the instability. Such a solution is
// refused: exit code 2, and no results in the file, neither new nor old.
TEST(cli, divergent_ladder)
{
    const std::string input = atomic_file("cli_divergent.h5", 16.0, 8.0);
    const std::string output = atomic_file("cli_valid2.h5", 4.0, 1.0);
    const std::string lattice = " --lattice=square --kpts=4 --n_bs_iter=2 --inp_section=atomic";
    ASSERT_EQ(run(opendf_exe + lattice + " --input=" + output + " --output=" + output), 0);

    // The log says it when it happens, once.
    const std::string log = opendf_test::temp_file("cli_divergent.log");
    const int status = std::system((opendf_exe + lattice + " --input=" + input + " --output=" + output + " > " + log + " 2>&1").c_str());
    EXPECT_EQ(WIFEXITED(status) ? WEXITSTATUS(status) : -1, 2);
    std::ifstream in(log);
    const std::string text(std::istreambuf_iterator<char>(in), {}), warning = "Warning: in DF iteration 0 the ladder series diverges";
    EXPECT_LT(text.find(warning), text.find("DF iteration 1:")) << text;
    EXPECT_EQ(text.find("the ladder series diverges", text.find(warning) + warning.size()), text.find("the ladder series diverges or was not summed: ")) << text;
    {
        alps::hdf5::archive ar(output, "r");
        bool valid = true, converged = false;
        int divergent = 0, cut_off = 0;
        ar["/df/status/ladder_valid"] >> valid;
        ar["/df/status/converged"] >> converged;
        ar["/df/status/bs_unsummed"] >> cut_off;
        EXPECT_TRUE(converged);
        EXPECT_GT(cut_off, 0);
        ar["/df/status/divergent_points"] >> divergent;
        EXPECT_FALSE(valid);
        EXPECT_GT(divergent, 0);
        EXPECT_FALSE(ar.is_group("/df/glat"));
    }
    // On request the flagged result is saved.
    EXPECT_EQ(run(opendf_exe + lattice + " --allow_bs_divergence=1 --input=" + input + " --output=" + output), 0);
    {
        alps::hdf5::archive ar(output, "r");
        bool valid = true;
        ar["/df/status/ladder_valid"] >> valid;
        EXPECT_FALSE(valid);
        EXPECT_TRUE(ar.is_group("/df/glat"));
    }
}

namespace {

template <class T>
T read(std::string const& file, std::string const& name)
{
    alps::hdf5::archive ar(file, "r");
    T value;
    ar[name] >> value;
    return value;
}

} // namespace

// The eigenvalue solver is stopped before it converges: this ladder is fine, but the program
// cannot know, which is an error of its own kind.
TEST(cli, unchecked_ladder)
{
    const std::string file = atomic_file("cli_unchecked.h5", 4.0, 1.0);
    const std::string command = opendf_exe + " --lattice=square --kpts=4 --inp_section=atomic --input=" + file +
                                " --output=" + file + " --eigenvalue_max_iter=1";
    const std::string status = "/df/status/";
    EXPECT_EQ(run(command), 2);
    EXPECT_FALSE(alps::hdf5::archive(file, "r").is_group("/df/glat"));
    EXPECT_FALSE(read<bool>(file, status + "ladder_valid"));
    EXPECT_GT(read<int>(file, status + "unchecked_points"), 0);
    EXPECT_EQ(read<int>(file, status + "divergent_points"), 0);

    EXPECT_EQ(run(command + " --allow_bs_divergence=1"), 0);
    EXPECT_TRUE(alps::hdf5::archive(file, "r").is_group("/df/glat"));
    EXPECT_FALSE(read<bool>(file, status + "ladder_valid"));
    EXPECT_TRUE(std::isnan(read<double>(file, status + "max_eigenvalue")));
}

// The ladder diverges at W != 0 only. With nbosonic = 1 that concerns the susceptibilities, by default also the
// self-energy, unless the iterations return below the instability (none are made here).
TEST(cli, susceptibility_beyond_nbosonic)
{
    const std::string file = opendf_test::temp_file("cli_susc.h5");
    opendf::df_input in = opendf::atomic_limit_input(4.0, 1.0, 8, 2);
    for (int im : {0, 2}) in.magnetic_vertex[im] *= 1e3; // W_{-1} and W_1
    {
        alps::hdf5::archive ar(file, "w");
        opendf::io::write_input(ar, "atomic", in);
    }
    const std::string command =
        opendf_exe + " --lattice=square --kpts=4 --inp_section=atomic --input=" + file + " --output=" + file;
    EXPECT_EQ(run(command + " --df_sc_iter=0 --save_susc=0"), 2);
    EXPECT_FALSE(read<bool>(file, "/df/status/ladder_valid"));
    EXPECT_EQ(run(command + " --nbosonic=1"), 2);
    EXPECT_TRUE(read<bool>(file, "/df/status/ladder_valid"));
    EXPECT_FALSE(read<bool>(file, "/df/status/susc_valid"));
    EXPECT_GT(read<int>(file, "/df/status/susc_divergent_points"), 0);
    EXPECT_FALSE(alps::hdf5::archive(file, "r").is_group("/df/glat"));
    EXPECT_EQ(run(command + " --nbosonic=1 --save_susc=0"), 0);
    EXPECT_TRUE(alps::hdf5::archive(file, "r").is_group("/df/glat"));
}

// Without options the mixing starts at 0.5 and is reduced when the iterations cycle, as they do here.
TEST(cli, default_mixing)
{
    const std::string file = atomic_file("cli_mixing.h5", 1.5, 1.5);
    const std::string command = opendf_exe + " --lattice=square --kpts=4 --inp_section=atomic --input=" + file + " --output=" + file;
    ASSERT_EQ(run(command), 0);
    EXPECT_TRUE(read<bool>(file, "/df/status/converged"));
    EXPECT_LT(read<double>(file, "/df/status/mixing"), 0.5);
    // At a fixed mixing they go on cycling, through a diverging ladder: exit code 2, with the status.
    ASSERT_EQ(run(command + " --update_df_mixing=false"), 2);
    EXPECT_FALSE(read<bool>(file, "/df/status/converged"));
    EXPECT_EQ(read<double>(file, "/df/status/mixing"), 0.5);
}

// An unfinished result that still contains a part of a cut-off series is refused. It can be saved and
// resumed on request, and the resumed run does not forget it.
TEST(cli, unfinished_after_a_cut_off_series)
{
    const std::string file = atomic_file("cli_unfinished.h5", 3.0, 2.0);
    const std::string command = opendf_exe + " --lattice=square --kpts=4 --df_sc_mix=0.05 --inp_section=atomic --input=" +
                                file + " --output=" + file;
    EXPECT_EQ(run(command + " --df_sc_iter=10"), 2);
    EXPECT_FALSE(alps::hdf5::archive(file, "r").is_group("/df/gd"));
    ASSERT_EQ(run(command + " --df_sc_iter=10 --allow_bs_divergence=1"), 0);
    ASSERT_EQ(run(command + " --df_sc_iter=1 --allow_bs_divergence=1 --resume=1"), 0);
    EXPECT_FALSE(read<bool>(file, "/df/status/ladder_valid"));
    EXPECT_EQ(run(command + " --df_sc_iter=2000 --resume=1"), 0);
    EXPECT_TRUE(read<bool>(file, "/df/status/converged"));
    EXPECT_TRUE(read<bool>(file, "/df/status/ladder_valid"));
}

// A converged solution with a convergent ladder need not be causal. That is a warning, not an error.
TEST(cli, causality_warning)
{
    const std::string log = opendf_test::temp_file("cli_causality.log");
    for (bool causal : {true, false}) {
        const std::string file = causal ? atomic_file("cli_causal.h5", 4.0, 1.0) : atomic_file("cli_acausal.h5", 2.0, 2.5);
        const int status = std::system((opendf_exe + " --lattice=square --kpts=4 --df_sc_iter=1000 --inp_section=atomic --input=" + file +
                                        " --output=" + file + " > /dev/null 2> " + log).c_str());
        EXPECT_EQ(WIFEXITED(status) ? WEXITSTATUS(status) : -1, 0);
        // The number in the warning is that of the Green's function in the file.
        int points = 0;
        {
            const df_input in = io::read_input(file, "atomic");
            alps::hdf5::archive ar(file, "r");
            const gk_type glat = io::read_gk(ar, "/df/glat", in.fgrid, kmesh(2, 4));
            for (int w = 0; w < in.fgrid.size; ++w)
                for (int k = 0; k < glat.rows(); ++k) points += in.fgrid.value(w).imag() > 0 && glat(k, w).imag() > 0;
        }
        EXPECT_EQ(points == 0, causal);
        std::ifstream f(log);
        const std::string text(std::istreambuf_iterator<char>(f), {});
        EXPECT_EQ(text.find("Im G(k, iw) > 0 at " + std::to_string(points) + " of") != std::string::npos, !causal) << text;
        EXPECT_EQ(text.find("not causal") != std::string::npos, !causal) << text;
    }
}

// Not converged is reported, but is not an error.
TEST(cli, not_converged)
{
    const std::string file = atomic_file("cli_nc.h5", 4.0, 1.0);
    EXPECT_EQ(run(opendf_exe + " --lattice=square --kpts=4 --df_sc_iter=1 --inp_section=atomic --input=" + file +
                  " --output=" + file),
              0);
    alps::hdf5::archive ar(file, "r");
    bool converged = true;
    ar["/df/status/converged"] >> converged;
    EXPECT_FALSE(converged);
}

namespace {

std::string content(std::string const& file)
{
    std::ifstream f(file, std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(f), {});
}

/// The command is refused with a message that contains `reason`, and leaves the output file alone.
void expect_refused(std::string const& command, std::string const& output, std::string const& reason)
{
    const std::string before = content(output), log = opendf_test::temp_file("cli_refused.log");
    ASSERT_FALSE(before.empty());
    const int status = std::system((command + " --output=" + output + " > /dev/null 2> " + log).c_str());
    EXPECT_EQ(WIFEXITED(status) ? WEXITSTATUS(status) : -1, 1) << command;
    EXPECT_NE(content(log).find(reason), std::string::npos) << command << "\n" << content(log);
    EXPECT_TRUE(content(output) == before) << command;
}

} // namespace

// More bosonic frequencies than the vertex has are an error. By default all of them are used.
TEST(cli, nbosonic_and_the_vertex)
{
    const std::string file = opendf_test::temp_file("cli_nbosonic.h5"), log = opendf_test::temp_file("cli_nbosonic.log");
    ASSERT_EQ(run(std::string(OPENDF_ATOMIC_EXECUTABLE) + " --U=4 --nfermionic=8 --nbosonic=3 --output=" + file), 0);
    const std::string common = opendf_exe + " --lattice=square --kpts=4 --inp_section=atomic --input=" + file;
    expect_refused(common + " --nbosonic=4", file, "it is given for m = -2 ... 2");
    expect_refused(common + " --nbosonic=0", file, "nbosonic must be at least 1");
    const auto sigma = [&](std::string const& options) {
        EXPECT_EQ(std::system((common + " --output=" + file + options + " > " + log + " 2>&1").c_str()), 0);
        EXPECT_EQ(content(log).find("nbosonic is not given: using 3,") != std::string::npos, options.empty());
        return read<std::vector<std::complex<double>>>(file, "/df/sigma_local/data");
    };
    const auto all = sigma("");
    EXPECT_EQ(read<int>(file, "/df/status/nbosonic"), 3);
    EXPECT_TRUE(all == sigma(" --nbosonic=3"));
    EXPECT_FALSE(all == sigma(" --nbosonic=1"));
    EXPECT_EQ(read<int>(file, "/df/status/nbosonic"), 1);
}

// U = 0: there is no vertex part, and the full susceptibilities are the exact ones of free
// electrons, for S_z = (n_up - n_dn) / 2 and for (n_up + n_dn) / sqrt(2).
TEST(cli, full_susceptibility_of_free_electrons)
{
    const double beta = 2.0;
    const int n = 4;
    const lattice lat = lattice::from_name("square", 1.0);
    const kmesh mesh(2, n);
    std::vector<double> eps;
    for (int k = 0; k < mesh.size(); ++k)
        eps.push_back(lat.dispersion({mesh.value(mesh.indices(k)[0]), mesh.value(mesh.indices(k)[1])}));
    df_input in = opendf_test::empty_input(beta, 5, 1);
    for (int w = 0; w < in.fgrid.size; ++w) {
        for (double e : eps) in.gw[w] += 1.0 / (in.fgrid.value(w) - e) / double(mesh.size());
        in.delta[w] = in.fgrid.value(w) - 1.0 / in.gw[w];
    }
    const std::string file = opendf_test::temp_file("cli_free.h5");
    {
        alps::hdf5::archive ar(file, "w");
        io::write_input(ar, "free", in);
    }
    ASSERT_EQ(run(opendf_exe + " --lattice=square --kpts=4 --inp_section=free --input=" + file + " --output=" + file), 0);

    // At q = (pi, pi), where e(k + q) = -e(k)
    double exact = 0;
    for (double e : eps) exact += (std::abs(e) < 1e-9 ? beta / 4 : std::tanh(beta * e / 2) / (2 * e)) / mesh.size();
    const auto at_pi_pi = [&](std::string const& name) {
        alps::hdf5::archive ar(file, "r");
        std::vector<double> v(2 * mesh.size());
        ar.read("/df/" + name + "_W0.000000_k/data", v.data(), {std::size_t(n), std::size_t(n), 2});
        return v[2 * mesh.flat({n / 2, n / 2})];
    };
    EXPECT_NEAR(at_pi_pi("spin_susc_full"), 0.5 * exact, 1e-9);
    EXPECT_NEAR(at_pi_pi("charge_susc_full"), exact, 1e-9);
}

// A misspelled parameter would otherwise leave the default in place.
TEST(cli, unknown_parameter)
{
    const std::string file = atomic_file("cli_unknown.h5", 4.0, 1.0);
    const std::string common = opendf_exe + " --lattice=square --kpts=4 --inp_section=atomic --input=" + file;
    expect_refused(std::string(OPENDF_ATOMIC_EXECUTABLE) + " --nbosonc=2", file, "nbosonc = 2");
    expect_refused(common + " --nbosonc=5", file, "nbosonc = 5");
    // The program finds beta in the input.
    expect_refused(common + " --beta=2", file, "beta = 2");

    const std::string ini = opendf_test::temp_file("cli_unknown.ini");
    std::ofstream(ini) << "kpts = 4\ndf_sc_itr = 5\n";
    expect_refused(common + " " + ini, file, "df_sc_itr = 5");
}

// What cannot work stops before the calculation, with one line that names the parameter or file.
TEST(cli, mistakes_in_the_input)
{
    const std::string file = atomic_file("cli_mistakes.h5", 4.0, 1.0);
    const std::string common = opendf_exe + " --lattice=square --kpts=4 --input=" + file;
    expect_refused(common, file, "No group /dmft in " + file + ". The file has input for inp_section=atomic\n");
    const std::string atomic = common + " --inp_section=atomic";
    for (std::string mix : {"0", "1.5"})
        expect_refused(atomic + " --df_sc_mix=" + mix, file, "df_sc_mix must be larger than 0 and at most 1\n");
    expect_refused(atomic + " --df_sc_iter=-1", file, "df_sc_iter must be at least 0\n");
    expect_refused(atomic + " --t=nan", file, "t must be a finite number\n");
    expect_refused(atomic + " --df_sc_cutoff=nan", file, "df_sc_cutoff must be a finite number\n");
    expect_refused(atomic + " --ctaux_bath_tolerance=-1", file, "ctaux_bath_tolerance must not be negative\n");
    for (std::string option : {"ctaux_greens=x.h5", "ctaux_one_particle=x.h5", "ctaux_bath_tolerance=0.1"})
        expect_refused(atomic + " --" + option, file, option.substr(0, option.find('=')) + " needs input_format=ctaux");
    expect_refused(std::string(OPENDF_ATOMIC_EXECUTABLE) + " --section=", file, "section must have a name\n");
    expect_refused(opendf_exe + " --lattice=square --input=missing.h5", file, "Error: No file missing.h5\n");
    const std::string text = opendf_test::temp_file("cli_mistakes.txt");
    std::ofstream(text) << "text\n";
    expect_refused(opendf_exe + " --lattice=square --input=" + text, file, "not an HDF5 file, no permission, or still being written\n");

    // A separated value, which would be read as a parameter file, and the data in place of one.
    expect_refused(opendf_exe + " --lattice square --input " + file, file, "Write --lattice=square,");
    expect_refused(std::string(OPENDF_ATOMIC_EXECUTABLE) + " --U 4", file, "Write --U=4,");
    expect_refused(opendf_exe + " " + file, file, "write --input=" + file + "\n");

    // An output file with other content, which would be replaced
    expect_refused(atomic, text, "the file exists and is not HDF5");
    expect_refused(std::string(OPENDF_ATOMIC_EXECUTABLE), text, "the file exists and is not HDF5");

    const std::string log = opendf_test::temp_file("cli_mistakes.log"), dir = opendf_test::temp_file("no_such_directory");
    EXPECT_NE(std::system((atomic + " --output=" + dir + "/x.h5 > " + log + " 2>&1").c_str()), 0);
    EXPECT_NE(content(log).find("Cannot write output="), std::string::npos) << content(log);
    EXPECT_EQ(content(log).find("DF iteration"), std::string::npos) << content(log);
    EXPECT_NE(std::system((atomic + " --output=" + std::filesystem::temp_directory_path().string() + " > " + log + " 2>&1").c_str()), 0);
    EXPECT_NE(content(log).find("it is a directory"), std::string::npos) << content(log);
}

// The parameters of an earlier run, which include the beta and run_time that it added, can be
// used again: as alps::params saves them, and as plain values.
TEST(cli, archived_parameters)
{
    const std::string file = atomic_file("cli_archived.h5", 4.0, 1.0);
    ASSERT_EQ(run(opendf_exe + " --lattice=square_nnn --tp=0.3 --kpts=4 --inp_section=atomic --input=" + file +
                  " --output=" + file),
              0);
    const std::string saved = opendf_test::temp_file("cli_saved.h5"), plain = opendf_test::temp_file("cli_plain.h5");
    {
        alps::params p;
        alps::hdf5::archive(file, "r")["/df/parameters"] >> p;
        alps::hdf5::archive(saved, "w")["/parameters"] << p;
        alps::hdf5::archive ar(plain, "w");
        for (std::string name : {"lattice", "input", "inp_section"}) ar["/parameters/" + name] << p[name].as<std::string>();
        for (std::string name : {"tp", "beta"}) ar["/parameters/" + name] << p[name].as<double>();
        for (std::string name : {"kpts", "run_time"}) ar["/parameters/" + name] << p[name].as<int>();
    }
    for (std::string const& archive : {saved, plain}) {
        const std::string output = opendf_test::temp_file("cli_again.h5");
        ASSERT_EQ(run(opendf_exe + " " + archive + " --output=" + output), 0) << archive;
        EXPECT_EQ(read<double>(output, "/df/parameters/tp"), 0.3);
        expect_refused(opendf_exe + " " + archive + " --beta=2", output, "beta = 2");
        // opendf_atomic has none of the lattice parameters.
        expect_refused(std::string(OPENDF_ATOMIC_EXECUTABLE) + " " + archive, output, "kpts = 4");
    }
}

// tp is an error where the lattice does not have it, changes the result where it does, and must be
// given there: with the default of 0 these lattices would be the square lattice.
TEST(cli, tp_needs_a_lattice_with_tp)
{
    const std::string file = atomic_file("cli_tp.h5", 4.0, 1.0);
    const std::string common = opendf_exe + " --kpts=4 --inp_section=atomic --input=" + file;
    ASSERT_EQ(run(common + " --lattice=square --tp=0 --output=" + file), 0);
    for (std::string name : {"cubic1d", "cubic2d", "square", "cubic3d", "cubic4d"})
        expect_refused(common + " --tp=0.3 --lattice=" + name, file, "tp is not 0");

    const auto sigma = read<std::vector<std::complex<double>>>(file, "/df/sigma_local/data");
    for (std::string name : {"square_nnn", "triangular"}) {
        expect_refused(common + " --lattice=" + name, file, "needs the hopping tp");
        ASSERT_EQ(run(common + " --tp=0.3 --lattice=" + name + " --output=" + file), 0) << name;
        const auto with_tp = read<std::vector<std::complex<double>>>(file, "/df/sigma_local/data");
        double change = 0;
        for (size_t i = 0; i < sigma.size(); ++i) change = std::max(change, std::abs(with_tp[i] - sigma[i]));
        EXPECT_GT(change, 1e-3) << name;
    }
}

// Both programs answer the information options without input or output files. Combined with other
// arguments they are an error with exit code 1, not an abort. citation_runs_test compares the texts.
TEST(cli, information_options)
{
    const std::string dir = opendf_test::temp_file("cli_info"), log = opendf_test::temp_file("cli_info.log");
    std::filesystem::remove_all(dir);
    std::filesystem::create_directory(dir);
    for (std::string const& exe : {opendf_exe, std::string(OPENDF_ATOMIC_EXECUTABLE)}) {
        const std::string in_dir = "cd " + dir + " && " + exe;
        for (std::string option : {"--help", "-h", "--license", "-l", "--citations", "--bibtex"}) {
            EXPECT_EQ(run(in_dir + " " + option), 0) << exe << option;
            for (std::string other : {"--t=2", "missing.ini", "--license --help"}) {
                const std::string command = in_dir + " " + option + " " + other;
                const int status = std::system(("(" + command + ") > /dev/null 2> " + log).c_str());
                EXPECT_EQ(WIFEXITED(status) ? WEXITSTATUS(status) : -1, 1) << command;
                EXPECT_EQ(content(log).rfind("Error: Use one of --help", 0), 0u) << command << "\n" << content(log);
            }
        }
    }
    EXPECT_TRUE(std::filesystem::is_empty(dir));
    std::filesystem::remove_all(dir);
}

// The request to cite opens a calculation; it does not hide why one was refused.
TEST(cli, citations_after_validation)
{
    const std::string file = atomic_file("cli_cite.h5", 4.0, 1.0), log = opendf_test::temp_file("cli_cite.log");
    const std::string common =
        "env -u ALPS_NO_CITATIONS " + opendf_exe + " --kpts=4 --inp_section=atomic --input=" + file + " --output=" + file;
    const auto cites = [&](std::string const& options) {
        (void)!std::system((common + options + " > " + log + " 2>&1").c_str());
        return content(log).find("Recommended citations") != std::string::npos;
    };
    EXPECT_TRUE(cites(" --lattice=square"));
    for (std::string bad : {"", " --lattice=kagome", " --lattice=square --tp=0.3", " --lattice=square --nbosonc=5",
                            " --lattice=square --nbosonic=x", " --lattice=square --input_format=x"})
        EXPECT_FALSE(cites(bad)) << bad;
}
