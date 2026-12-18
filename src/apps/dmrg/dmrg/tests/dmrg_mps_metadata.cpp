// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

// The MPS of SAVE_MPS=1 says its form and storage order (issue #554), and
// they hold: read in that order, the tensors left of the center are left
// orthonormal, those right of it right orthonormal, and the center carries
// the norm. The target defines DMRG_EXECUTABLE.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <string>
#include <vector>

#include "gtest/gtest.h"

#include <alps/hdf5.hpp>
#include <alps/hdf5/vector.hpp>

#include "alps/testing/program.hpp"
#include "alps/testing/temporary_directory.hpp"

namespace {
using alps::testing::ProgramResult;
using alps::testing::run_program;
using alps::testing::write_file;

std::string parameter(const std::string& name, const std::string& value) {
    return "<PARAMETER name=\"" + name + "\">" + value + "</PARAMETER>\n";
}

// sum over the contracted indices of A[a][s][b] A[a'][s'][b'] in row-major order;
// left contracts (a, s), right contracts (s, b). Returns max |overlap - identity|.
double orthonormality_error(const std::vector<double>& A, const std::vector<std::size_t>& shape, bool left) {
    const std::size_t da = shape[0], ds = shape[1], db = shape[2];
    const std::size_t n = left ? db : da;
    double error = 0;
    for (std::size_t x = 0; x < n; ++x)
        for (std::size_t y = 0; y < n; ++y) {
            double sum = 0;
            for (std::size_t a = 0; a < (left ? da : db); ++a)
                for (std::size_t s = 0; s < ds; ++s)
                    sum += left ? A[(a * ds + s) * db + x] * A[(a * ds + s) * db + y]
                                : A[(x * ds + s) * db + a] * A[(y * ds + s) * db + a];
            error = std::max(error, std::abs(sum - (x == y ? 1.0 : 0.0)));
        }
    return error;
}
}  // namespace

TEST(DmrgSaveMps, FormAndStorageOrderHold) {
    alps::testing::TemporaryDirectory work;
    write_file(work.path() / "task.in.xml",
               "<SIMULATION><PARAMETERS>\n" + parameter("LATTICE", "open chain lattice") +
                   parameter("MODEL", "spin") + parameter("L", "6") + parameter("J", "1") +
                   parameter("CONSERVED_QUANTUMNUMBERS", "Sz") + parameter("Sz_total", "0") +
                   parameter("SWEEPS", "4") + parameter("MAXSTATES", "20") +
                   parameter("NUMBER_EIGENVALUES", "1") + parameter("SAVE_MPS", "1") +
                   "</PARAMETERS></SIMULATION>\n");
    write_file(work.path() / "job.in.xml",
               "<JOB><OUTPUT file=\"job.out.xml\"/><TASK status=\"new\"><INPUT file=\"task.in.xml\"/>"
               "<OUTPUT file=\"task.out.xml\"/></TASK></JOB>\n");
    const ProgramResult result =
        run_program({DMRG_EXECUTABLE, "job.in.xml"}, {work.path(), "", {{"ALPS_NO_CITATIONS", "1"}}});
    ASSERT_TRUE(result.ok()) << result.report();

    alps::hdf5::archive ar((work.path() / "task.out.h5").string(), "r");
    std::string form, order;
    ar["mps/form"] >> form;
    ar["mps/storage_order"] >> order;
    EXPECT_EQ(form, "mixed-canonical");
    ASSERT_EQ(order, "row-major");

    int length = 0, center = 0;
    ar["mps/length"] >> length;
    ar["mps/center"] >> center;
    ASSERT_EQ(length, 6);
    for (int i = 0; i < length; ++i) {
        std::vector<std::size_t> shape;
        std::vector<double> values;
        ar["mps/tensors/" + std::to_string(i) + "/shape"] >> shape;
        ar["mps/tensors/" + std::to_string(i) + "/values"] >> values;
        ASSERT_EQ(shape.size(), 3u);
        ASSERT_EQ(values.size(), shape[0] * shape[1] * shape[2]);
        if (i == center) {
            double norm = 0;
            for (double v : values) norm += v * v;
            EXPECT_NEAR(norm, 1.0, 1e-10) << "center tensor " << i;
        } else {
            EXPECT_LT(orthonormality_error(values, shape, i < center), 1e-10) << "tensor " << i;
        }
    }
}
