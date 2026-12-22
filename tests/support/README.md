# Shared test support

`alps_add_gtest` and `alps_add_mpi_gtest` put this directory on every test's
include path.

| File | Purpose |
| --- | --- |
| `mpi_main.cpp` | `main()` for MPI tests: starts MPI and combines the ranks' results |
| `alps/testing/temporary_directory.hpp` | A private working directory per test case |
| `alps/testing/stream_fixture.hpp` | Redirects `std::cin` and `std::cout` to compare a test's output with a reference file |
| `alps/testing/program.hpp` | Runs a program given as `$<TARGET_FILE:...>` and captures its exit status, output and errors (POSIX) |

## Copied from ALPSCore

These are copied from ALPSCore commit
`7146b9e1f017938a94e5dae35d88467cc5ba7969`. Their notices refer to ALPSCore's top-level
[`COPYRIGHT.TXT`](https://github.com/ALPSCore/ALPSCore/blob/7146b9e1f017938a94e5dae35d88467cc5ba7969/COPYRIGHT.TXT), [`LICENSE.TXT`](https://github.com/ALPSCore/ALPSCore/blob/7146b9e1f017938a94e5dae35d88467cc5ba7969/LICENSE.TXT).
Publication pointers have been removed from imported comments. The substantive adaptation is in `near.hpp`: its matrix comparison now checks
the absolute error of every entry, matching its documented tolerance and scalar
overload, instead of using Eigen's relative `isApprox`. Regression coverage in
ALEA v2's `compare_test.cpp` includes large values, comparisons to zero, complex
entries, empty/mismatched shapes and nonfinite errors.

| ALPSCore path | Here |
| --- | --- |
| `utilities/include/alps/utilities/gtest_par_xml_output.hpp` | `alps/utilities/gtest_par_xml_output.hpp` |
| `utilities/src/gtest_par_xml_output.cpp` | `src/` |
| `utilities/include/alps/testing/near.hpp` | `alps/testing/near.hpp`, used by the ALEA and GF tests |
| `utilities/include/alps/testing/unique_file.hpp`, `utilities/src/unique_file.cpp` | `alps/testing/unique_file.hpp`, `src/unique_file.cpp`, used by the accumulators tests |

`alps_add_mpi_gtest(... OWN_MAIN)` links `gtest_par_xml_output`, which ALPSCore's
MPI tests call from their `main()`. It uses ALPSCore's file-name helpers,
`<alps/utilities/fs/*.hpp>`, which `ALPS::utilities` provides. They include `<alps/config.hpp>`, which
`ALPS::configuration` provides.
