[![CI](https://github.com/ALPSim/ALPS/actions/workflows/ci.yml/badge.svg)](https://github.com/ALPSim/ALPS/actions/workflows/ci.yml)
[![Compatibility](https://github.com/ALPSim/ALPS/actions/workflows/compatibility.yml/badge.svg)](https://github.com/ALPSim/ALPS/actions/workflows/compatibility.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.txt)

# ALPS — Algorithms and Libraries for Physics Simulations

The ALPS software package aims to provide a set of well tested, robust, and standardized components for numerical simulations of condensed matter systems, including bosonic, fermionic, and spin systems. They consist of a set of components that are used in state-of-the-art high performance codes.

**Project website:** [alps.comp-phys.org](https://alps.comp-phys.org/)

## Installation

For binary and Spack installation instructions, see the [ALPS installation website](https://alps.comp-phys.org/install/). To build this repository's C++ SDK and Python package from source, follow the [development setup](CONTRIBUTING.md#getting-started-with-the-code); [CHANGELOG.md](CHANGELOG.md) lists the migration steps for existing source builds and downstream projects.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for development and contribution guidance.

## License and citations

ALPS is distributed under the terms in [LICENSE.txt](LICENSE.txt). See [the citation page](https://alps.comp-phys.org/documentation/pubs/refs/) for citation guidance, generated from the bibliography in [CITATION.cff](CITATION.cff) and application policy in [CITATIONS.yaml](CITATIONS.yaml). Simulation applications print the relevant guidance at startup; use `--citations` to display it without input files. `--help` and `--license` show usage and legal terms separately.
