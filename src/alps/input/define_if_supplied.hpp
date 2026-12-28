// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT
#ifndef ALPS_INPUT_DEFINE_IF_SUPPLIED_HPP
#define ALPS_INPUT_DEFINE_IF_SUPPLIED_HPP

#include <alps/params.hpp>

#include <string>

namespace alps { namespace input {

    // Defines a parameter that has an older or a derived alternative only
    // if the input supplies it.
    template <typename T>
    void define_if_supplied(params & p, std::string const & name, std::string const & description) {
        if (p.supplied(name))
            p.define<T>(name, description);
    }

} }

#endif
