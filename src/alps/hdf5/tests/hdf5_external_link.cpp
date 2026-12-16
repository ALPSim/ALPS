/*
 * Copyright (C) 1998-2026 ALPS Collaboration. See COPYRIGHT.TXT
 * All rights reserved. Use is subject to license terms. See LICENSE.TXT
 */

#include <alps/hdf5/archive.hpp>
#include <alps/hdf5/vector.hpp>
#include <alps/testing/temporary_directory.hpp>
#include <gtest/gtest.h>

#include <filesystem>
#include <vector>

// a link to a dataset in another file reads as the dataset, also after the
// folder is moved, and a second link replaces the first
TEST(Hdf5, ExternalLinkReadsTheTarget) {
    alps::testing::TemporaryDirectory temporary;
    std::filesystem::path const dir = temporary.path() / "run";
    std::filesystem::create_directory(dir);
    std::vector<double> const first(5, 1.5), second(3, -2.);
    {
        alps::hdf5::archive ar((dir / "first.h5").string(), "w");
        ar["/data/values"] << first;
    }
    {
        alps::hdf5::archive ar((dir / "second.h5").string(), "w");
        ar["/data/values"] << second;
    }
    {
        alps::hdf5::archive ar((dir / "main.h5").string(), "w");
        ar.create_external_link("/sector/data", "first.h5", "/data");
        ar.create_external_link("/sector/data", "second.h5", "/data");
    }
    std::filesystem::path const moved = temporary.path() / "moved";
    std::filesystem::rename(dir, moved);
    alps::hdf5::archive ar((moved / "main.h5").string(), "r");
    EXPECT_TRUE(ar.is_group("/sector/data"));
    std::vector<double> values;
    ar["/sector/data/values"] >> values;
    EXPECT_EQ(values, second);
}
