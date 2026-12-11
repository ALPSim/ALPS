// Copyright (C) 2026 by the ALPS collaboration
// SPDX-License-Identifier: MIT

#include <gtest/gtest.h>
#include <alps/testing/temporary_directory.hpp>

#include <alps/hdf5/archive.hpp>
#include <alps/hdf5/vector.hpp>

#include <filesystem>
#include <vector>

TEST(Hdf5, DeflateRoundTripAndShrinks) {
    alps::testing::TemporaryDirectory temporary;
    std::vector<int> data(100000);
    for (std::size_t i = 0; i < data.size(); ++i)
        data[i] = static_cast<int>(i % 3);
    auto write = [&](std::string const& name, int level) {
        std::filesystem::path const file = temporary.path() / name;
        bool compressing;
        {
            alps::hdf5::archive ar(file.string(), "w");
            compressing = ar.set_deflate(level);
            EXPECT_EQ(ar.get_deflate(), compressing ? level : 0);
            ar << alps::make_pvp("/data", data);
        }
        return std::make_pair(compressing, std::filesystem::file_size(file));
    };
    auto const plain = write("plain.h5", 0);
    auto const packed = write("packed.h5", 4);
    if (!packed.first)
        GTEST_SKIP() << "this HDF5 library has no gzip filter";
    EXPECT_LT(packed.second, plain.second / 10);
    std::vector<int> back;
    alps::hdf5::archive ar((temporary.path() / "packed.h5").string());
    ar >> alps::make_pvp("/data", back);
    EXPECT_EQ(back, data);
}
