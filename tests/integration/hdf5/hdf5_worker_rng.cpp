// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

#include <gtest/gtest.h>
#include <alps/testing/temporary_directory.hpp>
#include <alps/random.h>
#include <alps/scheduler/scheduler.h>
#include <alps/hdf5/archive.hpp>
#include <cstdint>
#include <memory>
#include <sstream>
#include <string>

#ifdef ALPS_ONLY_HDF5
namespace {
class TestWorker : public alps::scheduler::Worker {
public:
    explicit TestWorker(const alps::Parameters& p) : Worker(p) {
        // An empty task log has no /log/alps group on reload.
        for (int i = 0; i < 7; ++i) next();
        start_worker();
        halt_worker();
    }
    std::uint32_t next() { return (*engine_ptr)(); }
    std::string engine_state() const {
        std::ostringstream out;
        out << *engine_ptr;
        return out.str();
    }
};

void check_restart(bool legacy, int consumed)
{
    alps::testing::TemporaryDirectory tmp;
    const auto dump = tmp.path() / "worker.xdr";
    const auto h5 = tmp.path() / "worker.h5";
    alps::Parameters p;
    p["SEED"] = 2873;
    TestWorker control(p), live(p);
    for (int i = 7; i < consumed; ++i)
        ASSERT_EQ(control.next(), live.next());
    live.save_to_file(dump, h5);
    {
        alps::hdf5::archive ar(h5.string(), "a");
        std::string state;
        ar["/rng"] >> state;
        ASSERT_EQ(live.engine_state(), state);
        if (legacy && ar.is_data("/rng_buffer"))
            ar.delete_data("/rng_buffer");
    }
    TestWorker resumed(p);
    resumed.load_from_file(dump, h5);
    // Legacy checkpoints contain only the engine at the end of the refill.
    if (legacy)
        for (int i = consumed; i < 10240; ++i) control.next();
    for (int i = 0; i < 16384; ++i) {
        const auto expected = control.next();
        if (!legacy) ASSERT_EQ(expected, live.next());
        ASSERT_EQ(expected, resumed.next()) << "word after restart: " << i;
    }
}

TEST(Hdf5WorkerRng, MidBuffer) { check_restart(false, 4103); }
TEST(Hdf5WorkerRng, LegacyDiscardsConstructorBuffer) { check_restart(true, 4103); }
TEST(Hdf5WorkerRng, AtRefillBoundary) { check_restart(false, 10240); }
} // namespace
#endif
