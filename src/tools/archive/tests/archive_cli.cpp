// ALPS Project: https://alps.comp-phys.org/
// SPDX-License-Identifier: MIT

// txt2archive, xml2archive and archive (with SQLite) run as programs: the
// archives they write and the database archive keeps between runs. The target
// defines TXT2ARCHIVE_EXECUTABLE, XML2ARCHIVE_EXECUTABLE and, when archive is
// built, ARCHIVE_EXECUTABLE.

#include <filesystem>
#include <regex>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "gtest/gtest.h"

#include "alps/testing/program.hpp"
#include "alps/testing/temporary_directory.hpp"

#ifdef ARCHIVE_EXECUTABLE
#include <sqlite3.h>
#endif

namespace {
namespace fs = std::filesystem;
using alps::testing::ProgramResult;
using alps::testing::read_file;
using alps::testing::run_program;
using alps::testing::write_file;

// Runs the command and checks that it succeeds or fails as expected.
ProgramResult run(const std::vector<std::string>& command, bool success = true, const fs::path& directory = {}) {
    const ProgramResult result = run_program(command, {directory});
    EXPECT_EQ(result.ok(), success) << result.report();
    return result;
}

// The texts of every <tag>...</tag> in xml, in order.
std::vector<std::string> elements(const std::string& xml, const std::string& tag) {
    const std::regex element("<" + tag + "(?:\\s[^>]*)?>([\\s\\S]*?)</" + tag + ">");
    std::vector<std::string> found;
    for (std::sregex_iterator m(xml.begin(), xml.end(), element), end; m != end; ++m)
        found.push_back((*m)[1].str());
    return found;
}

std::string element(const std::string& xml, const std::string& tag) {
    const auto found = elements(xml, tag);
    return found.empty() ? std::string("<no " + tag + ">") : found.front();
}

TEST(ArchiveCli, TextArchiveHasOneSimulationPerRow) {
    alps::testing::TemporaryDirectory work;
    const auto data = work.path() / "data.txt";
    write_file(data, "1 3 0.1\n\n2 4 0.2\n");
    const std::string xml = run({TXT2ARCHIVE_EXECUTABLE, "-x", "T", "-y", "Energy", "-e", data.string()}).out;
    EXPECT_NE(xml.find("<ARCHIVE"), std::string::npos) << xml;
    const auto simulations = elements(xml, "SIMULATION");
    ASSERT_EQ(simulations.size(), 2u) << xml;
    const double x[] = {1, 2}, y[] = {3, 4}, error[] = {0.1, 0.2};
    for (std::size_t i = 0; i < 2; ++i) {
        const std::string& simulation = simulations[i];
        EXPECT_NE(simulation.find("<PARAMETER name=\"T\">"), std::string::npos) << simulation;
        EXPECT_EQ(std::stod(element(simulation, "PARAMETER")), x[i]);
        EXPECT_NE(simulation.find("<SCALAR_AVERAGE name=\"Energy\""), std::string::npos) << simulation;
        EXPECT_EQ(std::stod(element(simulation, "MEAN")), y[i]);
        EXPECT_EQ(std::stod(element(simulation, "ERROR")), error[i]);
    }
}

TEST(ArchiveCli, TextArchiveRefusesMissingOrMalformedInput) {
    alps::testing::TemporaryDirectory work;
    run({TXT2ARCHIVE_EXECUTABLE, "-x", "T", "-y", "Energy", (work.path() / "absent").string()}, false);
    const auto data = work.path() / "data.txt";
    write_file(data, "bad row\n");
    run({TXT2ARCHIVE_EXECUTABLE, "-x", "T", "-y", "Energy", data.string()}, false);
}

const char* const simulation_xml = R"(<SIMULATION><PARAMETERS>
<PARAMETER name="T">1.25</PARAMETER></PARAMETERS><AVERAGES>
<SCALAR_AVERAGE name="Energy"><COUNT>64</COUNT><MEAN>-2</MEAN>
<ERROR converged="yes">0.125</ERROR><VARIANCE>1</VARIANCE><AUTOCORR>0</AUTOCORR>
</SCALAR_AVERAGE></AVERAGES></SIMULATION>)";

TEST(ArchiveCli, XmlArchiveReadsTheJobsTasks) {
    alps::testing::TemporaryDirectory work;
    write_file(work.path() / "simulation.xml", simulation_xml);
    const auto job = work.path() / "job.in.xml";
    write_file(job, R"(<JOB name="archive regression"><OUTPUT file="job.out.xml"/>
<TASK status="finished"><INPUT file="simulation.xml"/>
<OUTPUT file="simulation.xml"/></TASK></JOB>)");
    const std::string xml = run({XML2ARCHIVE_EXECUTABLE, job.string()}).out;
    // A relative job path is read from the working directory.
    EXPECT_EQ(run({XML2ARCHIVE_EXECUTABLE, "job.in.xml"}, true, work.path()).out, xml);
    EXPECT_TRUE(std::regex_search(xml, std::regex("<ARCHIVE\\s[^>]*name=\"archive regression\""))) << xml;
    const std::string simulation = element(xml, "SIMULATION");
    EXPECT_EQ(std::stod(element(simulation, "PARAMETER")), 1.25);
    EXPECT_EQ(std::stod(element(simulation, "MEAN")), -2);
    run({XML2ARCHIVE_EXECUTABLE, (work.path() / "absent.xml").string()}, false);
}

#ifdef ARCHIVE_EXECUTABLE

// The rows of a query, each column as text.
std::vector<std::vector<std::string>> query(const fs::path& database, const std::string& sql) {
    sqlite3* db = nullptr;
    std::vector<std::vector<std::string>> rows;
    if (sqlite3_open_v2(database.string().c_str(), &db, SQLITE_OPEN_READONLY, nullptr) != SQLITE_OK) {
        ADD_FAILURE() << "cannot open " << database << ": " << sqlite3_errmsg(db);
        sqlite3_close(db);
        return rows;
    }
    sqlite3_stmt* statement = nullptr;
    if (sqlite3_prepare_v2(db, sql.c_str(), -1, &statement, nullptr) != SQLITE_OK) {
        ADD_FAILURE() << sql << ": " << sqlite3_errmsg(db);
    } else {
        while (sqlite3_step(statement) == SQLITE_ROW) {
            std::vector<std::string> row;
            for (int c = 0; c < sqlite3_column_count(statement); ++c) {
                const auto* text = sqlite3_column_text(statement, c);
                row.emplace_back(text ? reinterpret_cast<const char*>(text) : "");
            }
            rows.push_back(std::move(row));
        }
    }
    sqlite3_finalize(statement);
    sqlite3_close(db);
    return rows;
}

using Rows = std::vector<std::vector<std::string>>;

class ArchiveDatabase : public ::testing::Test {
protected:
    void SetUp() override {
        simulation = work.path() / "simulation.xml";
        write_file(simulation, simulation_xml);
        run({ARCHIVE_EXECUTABLE, "--command", "install", "--db-file", database.string()});
        run({ARCHIVE_EXECUTABLE, "--command", "append", "--db-file", database.string(),
             "--xml-file", simulation.string()});
        second = work.path() / "second.xml";
        std::string text = simulation_xml;
        text.replace(text.find("1.25"), 4, "2.5");
        text.replace(text.find("<MEAN>-2</MEAN>"), 15, "<MEAN>-4</MEAN>");
        write_file(second, text);
    }
    alps::testing::TemporaryDirectory work;
    fs::path database = work.path() / "results.db", simulation, second;
};

TEST_F(ArchiveDatabase, AppendStoresTheParametersAndMeasurements) {
    EXPECT_EQ(query(database, "SELECT value FROM parameter WHERE name='T'"), (Rows{{"1.25"}}));
    EXPECT_EQ(query(database, "SELECT count, mean, error FROM measurement WHERE name='Energy'"),
              (Rows{{"64", "-2", "0.125"}}));
}

TEST_F(ArchiveDatabase, ASecondRunReopensTheSchemaAndKeepsTheData) {
    const std::string listing = run({ARCHIVE_EXECUTABLE, "--command", "list", "--db-file", database.string()}).out;
    EXPECT_NE(listing.find("Energy"), std::string::npos) << listing;
    EXPECT_NE(listing.find("1.25"), std::string::npos) << listing;
    // Appending the same simulation again adds nothing.
    run({ARCHIVE_EXECUTABLE, "--command", "append", "--db-file", database.string(), "--xml-file", simulation.string()});
    EXPECT_EQ(query(database, "SELECT count(*) FROM measurement"), (Rows{{"1"}}));
}

TEST_F(ArchiveDatabase, TheInputFileIsGivenOneWayOnly) {
    run({ARCHIVE_EXECUTABLE, "--command", "append", "--db-file", database.string(), second.string()});
    EXPECT_EQ(query(database, "SELECT count(*) FROM measurement"), (Rows{{"2"}}));
    EXPECT_EQ(query(database, "SELECT value FROM parameter WHERE name='T' ORDER BY value"), (Rows{{"1.25"}, {"2.5"}}));
    run({ARCHIVE_EXECUTABLE, "--command", "append", "--db-file", database.string(), "--xml-file", simulation.string(),
         second.string()}, false);
    run({ARCHIVE_EXECUTABLE, "--command", "list", "--db-file", database.string(), second.string()}, false);
}

TEST_F(ArchiveDatabase, Version) {
    EXPECT_EQ(run({ARCHIVE_EXECUTABLE, "--version"}).out.rfind("ALPS Plot Generator", 0), 0u);
}

TEST_F(ArchiveDatabase, APairedConstraintSelectsThePlottedPoints) {
    run({ARCHIVE_EXECUTABLE, "--command", "append", "--db-file", database.string(), second.string()});
    const auto plot = work.path() / "energy.plot.xml";
    const std::string plot_xml = R"(<plot name="energy" output="text"><xaxis name="T" type="parameter"/>
<yaxis name="Energy" type="mean"/>
<constraint name="T" type="parameter" operator="greaterthan" value="2"></constraint>
</plot>
)";
    write_file(plot, plot_xml);
    const auto output = work.path() / "plots";
    fs::create_directory(output);
    run({ARCHIVE_EXECUTABLE, "--command", "plot", "--db-file", database.string(), "--output-path", output.string(),
         plot.string()});
    const auto written = output / "energy.plot.xml.text";
    ASSERT_TRUE(fs::is_regular_file(written));
    std::vector<std::vector<std::string>> rows;
    std::istringstream lines(read_file(written));
    for (std::string line; std::getline(lines, line);) {
        if (line.empty() || line[0] == '#')
            continue;
        std::istringstream words(line);
        std::vector<std::string> row;
        for (std::string word; words >> word;)
            row.push_back(word);
        rows.push_back(row);
    }
    EXPECT_EQ(rows, (Rows{{"2.5", "-4"}})) << read_file(written);
    // A plot file that only partly matches the DTD is rejected.
    write_file(plot, plot_xml + "<stray/>\n");
    run({ARCHIVE_EXECUTABLE, "--command", "plot", "--db-file", database.string(), "--output-path", output.string(),
         plot.string()}, false);
}

#endif // ARCHIVE_EXECUTABLE

} // namespace
