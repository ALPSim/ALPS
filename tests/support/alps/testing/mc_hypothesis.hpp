// Copyright (C) 2026 ALPS Collaboration
// Part of the ALPS Project — see LICENSE.txt for full license text.
// SPDX-License-Identifier: MIT

// Hypothesis tests of Monte Carlo averages against exact values, following
// Wallerberger and Gull, Phys. Rev. E 96, 053303 (2017),
// https://doi.org/10.1103/PhysRevE.96.053303, Sec. II A. Each average is
// compared with its exact value through z = (mean - exact) / error, where the
// error is the binning error the program reports. Many bins enter that error,
// so z is taken as standard normal and the two-sided p value is
// erfc(|z| / sqrt(2)).
//
// All comparisons of one test form a family that shares the level alpha: each
// of the K comparisons fails when p < alpha / K (Bonferroni), which holds
// however they are correlated. The runs are seeded, so a test reproduces one
// trajectory; alpha is the probability that a correct code fails the test
// after a change that alters the random stream.
//
// A bias of the size of the error bar is not caught by one run. The tests
// choose the number of sweeps so that the bias they are meant to catch is
// several error bars.

#ifndef ALPS_TESTING_MC_HYPOTHESIS_HPP
#define ALPS_TESTING_MC_HYPOTHESIS_HPP

#include <gtest/gtest.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>

namespace mc_hypothesis {

// One average of a task's output file.
struct average {
  double mean, error;
  std::string converged;  // the ERROR's "converged" attribute: yes, maybe or no
};

// The text between the first begin at or after from and the following end;
// from is moved past end. Empty, and from npos, if there is none.
inline std::string next_between(std::string const & text, std::string const & begin, std::string const & end,
                                std::size_t & from) {
  const std::size_t start = text.find(begin, from);
  const std::size_t stop = start == std::string::npos ? start : text.find(end, start + begin.size());
  if (stop == std::string::npos) {
    from = std::string::npos;
    return "";
  }
  from = stop + end.size();
  return text.substr(start + begin.size(), stop - start - begin.size());
}

// The averages of the task (its AVERAGES element, not those of the runs
// under MCRUN) in a task's XML output file, by name.
inline std::map<std::string, average> read_averages(std::filesystem::path const & file) {
  std::ifstream stream(file);
  if (!stream) {
    ADD_FAILURE() << "cannot read " << file;
    return {};
  }
  std::ostringstream text;
  text << stream.rdbuf();
  std::string xml = text.str();
  for (std::size_t run; (run = xml.find("<MCRUN")) != std::string::npos;) {
    const std::size_t stop = xml.find("</MCRUN>", run);
    xml.erase(run, stop == std::string::npos ? std::string::npos : stop + 8 - run);
  }
  std::size_t at = 0;
  const std::string task = next_between(xml, "<AVERAGES>", "</AVERAGES>", at);
  std::map<std::string, average> averages;
  for (std::size_t from = 0;;) {
    const std::string block = next_between(task, "<SCALAR_AVERAGE name=\"", "</SCALAR_AVERAGE>", from);
    if (from == std::string::npos)
      break;
    const std::string name = block.substr(0, block.find('"'));
    average a{NAN, NAN, "yes"};
    std::size_t in = 0;
    const std::string mean = next_between(block, "<MEAN", "</MEAN>", in);
    if (in != std::string::npos)
      a.mean = std::stod(mean.substr(mean.find('>') + 1));
    in = 0;
    const std::string error = next_between(block, "<ERROR", "</ERROR>", in);
    if (in != std::string::npos) {
      const std::string attributes = error.substr(0, error.find('>'));
      a.error = std::stod(error.substr(error.find('>') + 1));
      std::size_t flag = 0;
      const std::string converged = next_between(attributes, "converged=\"", "\"", flag);
      if (flag != std::string::npos)
        a.converged = converged;
    }
    averages[name] = a;
  }
  return averages;
}

// The comparisons of one test, which share the level alpha.
class family {
public:
  explicit family(int size, double alpha = 1e-3) : size_(size), threshold_(alpha / size) {}
  ~family() { EXPECT_EQ(count_, size_) << "comparisons in the family"; }

  void expect(std::string const & name, double mean, double error, double exact) {
    ++count_;
    if (!(std::isfinite(error) && error > 0)) {
      ADD_FAILURE() << name << " has error " << error;
      return;
    }
    const double z = (mean - exact) / error, p = std::erfc(std::abs(z) / std::sqrt(2.));
    std::cout << name << " = " << mean << " +- " << error << ", exact " << exact << ", z = " << z << '\n';
    EXPECT_GE(p, threshold_) << name << " = " << mean << " +- " << error << " differs from exact " << exact
                             << " by " << z << " error bars";
  }

  // Compares each average named in exact; one that is missing or whose
  // binning analysis did not converge also fails.
  void expect(std::string const & label, std::map<std::string, average> const & averages,
              std::map<std::string, double> const & exact) {
    for (auto const & [name, value] : exact) {
      const auto found = averages.find(name);
      if (found == averages.end()) {
        ++count_;
        ADD_FAILURE() << label << ": " << name << " missing from the output";
        continue;
      }
      expect(label + ": " + name, found->second.mean, found->second.error, value);
      EXPECT_NE(found->second.converged, "no") << label << ": " << name << " error not converged";
    }
  }

private:
  int size_, count_ = 0;
  double threshold_;
};

} // namespace mc_hypothesis

#endif
