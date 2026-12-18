// Copyright (c) 2025-2026 Board of Trustees of the University of Illinois
//
// SPDX-License-Identifier: BSD-3-Clause
#include "timer.hpp"
#include "unit_test.hpp"

#include <regex>
#include <sstream>

namespace
{
  class ObservedOutputBuffer : public std::stringbuf
  {
  public:
    std::string delivered;

    int sync() override
    {
      delivered = str();
      return 0;
    }
  };
}

TEST(progress_report_delivers_the_complete_block_without_waiting_for_shutdown)
{
  ObservedOutputBuffer buffer;
  std::ostream output(&buffer);
  Theseus::WriteProgressReport(output, "diagnostics\n", 12, 3.0);
  EXPECT_TRUE(!buffer.delivered.empty());
  EXPECT_TRUE(buffer.delivered == buffer.str());
  EXPECT_TRUE(buffer.delivered.find("diagnostics\n") == 0);

  std::smatch values;
  const std::regex interval("Interval: ([0-9]+) steps, ([^ ]+) s, ([^ ]+) steps/s");
  const bool matched = std::regex_search(buffer.delivered, values, interval);
  EXPECT_TRUE(matched);
  if (matched)
    {
      EXPECT_EQ(std::stoi(values[1]), 12);
      EXPECT_EQ(std::stod(values[2]), 3.0);
      EXPECT_EQ(std::stod(values[3]), 4.0);
    }
  return 0;
}

TEST(progress_report_uses_actual_completed_steps_and_fractional_seconds)
{
  std::ostringstream output;
  Theseus::WriteProgressReport(output, "", 2, 0.25);
  EXPECT_TRUE(output.str().find("2 steps, 0.25 s, 8 steps/s") != std::string::npos);
  return 0;
}

TEST(zero_clock_resolution_does_not_print_an_infinite_rate)
{
  std::ostringstream output;
  Theseus::WriteProgressReport(output, "", 1, 0.0);
  EXPECT_TRUE(output.str().find("0 steps/s") != std::string::npos);
  EXPECT_TRUE(output.str().find("inf") == std::string::npos);
  EXPECT_TRUE(output.str().find("nan") == std::string::npos);
  return 0;
}
