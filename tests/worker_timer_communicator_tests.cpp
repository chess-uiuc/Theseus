// Copyright (c) 2026 Board of Trustees of the University of Illinois
// SPDX-License-Identifier: BSD-3-Clause
#include "timer.hpp"
#include <sstream>

int main(int argc, char **argv)
{
  MPI_Init(&argc, &argv);
  int rank = 0, size = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  const bool fluid = rank < size / 2;
  MPI_Comm local;
  MPI_Comm_split(MPI_COMM_WORLD, fluid ? 0 : 1, rank, &local);
  if (fluid)
    {
      Theseus::ScopedTimer::SetCommunicator(local);
      {
        Theseus::ScopedTimer timer("fluid-only scope");
      }
      Theseus::TimestepTimer timer(local);
      timer.Start();
      timer.Stop();
      std::ostringstream summary;
      timer.Finalize(summary);
      if (timer.Count() != 1)
        {
          MPI_Abort(MPI_COMM_WORLD, 1);
        }
    }
  // Worker ranks never enter fluid timer collectives. Using world in a timer
  // would deadlock this test, rather than accidentally including the workers.
  MPI_Barrier(MPI_COMM_WORLD);
  MPI_Comm_free(&local);
  MPI_Finalize();
  return 0;
}
