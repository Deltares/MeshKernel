//---- GPL ---------------------------------------------------------------------
//
// Copyright (C)  Stichting Deltares, 2011-2025.
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation version 3.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.
//
// contact: delft3d.support@deltares.nl
// Stichting Deltares
// P.O. Box 177
// 2600 MH Delft, The Netherlands
//
// All indications and logos of, and references to, "Delft3D" and "Deltares"
// are registered trademarks of Stichting Deltares, and remain the property of
// Stichting Deltares. All rights reserved.
//
//------------------------------------------------------------------------------

#include <benchmark/benchmark.h>

#include <vector>

#include "MeshKernel/Mesh2D.hpp"
#include "MeshKernel/Point.hpp"
#include "MeshKernel/Polygons.hpp"

#include "TestUtils/MakeMeshes.hpp"

static void BM_DeleteMesh(benchmark::State& state)
{

    // Benchmark for deleting a mesh using a complex polyline pattern
    // The polygon is defined by a complex polyline that traces the
    // mesh boundaries and interior with a zig-zag pattern.

    for (auto _ : state)
    {
        // pause the timers to prepare the benchmark (excludes operation
        // that are irrelevant to the benchmark and should not be measured)
        state.PauseTiming();

        const meshkernel::UInt size = static_cast<meshkernel::UInt>(state.range(0));
        const int N = static_cast<int>(size);

        // 1 Setup
        auto mesh = MakeRectangularMeshForTesting(size + 1, size + 1, 1.0, meshkernel::Projection::cartesian);

        std::vector<meshkernel::Point> polyline;
        polyline.reserve(N * N);

        // 1. Bottom Edge (Left -> Right): x from 0.5 to N - 0.5, y bounces 0.5 <-> 1.5
        // Starts at (0.5, 0.5), ends at (N - 0.5, 1.5)
        for (int i = 0; i < N; ++i)
        {
            double x = i + 0.5;
            double y = (i % 2 == 0) ? 0.5 : 1.5;
            polyline.push_back({x, y});
        }

        // 2. Interior Serpentine Lanes (y from 2 to N - 3 in 2-row bands)
        // Stays within x in [2.5, N - 0.5], leaving x = 0.5 and 1.5 free for the return trip
        int numInteriorBands = (N - 4) / 2;
        for (int band = 0; band < numInteriorBands; ++band)
        {
            double yLow = 2.5 + 2.0 * band;
            double yHigh = yLow + 1.0;

            if (band % 2 == 0)
            {
                // Even band: Zig-zag Right -> Left (from x = N - 1.5 down to 2.5)
                // First point (N - 1.5, yLow) connects diagonally from previous (N - 0.5, yLow - 1.0)
                for (int i = N - 2; i >= 2; --i)
                {
                    double x = i + 0.5;
                    // Since N is even, i = N - 2 is even -> yLow; i = 2 is even -> yLow
                    double y = (i % 2 == 0) ? yLow : yHigh;
                    polyline.push_back({x, y});
                }
            }
            else
            {
                // Odd band: Zig-zag Left -> Right (from x = 2.5 up to N - 0.5)
                // First point (2.5, yLow) connects vertically from previous (2.5, yLow - 2.0)
                for (int i = 2; i < N; ++i)
                {
                    double x = i + 0.5;
                    double y = (i % 2 == 0) ? yLow : yHigh;
                    polyline.push_back({x, y});
                }
            }
        }

        // 3. Top Edge (Right -> Left): y bounces (N - 1.5) <-> (N - 0.5)
        // Connects diagonally from last interior point (N - 0.5, N - 2.5) to (N - 1.5, N - 1.5)
        double yTopLow = N - 1.5;
        double yTopHigh = N - 0.5;
        for (int i = N - 2; i >= 0; --i)
        {
            double x = i + 0.5;
            double y = (i % 2 == 0) ? yTopLow : yTopHigh;
            polyline.push_back({x, y});
        }

        // 4. Left Return Corridor (Top -> Bottom): x bounces 1.5 <-> 0.5
        // Connects diagonally from (0.5, N - 1.5) to (1.5, N - 2.5) down to (0.5, 2.5)
        for (int j = N - 3; j >= 2; --j)
        {
            double x = (j % 2 == 0) ? 0.5 : 1.5;
            double y = j + 0.5;
            polyline.push_back({x, y});
        }

        // 5. Close loop cleanly back to (0.5, 0.5) without touching (1.5, 1.5)
        polyline.push_back({0.5, 0.5});

        meshkernel::Polygons poly(polyline, meshkernel::Projection::cartesian);

        meshkernel::Mesh2D::DeleteMeshOptions option = meshkernel::Mesh2D::InsideAndIntersected;

        // resume the timers to begin benchmarking
        state.ResumeTiming();
        [[maybe_unused]] auto result = mesh->DeleteMesh(poly, option, false);
    }
}

BENCHMARK(BM_DeleteMesh)->ArgNames({"nodes"})->Args({100})->Args({200});
