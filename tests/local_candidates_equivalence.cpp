// The prefilters that restrict a query to the boxes around each point it tests -- the 2D
// segment query's bounds check and per-query index, the 3D triangle query's local cover -- skip
// only boxes that cannot contain the point, so they must give the answer the full scan gives on
// every query. Checked here against the full scan, which the verification switches bring back, on
// envelopes where a query cuts many boxes: densely sampled curves and surfaces, curves drawn
// many times over, and integer coordinates for the degenerate cases (a query through a box
// corner or along a box side).
#include "envelope_test_access.h"

#include <catch2/catch_test_macros.hpp>

#include <array>
#include <cmath>
#include <random>
#include <vector>

using namespace fastEnvelope;

namespace {

struct Counts
{
    int inside = 0;
    int outside = 0;
};

// The three ways a 2D segment query can run: the full scan, the bounds-checked scan, the
// per-query index. Every query must get one answer from all three.
Counts check_2d(
    const std::vector<Vector2>& vertices,
    const std::vector<Vector2i>& edges,
    Scalar epsilon,
    const std::vector<std::array<Vector2, 2>>& queries)
{
    FastEnvelope2D reference(vertices, edges, epsilon);
    EnvelopeTestAccess::set_bounds_prefilter(reference, false);
    FastEnvelope2D scan(vertices, edges, epsilon);
    EnvelopeTestAccess::set_scan_candidates(scan, std::size_t(-1));
    FastEnvelope2D look_up(vertices, edges, epsilon);
    EnvelopeTestAccess::set_scan_candidates(look_up, 0);

    Counts counts;
    for (const auto& q : queries) {
        const bool expected = reference.is_outside(q[0], q[1]);
        CHECK(scan.is_outside(q[0], q[1]) == expected);
        CHECK(look_up.is_outside(q[0], q[1]) == expected);
        (expected ? counts.outside : counts.inside)++;
    }
    return counts;
}

} // namespace

TEST_CASE("2D bounds prefilter: densely sampled and overlapping curves", "[envelope-2d][prefilter]")
{
    std::mt19937_64 random(0x5E6F17);
    std::uniform_real_distribution<Scalar> unit(0, 1);
    Counts total;
    for (int trial = 0; trial < 8; ++trial) {
        // `depth` copies of a polyline of n short segments along a random direction, each copy
        // sampled at its own offset, with a slight wobble so that some queries leave it.
        const int n = 60;
        const int depth = 1 + trial % 3;
        const Scalar angle = 6.283185307179586 * unit(random);
        const Vector2 direction(std::cos(angle), std::sin(angle));
        const Vector2 normal(-direction[1], direction[0]);
        const Scalar wobble = trial < 4 ? 0 : 0.05;
        std::vector<Vector2> vertices;
        std::vector<Vector2i> edges;
        for (int c = 0; c < depth; ++c) {
            const int base = int(vertices.size());
            const Scalar offset = Scalar(c) / depth;
            for (int i = 0; i <= n; ++i)
                vertices.push_back(
                    (i + offset) * direction + wobble * std::sin(Scalar(i)) * normal);
            for (int i = 0; i < n; ++i) edges.emplace_back(base + i, base + i + 1);
        }
        std::vector<std::array<Vector2, 2>> queries;
        for (int q = 0; q < 30; ++q) {
            const Scalar a = 1 + (n - 2) * unit(random);
            const Scalar b = 1 + (n - 2) * unit(random);
            const Scalar side = Scalar(0.12) * (unit(random) - Scalar(0.5));
            queries.push_back({a * direction + side * normal, b * direction - side * normal});
        }
        const Counts counts = check_2d(vertices, edges, Scalar(0.1), queries);
        total.inside += counts.inside;
        total.outside += counts.outside;
    }
    CHECK(total.inside > 0);
    CHECK(total.outside > 0);
}

TEST_CASE("2D bounds prefilter: integer coordinates", "[envelope-2d][prefilter][exact]")
{
    // Unit-length axis-aligned and diagonal segments on a small grid, and queries between grid
    // and half-grid points: queries through box corners, along box sides and through shared
    // endpoints.
    std::mt19937_64 random(0x1D7E6E);
    std::uniform_int_distribution<int> coordinate(0, 12);
    std::uniform_int_distribution<int> step(-1, 1);
    Counts total;
    for (int trial = 0; trial < 6; ++trial) {
        std::vector<Vector2> vertices;
        std::vector<Vector2i> edges;
        for (int e = 0; e < 150; ++e) {
            const int x = coordinate(random), y = coordinate(random);
            int dx = step(random), dy = step(random);
            if (dx == 0 && dy == 0) dx = 1;
            vertices.emplace_back(x, y);
            vertices.emplace_back(x + dx, y + dy);
            edges.emplace_back(int(vertices.size()) - 2, int(vertices.size()) - 1);
        }
        std::uniform_int_distribution<int> half(0, 24);
        std::vector<std::array<Vector2, 2>> queries;
        for (int q = 0; q < 150; ++q) {
            const Vector2 a(half(random) / Scalar(2), half(random) / Scalar(2));
            const Vector2 b(coordinate(random), coordinate(random));
            if (a == b) continue;
            queries.push_back({a, b});
        }
        // A tolerance of exactly 1/2: the rectangles' sides meet the half-grid points.
        const Counts counts = check_2d(vertices, edges, std::sqrt(Scalar(2)) / 2, queries);
        total.inside += counts.inside;
        total.outside += counts.outside;
    }
    CHECK(total.inside > 0);
    CHECK(total.outside > 0);
}

TEST_CASE("3D local cover: densely sampled surfaces", "[envelope-3d][prefilter]")
{
    std::mt19937_64 random(0x3DC0E7);
    std::uniform_real_distribution<Scalar> unit(-1, 1);
    Counts total;
    for (int trial = 0; trial < 4; ++trial) {
        // A jittered grid of m x m squares, two triangles each, and triangles spanning much of
        // it; the integer trials keep the grid flat and the coordinates exact.
        const int m = 9;
        const bool exact = trial >= 2;
        const Scalar jitter = exact ? 0 : Scalar(0.2);
        std::vector<Vector3> vertices;
        std::vector<Vector3i> faces;
        for (int j = 0; j <= m; ++j)
            for (int i = 0; i <= m; ++i)
                vertices.emplace_back(
                    i + jitter * unit(random),
                    j + jitter * unit(random),
                    exact ? 0 : Scalar(0.02) * unit(random));
        const auto id = [&](int i, int j) { return j * (m + 1) + i; };
        for (int j = 0; j < m; ++j)
            for (int i = 0; i < m; ++i) {
                faces.emplace_back(id(i, j), id(i + 1, j), id(i + 1, j + 1));
                faces.emplace_back(id(i, j), id(i + 1, j + 1), id(i, j + 1));
            }
        FastEnvelope reference(vertices, faces, Scalar(0.2));
        EnvelopeTestAccess::set_local_cover(reference, false);
        FastEnvelope local(vertices, faces, Scalar(0.2));

        for (int q = 0; q < 12; ++q) {
            const Scalar span = (m - 2) * (Scalar(0.4) + Scalar(0.6) * (unit(random) + 1) / 2);
            const Scalar x = 1 + Scalar(0.3) * unit(random);
            const Scalar y = 1 + Scalar(0.3) * unit(random);
            // Lifted by up to 0.15 at a corner: some leave the envelope (0.2 / sqrt(3) thick).
            const Scalar lift = q % 3 == 0 ? Scalar(0.15) : Scalar(0.02);
            std::array<Vector3, 3> triangle = {
                Vector3(x, y, lift * unit(random)),
                Vector3(
                    x + span,
                    y + Scalar(0.1) * span * std::abs(unit(random)),
                    lift * unit(random)),
                Vector3(
                    x + Scalar(0.1) * span * std::abs(unit(random)),
                    y + span,
                    lift * unit(random))};
            if (exact) {
                for (auto& p : triangle) p = Vector3(std::round(p[0]), std::round(p[1]), 0);
                if (q % 2 == 0) triangle[1][2] = Scalar(0.25); // tilted, through grid planes
            }
            const bool expected = reference.is_outside(triangle);
            CHECK(local.is_outside(triangle) == expected);
            (expected ? total.outside : total.inside)++;
        }
    }
    CHECK(total.inside > 0);
    CHECK(total.outside > 0);
}

TEST_CASE("3D LPI box: large triangles over dense surfaces", "[envelope-3d][prefilter]")
{
    // Triangles spanning much of a dense jittered grid cut hundreds of prisms, and each of their
    // edges crosses facet planes all along it: the LPI points every scan is about. Compared
    // with the box off, both when every point is boxed and at the default threshold; and with
    // the segment queries, whose LPI points go through the same scans.
    std::mt19937_64 random(0x1B1B0C);
    std::uniform_real_distribution<Scalar> unit(-1, 1);
    Counts total;
    for (int trial = 0; trial < 4; ++trial) {
        const int m = 16;
        const bool exact = trial >= 2;
        const Scalar jitter = exact ? 0 : Scalar(0.2);
        std::vector<Vector3> vertices;
        std::vector<Vector3i> faces;
        for (int j = 0; j <= m; ++j)
            for (int i = 0; i <= m; ++i)
                vertices.emplace_back(
                    i + jitter * unit(random),
                    j + jitter * unit(random),
                    exact ? 0 : Scalar(0.02) * unit(random));
        const auto id = [&](int i, int j) { return j * (m + 1) + i; };
        for (int j = 0; j < m; ++j)
            for (int i = 0; i < m; ++i) {
                faces.emplace_back(id(i, j), id(i + 1, j), id(i + 1, j + 1));
                faces.emplace_back(id(i, j), id(i + 1, j + 1), id(i, j + 1));
            }
        FastEnvelope reference(vertices, faces, Scalar(0.2));
        EnvelopeTestAccess::set_lpi_box(reference, false);
        FastEnvelope always(vertices, faces, Scalar(0.2));
        EnvelopeTestAccess::set_lpi_box_prisms(always, 0);
        FastEnvelope threshold(vertices, faces, Scalar(0.2));

        for (int q = 0; q < 16; ++q) {
            const Scalar span = (m - 2) * (Scalar(0.4) + Scalar(0.6) * (unit(random) + 1) / 2);
            const Scalar x = 1 + Scalar(0.3) * unit(random);
            const Scalar y = 1 + Scalar(0.3) * unit(random);
            // Lifted by up to 0.15 at a corner: some leave the envelope (0.2 / sqrt(3) thick).
            const Scalar lift = q % 3 == 0 ? Scalar(0.15) : Scalar(0.02);
            std::array<Vector3, 3> triangle = {
                Vector3(x, y, lift * unit(random)),
                Vector3(
                    x + span,
                    y + Scalar(0.1) * span * std::abs(unit(random)),
                    lift * unit(random)),
                Vector3(
                    x + Scalar(0.1) * span * std::abs(unit(random)),
                    y + span,
                    lift * unit(random))};
            if (exact) {
                for (auto& p : triangle) p = Vector3(std::round(p[0]), std::round(p[1]), 0);
                if (q % 2 == 0) triangle[1][2] = Scalar(0.25); // tilted, through grid planes
            }
            const bool expected = reference.is_outside(triangle);
            CHECK(always.is_outside(triangle) == expected);
            CHECK(threshold.is_outside(triangle) == expected);
            (expected ? total.outside : total.inside)++;
            for (int e = 0; e < 3; ++e) {
                const Vector3& a = triangle[e];
                const Vector3& b = triangle[(e + 1) % 3];
                const bool segment_expected = reference.is_outside(a, b);
                CHECK(always.is_outside(a, b) == segment_expected);
                CHECK(threshold.is_outside(a, b) == segment_expected);
                (segment_expected ? total.outside : total.inside)++;
            }
        }
    }
    CHECK(total.inside > 0);
    CHECK(total.outside > 0);
}
