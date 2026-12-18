// FastEnvelope2D::init merges axis-aligned segments on one line, with one tolerance, whose
// rectangles overlap or touch into one rectangle. The union of the rectangles is the same set of
// points, so every query must get the answer it gets without the merge. Checked here against the
// unmerged envelope, which the verification switch brings back, on curves drawn many times over,
// on segments that overlap, touch, or miss by less or more than the rectangles reach, with
// several tolerances on one line, and on integer coordinates for the degenerate queries: through
// a rectangle's corner, along its side, through the seam where two rectangles touch.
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

Counts check_merge(
    const std::vector<Vector2>& vertices,
    const std::vector<Vector2i>& edges,
    const std::vector<Scalar>& epsilons,
    const std::vector<std::array<Vector2, 2>>& queries)
{
    FastEnvelope2D merged;
    merged.init(vertices, edges, epsilons);
    FastEnvelope2D unmerged;
    EnvelopeTestAccess::set_merge_axis_aligned(unmerged, false);
    unmerged.init(vertices, edges, epsilons);
    // The merge must have happened, or there is nothing to compare.
    REQUIRE(EnvelopeTestAccess::rectangles(unmerged) == edges.size());
    REQUIRE(EnvelopeTestAccess::rectangles(merged) < edges.size());

    Counts counts;
    for (const auto& q : queries) {
        const bool expected = unmerged.is_outside(q[0], q[1]);
        CHECK(merged.is_outside(q[0], q[1]) == expected);
        CHECK(merged.is_outside(q[0]) == unmerged.is_outside(q[0]));
        (expected ? counts.outside : counts.inside)++;
    }
    return counts;
}

} // namespace

TEST_CASE("2D axis-aligned merge: curves drawn many times over", "[envelope-2d][merge]")
{
    std::mt19937_64 random(0xA11C3D);
    std::uniform_real_distribution<Scalar> unit(0, 1);
    Counts total;
    for (int trial = 0; trial < 6; ++trial) {
        const Scalar length = 20;
        const Scalar epsilon = 0.1;
        std::vector<Vector2> vertices;
        std::vector<Vector2i> edges;
        // Two vertical and two horizontal lines, each drawn `depth` times with its own random
        // samples, and some passes leaving a gap so that a line is several runs.
        const int depth = 2 + 3 * trial;
        for (int line = 0; line < 4; ++line) {
            const int along = line % 2;
            const Scalar coordinate = 3 + 7 * line + (trial % 2 ? 0.5 : 0);
            for (int pass = 0; pass < depth; ++pass) {
                std::vector<Scalar> samples = {0, length};
                for (int s = 0; s < 12; ++s) samples.push_back(length * unit(random));
                std::sort(samples.begin(), samples.end());
                for (std::size_t s = 0; s + 1 < samples.size(); ++s) {
                    if (samples[s] == samples[s + 1]) continue;
                    if (pass % 3 == 2 && samples[s] > 8 && samples[s] < 11) continue; // a gap
                    Vector2 a, b;
                    a[along] = samples[s];
                    b[along] = samples[s + 1];
                    a[1 - along] = b[1 - along] = coordinate;
                    // Every other segment reversed: a rectangle must not depend on it.
                    if (s % 2) std::swap(a, b);
                    vertices.push_back(a);
                    vertices.push_back(b);
                    edges.emplace_back(int(vertices.size()) - 2, int(vertices.size()) - 1);
                }
            }
        }
        // Diagonal segments crossing them, which stay as they are.
        for (int d = 0; d < 10; ++d) {
            vertices.emplace_back(length * unit(random), length * unit(random));
            vertices.emplace_back(length * unit(random), length * unit(random));
            edges.emplace_back(int(vertices.size()) - 2, int(vertices.size()) - 1);
        }
        const std::vector<Scalar> epsilons(edges.size(), epsilon);

        std::vector<std::array<Vector2, 2>> queries;
        for (int q = 0; q < 60; ++q) {
            // Along a line, just inside or just outside its rectangles across it; or anywhere.
            const int line = q % 4;
            const int along = line % 2;
            const Scalar coordinate = 3 + 7 * line + (trial % 2 ? 0.5 : 0);
            Vector2 a, b;
            a[along] = length * unit(random);
            b[along] = length * unit(random);
            const Scalar reach = epsilon / std::sqrt(Scalar(2));
            a[1 - along] = coordinate + reach * (2 * unit(random) - 1) * 1.1;
            b[1 - along] = coordinate + reach * (2 * unit(random) - 1) * 1.1;
            if (q % 5 == 4) {
                a = Vector2(length * unit(random), length * unit(random));
                b = Vector2(length * unit(random), length * unit(random));
            }
            if (a == b) continue;
            queries.push_back({{a, b}});
        }
        const Counts counts = check_merge(vertices, edges, epsilons, queries);
        total.inside += counts.inside;
        total.outside += counts.outside;
    }
    CHECK(total.inside > 0);
    CHECK(total.outside > 0);
}

TEST_CASE("2D axis-aligned merge: integer coordinates", "[envelope-2d][merge][exact]")
{
    // Unit-length segments on the lines x = 4, x = 8 and y = 6 of a small grid, with gaps of 0
    // to 3 between consecutive ones: with a tolerance of exactly 1/2, a gap of 1 is where two
    // rectangles touch, so it merges, and a gap of 2 or more does not. Each line also carries a
    // second tolerance, which must not merge with the first. Queries run between grid and
    // half-grid points, so they pass through rectangle corners, along their sides and through the
    // seams.
    std::mt19937_64 random(0x5EA115);
    std::uniform_int_distribution<int> gap(0, 3);
    std::uniform_int_distribution<int> half(0, 32);
    const Scalar half_width = std::sqrt(Scalar(2)) / 2; // a tolerance of 1/2
    Counts total;
    for (int trial = 0; trial < 6; ++trial) {
        std::vector<Vector2> vertices;
        std::vector<Vector2i> edges;
        std::vector<Scalar> epsilons;
        const auto add = [&](const Vector2& a, const Vector2& b, Scalar epsilon) {
            vertices.push_back(a);
            vertices.push_back(b);
            edges.emplace_back(int(vertices.size()) - 2, int(vertices.size()) - 1);
            epsilons.push_back(epsilon);
        };
        for (const auto& [along, coordinate] :
             std::vector<std::pair<int, Scalar>>{{1, 4}, {1, 8}, {0, 6}}) {
            for (const Scalar epsilon : {half_width, half_width / 2}) {
                int t = 0;
                while (t < 15) {
                    Vector2 a, b;
                    a[along] = t;
                    b[along] = t + 1;
                    a[1 - along] = b[1 - along] = coordinate;
                    add(a, b, epsilon);
                    // and the same span again, half the time, overlapping it exactly
                    if (gap(random) % 2) add(b, a, epsilon);
                    t += 1 + gap(random);
                }
            }
        }
        // A few diagonal and off-grid segments.
        add(Vector2(0, 0), Vector2(16, 16), half_width);
        add(Vector2(2, 14), Vector2(14, 2), half_width / 2);
        add(Vector2(4, 3), Vector2(4, 3), half_width); // degenerate

        std::vector<std::array<Vector2, 2>> queries;
        for (int q = 0; q < 200; ++q) {
            const Vector2 a(half(random) / Scalar(2), half(random) / Scalar(2));
            Vector2 b(half(random) / Scalar(2), half(random) / Scalar(2));
            // Half of them along a line or one of its rectangles' sides.
            if (q % 2) {
                const Scalar side = std::vector<Scalar>{4, 3.5, 4.5, 8, 7.5, 8.5}[q % 6];
                const Vector2 c(side, half(random) / Scalar(2));
                const Vector2 d(side, half(random) / Scalar(2));
                if (c == d) continue;
                queries.push_back({{c, d}});
                continue;
            }
            if (a == b) continue;
            queries.push_back({{a, b}});
        }
        const Counts counts = check_merge(vertices, edges, epsilons, queries);
        total.inside += counts.inside;
        total.outside += counts.outside;
    }
    CHECK(total.inside > 0);
    CHECK(total.outside > 0);
}
