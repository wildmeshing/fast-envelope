#pragma once

#include "AABB.h"
#include "Types.hpp"

#include <array>
#include <vector>

namespace IPs {
class genericPoint;
}

namespace fastEnvelope {

struct EnvelopeTestAccess;

/// Conservative two-dimensional envelope around a collection of line segments.
///
/// Each input edge is expanded into an edge-aligned rectangle. A point or segment
/// is inside the envelope when it is covered by the union of these rectangles.
class FastEnvelope2D
{
public:
    using HalfPlane = std::array<Vector2, 2>;

    FastEnvelope2D() = default;
    FastEnvelope2D(
        const std::vector<Vector2>& vertices,
        const std::vector<Vector2i>& edges,
        Scalar epsilon);

    void
    init(const std::vector<Vector2>& vertices, const std::vector<Vector2i>& edges, Scalar epsilon);

    void init(
        const std::vector<Vector2>& vertices,
        const std::vector<Vector2i>& edges,
        const std::vector<Scalar>& epsilons);

    bool is_outside(const Vector2& point) const;
    bool is_outside(const Vector2& point0, const Vector2& point1) const;

private:
    struct EdgeEnvelope
    {
        std::array<HalfPlane, 4> halfplanes;
        std::array<Vector2, 2> bounds;
    };

    static EdgeEnvelope
    make_edge_envelope(const Vector2& point0, const Vector2& point1, Scalar epsilon);
    static bool contains(const EdgeEnvelope& envelope, const Vector2& point);
    static bool contains(const EdgeEnvelope& envelope, const IPs::genericPoint& point);

    AABB tree_;
    std::vector<EdgeEnvelope> envelopes_;

    // A segment query cutting more boxes than this indexes them for the query, and finds the
    // boxes around each point it tests in that index; fewer are scanned.
    std::size_t scan_candidates_ = 32;
    // Off, every box the query cuts is tested exactly against every point, as before the
    // bounds prefilter: the reference the tests check the prefilter against.
    bool bounds_prefilter_ = true;
    // Off, every input segment gets its own rectangle, as before axis-aligned segments that
    // overlap were merged: the reference the tests check the merge against. Read by init().
    bool merge_axis_aligned_ = true;
    friend struct EnvelopeTestAccess;
};

} // namespace fastEnvelope
