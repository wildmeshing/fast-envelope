#include "FastEnvelope2D.h"

#include "common_algorithms.h"
#include "indirectPredicates/ip_filtered.h"
#include "orient_predicates.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace fastEnvelope {
namespace {

Vector3 lift_to_3d(const Vector2& point)
{
    return Vector3(point[0], point[1], 0);
}

bool point_in_segment_bounds(const Vector2& point, const Vector2& segment0, const Vector2& segment1)
{
    return point[0] >= std::min(segment0[0], segment1[0]) &&
           point[0] <= std::max(segment0[0], segment1[0]) &&
           point[1] >= std::min(segment0[1], segment1[1]) &&
           point[1] <= std::max(segment0[1], segment1[1]);
}

} // namespace

FastEnvelope2D::FastEnvelope2D(
    const std::vector<Vector2>& vertices,
    const std::vector<Vector2i>& edges,
    Scalar epsilon)
{
    init(vertices, edges, epsilon);
}

void FastEnvelope2D::init(
    const std::vector<Vector2>& vertices,
    const std::vector<Vector2i>& edges,
    Scalar epsilon)
{
    init(vertices, edges, std::vector<Scalar>(edges.size(), epsilon));
}

void FastEnvelope2D::init(
    const std::vector<Vector2>& vertices,
    const std::vector<Vector2i>& edges,
    const std::vector<Scalar>& epsilons)
{
    assert(epsilons.size() == edges.size());

    envelopes_.clear();
    envelopes_.reserve(edges.size());
    std::vector<std::array<Vector3, 2>> boxes;
    boxes.reserve(edges.size());
    for (std::size_t i = 0; i < edges.size(); ++i) {
        const int first = edges[i][0];
        const int second = edges[i][1];
        assert(first >= 0 && second >= 0);
        assert(first < vertices.size());
        assert(second < vertices.size());

        envelopes_.push_back(make_edge_envelope(vertices[first], vertices[second], epsilons[i]));
        const EdgeEnvelope& envelope = envelopes_.back();
        std::array<Vector3, 2> box;
        box[0] = lift_to_3d(envelope.bounds[0]);
        box[1] = lift_to_3d(envelope.bounds[1]);
        boxes.push_back(box);
    }

    if (!boxes.empty()) tree_.init(boxes);

    initFPU();
}

FastEnvelope2D::EdgeEnvelope
FastEnvelope2D::make_edge_envelope(const Vector2& point0, const Vector2& point1, Scalar epsilon)
{
    assert(std::isfinite(epsilon) && epsilon > 0);

    const Scalar tolerance = epsilon / std::sqrt(Scalar(2));
    const Vector2 edge = point1 - point0;
    std::array<Vector2, 4> corners;

    if (edge[0] == 0 && edge[1] == 0) {
        corners[0] = point0 + Vector2(-tolerance, -tolerance);
        corners[1] = point0 + Vector2(tolerance, -tolerance);
        corners[2] = point0 + Vector2(tolerance, tolerance);
        corners[3] = point0 + Vector2(-tolerance, tolerance);
    } else {
        const Vector2 direction = edge.normalized();
        const Vector2 normal(-direction[1], direction[0]);
        corners[0] = point0 - tolerance * direction - tolerance * normal;
        corners[1] = point1 + tolerance * direction - tolerance * normal;
        corners[2] = point1 + tolerance * direction + tolerance * normal;
        corners[3] = point0 - tolerance * direction + tolerance * normal;
    }

    EdgeEnvelope envelope;
    envelope.bounds[0] = corners[0];
    envelope.bounds[1] = corners[0];
    for (std::size_t i = 0; i < corners.size(); ++i) {
        envelope.halfplanes[i][0] = corners[i];
        envelope.halfplanes[i][1] = corners[(i + 1) % corners.size()];
        envelope.bounds[0] = envelope.bounds[0].cwiseMin(corners[i]);
        envelope.bounds[1] = envelope.bounds[1].cwiseMax(corners[i]);
    }
    for (int dimension = 0; dimension < 2; ++dimension) {
        envelope.bounds[0][dimension] =
            std::nextafter(envelope.bounds[0][dimension], -std::numeric_limits<Scalar>::infinity());
        envelope.bounds[1][dimension] =
            std::nextafter(envelope.bounds[1][dimension], std::numeric_limits<Scalar>::infinity());
    }
    return envelope;
}

bool FastEnvelope2D::contains(const EdgeEnvelope& envelope, const Vector2& point)
{
    if (point[0] < envelope.bounds[0][0] || point[0] > envelope.bounds[1][0] ||
        point[1] < envelope.bounds[0][1] || point[1] > envelope.bounds[1][1]) {
        return false;
    }

    for (const HalfPlane& halfplane : envelope.halfplanes) {
        // The rectangle is counter-clockwise. The legacy explicit orientation
        // convention returns negative for a point on the left of an oriented line.
        if (algorithms::orient_2d(halfplane[0], halfplane[1], point) > 0) return false;
    }
    return true;
}

bool FastEnvelope2D::contains(const EdgeEnvelope& envelope, const IPs::genericPoint& point)
{
    for (const HalfPlane& halfplane : envelope.halfplanes) {
        const explicitPoint2D line0(halfplane[0][0], halfplane[0][1]);
        const explicitPoint2D line1(halfplane[1][0], halfplane[1][1]);
        // The rectangle is counter-clockwise, so its closed interior is on the
        // left of every edge. Indirect_Predicates returns positive on that side.
        if (genericPoint::orient2D(line0, line1, point) < 0) return false;
    }
    return true;
}

bool FastEnvelope2D::is_outside(const Vector2& point) const
{
    if (envelopes_.empty()) return true;

    static thread_local std::vector<unsigned int> candidates;
    candidates.clear();
    tree_.point_find_bbox(lift_to_3d(point), candidates);
    return std::none_of(candidates.begin(), candidates.end(), [&](unsigned int candidate) {
        return contains(envelopes_[candidate], point);
    });
}

bool FastEnvelope2D::is_outside(const Vector2& point0, const Vector2& point1) const
{
    if (point0[0] == point1[0] && point0[1] == point1[1]) return is_outside(point0);
    if (envelopes_.empty()) return true;

    const explicitPoint2D query0(point0[0], point0[1]);
    const explicitPoint2D query1(point1[0], point1[1]);

    // The buffers are reused across queries -- they are pure scratch, and thread_local keeps
    // the query const and safe to call from several threads. Reentrancy is not a concern: the
    // only nested call is the degenerate-query forward above, which returns before any of this
    // is touched.
    //
    // A box is marked reached by stamping it with this query's number, so the envelope-sized
    // array is never zeroed: this predicate runs once per candidate operation in a remeshing
    // loop, and clearing O(#input edges) per query would cost more than the query, however few
    // boxes the tree returned. The array only grows, to the largest envelope this thread has
    // queried; the numbers are per thread, so a stamp left by an earlier query, on this
    // envelope or another, is never this query's.
    static thread_local std::vector<unsigned int> candidates;
    static thread_local std::vector<unsigned int> queue;
    static thread_local std::vector<unsigned int> nearby;
    static thread_local std::vector<std::uint64_t> reached_by;
    static thread_local std::uint64_t query_number = 0;
    candidates.clear();
    queue.clear();
    tree_.segment_find_bbox(point0, point1, candidates);
    if (reached_by.size() < envelopes_.size()) reached_by.resize(envelopes_.size(), 0);
    const std::uint64_t this_query = ++query_number;

    // Every box containing the first endpoint is initially reachable. Reaching
    // any box containing the second endpoint proves continuous union coverage.
    for (const unsigned int candidate : candidates) {
        const bool contains0 = contains(envelopes_[candidate], point0);
        const bool contains1 = contains(envelopes_[candidate], point1);
        if (contains0 && contains1) return false;

        if (contains0) {
            reached_by[candidate] = this_query;
            queue.push_back(candidate);
        }
    }
    if (queue.empty()) return true;

    // Every point handed to enqueue_boxes_containing lies on the query segment and inside the
    // box [lo, hi], so the boxes that can contain it are those whose bounds meet [lo, hi]: the
    // exact test -- for a clipped point, an indirect predicate per halfplane -- runs only on
    // those. Testing every candidate instead made a query O(k^2) predicates in the k boxes it
    // cuts, minutes for one long segment over a densely sampled curve (k ~ 10^4). Skipping a
    // box that cannot contain the point changes no answer.
    //
    // Few candidates are scanned with a bounds check each; many are looked up in the tree,
    // whose leaves are the envelope bounds themselves. Any box holding a point of the query
    // is one the query cuts, i.e. a candidate, so the lookup finds the same boxes as the scan.
    const bool look_up = bounds_prefilter_ && candidates.size() > scan_candidates_;
    const auto enqueue_boxes_containing =
        [&](const auto& point, const Vector2& lo, const Vector2& hi) {
            const auto visit = [&](const unsigned int id) {
                if (reached_by[id] == this_query) return false;

                const EdgeEnvelope& candidate = envelopes_[id];
                if (bounds_prefilter_ &&
                    (candidate.bounds[1][0] < lo[0] || candidate.bounds[0][0] > hi[0] ||
                     candidate.bounds[1][1] < lo[1] || candidate.bounds[0][1] > hi[1]))
                    return false;
                if (!contains(candidate, point)) return false;

                if (contains(candidate, point1)) return true;
                reached_by[id] = this_query;
                queue.push_back(id);
                return false;
            };
            if (!look_up) {
                for (const unsigned int id : candidates)
                    if (visit(id)) return true;
                return false;
            }
            tree_.bbox_find_bbox(lift_to_3d(lo), lift_to_3d(hi), nearby);
            for (const unsigned int id : nearby)
                if (visit(id)) return true;
            return false;
        };

    for (std::size_t next = 0; next < queue.size(); ++next) {
        const EdgeEnvelope& current = envelopes_[queue[next]];

        for (const HalfPlane& boundary : current.halfplanes) {
            const int side0 = algorithms::orient_2d(boundary[0], boundary[1], point0);
            const int side1 = algorithms::orient_2d(boundary[0], boundary[1], point1);
            const int boundary_side0 = algorithms::orient_2d(point0, point1, boundary[0]);
            const int boundary_side1 = algorithms::orient_2d(point0, point1, boundary[1]);

            // A boundary vertex on the query handles corner tangencies and
            // collinear overlaps without constructing a degenerate SSI point.
            if (boundary_side0 == 0 && point_in_segment_bounds(boundary[0], point0, point1) &&
                enqueue_boxes_containing(boundary[0], boundary[0], boundary[0]))
                return false;
            if (boundary_side1 == 0 && point_in_segment_bounds(boundary[1], point0, point1) &&
                enqueue_boxes_containing(boundary[1], boundary[1], boundary[1]))
                return false;

            // The remaining finite segment intersection is a proper crossing.
            if (side0 * side1 >= 0 || boundary_side0 * boundary_side1 >= 0) continue;

            const explicitPoint2D line0(boundary[0][0], boundary[0][1]);
            const explicitPoint2D line1(boundary[1][0], boundary[1][1]);

            const implicitPoint2D_SSI clipped_point(query0, query1, line0, line1);
            // A proper crossing lies on both segments, so inside both bounding boxes.
            const Vector2 lo = point0.cwiseMin(point1).cwiseMax(boundary[0].cwiseMin(boundary[1]));
            const Vector2 hi = point0.cwiseMax(point1).cwiseMin(boundary[0].cwiseMax(boundary[1]));
            if (enqueue_boxes_containing(clipped_point, lo, hi)) return false;
        }
    }
    return true;
}

} // namespace fastEnvelope
