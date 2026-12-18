#include "FastEnvelope2D.h"

#include "common_algorithms.h"
#include "indirectPredicates/ip_filtered.h"
#include "orient_predicates.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <tuple>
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

// The half-width of the rectangle around a segment, for both make_edge_envelope and the merge
// of axis-aligned rectangles, which relies on the two using the very same value.
Scalar tolerance_of(Scalar epsilon)
{
    return epsilon / std::sqrt(Scalar(2));
}

// The axis a segment runs along when make_edge_envelope gives it an exactly axis-aligned
// rectangle, -1 otherwise. That takes the segment to be axis-aligned and its normalized direction
// to come out as exactly +-1 along that axis, as it does unless the length under- or overflows
// when squared. Then each corner is one rounding of an endpoint's coordinate plus or minus the
// tolerance -- the other terms of make_edge_envelope's corner sums are products with 0 -- so the
// rectangle is [fl(c - t), fl(c + t)] across the line, c the segment's coordinate there, and
// [fl(lo - t), fl(hi + t)] along it, whichever way the segment points.
int exact_axis(const Vector2& point0, const Vector2& point1)
{
    for (int along = 0; along < 2; ++along) {
        const int across = 1 - along;
        if (point0[across] != point1[across] || point0[along] == point1[along]) continue;
        const Vector2 direction = (point1 - point0).normalized();
        if (direction[across] == 0 && std::abs(direction[along]) == 1) return along;
    }
    return -1;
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

    // The segments the rectangles are built around: the input's, except that axis-aligned
    // segments on one line with one tolerance whose rectangles overlap or touch are replaced by
    // the segment spanning them. Their rectangles share the two sides across the line (see
    // exact_axis), so their union is a single rectangle; and since rounding is monotone, its ends
    // along the line, the lowest fl(lo - t) and the highest fl(hi + t), are exactly the ends of
    // the spanning segment's rectangle. The envelope -- the union of the rectangles -- is the
    // same set of points, so every query gets the same answer. A curve drawn many times over,
    // each time sampled differently, otherwise left hundreds of rectangles stacked on every
    // point of it, and every query along it cut all of them.
    std::vector<std::array<Vector2, 2>> segments;
    std::vector<Scalar> segment_epsilons;
    segments.reserve(edges.size());
    segment_epsilons.reserve(edges.size());
    // (axis along the line, coordinate across it, epsilon) -> the [lo, hi] of its segments
    std::map<std::tuple<int, Scalar, Scalar>, std::vector<std::array<Scalar, 2>>> lines;
    for (std::size_t i = 0; i < edges.size(); ++i) {
        const int first = edges[i][0];
        const int second = edges[i][1];
        assert(first >= 0 && second >= 0);
        assert(first < vertices.size());
        assert(second < vertices.size());

        const Vector2& point0 = vertices[first];
        const Vector2& point1 = vertices[second];
        const int along = merge_axis_aligned_ ? exact_axis(point0, point1) : -1;
        if (along < 0) {
            segments.push_back({{point0, point1}});
            segment_epsilons.push_back(epsilons[i]);
            continue;
        }
        lines[{along, point0[1 - along], epsilons[i]}].push_back(
            {{std::min(point0[along], point1[along]), std::max(point0[along], point1[along])}});
    }
    for (auto& [line, spans] : lines) {
        const int along = std::get<0>(line);
        const Scalar coordinate = std::get<1>(line);
        const Scalar epsilon = std::get<2>(line);
        const Scalar tolerance = tolerance_of(epsilon);
        const auto at = [&](Scalar t) {
            Vector2 point;
            point[along] = t;
            point[1 - along] = coordinate;
            return point;
        };
        // spans[begin, end) as one segment reaching `hi`, or each on its own if the spanning
        // segment's rectangle were not exactly axis-aligned (its length overflowing when
        // squared). On its own, a span is its input segment, possibly reversed, which gives the
        // same rectangle.
        const auto emit = [&](std::size_t begin, std::size_t end, Scalar hi) {
            const Vector2 low = at(spans[begin][0]);
            const Vector2 high = at(hi);
            if (end - begin == 1 || exact_axis(low, high) == along) {
                segments.push_back({{low, high}});
                segment_epsilons.push_back(epsilon);
                return;
            }
            for (std::size_t j = begin; j < end; ++j) {
                segments.push_back({{at(spans[j][0]), at(spans[j][1])}});
                segment_epsilons.push_back(epsilon);
            }
        };

        std::sort(spans.begin(), spans.end());
        std::size_t begin = 0;
        Scalar hi = spans[0][1];
        for (std::size_t j = 1; j < spans.size(); ++j) {
            // Sorted by lo, the next rectangle starts no lower than the run's; the two make one
            // rectangle when it starts no higher than the run's rectangle ends.
            if (spans[j][0] - tolerance <= hi + tolerance) {
                hi = std::max(hi, spans[j][1]);
                continue;
            }
            emit(begin, j, hi);
            begin = j;
            hi = spans[j][1];
        }
        emit(begin, spans.size(), hi);
    }

    envelopes_.clear();
    envelopes_.reserve(segments.size());
    std::vector<std::array<Vector3, 2>> boxes;
    boxes.reserve(segments.size());
    for (std::size_t i = 0; i < segments.size(); ++i) {
        envelopes_.push_back(
            make_edge_envelope(segments[i][0], segments[i][1], segment_epsilons[i]));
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

    const Scalar tolerance = tolerance_of(epsilon);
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
    static thread_local std::vector<std::uint64_t> reached_by;
    // The per-query index of the candidates; see below.
    static thread_local std::vector<unsigned int> by_start;
    static thread_local std::vector<Scalar> starts;
    static thread_local std::vector<Scalar> latest_end;
    static thread_local std::vector<std::array<std::size_t, 3>> pending;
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
    // Few candidates are scanned with a bounds check each. Many are indexed for this query:
    // sorted by where their bounds start along the query's longer axis, with the latest end
    // over every range of that order kept in a binary tree (a max segment tree). A lookup
    // descends only into ranges that start by hi and still end at or after lo there. A box
    // leaves the index once it is reached, so a point inside many boxes found earlier costs
    // only the ones not found yet. That is what a curve drawn hundreds of times over needs:
    // the envelope-wide tree this replaced returned every box around the point, reached or
    // not, and on such input cost twice the scan it was there to beat.
    const bool look_up = bounds_prefilter_ && candidates.size() > scan_candidates_;
    const int axis = std::abs(point1[0] - point0[0]) >= std::abs(point1[1] - point0[1]) ? 0 : 1;
    const int across = 1 - axis;
    constexpr Scalar gone = -std::numeric_limits<Scalar>::infinity();
    std::size_t width = 1; // leaves of the segment tree: node 1 is the root, width + j leaf j
    if (look_up) {
        by_start.assign(candidates.begin(), candidates.end());
        std::sort(by_start.begin(), by_start.end(), [&](unsigned int a, unsigned int b) {
            const Scalar sa = envelopes_[a].bounds[0][axis];
            const Scalar sb = envelopes_[b].bounds[0][axis];
            return sa < sb || (sa == sb && a < b);
        });
        while (width < by_start.size()) width *= 2;
        starts.resize(by_start.size());
        latest_end.assign(2 * width, gone);
        for (std::size_t j = 0; j < by_start.size(); ++j) {
            const EdgeEnvelope& box = envelopes_[by_start[j]];
            starts[j] = box.bounds[0][axis];
            if (reached_by[by_start[j]] != this_query) latest_end[width + j] = box.bounds[1][axis];
        }
        for (std::size_t n = width - 1; n >= 1; --n)
            latest_end[n] = std::max(latest_end[2 * n], latest_end[2 * n + 1]);
    }

    const auto enqueue_boxes_containing =
        [&](const auto& point, const Vector2& lo, const Vector2& hi) {
            if (!look_up) {
                for (const unsigned int id : candidates) {
                    if (reached_by[id] == this_query) continue;

                    const EdgeEnvelope& candidate = envelopes_[id];
                    if (bounds_prefilter_ &&
                        (candidate.bounds[1][0] < lo[0] || candidate.bounds[0][0] > hi[0] ||
                         candidate.bounds[1][1] < lo[1] || candidate.bounds[0][1] > hi[1]))
                        continue;
                    if (!contains(candidate, point)) continue;

                    if (contains(candidate, point1)) return true;
                    reached_by[id] = this_query;
                    queue.push_back(id);
                }
                return false;
            }

            // Leaves [0, count) start no later than hi along the axis.
            const std::size_t count =
                std::upper_bound(starts.begin(), starts.end(), hi[axis]) - starts.begin();
            pending.clear();
            pending.push_back({{1, 0, width}}); // node, first leaf, number of leaves
            while (!pending.empty()) {
                const auto [node, first, size] = pending.back();
                pending.pop_back();
                if (first >= count || latest_end[node] < lo[axis]) continue;
                if (size > 1) {
                    pending.push_back({{2 * node + 1, first + size / 2, size / 2}});
                    pending.push_back({{2 * node, first, size / 2}});
                    continue;
                }

                // A box not yet reached, whose bounds meet [lo, hi] along the axis.
                const unsigned int id = by_start[first];
                const EdgeEnvelope& candidate = envelopes_[id];
                if (candidate.bounds[1][across] < lo[across] ||
                    candidate.bounds[0][across] > hi[across])
                    continue;
                if (!contains(candidate, point)) continue;

                if (contains(candidate, point1)) return true;
                reached_by[id] = this_query;
                queue.push_back(id);
                latest_end[node] = gone;
                for (std::size_t n = node / 2; n >= 1; n /= 2) {
                    const Scalar latest = std::max(latest_end[2 * n], latest_end[2 * n + 1]);
                    if (latest_end[n] == latest) break;
                    latest_end[n] = latest;
                }
            }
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
