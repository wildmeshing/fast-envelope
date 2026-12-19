#pragma once

#include <fastenvelope/FastEnvelope.h>
#include <fastenvelope/FastEnvelope2D.h>

#include <cstddef>

namespace fastEnvelope {

// The verification switches of the envelopes, for the tests only.
struct EnvelopeTestAccess
{
    // Off: every box a 2D segment query cuts is tested exactly against every point, as before
    // the bounds prefilter.
    static void set_bounds_prefilter(FastEnvelope2D& envelope, bool on)
    {
        envelope.bounds_prefilter_ = on;
    }
    // Above this many boxes cut, a 2D segment query looks up the boxes around each point in an
    // index of them built for the query, instead of scanning them.
    static void set_scan_candidates(FastEnvelope2D& envelope, std::size_t n)
    {
        envelope.scan_candidates_ = n;
    }
    // Off: every input segment of a 2D envelope gets its own rectangle, as before overlapping
    // axis-aligned segments were merged. Takes effect at the next init().
    static void set_merge_axis_aligned(FastEnvelope2D& envelope, bool on)
    {
        envelope.merge_axis_aligned_ = on;
    }
    // The number of rectangles a 2D envelope is made of.
    static std::size_t rectangles(const FastEnvelope2D& envelope)
    {
        return envelope.envelopes_.size();
    }
    // Off: a 3D triangle query scans the whole cover, as before it visited only the prisms
    // around each point.
    static void set_local_cover(FastEnvelope& envelope, bool on) { envelope.local_cover_ = on; }
    // Off: an LPI point is tested exactly against every prism it might be inside, as before
    // those whose box misses the point's were skipped.
    static void set_lpi_box(FastEnvelope& envelope, bool on) { envelope.lpi_box_ = on; }
    // From this many prisms to check an LPI point against, it is boxed first.
    static void set_lpi_box_prisms(FastEnvelope& envelope, std::size_t n)
    {
        envelope.lpi_box_prisms_ = n;
    }
};

} // namespace fastEnvelope
