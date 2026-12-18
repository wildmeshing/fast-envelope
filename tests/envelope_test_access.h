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
    // Off: a 3D triangle query scans the whole cover, as before it visited only the prisms
    // around each point.
    static void set_local_cover(FastEnvelope& envelope, bool on) { envelope.local_cover_ = on; }
};

} // namespace fastEnvelope
