//
// Strelka - Small Variant Caller
// Copyright (c) 2009-2018 Illumina, Inc.
// Modified in 2026 for fast_strelka2 (GPL-3.0-or-later).
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.
//
//

/// \file
/// \author Sangtae Kim
///

#include "ReferenceRepeatFinder.hh"

#ifdef __SSE4_1__
#include <smmintrin.h>
#endif

void ReferenceRepeatFinder::updateRepeatSpan(pos_t pos)
{
    const char base(_ref.get_base(pos));
    const unsigned posIndex(pos % _maxBufferSize);
    uint16_t* const cur(&_repeatSpan[static_cast<size_t>(posIndex)*_stride]);
    const uint16_t* const prev(&_repeatSpan[static_cast<size_t>((pos - 1) % _maxBufferSize)*_stride]);
    _isRowSet[posIndex] = 1;
    _isAnchor[posIndex] = true;

    auto handleRepeat = [&](const unsigned repeatUnitLength)
    {
        // repeat found
        const unsigned repeatSpan(cur[repeatUnitLength-1]);
        if (repeatSpan == repeatUnitLength*2u or repeatSpan == _minRepeatSpan)
        {
            // unset _isAnchor for pos [pos-repeatSpan+1, pos-1]
            for (pos_t prevPos(pos-1u); prevPos > (pos_t)(pos-repeatSpan); --prevPos)
            {
                _isAnchor[prevPos % _maxBufferSize] = false;
            }
        }
        _isAnchor[posIndex] = false;
    };

#ifdef __SSE4_1__
    // all reference bases touched below are inside of the loaded segment:
    if ((pos - static_cast<pos_t>(_stride) >= _ref.get_offset()) and (pos < _ref.end()))
    {
        const char* const refPtr(_ref.seq().data() + (pos - _ref.get_offset()));
        const __m128i reverse(_mm_set_epi8(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15));
        const __m128i vbase(_mm_set1_epi8(base == 'N' ? '\0' : base)); // 'N' never matches
        const __m128i one(_mm_set1_epi16(1));
        const __m128i eight(_mm_set1_epi16(8));
        __m128i unit(_mm_set_epi16(8,7,6,5,4,3,2,1));
        for (unsigned i(0); i<_stride; i+=16)
        {
            const __m128i bases(_mm_shuffle_epi8(_mm_loadu_si128(reinterpret_cast<const __m128i*>(refPtr-i-16)), reverse));
            const __m128i eq(_mm_cmpeq_epi8(bases, vbase));
            const __m128i eqHalf[2] = {_mm_unpacklo_epi8(eq,eq), _mm_unpackhi_epi8(eq,eq)};
            for (unsigned h(0); h<2; ++h)
            {
                const unsigned o(i+h*8);
                const __m128i extended(_mm_adds_epu16(_mm_loadu_si128(reinterpret_cast<const __m128i*>(prev+o)), one));
                const __m128i span(_mm_blendv_epi8(unit, extended, eqHalf[h]));
                _mm_storeu_si128(reinterpret_cast<__m128i*>(cur+o), span);
                const __m128i threshold(_mm_loadu_si128(reinterpret_cast<const __m128i*>(&_threshold[o])));
                unsigned hit(_mm_movemask_epi8(_mm_cmpeq_epi16(_mm_max_epu16(span, threshold), span)));
                while (hit)
                {
                    const unsigned b(static_cast<unsigned>(__builtin_ctz(hit))/2u);
                    hit &= ~(3u << (b*2u));
                    if (o+b < _maxRepeatUnitLength) handleRepeat(o+b+1);
                }
                unit = _mm_add_epi16(unit, eight);
            }
        }
        return;
    }
#endif

    for (unsigned repeatUnitLength(1u); repeatUnitLength<=_maxRepeatUnitLength; ++repeatUnitLength)
    {
        const char prevBase(_ref.get_base(pos - repeatUnitLength));
        const unsigned i(repeatUnitLength-1);
        if (prevBase != 'N' and base == prevBase)
            cur[i] = (prev[i] == 0xffffu) ? 0xffffu : static_cast<uint16_t>(prev[i]+1u);
        else
            cur[i] = static_cast<uint16_t>(repeatUnitLength);
        if (cur[i] >= _threshold[i]) handleRepeat(repeatUnitLength);
    }
}

void ReferenceRepeatFinder::initRepeatSpan(pos_t pos)
{
    pos_t minPos = pos - 2*_maxRepeatUnitLength + 1;
    if (minPos < _ref.get_offset())
        minPos = _ref.get_offset();

    // The first update below extends whatever row precedes minPos in the ring buffer. When that row hasn't been
    // written by this object, its true content belongs to an earlier interval: check if it can matter.
    if (_handoff && (not _isRowSet[(minPos - 1) % _maxBufferSize]))
    {
        bool isDependent(false);
        for (unsigned repeatUnitLength(1u); repeatUnitLength<=_maxRepeatUnitLength; ++repeatUnitLength)
        {
            bool isReset(false);
            for (pos_t p(minPos); (not isReset) and (p < pos-1); ++p)
            {
                const char b(_ref.get_base(p));
                isReset = ((b == 'N') or (b != _ref.get_base(p - repeatUnitLength)));
            }
            if (not isReset) isDependent = true;
        }
        if (isDependent) _handoff->repeatDependent = true;
    }

    // Update repeatSpan information up to pos + _maxRepeatUnitLength*2 - 1
    for (pos_t initPos(minPos); initPos < (pos_t)(pos + _maxRepeatUnitLength*2u); ++initPos)
    {
        updateRepeatSpan(initPos);
    }
}
