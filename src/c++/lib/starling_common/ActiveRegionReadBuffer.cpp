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

#include "ActiveRegionReadBuffer.hh"

#include <cstring>

void ActiveRegionReadBuffer::allocateCells()
{
    _variantInfo.assign(MaxDepth*MaxBufferSize, 0);
    _snvBuffer.assign(MaxDepth*MaxBufferSize, 0);
    if (_handoff && _handoff->hasInput)
    {
        // Only a stale MISMATCH can influence later results (see setInsert)
        const std::vector<char>& mm(_handoff->inMismatch);
        for (uint32_t c(0); c<mm.size(); ++c)
        {
            if (! mm[c]) continue;
            _variantInfo[c] = MISMATCH;
            _snvBuffer[c] = mm[c];
        }
    }
}

void ActiveRegionReadBuffer::exportCells()
{
    const uint32_t cellCount(_variantInfo.size());
    _handoff->cellWritten.assign((cellCount+63)/64, 0);
    _handoff->cellMismatch.clear();
    for (uint32_t c(0); c<cellCount; ++c)
    {
        const uint8_t v(_variantInfo[c]);
        if (! (v & WrittenFlag)) continue;
        _handoff->cellWritten[c>>6] |= (1ull << (c&63));
        if ((v & 0x7f) == MISMATCH) _handoff->cellMismatch.emplace_back(c, _snvBuffer[c]);
    }
}

void ActiveRegionReadBuffer::insertMatch(const align_id_t alignId, const pos_t pos)
{
    addVariantCount(pos, 0);
    setMatch(alignId, pos);
    addAlignIdToPos(alignId, pos);
}

void ActiveRegionReadBuffer::insertAlignedSegment(
    const align_id_t alignId, const pos_t refPos, const bam_seq_base& readSeq,
    const unsigned readOffset, const unsigned length)
{
    if (length == 0) return;
    const bam_seq* const bamSeq(dynamic_cast<const bam_seq*>(&readSeq));  // avoids virtual calls per base
    unsigned done(0);
    while (done < length)
    {
        // contiguous part of the ring buffers:
        const pos_t begin(refPos + static_cast<pos_t>(done));
        const unsigned index(static_cast<unsigned>(begin % MaxBufferSize));
        const unsigned n(std::min(length-done, static_cast<unsigned>(MaxBufferSize)-index));

        unsigned* const depth(&_depth[index]);
        for (unsigned i(0); i<n; ++i) ++depth[i];

        const uint32_t c(cell(alignId, begin));
        std::memset(&_variantInfo[c], MATCH|WrittenFlag, n);
        auto markMismatches = [&](auto&& getBase)
        {
            for (unsigned i(0); i<n; ++i)
            {
                const char baseChar(getBase(readOffset+done+i));
                if (_ref.get_base(begin + static_cast<pos_t>(i)) != baseChar)
                {
                    _variantCounter[index+i] += MismatchWeight;
                    _variantInfo[c+i] = MISMATCH|WrittenFlag;
                    _snvBuffer[c+i] = baseChar;
                }
            }
        };
        if (bamSeq && ((readOffset+length) <= bamSeq->size()))
            markMismatches([&](const unsigned i) { return get_bam_seq_char(bamSeq->get_code_fast(i)); });
        else
            markMismatches([&](const unsigned i) { return readSeq.get_char(static_cast<pos_t>(i)); });

        std::vector<align_id_t>* const ids(&_positionToAlignIds[index]);
        for (unsigned i(0); i<n; ++i)
        {
            if (i+4 < n) __builtin_prefetch(ids[i+4].data()+ids[i+4].size(), 1);
            if (ids[i].empty() || ids[i].back() != alignId) ids[i].push_back(alignId);
        }
        done += n;
    }
}

void ActiveRegionReadBuffer::insertSoftClipSegment(const align_id_t alignId, const pos_t pos, const std::string& segmentSeq, const bool isBeginEdge)
{
    // For invariant counting
    addVariantCount(pos, IndelWeight);
    if (isBeginEdge)
    {
        addSoftClipCount(pos+1, IndelWeight);
    }
    else
    {
        addSoftClipCount(pos-1, IndelWeight);
    }

    // soft clipp doesn't add mismatch count, but the base is used in haplotype generation
    setSoftClipSegment(alignId, pos, segmentSeq);
    addAlignIdToPos(alignId, pos);
}

void
ActiveRegionReadBuffer::insertMismatch(const align_id_t alignId, const pos_t pos, const char baseChar)
{
    addVariantCount(pos, MismatchWeight);
    setMismatch(alignId, pos, baseChar);
    addAlignIdToPos(alignId, pos);
}

void
ActiveRegionReadBuffer::insertIndel(const IndelObservation& indelObservation)
{
    const auto pos = indelObservation.key.pos;

    const auto alignId = indelObservation.data.id;
    if (_variantInfo.empty()) allocateCells();
    if (_handoff && pos < _handoff->minIndelPos) _handoff->minIndelPos = pos;
    const auto& indelObservationKey = indelObservation.key;
    const auto& indelObservationData = indelObservation.data;
    const auto isExternalCandidate(indelObservationData.is_external_candidate);
    const auto isForcedOutput(indelObservationData.is_forced_output);

    if (!indelObservation.data.is_low_map_quality)
    {
        if (isExternalCandidate and (not isForcedOutput))
        {
            // make sure an active region is created around the external candidate indel
            for (pos_t refPos(pos-1); refPos<indelObservationKey.right_pos(); ++refPos)
            {
                addVariantCount(refPos, MinNumVariantsPerPosition);
            }
            // skip adding this indel to the indel buffer
            return;
        }
        else if (indelObservationKey.isPrimitiveInsertionAllele())
        {
            addVariantCount(pos - 1, IndelWeight);
            addVariantCount(pos, IndelWeight);
            setInsert(alignId, pos - 1, indelObservationKey.insert_seq());
            addAlignIdToPos(alignId, pos - 1);
        }
        else if (indelObservationKey.isPrimitiveDeletionAllele())
        {
            unsigned length = indelObservationKey.deletionLength;
            for (unsigned i(0); i<length; ++i)
            {
                addVariantCount(pos + i, IndelWeight);
                setDelete(alignId, pos + i);
                addAlignIdToPos(alignId, pos + i);
            }
            addVariantCount(pos - 1, IndelWeight);
        }
        else
        {
            // ignore BP_LEFT, BP_RIGHT, SWAP
        }
    }

    _indelBuffer.addIndelObservation(getSampleIndex(alignId), indelObservation);
}

void ActiveRegionReadBuffer::setMatch(const align_id_t id, const pos_t pos)
{
    _variantInfo[cell(id,pos)] = MATCH|WrittenFlag;
}

void ActiveRegionReadBuffer::setMismatch(const align_id_t id, const pos_t pos, const char baseChar)
{
    const uint32_t c(cell(id,pos));
    _variantInfo[c] = MISMATCH|WrittenFlag;
    _snvBuffer[c] = baseChar;
}

void ActiveRegionReadBuffer::setSoftClipSegment(const align_id_t id, const pos_t pos, const std::string& segmentSeq)
{
    const uint32_t c(cell(id,pos));
    _variantInfo[c] = SOFT_CLIP|WrittenFlag;
    _insertSeqBuffer[c] = segmentSeq;
}

void ActiveRegionReadBuffer::setDelete(const align_id_t id, const pos_t pos)
{
    _variantInfo[cell(id,pos)] = DELETE|WrittenFlag;
}

void ActiveRegionReadBuffer::setInsert(const align_id_t id, const pos_t pos, const std::string& insertSeq)
{
    const uint32_t c(cell(id,pos));
    const uint8_t v(_variantInfo[c]);
    if (_handoff && (! (v & WrittenFlag))) _handoff->queries.push_back(c);
    _variantInfo[c] = ((v & 0x7f) == MISMATCH ? MISMATCH_INSERT : INSERT)|WrittenFlag;
    _insertSeqBuffer[c] = insertSeq;
}

void ActiveRegionReadBuffer::setEndPos(const pos_t endPos)
{
    const bool isPosJumped((_readBufferRange.end_pos()+1) != endPos);

    const auto pos(endPos-1);

    if ((not _readBufferRange.end_pos()) or isPosJumped)
    {
        // initialization
        _readBufferRange.set_begin_pos(pos);
        _refRepeatFinder.initRepeatSpan(pos);
    }

    _refRepeatFinder.updateRepeatSpan(pos + MaxRepeatUnitLength*2u);

    _readBufferRange.set_end_pos(endPos);
}

namespace
{
struct SegSlot
{
    align_id_t id;
    bool inMap;
    bool invalid;
    bool reachesEnd;
    std::string hap;
};
}

void ActiveRegionReadBuffer::getReadSegments(
    const known_pos_range2& posRange,
    ActiveRegionReadInfo& readInfo,
    const bool includePartialReads,
    const unsigned minReadSegmentLength) const
{
    // Same per-(pos,read) semantics as the original std::map/std::set version; slots are
    // looked up through a dense id window and emitted in ascending id (= map) order.
    static thread_local std::vector<SegSlot> slots;
    static thread_local std::vector<int32_t> window;
    unsigned slotCount(0);

    align_id_t minId(0), maxId(0);
    size_t total(0);
    for (pos_t pos(posRange.begin_pos()); pos<posRange.end_pos(); ++pos)
    {
        if (not _readBufferRange.is_pos_intersect(pos)) continue;
        for (const align_id_t id : getPositionToAlignIds(pos))
        {
            if (total == 0) minId = maxId = id;
            else if (id < minId) minId = id;
            else if (id > maxId) maxId = id;
            ++total;
        }
    }
    if (total == 0)
    {
        readInfo.numReadsAlignedToActiveRegion = 0;
        return;
    }
    const size_t windowSize(static_cast<size_t>(maxId-minId)+1);
    window.assign(windowSize, -1);

    for (pos_t pos(posRange.begin_pos()); pos<posRange.end_pos(); ++pos)
    {
        if (not _readBufferRange.is_pos_intersect(pos)) continue;
        const bool isBegin(pos == posRange.begin_pos());
        const bool isLast(pos == (posRange.end_pos()-1));
        const char refBase(_ref.get_base(pos));

        for (const align_id_t alignId : getPositionToAlignIds(pos))
        {
            int32_t& w(window[alignId-minId]);
            if (w < 0)
            {
                w = static_cast<int32_t>(slotCount++);
                if (slots.size() < slotCount) slots.emplace_back();
                SegSlot& n(slots[w]);
                n.id = alignId;
                n.inMap = n.invalid = n.reachesEnd = false;
                n.hap.clear();
            }
            SegSlot& sl(slots[w]);
            if ((not includePartialReads) and sl.invalid) continue;
            if (isBegin)
            {
                sl.inMap = true;
                sl.hap.clear();
            }

            const uint32_t c(cell(alignId,pos));
            const uint8_t variant(_variantInfo[c] & 0x7f);
            const bool isSoftClipped(variant == SOFT_CLIP);
            char base(0);
            const std::string* ins(nullptr);
            switch (variant)
            {
            case MATCH:           base = refBase; break;
            case MISMATCH:        base = _snvBuffer[c]; break;
            case DELETE:          break;
            case INSERT:          base = refBase; ins = &insertSeq(c); break;
            case SOFT_CLIP:       ins = &insertSeq(c); break;
            case MISMATCH_INSERT: base = _snvBuffer[c]; ins = &insertSeq(c); break;
            }
            const bool isContainingN((base == 'N') or (ins and (ins->find('N') != std::string::npos)));
            if (isContainingN or (!includePartialReads and isSoftClipped)) sl.invalid = true;

            if (not sl.inMap)
            {
                if (not includePartialReads) continue;
                sl.inMap = true;
            }
            if (includePartialReads or (not isSoftClipped))
            {
                if ((variant != DELETE) and (variant != SOFT_CLIP)) sl.hap.push_back(base);
                if (ins) sl.hap.append(*ins);
            }
            if (isLast) sl.reachesEnd = true;
        }
    }

    for (size_t i(0); i<windowSize; ++i)
    {
        if (window[i] < 0) continue;
        const SegSlot& sl(slots[window[i]]);
        if (not sl.inMap) continue;
        if ((not includePartialReads) and (sl.invalid or (not sl.reachesEnd))) continue;
        if (sl.hap.length() < minReadSegmentLength) continue;
        readInfo.readSegmentsForHaplotypeGeneration.emplace_back(sl.id, sl.hap);
    }
    readInfo.numReadsAlignedToActiveRegion = slotCount;
}

bool ActiveRegionReadBuffer::isCandidateVariant(const pos_t pos) const
{
    if (_ref.get_base(pos) == 'N')
        return false;

    const auto count = getVariantCount(pos);
    if ((count >= MinNumVariantsPerPosition and count >= (_minAlternativeAlleleFraction*getDepth(pos)))
        or count >= (MinAlternativeAlleleFractionLowDepth*getDepth(pos)))
        return true;

    return false;
}
