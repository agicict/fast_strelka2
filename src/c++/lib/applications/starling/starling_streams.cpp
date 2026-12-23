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

#include "starling_streams.hh"
#include "htsapi/bam_header_util.hh"

#include <cassert>

#include <fstream>
#include <iostream>


namespace {
thread_local FastStarlingStreamSinks* g_tls_starling_sinks = nullptr;
}

void
starling_streams::
setThreadStreamSinks(FastStarlingStreamSinks* sinks)
{
    g_tls_starling_sinks = sinks;
}

void
starling_streams::
writeGermlineHeader(
    const starling_options& opt,
    const prog_info& pinfo,
    const bam_hdr_t& header,
    std::ostream& os)
{
    if (not opt.gvcf.is_skip_header)
    {
        const char* const cmdline(opt.cmdline.c_str());
        write_vcf_audit(opt,pinfo,cmdline,header,os);
        os << "##content=" << pinfo.name() << " germline small-variant calls\n";
    }
}

std::unique_ptr<std::ostream>
starling_streams::
initializeGermlineVCFStream(
    const starling_options& opt,
    const prog_info& pinfo,
    const std::string& filename,
    const char* label,
    const bam_hdr_t& header)
{
    std::ofstream* fosPtr(new std::ofstream);
    open_ofstream(pinfo, filename, label, *fosPtr);
    writeGermlineHeader(opt, pinfo, header, *fosPtr);
    return std::unique_ptr<std::ostream>(fosPtr);
}



starling_streams::
starling_streams(
    const starling_options& opt,
    const prog_info& pinfo,
    const std::vector<std::reference_wrapper<const bam_hdr_t>>& bamHeaders,
    const std::vector<std::string>& sampleNames)
    : base_t(sampleNames.size()),
      _sampleNames(sampleNames),
      _externalSinks(g_tls_starling_sinks)
{
    assert(not bamHeaders.empty());
    const bam_hdr_t& referenceHeader(bamHeaders.front());

    if (opt.gvcf.is_gvcf_output())
    {
        const unsigned sampleCount(getSampleCount());
        if (_externalSinks && _externalSinks->variants && _externalSinks->gvcf.size() == sampleCount)
        {
            writeGermlineHeader(opt, pinfo, referenceHeader, *_externalSinks->variants);
            for (unsigned sampleIndex(0); sampleIndex < sampleCount; ++sampleIndex)
            {
                writeGermlineHeader(opt, pinfo, referenceHeader, *_externalSinks->gvcf[sampleIndex]);
            }
        }
        else
        {
            _externalSinks = nullptr;
            const std::string gvcfVariantsPath(opt.gvcf.outputPrefix+"variants.vcf");
            _variantsVCFStreamPtr = initializeGermlineVCFStream(opt, pinfo, gvcfVariantsPath, "variants", referenceHeader);
            for (unsigned sampleIndex(0); sampleIndex < sampleCount; ++sampleIndex)
            {
                std::ostringstream sampleTag;
                sampleTag << "S" << (sampleIndex+1);
                const std::string gvcfSamplePath(opt.gvcf.outputPrefix+"genome." + sampleTag.str() + ".vcf");
                _gvcfSampleStreamPtr.push_back(
                    initializeGermlineVCFStream(opt, pinfo, gvcfSamplePath, sampleTag.str().c_str(), referenceHeader));
            }
        }
    }

    if (opt.isWriteRealignedReads())
    {
        const unsigned inputAlignFileCount(bamHeaders.size());
        for (unsigned alignFileIndex(0); alignFileIndex < inputAlignFileCount; alignFileIndex++)
        {
            std::ostringstream rfile;
            rfile << opt.realignedReadFilenamePrefix << "S" << (alignFileIndex+1) << ".bam";
            _realign_bam_ptr[alignFileIndex] = initialize_realign_bam(rfile.str(), bamHeaders[alignFileIndex]);
        }
    }
}
