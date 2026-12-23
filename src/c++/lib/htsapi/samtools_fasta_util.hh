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
/// \author Bret Barnes
///

#pragma once

#include <functional>
#include <map>
#include <string>

/// Optional process-global thread-safe FASTA slice fetcher hook (registered once before spawning workers)
using FastRegionFetcherFn = std::function<void(const std::string& chrom, int begin_pos, int end_pos, std::string& ref_seq)>;
void setSharedRegionFetcher(const std::string& ref_file, FastRegionFetcherFn fn);
void clearSharedRegionFetcher();


/// retrieve a map of chromosome sizes from the fasta index
///
void
get_chrom_sizes(
    const std::string& fai_file,
    std::map<std::string,unsigned>& chrom_sizes);


/// retrieve size of specific chromosome from the fasta index
///
unsigned
get_chrom_length(
    const std::string& fai_file,
    const std::string& chrom_name);


/// get reference sequence from region
void
get_region_seq(
    const std::string& ref_file,
    const std::string& fa_region,
    std::string& ref_seq);

/// get reference sequence from decomposed region
void
get_region_seq(
    const std::string& ref_file,
    const std::string& chrom,
    const int begin_pos,
    const int end_pos,
    std::string& ref_seq);


/// get reference sequence from decomposed region and run standardization result
///
/// \param begin_pos begin position (zero-indexed, closed)
/// \param end_pos end position (zero-indexed, closed)
void
get_standardized_region_seq(
    const std::string& ref_file,
    const std::string& chrom,
    const int begin_pos,
    const int end_pos,
    std::string& ref_seq);
