#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# fast_strelka2 - Copyright (c) 2026 fast_strelka2 contributors
# SPDX-License-Identifier: GPL-3.0-or-later
"""
분할 불변성 테스트용 합성 BAM 생성기.

커버리지 섬(island)과 무커버리지 gap을 번갈아 배치하고, 원본 Strelka2 단일 패스에서 gap을 넘어 유지되는 상태를
의도적으로 자극함: 섬 가장자리 변이(active region이 gap을 넘어 열림), gap에 인접한 indel, 1,000개 초과 read id 순환,
STR 서열, soft-clip, 고심도 지점.

[실행 환경에서 확인한 버전]
- python: 3.10.12 (표준 라이브러리 ctypes로 libhts 1.21 호출)
"""
import argparse
import ctypes
import ctypes.util
from pathlib import Path
import random

params = {
    # 합성 컨티그 길이(bp).
    'contig-length': 1200000,
    # 커버리지 섬 사이 최소/최대 gap 길이(bp). safe border(±5,000bp)보다 커야 분할 후보가 됨.
    'gap-range': (12000, 60000),
    # 섬 길이 범위(bp).
    'island-range': (150, 2500),
    # read 길이(bp).
    'read-length': 100,
    # 드물게 섞는 긴 read 길이 범위(bp). 1.25배가 초기 stage 크기(250)를 넘어 이후 구간의 처리 순서를 바꿈.
    'long-read-range': (205, 290),
    # 긴 read가 나타나는 섬의 비율과, 그 섬 안에서 긴 read의 비율.
    'long-read-island-rate': 0.12,
    'long-read-rate': 0.02,
    # 앰플리콘형 섬의 비율. 모든 read가 거의 같은 위치에서 시작해 섬의 양 끝까지 깊이가 유지되므로,
    # 가장자리 변이가 실제 후보가 되고 active region이 gap을 넘어 열린 상태로 남음.
    'amplicon-rate': 0.5,
    # 앰플리콘형 섬에서 read 시작 위치의 흔들림 최대값(bp).
    'amplicon-jitter': 1,
    # 앰플리콘형 섬의 시작 위치를 1,000 단위 같은 위상에 맞추는 비율. ActiveRegionReadBuffer의 (read id % 1000, pos % 1000)
    # 셀이 앞 섬의 값을 가진 채 다시 읽히는 상황을 만듦.
    'phase-lock-rate': 0.7,
    # 위상을 맞춘 섬에서 시작점+29bp에 SNV를 두는 비율과, 시작점+30bp에서 인트론 직후 삽입 read(예: 30M600N5I65M)를 섞는 비율.
    # 인트론 직후 삽입은 직전 위치의 셀을 쓰지 않고 읽으므로 앞 섬의 MISMATCH가 결과에 섞일 수 있음.
    'stale-snv-rate': 0.6,
    'leading-insert-island-rate': 0.5,
    'leading-insert-read-rate': 0.35,
    # libhts 탐색 경로 목록.
    'libhts-candidates': ['/opt/htslib/lib/libhts.so', 'libhts.so.3', 'libhts.so'],
}


def load_hts_v01():
    """libhts를 찾아 ctypes 핸들로 반환함."""
    #1. 후보 경로를 순서대로 시도함.
    for cand in params['libhts-candidates']:
        try:
            lib = ctypes.CDLL(cand)
        except OSError:
            continue
        #2. 포인터 반환형을 지정함.
        for name in ('hts_open', 'sam_hdr_read', 'bam_init1'):
            getattr(lib, name).restype = ctypes.c_void_p
        return lib
    raise RuntimeError('libhts not found')
# pdata['lib'] = load_hts_v01()


def make_reference_v01(rng, length):
    """STR을 섞은 무작위 참조 서열을 반환함."""
    #1. 무작위 염기 사이에 반복 단위를 삽입함.
    out = []
    total = 0
    while total < length:
        if rng.random() < 0.15:
            unit = ''.join(rng.choice('ACGT') for _ in range(rng.randint(1, 6)))
            block = unit * rng.randint(4, 14)
        else:
            block = ''.join(rng.choice('ACGT') for _ in range(rng.randint(40, 300)))
        out.append(block)
        total += len(block)
    #2. 요청 길이로 잘라 반환함.
    return ''.join(out)[:length]
# pdata['ref'] = make_reference_v01(random.Random(1), 10000)


def make_island_reads_v01(rng, ref, beg, end, n_reads, tag, allow_long=True):
    """한 섬의 (pos0, SAM 라인) 목록을 반환함."""
    is_amplicon = end - beg <= params['read-length'] + params['amplicon-jitter']
    has_long = allow_long and (rng.random() < params['long-read-island-rate'])
    #1. 섬 안에 공유 변이(SNV/삽입/결실)를 배치함. 가장자리 변이를 일부러 포함함.
    variants = {}
    if is_amplicon:
        sites = [beg + rng.randint(1, 14) for _ in range(rng.randint(0, 2))] + [end - rng.randint(2, 14) for _ in range(rng.randint(0, 2))]
    else:
        sites = [beg + rng.randint(1, 12), end - rng.randint(2, 12)] + [rng.randint(beg, end) for _ in range(rng.randint(0, 8))]
    for pos in sites:
        kind = rng.choice(['snv', 'snv', 'ins', 'del'])
        if kind == 'snv':
            variants[pos] = ('snv', rng.choice([b for b in 'ACGT' if b != ref[pos]]))
        elif kind == 'ins':
            variants[pos] = ('ins', ''.join(rng.choice('ACGT') for _ in range(rng.randint(1, 12))))
        else:
            del_len = rng.randint(30, 48) if (allow_long and rng.random() < 0.15) else rng.randint(1, 15)
            variants[pos] = ('del', del_len)
    lead_ins = ''
    if is_amplicon and beg % 1000 == 400:
        if rng.random() < params['stale-snv-rate']:
            variants[beg + 29] = ('snv', rng.choice([b for b in 'ACGT' if b != ref[beg + 29]]))
        if rng.random() < params['leading-insert-island-rate']:
            lead_ins = ''.join(rng.choice('ACGT') for _ in range(rng.randint(2, 8)))
    #2. read를 배치하고 haplotype에 따라 변이를 적용함.
    reads = []
    for i in range(n_reads):
        is_long = has_long and rng.random() < params['long-read-rate']
        rl = rng.randint(*params['long-read-range']) if is_long else params['read-length']
        start = beg + rng.randint(0, params['amplicon-jitter']) if is_amplicon else rng.randint(beg, max(beg, end - rl))
        carry = rng.random() < 0.5
        seq, cigar, pos = [], [], start

        def push(op, n):
            if cigar and cigar[-1][0] == op:
                cigar[-1][1] += n
            else:
                cigar.append([op, n])
        if lead_ins and rng.random() < params['leading-insert-read-rate']:
            start = beg - 600
            seq.extend(ref[start:start + 30])
            push('M', 30)
            push('N', 600)
            seq.extend(lead_ins)
            push('I', len(lead_ins))
            pos = beg + 30
        while len(seq) < rl:
            var = variants.get(pos) if carry else None
            if var and var[0] == 'snv':
                seq.append(var[1])
            else:
                base = ref[pos]
                seq.append(rng.choice('ACGT') if rng.random() < 0.004 else base)
            push('M', 1)
            pos += 1
            inner = 5 < len(seq) < rl - 5
            if var and var[0] == 'ins' and inner:
                ins = var[1][:rl - len(seq) - 1]
                seq.extend(ins)
                push('I', len(ins))
            elif var and var[0] == 'del' and inner:
                push('D', var[1])
                pos += var[1]
        if rng.random() < 0.06 and cigar[-1][0] == 'M' and cigar[-1][1] > 20:
            clip = rng.randint(3, 12)
            cigar[-1][1] -= clip
            cigar.append(['S', clip])
            seq[-clip:] = [rng.choice('ACGT') for _ in range(clip)]
        qual = ''.join(chr(33 + rng.choice([12, 25, 32, 37, 37, 37])) for _ in range(rl))
        flag = 16 if rng.random() < 0.5 else 0
        mapq = rng.choice([60, 60, 60, 60, 30, 10, 0])
        cg = ''.join(f'{n}{op}' for op, n in cigar)
        reads.append((start, f'{tag}_{i}\t{flag}\tchrT\t{start + 1}\t{mapq}\t{cg}\t*\t0\t0\t{"".join(seq)}\t{qual}'))
    #3. 결과를 반환함.
    return reads
# pdata['reads'] = make_island_reads_v01(rng, ref, 1000, 2000, 50, 'r')


def make_counterexample_islands_v01(ref_chars, sample_name):
    """셀 검사·Germline stage 크기 검사 변이 테스트용으로 서로 격리된 표적 섬 쌍을 생성함."""
    anchor_motif = 'ACGTTGCATGCAAGTCGCTAGCATGCTAGCATCGTACGTAGCTGACTGATGC'
    reads = []

    def put_nonrepeat(start, length):
        for i in range(length):
            ref_chars[start + i] = anchor_motif[i % len(anchor_motif)]

    def other_base(b):
        return 'C' if b != 'C' else 'G'

    def add_read(start, name, cigar, seq, qual_char='F', mapq=60, flag=0):
        reads.append((start, f'{name}\t{flag}\tchrT\t{start + 1}\t{mapq}\t{cigar}\t*\t0\t0\t{seq}\t{qual_char * len(seq)}'))

    # 1. Stale-cell 반례 (컷 600,000을 사이에 둔 posA -> posB; 이 구간 앞에는 긴 read/큰 결실 없음).
    pos_a = 560400  # (pos_a + 29) % 1000 == 429
    pos_b = 625400  # (pos_b + 29) % 1000 == 429
    put_nonrepeat(pos_a - 20, 160)
    put_nonrepeat(pos_b - 620, 760)
    ref_chars[pos_a + 29] = 'A'
    ref_chars[pos_b + 29] = 'A'
    ins10 = 'CCTCCGGAGG'
    snv42 = other_base(ref_chars[pos_b + 42])

    for i in range(1000):
        s = list(ref_chars[pos_a:pos_a + 100])
        s[29] = 'T'
        add_read(pos_a, f'{sample_name}_ce_cellA_{i}', '100M', ''.join(s), flag=(16 if i % 2 else 0))

    for i in range(4):
        s1 = list(ref_chars[pos_b:pos_b + 30])
        s1[29] = 'T'
        s2 = list(ref_chars[pos_b + 30:pos_b + 90])
        s2[12] = snv42
        add_read(pos_b, f'{sample_name}_ce_cellB_brT_{i}', '30M10I60M', ''.join(s1) + ins10 + ''.join(s2), flag=(16 if i % 2 else 0))
    for i in range(4):
        s1 = list(ref_chars[pos_b:pos_b + 30])
        s2 = list(ref_chars[pos_b + 30:pos_b + 90])
        s2[12] = snv42
        add_read(pos_b, f'{sample_name}_ce_cellB_brA_{i}', '30M10I60M', ''.join(s1) + ins10 + ''.join(s2), flag=(16 if i % 2 else 0))
    for i in range(10):
        add_read(pos_b, f'{sample_name}_ce_cellB_ref_{i}', '100M', ''.join(ref_chars[pos_b:pos_b + 100]), flag=(16 if i % 2 else 0))
    for i in range(25):
        exon1 = ''.join(ref_chars[pos_b - 600:pos_b - 570])
        exon2 = list(ref_chars[pos_b + 30:pos_b + 90])
        exon2[12] = snv42
        add_read(pos_b - 600, f'{sample_name}_ce_cellB_sp_{i}', '30M600N10I60M', exon1 + ins10 + ''.join(exon2), flag=(16 if i % 2 else 0))

    # 2. Germline stage-size 반례 (컷 900,000을 사이에 둔 posC -> posD).
    #    posC의 320M read는 5,500 read 이후에 두어 sampleStageReadSize() 선검사에 걸리지 않게 함.
    pos_c = 860000
    pos_d = 925000
    put_nonrepeat(pos_c - 20, 420)
    put_nonrepeat(pos_d - 20, 700)
    for k in range(355, 535):
        ref_chars[pos_d + k] = 'AT'[k % 2]

    add_read(pos_c, f'{sample_name}_ce_sizeC_long', '320M', ''.join(ref_chars[pos_c:pos_c + 320]))
    del_c = (
        ''.join(ref_chars[pos_c:pos_c + 30])
        + ''.join(ref_chars[pos_c + 70:pos_c + 100])
        + ''.join(ref_chars[pos_c + 140:pos_c + 180])
    )
    for i in range(2):
        add_read(pos_c, f'{sample_name}_ce_sizeC_del_{i}', '30M40D30M40D40M', del_c, flag=(16 if i % 2 else 0))

    snv_sites = set(range(pos_d + 52, pos_d + 355, 13))

    def apply_snvs(start, end):
        return ''.join(other_base(ref_chars[p]) if p in snv_sites else ref_chars[p] for p in range(start, end))

    d10 = apply_snvs(pos_d, pos_d + 40) + apply_snvs(pos_d + 50, pos_d + 110)
    for i in range(20):
        add_read(pos_d, f'{sample_name}_ce_sizeD_del_{i}', '40M10D60M', d10, flag=(16 if i % 2 else 0))
    for i in range(10):
        add_read(pos_d, f'{sample_name}_ce_sizeD_ref_{i}', '100M', apply_snvs(pos_d, pos_d + 100), flag=(16 if i % 2 else 0))
    for st in range(pos_d + 60, pos_d + 300, 40):
        seq = apply_snvs(st, st + 100)
        for i in range(15):
            add_read(st, f'{sample_name}_ce_sizeD_t_{st}_{i}', '100M', seq, flag=(16 if i % 2 else 0))
    for i in range(5):
        add_read(pos_d + 520, f'{sample_name}_ce_sizeD_end_{i}', '100M', ''.join(ref_chars[pos_d + 520:pos_d + 620]))

    return reads


def make_dataset_v01(out_dir, seed):
    """참조 FASTA와 정렬·인덱싱된 BAM 2개(normal, tumor)를 만들고 경로 사전을 반환함."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)
    length = params['contig-length']
    #1. 참조 서열과 섬 배치를 정함. [480,000, 955,000] 구간은 격리된 반례 섬 전용으로 비워둠.
    ref_chars = list(make_reference_v01(rng, length))
    islands = []
    pos = rng.randint(8000, 30000)
    while pos < 475000:
        ilen = rng.randint(*params['island-range'])
        if rng.random() < params['amplicon-rate']:
            ilen = params['read-length'] + rng.randint(0, params['amplicon-jitter'])
            if rng.random() < params['phase-lock-rate']:
                pos += (400 - pos) % 1000
        if pos + ilen >= 480000:
            break
        islands.append((pos, pos + ilen))
        pos += ilen + rng.randint(*params['gap-range'])
    pos = 960000
    while pos < length - 20000:
        ilen = rng.randint(*params['island-range'])
        if rng.random() < params['amplicon-rate']:
            ilen = params['read-length'] + rng.randint(0, params['amplicon-jitter'])
            if rng.random() < params['phase-lock-rate']:
                pos += (400 - pos) % 1000
        islands.append((pos, pos + ilen))
        pos += ilen + rng.randint(*params['gap-range'])
    #2. 샘플별 반례 섬을 추가한 뒤 FASTA/FAI를 기록함.
    ce_reads = {}
    for name in ('normal', 'tumor'):
        ce_reads[name] = make_counterexample_islands_v01(ref_chars, name)
    ref = ''.join(ref_chars)
    fa = out_dir / 'ref.fa'
    fa.write_text('>chrT\n' + ref + '\n', encoding='ascii')
    Path(str(fa) + '.fai').write_text(f'chrT\t{length}\t6\t{length}\t{length + 1}\n', encoding='ascii')
    #3. 샘플별 SAM을 만들고 libhts로 BAM과 BAI를 생성함.
    lib = load_hts_v01()
    paths = {'ref': fa}
    for name in ('normal', 'tumor'):
        reads = []
        pre_cut_reads = 0
        for k, (beg, end) in enumerate(islands):
            depth = rng.choice([1, 3, 12, 40, 40, 90, 700 if end - beg < 700 else 60])
            n_reads = max(1, (end - beg) * depth // params['read-length'])
            if end - beg <= params['read-length'] + params['amplicon-jitter']:
                n_reads = rng.choice([8, 20, 60, 60, 150])
            ir = make_island_reads_v01(rng, ref, beg, end, n_reads, f'{name}{k}', allow_long=(beg >= 960000))
            reads.extend(ir)
            if end < 480000:
                pre_cut_reads += len(ir)
        # sampleStageReadSize가 앞 5,000 read만 보도록 posC(860,000) 이전에 >= 5,500 read를 보장함.
        if pre_cut_reads < 5500:
            filler_pos = 500000
            filler_seq = ref[filler_pos:filler_pos + 100]
            for i in range(5500 - pre_cut_reads):
                reads.append((filler_pos, f'{name}_filler_{i}\t{16 if i % 2 else 0}\tchrT\t{filler_pos + 1}\t60\t100M\t*\t0\t0\t{filler_seq}\t{"F" * 100}'))
        reads.extend(ce_reads[name])
        reads.sort(key=lambda x: x[0])
        sam = out_dir / f'{name}.sam'
        bam = out_dir / f'{name}.bam'
        sam.write_text(f'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrT\tLN:{length}\n@RG\tID:{name}\tSM:{name}\n' + ''.join(line + f'\tRG:Z:{name}\n' for _, line in reads), encoding='ascii')
        fin = ctypes.c_void_p(lib.hts_open(str(sam).encode(), b'r'))
        fout = ctypes.c_void_p(lib.hts_open(str(bam).encode(), b'wb'))
        hdr = ctypes.c_void_p(lib.sam_hdr_read(fin))
        rec = ctypes.c_void_p(lib.bam_init1())
        if lib.sam_hdr_write(fout, hdr) != 0:
            raise RuntimeError('sam_hdr_write failed')
        n = 0
        while lib.sam_read1(fin, hdr, rec) >= 0:
            if lib.sam_write1(fout, hdr, rec) < 0:
                raise RuntimeError('sam_write1 failed')
            n += 1
        lib.hts_close(fin)
        lib.hts_close(fout)
        if n != len(reads):
            raise RuntimeError(f'wrote {n} of {len(reads)} reads')
        if lib.sam_index_build(str(bam).encode(), 0) != 0:
            raise RuntimeError('sam_index_build failed')
        sam.unlink()
        paths[name] = bam
    paths['n_islands'] = len(islands)
    #4. 경로 사전을 반환함.
    return paths
# pdata['paths'] = make_dataset_v01('/tmp/split_test', 1)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description='Create a synthetic BAM pair for the split invariance test.')
    ap.add_argument('--out-dir', required=True)
    ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()
    print(make_dataset_v01(a.out_dir, a.seed))
