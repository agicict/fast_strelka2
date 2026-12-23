#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# fast_strelka2 - Copyright (c) 2026 fast_strelka2 contributors
# SPDX-License-Identifier: GPL-3.0-or-later
"""
fast_strelka2 공통 라이브러리: 옵션 파싱, 입력 검증, 자원 감지, WGS 오류율 추정,
fast-strelka2-engine 실행, 결과 검증, 중간산출물 정리를 제공함.

[설계 기준]
- Strelka2 v2.9.10 CLI 옵션과 출력 구조를 100% 유지함.
- 기존 Strelka2 바이너리 및 pyflow 의존성 없이 Python 3 표준 라이브러리만으로 동작함.
- 성공 검증 후 workspace/, runWorkflow.py, runWorkflow.py.config.pickle, workflow.*.txt를 자동 삭제함.
- results/stats/runStats.tsv 및 results/stats/runStats.xml은 항상 보존함.

[실행 환경에서 확인한 버전]
- python: 3.10+ (표준 라이브러리만 사용)
- htslib: 1.21 (libdeflate 포함)
- fast-strelka2-engine: 2.9.10
- Strelka2 호환 기준: 2.9.10
"""
from concurrent.futures import ThreadPoolExecutor, as_completed
import configparser
import gzip
import json
import math
import os
from pathlib import Path
import pickle
import random
import shutil
import stat
import struct
import subprocess
import sys
import tempfile

params = {
    # fast_strelka2 기본 설치 루트 경로.
    'default-install-root': str(Path(__file__).resolve().parents[2]),
    # 실행할 통합 엔진 바이너리 이름.
    'engine-bin-name': 'fast-strelka2-engine',
    # WGS 염색체 평균 깊이 계산 바이너리 이름.
    'chrom-depth-bin-name': 'GetChromDepth',
    # WGS 서열 오류율 계산 바이너리 이름 목록.
    'error-est-bins': ['GetSequenceAlleleCounts', 'MergeSequenceAlleleCounts', 'EstimateVariantErrorRates'],
    # 기본 CPU 사용 비율(%) - 72/100/115/144 스레드 실측에서 100%가 가장 빠르거나 동등함(논리 코어 144개 서버 기준).
    'default-cpu-percent': 100.0,
    # 기본 RAM 사용 비율(%) - 최대 80%를 기본값으로 유지함.
    'default-mem-percent': 80.0,
    # 기본 스캔 구간 크기(Mb).
    'default-scan-size-mb': 12,
    # 기본 SIMD 백엔드 선택 값.
    'default-simd': 'auto',
    # WGS 오류율 추정용 최소 염색체 크기(Mb).
    'error-est-min-chrom-mb': 5,
    # WGS 오류율 추정용 최소 총 염기 수(Mb).
    'error-est-min-total-mb': 50,
    # WGS 샘플링 오류율 추정의 목표 연속 비공백 사이트 수.
    'error-est-target-sites': 50000000,
    # WGS 샘플링 셔플 고정 시드(Strelka2 v2.9.10 동일).
    'error-est-seed': 4000,
    # 워크플로 실행 스크립트 파일 이름.
    'workflow-script-name': 'runWorkflow.py',
    # 성공 시 자동 삭제할 중간산출물 패턴 목록.
    'temp-patterns': ['workspace', 'runWorkflow.py', 'runWorkflow.py.config.pickle', 'workflow.*.txt'],
}

indata = {}
pdata = {}


def get_install_paths_v01(script_file=None):
    """스크립트 경로를 받아 libexec/config/bin 경로 사전을 반환함."""
    #1. 실행 스크립트 위치를 기준으로 설치 루트를 계산함.
    if script_file is None:
        root = Path(params['default-install-root'])
    else:
        resolved = Path(script_file).resolve()
        root = resolved.parent.parent
    #2. 주요 디렉터리와 실행 파일 경로를 사전으로 반환함.
    libexec = root / 'libexec'
    config = root / 'share' / 'config'
    return {
        'root': str(root),
        'bin': str(root / 'bin'),
        'libexec': str(libexec),
        'config': str(config),
        'engine': str(libexec / params['engine-bin-name']),
        'get_chrom_depth': str(libexec / params['chrom-depth-bin-name']),
        'get_counts': str(libexec / 'GetSequenceAlleleCounts'),
        'merge_counts': str(libexec / 'MergeSequenceAlleleCounts'),
        'estimate_error': str(libexec / 'EstimateVariantErrorRates'),
        'germline_snv_model': str(config / 'germlineSNVScoringModels.json'),
        'germline_indel_model': str(config / 'germlineIndelScoringModels.json'),
        'rna_snv_model': str(config / 'RNASNVScoringModels.json'),
        'rna_indel_model': str(config / 'RNAIndelScoringModels.json'),
        'somatic_snv_model': str(config / 'somaticSNVScoringModels.json'),
        'somatic_indel_model': str(config / 'somaticIndelScoringModels.json'),
        'theta_file': str(config / 'theta.json'),
        'indel_error_default': str(config / 'indelErrorModel.json'),
    }
# pdata['paths'] = get_install_paths_v01(__file__)


def load_ini_section_v01(ini_path, section_name):
    """INI 파일 경로와 섹션 이름을 받아 대소문자 유지 설정 사전을 반환함."""
    #1. 파일 존재 여부를 확인하고 빈 사전을 준비함.
    result = {}
    path = Path(ini_path)
    if not path.is_file():
        return result
    #2. 대소문자를 보존하는 ConfigParser로 값을 읽음.
    parser = configparser.ConfigParser()
    parser.optionxform = str
    parser.read(str(path), encoding='utf-8')
    if parser.has_section(section_name):
        for key, value in parser.items(section_name):
            result[key] = value.strip()
    #3. 파싱된 키-값 사전을 반환함.
    return result
# indata['ini'] = load_ini_section_v01('/path/to/file.ini', 'StrelkaGermline')


def detect_host_resources_v01():
    """현재 프로세스(cgroup v1/v2 및 affinity 포함)의 사용 가능 CPU 수와 RAM 바이트를 반환함."""
    #1. affinity 또는 os.cpu_count로 논리 CPU 수를 읽음.
    try:
        cpus = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        cpus = os.cpu_count() or 1
    #2. cgroup v2/v1 CPU quota 제한이 있으면 더 작은 값을 선택함.
    cpu_max_path = Path('/sys/fs/cgroup/cpu.max')
    if cpu_max_path.is_file():
        parts = cpu_max_path.read_text(encoding='utf-8').strip().split()
        if len(parts) == 2 and parts[0] != 'max':
            quota = int(parts[0])
            period = int(parts[1])
            if quota > 0 and period > 0:
                cpus = max(1, min(cpus, math.ceil(quota / period)))
    else:
        q_path = Path('/sys/fs/cgroup/cpu/cpu.cfs_quota_us')
        p_path = Path('/sys/fs/cgroup/cpu/cpu.cfs_period_us')
        if q_path.is_file() and p_path.is_file():
            quota = int(q_path.read_text(encoding='utf-8').strip())
            period = int(p_path.read_text(encoding='utf-8').strip())
            if quota > 0 and period > 0:
                cpus = max(1, min(cpus, math.ceil(quota / period)))
    #3. /proc/meminfo의 전체 메모리를 읽음.
    ram_bytes = 4 * (1024 ** 3)
    meminfo_path = Path('/proc/meminfo')
    if meminfo_path.is_file():
        for line in meminfo_path.read_text(encoding='utf-8').splitlines():
            if line.startswith('MemTotal:'):
                ram_bytes = int(line.split()[1]) * 1024
                break
    #4. cgroup v2/v1 메모리 제한이 있으면 더 작은 값을 선택함.
    for cgroup_mem in ('/sys/fs/cgroup/memory.max', '/sys/fs/cgroup/memory/memory.limit_in_bytes'):
        mp = Path(cgroup_mem)
        if mp.is_file():
            raw = mp.read_text(encoding='utf-8').strip()
            if raw.isdigit():
                val = int(raw)
                if 0 < val < ram_bytes:
                    ram_bytes = val
    #5. 감지 결과를 사전으로 반환함.
    return {'cpus': max(1, cpus), 'ram_bytes': ram_bytes}
# indata['resources'] = detect_host_resources_v01()


def compute_resource_limits_v01(resources, jobs=None, mem_gb=None, cpu_percent=None, mem_percent=None):
    """감지 자원과 사용자 옵션을 받아 실행 스레드 수와 메모리 제한(GB)을 반환함."""
    #1. CPU 사용 비율과 job 수로 스레드 수를 계산함.
    cp = params['default-cpu-percent'] if cpu_percent is None else float(cpu_percent)
    mp = params['default-mem-percent'] if mem_percent is None else float(mem_percent)
    if cp <= 0 or cp > 100:
        raise ValueError('--cpu-percent must be in (0, 100].')
    if mp <= 0 or mp > 100:
        raise ValueError('--mem-percent must be in (0, 100].')
    if jobs is None or str(jobs) == 'unlimited':
        n_jobs = max(1, int(math.floor(resources['cpus'] * (cp / 100.0))))
    else:
        n_jobs = int(jobs)
        if n_jobs < 1:
            raise ValueError('--jobs must be a positive integer or unlimited.')
    #2. 메모리 사용 비율과 memGb로 메모리 제한(GB)을 계산함.
    if mem_gb is None or str(mem_gb) == 'unlimited':
        n_mem_gb = max(1, int(math.floor((resources['ram_bytes'] / (1024 ** 3)) * (mp / 100.0))))
    else:
        n_mem_gb = int(mem_gb)
        if n_mem_gb < 1:
            raise ValueError('--memGb must be a positive integer or unlimited.')
    #3. 계산된 자원 한도를 반환함.
    return {'jobs': n_jobs, 'mem_gb': n_mem_gb, 'cpu_percent': cp, 'mem_percent': mp}
# pdata['limits'] = compute_resource_limits_v01(indata['resources'])


def read_fai_contigs_v01(ref_fasta):
    """참조 FASTA 경로를 받아 (염색체 순서 목록, 길이 사전)을 반환함."""
    #1. FASTA 및 .fai 파일 존재를 확인함.
    ref_path = Path(ref_fasta)
    fai_path = Path(str(ref_path) + '.fai')
    if not ref_path.is_file():
        raise FileNotFoundError(f"Can't find reference fasta file: '{ref_path}'")
    if not fai_path.is_file():
        raise FileNotFoundError(f"Can't find expected fasta index file: '{fai_path}'")
    #2. FAI 레코드에서 순서와 길이를 읽음.
    order = []
    sizes = {}
    with fai_path.open(encoding='utf-8') as handle:
        for line in handle:
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 2:
                continue
            name = fields[0]
            length = int(fields[1])
            order.append(name)
            sizes[name] = length
    #3. 빈 인덱스 여부를 검사하고 결과를 반환함.
    if not order:
        raise ValueError(f"Empty fasta index file: '{fai_path}'")
    return order, sizes
# indata['fai'] = read_fai_contigs_v01('/path/to/ref.fa')


def check_alignment_file_v01(aln_path, label):
    """BAM/CRAM 경로를 받아 절대 경로와 인덱스 존재 여부를 검사해 반환함."""
    #1. 정렬 파일 존재를 확인함.
    path = Path(aln_path).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"Can't find {label} alignment file: '{path}'")
    #2. BAM/CRAM 인덱스 후보(.bam.bai, .bai, .recal.bai, .cram.crai, .crai)를 검사함.
    candidates = [Path(str(path) + '.bai'), path.with_suffix('.bai'), Path(str(path) + '.crai'), path.with_suffix('.crai')]
    if not any(c.is_file() for c in candidates):
        raise FileNotFoundError(f"Can't find index file for {label} alignment file: '{path}'")
    #3. 정규화된 경로 문자열을 반환함.
    return str(path)
# pdata['bam'] = check_alignment_file_v01('/path/to/sample.bam', 'input')


def check_tabix_file_v01(file_path, label):
    """bgzip+tabix 파일 경로를 받아 절대 경로를 반환함."""
    #1. 빈 값은 그대로 반환함.
    if file_path is None:
        return None
    #2. 데이터 파일과 .tbi 또는 .csi 인덱스 존재를 확인함.
    path = Path(file_path).expanduser().resolve()
    if not path.is_file():
        raise FileNotFoundError(f"Can't find {label} file: '{path}'")
    if not (Path(str(path) + '.tbi').is_file() or Path(str(path) + '.csi').is_file()):
        raise FileNotFoundError(f"Can't find tabix index (.tbi/.csi) for {label} file: '{path}'")
    #3. 정규화된 경로를 반환함.
    return str(path)
# pdata['tabix'] = check_tabix_file_v01('/path/to/file.vcf.gz', 'forcedGT')


def read_bam_contigs_if_bam_v01(aln_path):
    """BAM 파일이면 헤더 염색체 목록[(이름, 길이)]을, CRAM이면 None을 반환함."""
    #1. CRAM 파일은 헤더 검사를 건너뛰도록 None을 반환함.
    if str(aln_path).lower().endswith('.cram'):
        return None
    #2. BAM 바이너리 헤더의 염색체 테이블을 읽음.
    with gzip.open(str(aln_path), 'rb') as handle:
        if handle.read(4) != b'BAM\x01':
            return None
        header_len = struct.unpack('<i', handle.read(4))[0]
        handle.read(header_len)
        n_ref = struct.unpack('<i', handle.read(4))[0]
        contigs = []
        for _ in range(n_ref):
            name_len = struct.unpack('<i', handle.read(4))[0]
            name = handle.read(name_len)[:-1].decode('utf-8')
            length = struct.unpack('<i', handle.read(4))[0]
            contigs.append((name, length))
    #3. 염색체 목록을 반환함.
    return contigs
# indata['bam_contigs'] = read_bam_contigs_if_bam_v01('/path/to/sample.bam')


def validate_bam_ref_contigs_v01(aln_paths, ref_order, ref_sizes):
    """정렬 파일 목록과 참조 FAI 정보를 비교해 불일치 시 예외를 발생시킴."""
    #1. 참조 염색체 (이름, 길이) 목록을 준비함.
    expected = [(name, ref_sizes[name]) for name in ref_order]
    #2. 각 BAM 파일 헤더가 참조와 일치하는지 검사함.
    for aln in aln_paths:
        got = read_bam_contigs_if_bam_v01(aln)
        if got is None:
            continue
        if got != expected:
            idx = next((i for i, pair in enumerate(zip(got, expected)) if pair[0] != pair[1]), min(len(got), len(expected)))
            g_item = got[idx] if idx < len(got) else None
            e_item = expected[idx] if idx < len(expected) else None
            raise ValueError(f"Incompatible contig set in '{aln}' vs reference FASTA at index {idx + 1}: BAM={g_item} FASTA={e_item} (counts {len(got)}/{len(expected)})")
    #3. 모든 검증을 통과하면 True를 반환함.
    return True
# pdata['contigs_ok'] = validate_bam_ref_contigs_v01(['/path/to/sample.bam'], indata['fai'][0], indata['fai'][1])


def expand_regions_v01(region_list):
    """--region 인자 목록에서 '+' 구분자를 분해해 평탄화한 목록을 반환함."""
    #1. 빈 목록이면 빈 리스트를 반환함.
    if not region_list:
        return []
    #2. 각 항목을 '+' 기준으로 분리하고 공백을 제거함.
    expanded = []
    for entry in region_list:
        for item in entry.split('+'):
            cleaned = item.strip()
            if cleaned:
                expanded.append(cleaned)
    #3. 확장된 지역 목록을 반환함.
    return expanded
# pdata['regions'] = expand_regions_v01(['chr1:1-1000+chr2:1-500'])


def validate_region_chroms_v01(regions, ref_sizes):
    """지역 문자열 목록의 염색체 이름이 참조 FASTA에 있는지 검사함."""
    #1. 각 지역 문자열에서 염색체 이름을 추출함.
    for reg in regions:
        chrom = reg.split(':', 1)[0]
        if chrom not in ref_sizes:
            raise ValueError(f"Chromosome label '{chrom}', parsed from region argument '{reg}', not found in reference genome.")
    #2. 통과 시 True를 반환함.
    return True
# pdata['regions_ok'] = validate_region_chroms_v01(['chr1:1-100'], indata['fai'][1])


def py2_shuffle_v01(items, seed):
    """Python 2.7 random.Random(seed).shuffle과 동일한 순서로 리스트를 섞어 반환함."""
    #1. 복사본과 고정 시드 난수 생성기를 초기화함.
    arr = list(items)
    rng = random.Random(seed)
    #2. Python 2의 int(random() * (i + 1)) Fisher-Yates 순서를 그대로 재현함.
    for i in reversed(range(1, len(arr))):
        j = int(rng.random() * (i + 1))
        arr[i], arr[j] = arr[j], arr[i]
    #3. 섞인 리스트를 반환함.
    return arr
# pdata['shuffled'] = py2_shuffle_v01([1, 2, 3], 4000)


def check_error_est_feasible_v01(ref_sizes, min_chrom_mb=None, min_total_mb=None):
    """참조 유전체가 동적 서열 오류율 추정에 충분한 크기인지 판별함."""
    #1. 기준 크기를 바이트 단위로 환산함.
    mc = (params['error-est-min-chrom-mb'] if min_chrom_mb is None else min_chrom_mb) * 1000000
    mt = (params['error-est-min-total-mb'] if min_total_mb is None else min_total_mb) * 1000000
    #2. 최소 염색체 크기 이상인 염색체 길이 합을 계산함.
    total = sum(sz for sz in ref_sizes.values() if sz >= mc)
    #3. 총합이 기준 이상이면 True를 반환함.
    return total >= mt
# pdata['err_est_ok'] = check_error_est_feasible_v01(indata['fai'][1])


def build_error_est_intervals_v01(ref_order, ref_sizes, use_all_data=False):
    """WGS 서열 오류율 추정용 구간 목록[(id, bam_region)]을 Strelka2 동일 규칙으로 반환함."""
    #1. 대형 염색체와 청크 크기를 결정함.
    min_chrom = params['error-est-min-chrom-mb'] * 1000000
    chunk_size = (12 if use_all_data else 2) * 1000000
    large_chroms = [c for c in ref_order if ref_sizes[c] >= min_chrom]
    #2. 각 염색체를 고정 청크로 분할함.
    intervals = []
    idx = 0
    for chrom in large_chroms:
        size = ref_sizes[chrom]
        beg = 1
        while beg <= size:
            end = min(size, beg + chunk_size - 1)
            intervals.append((f'{idx:04d}', f'{chrom}:{beg}-{end}'))
            beg = end + 1
            idx += 1
    #3. 샘플링 모드에서는 Python 2 동일 셔플(seed=4000)을 적용함.
    if not use_all_data:
        intervals = py2_shuffle_v01(intervals, params['error-est-seed'])
    #4. 구간 목록을 반환함.
    return intervals
# pdata['est_intervals'] = build_error_est_intervals_v01(indata['fai'][0], indata['fai'][1], False)


def run_sequence_error_estimation_v01(cfg, paths, n_jobs, quiet=False):
    """WGS Germline 샘플별 동적 서열 오류율을 병렬 추정하고 모델 파일 목록을 반환함."""
    #1. 작업 디렉터리와 참조 염색체 정보를 준비함.
    work_dir = Path(cfg['runDir']) / 'workspace'
    est_dir = work_dir / 'errorEstimation.tmpdir'
    est_dir.mkdir(parents=True, exist_ok=True)
    ref_order, ref_sizes = read_fai_contigs_v01(cfg['referenceFasta'])
    intervals = build_error_est_intervals_v01(ref_order, ref_sizes, cfg.get('isErrorEstimationFromAllData', False))
    chrom_depth = str(work_dir / 'chromDepth.tsv')
    #2. GetChromDepth가 아직 없으면 모든 샘플에 대해 병렬 계산 후 합산함(Strelka2 mergeChromDepth.py 동일).
    if cfg.get('isHighDepthFilter') and not Path(chrom_depth).is_file():
        def _depth_one(task):
            s_idx, chrom = task
            out = str(est_dir / f'depth.S{s_idx:03d}.{chrom}.tsv')
            subprocess.run([paths['get_chrom_depth'], '--ref', cfg['referenceFasta'], '--align-file', cfg['bamList'][s_idx], '--chrom', chrom, '--output-file', out], check=True)
            return s_idx, chrom, out
        tasks = [(s_idx, chrom) for s_idx in range(len(cfg['bamList'])) for chrom in ref_order]
        if not quiet:
            print(f'[fast-strelka2] Estimating chromosome depth ({len(cfg["bamList"])} samples x {len(ref_order)} contigs, {n_jobs} workers)...', flush=True)
        totals = {chrom: 0.0 for chrom in ref_order}
        with ThreadPoolExecutor(max_workers=max(1, min(n_jobs, len(tasks)))) as pool:
            for _, chrom, part in pool.map(_depth_one, tasks):
                line = Path(part).read_text(encoding='utf-8').strip().split('\t')
                if len(line) >= 2:
                    totals[chrom] += float(line[1])
        with open(chrom_depth, 'w', encoding='utf-8') as out_fp:
            for chrom in ref_order:
                out_fp.write(f'{chrom}\t{totals[chrom]:.3f}\n')
    #3. 각 샘플에 대해 오류 카운트 -> 병합 -> 파라미터 추정을 수행함.
    model_files = []
    target_sites = params['error-est-target-sites']
    use_all = cfg.get('isErrorEstimationFromAllData', False)
    for s_idx, bam_path in enumerate(cfg['bamList']):
        s_str = f'{s_idx:03d}'
        def _count_one(item):
            seg_id, region = item
            counts_f = str(est_dir / f'sequenceAlleleCounts.Sample{s_str}.{seg_id}.bin')
            sites_f = str(est_dir / f'nonEmptySiteCounts.Sample{s_str}.{seg_id}.tsv')
            cmd = [paths['get_counts'], '--region', region, '--ref', cfg['referenceFasta'], '--max-indel-size', str(cfg['maxIndelSize']), '--counts-file', counts_f, '--nonempty-site-count-file', sites_f, '--align-file', bam_path]
            if cfg.get('isHighDepthFilter'):
                cmd.extend(['--chrom-depth-file', chrom_depth])
            for vcf in (cfg.get('indelCandidatesList') or []):
                cmd.extend(['--candidate-indel-input-vcf', vcf])
            for vcf in (cfg.get('forcedGTList') or []):
                cmd.extend(['--force-output-vcf', vcf])
            subprocess.run(cmd, check=True)
            nonempty = int(Path(sites_f).read_text(encoding='utf-8').strip().split()[1])
            return counts_f, nonempty
        if not quiet:
            print(f'[fast-strelka2] Estimating sequence error rates for sample {s_idx + 1}/{len(cfg["bamList"])}...', flush=True)
        selected_counts = []
        if use_all:
            with ThreadPoolExecutor(max_workers=max(1, n_jobs)) as pool:
                for counts_f, _ in pool.map(_count_one, intervals):
                    selected_counts.append(counts_f)
        else:
            results = [None] * len(intervals)
            next_idx = 0
            with ThreadPoolExecutor(max_workers=max(1, n_jobs)) as pool:
                in_flight = {}
                while True:
                    while next_idx < len(intervals) and len(in_flight) < max(1, n_jobs):
                        fut = pool.submit(_count_one, intervals[next_idx])
                        in_flight[fut] = next_idx
                        next_idx += 1
                    if not in_flight:
                        break
                    done = next(iter(as_completed(list(in_flight.keys()))))
                    idx = in_flight.pop(done)
                    results[idx] = done.result()
                    cont_sum = 0
                    cont_n = 0
                    for entry in results:
                        if entry is None:
                            break
                        cont_sum += entry[1]
                        cont_n += 1
                        if cont_sum >= target_sites:
                            break
                    if cont_sum >= target_sites:
                        for fut in in_flight:
                            fut.cancel()
                        selected_counts = [results[k][0] for k in range(cont_n)]
                        break
                if not selected_counts:
                    selected_counts = [r[0] for r in results if r is not None]
        merged_counts = str(work_dir / f'sequenceAlleleCounts.Sample{s_str}.bin')
        merge_cmd = [paths['merge_counts'], '--output-file', merged_counts]
        for cf in selected_counts:
            merge_cmd.extend(['--counts-file', cf])
        subprocess.run(merge_cmd, check=True)
        model_out = str(work_dir / f'sequenceErrorModel.Sample{s_str}.json')
        est_cmd = [paths['estimate_error'], '--counts-file', merged_counts, '--theta-file', cfg['thetaParamFile'], '--output-file', model_out, '--fallback-file', cfg['indelErrorRateDefault']]
        subprocess.run(est_cmd, check=True)
        model_files.append(model_out)
    #4. 생성된 샘플별 오류 모델 JSON 경로 목록을 반환함.
    return model_files
# pdata['error_models'] = run_sequence_error_estimation_v01(indata['cfg'], pdata['paths'], 16)


def build_germline_engine_cmd_v01(cfg, paths, limits, error_model_files=None, verbose=False):
    """Germline 설정을 받아 fast-strelka2-engine 실행 명령어 목록을 반환함."""
    #1. 엔진 상위 옵션과 출력 경로를 구성함.
    run_dir = Path(cfg['runDir'])
    out_dir = run_dir / 'results' / 'variants'
    stats_dir = run_dir / 'results' / 'stats'
    cmd = [
        paths['engine'],
        '--mode', 'germline',
        '--out-dir', str(out_dir),
        '--stats-dir', str(stats_dir),
        '--jobs', str(limits['jobs']),
        '--mem-gb', str(limits['mem_gb']),
        '--cpu-percent', str(limits['cpu_percent']),
        '--mem-percent', str(limits['mem_percent']),
        '--scan-size-mb', str(cfg['scanSizeMb']),
        '--simd', str(cfg.get('simd', params['default-simd'])),
        '--config-cmdline', cfg['configCmdlineStr'],
    ]
    if verbose:
        cmd.append('--verbose')
    for reg in (cfg.get('expandedRegions') or []):
        cmd.extend(['--region', reg])
    for ch in (cfg.get('callContinuousVf') or []):
        cmd.extend(['--call-continuous-vf', ch])
    chrom_depth = run_dir / 'workspace' / 'chromDepth.tsv'
    if cfg.get('isHighDepthFilter') and not chrom_depth.is_file():
        cmd.extend(['--estimate-depth', '--chrom-depth-out', str(chrom_depth)])
    #2. Strelka2/starling2 전달 인자를 추가함.
    cmd.append('--')
    cmd.extend(['--ref', cfg['referenceFasta']])
    cmd.extend(['--max-indel-size', str(cfg['maxIndelSize'])])
    cmd.extend(['--min-mapping-quality', str(cfg['minMapq'])])
    cmd.extend(['--gvcf-min-gqx', '15', '--gvcf-min-homref-gqx', '15', '--gvcf-max-snv-strand-bias', '10', '--enable-read-backed-phasing'])
    if cfg.get('isRNA'):
        cmd.extend(['--het-variant-frequency-extension', '0.45', '--use-rna-scoring', '--retain-optimal-soft-clipping'])
    if cfg.get('isEVS'):
        if cfg.get('snvScoringModelFile'):
            cmd.extend(['--snv-scoring-model-file', cfg['snvScoringModelFile']])
        if cfg.get('indelScoringModelFile'):
            cmd.extend(['--indel-scoring-model-file', cfg['indelScoringModelFile']])
    if cfg.get('isReportEVSFeatures'):
        cmd.append('--report-evs-features')
    for bam in cfg['bamList']:
        cmd.extend(['--align-file', bam])
    if cfg.get('isHighDepthFilter') and chrom_depth.is_file():
        cmd.extend(['--chrom-depth-file', str(chrom_depth)])
    if cfg.get('noCompressBed'):
        cmd.extend(['--nocompress-bed', cfg['noCompressBed']])
    if cfg.get('ploidyFilename'):
        cmd.extend(['--ploidy-region-vcf', cfg['ploidyFilename']])
    if cfg.get('callRegionsBed'):
        cmd.extend(['--call-regions-bed', cfg['callRegionsBed']])
    for vcf in (cfg.get('indelCandidatesList') or []):
        cmd.extend(['--candidate-indel-input-vcf', vcf])
    for vcf in (cfg.get('forcedGTList') or []):
        cmd.extend(['--force-output-vcf', vcf])
    if error_model_files:
        for mf in error_model_files:
            cmd.extend(['--indel-error-models-file', mf])
    else:
        cmd.extend(['--indel-error-models-file', cfg['indelErrorRateDefault']])
    cmd.extend(['--theta-file', cfg['thetaParamFile']])
    if cfg.get('extraVariantCallerArguments'):
        cmd.extend(cfg['extraVariantCallerArguments'].strip().split())
    #3. 완성된 명령어 리스트를 반환함.
    return cmd
# pdata['cmd'] = build_germline_engine_cmd_v01(indata['cfg'], pdata['paths'], pdata['limits'])


def build_somatic_engine_cmd_v01(cfg, paths, limits, verbose=False):
    """Somatic 설정을 받아 fast-strelka2-engine 실행 명령어 목록을 반환함."""
    #1. 엔진 상위 옵션과 출력 경로를 구성함.
    run_dir = Path(cfg['runDir'])
    out_dir = run_dir / 'results' / 'variants'
    stats_dir = run_dir / 'results' / 'stats'
    regions_dir = run_dir / 'results' / 'regions'
    cmd = [
        paths['engine'],
        '--mode', 'somatic',
        '--out-dir', str(out_dir),
        '--stats-dir', str(stats_dir),
        '--jobs', str(limits['jobs']),
        '--mem-gb', str(limits['mem_gb']),
        '--cpu-percent', str(limits['cpu_percent']),
        '--mem-percent', str(limits['mem_percent']),
        '--scan-size-mb', str(cfg['scanSizeMb']),
        '--simd', str(cfg.get('simd', params['default-simd'])),
        '--config-cmdline', cfg['configCmdlineStr'],
    ]
    if cfg.get('isOutputCallableRegions'):
        cmd.extend(['--regions-dir', str(regions_dir)])
    if verbose:
        cmd.append('--verbose')
    for reg in (cfg.get('expandedRegions') or []):
        cmd.extend(['--region', reg])
    chrom_depth = run_dir / 'workspace' / 'chromDepth.tsv'
    if cfg.get('isHighDepthFilter'):
        cmd.extend(['--estimate-depth', '--chrom-depth-out', str(chrom_depth)])
    #2. Strelka2 somatic 전달 인자를 추가함.
    cmd.append('--')
    cmd.extend(['--ref', cfg['referenceFasta']])
    cmd.extend(['--max-indel-size', str(cfg['maxIndelSize'])])
    cmd.extend(['--min-mapping-quality', str(cfg['minTier1Mapq'])])
    cmd.extend(['--somatic-snv-rate', str(cfg['ssnvPrior'])])
    cmd.extend(['--shared-site-error-rate', str(cfg['ssnvNoise'])])
    cmd.extend(['--shared-site-error-strand-bias-fraction', str(cfg['ssnvNoiseStrandBiasFrac'])])
    cmd.extend(['--somatic-indel-rate', str(cfg['sindelPrior'])])
    cmd.extend(['--shared-indel-error-factor', str(cfg['sindelNoiseFactor'])])
    cmd.extend(['--tier2-min-mapping-quality', str(cfg['minTier2Mapq'])])
    cmd.extend(['--strelka-snv-max-filtered-basecall-frac', str(cfg['snvMaxFilteredBasecallFrac'])])
    cmd.extend(['--strelka-snv-max-spanning-deletion-frac', str(cfg['snvMaxSpanningDeletionFrac'])])
    cmd.extend(['--strelka-snv-min-qss-ref', str(cfg['ssnvQuality_LowerBound'])])
    cmd.extend(['--strelka-indel-max-window-filtered-basecall-frac', str(cfg['indelMaxWindowFilteredBasecallFrac'])])
    cmd.extend(['--strelka-indel-min-qsi-ref', str(cfg['sindelQuality_LowerBound'])])
    cmd.extend(['--ssnv-contam-tolerance', str(cfg['ssnvContamTolerance'])])
    cmd.extend(['--indel-contam-tolerance', str(cfg['indelContamTolerance'])])
    if cfg.get('isHighDepthFilter'):
        cmd.extend(['--strelka-max-depth-factor', str(cfg['depthFilterMultiple'])])
    if cfg.get('isEVS'):
        if cfg.get('snvScoringModelFile'):
            cmd.extend(['--somatic-snv-scoring-model-file', cfg['snvScoringModelFile']])
        if cfg.get('indelScoringModelFile'):
            cmd.extend(['--somatic-indel-scoring-model-file', cfg['indelScoringModelFile']])
    if cfg.get('isReportEVSFeatures'):
        cmd.append('--report-evs-features')
    for bam in (cfg.get('normalBamList') or []):
        cmd.extend(['--normal-align-file', bam])
    for bam in (cfg.get('tumorBamList') or []):
        cmd.extend(['--tumor-align-file', bam])
    if cfg.get('isOutputCallableRegions'):
        cmd.extend(['--somatic-callable-regions-file', str(regions_dir / 'somatic.callable.regions.bed')])
    if cfg.get('callRegionsBed'):
        cmd.extend(['--call-regions-bed', cfg['callRegionsBed']])
    for vcf in (cfg.get('indelCandidatesList') or []):
        cmd.extend(['--candidate-indel-input-vcf', vcf])
    for vcf in (cfg.get('forcedGTList') or []):
        cmd.extend(['--force-output-vcf', vcf])
    for vcf in (cfg.get('noiseVcfList') or []):
        cmd.extend(['--noise-vcf', vcf])
    if cfg.get('extraVariantCallerArguments'):
        cmd.extend(cfg['extraVariantCallerArguments'].strip().split())
    #3. 완성된 명령어 리스트를 반환함.
    return cmd
# pdata['cmd'] = build_somatic_engine_cmd_v01(indata['cfg'], pdata['paths'], pdata['limits'])


def verify_expected_outputs_v01(cfg):
    """모드별 필수 결과 파일(.vcf.gz, .tbi, runStats) 존재 및 크기를 검증함."""
    #1. 모드에 따른 필수 산출물 경로 목록을 만듦.
    run_dir = Path(cfg['runDir'])
    var_dir = run_dir / 'results' / 'variants'
    stats_dir = run_dir / 'results' / 'stats'
    required = [stats_dir / 'runStats.tsv', stats_dir / 'runStats.xml']
    if cfg['mode'] == 'germline':
        required.extend([var_dir / 'variants.vcf.gz', var_dir / 'variants.vcf.gz.tbi'])
        for i in range(len(cfg['bamList'])):
            required.extend([var_dir / f'genome.S{i + 1}.vcf.gz', var_dir / f'genome.S{i + 1}.vcf.gz.tbi'])
    else:
        required.extend([var_dir / 'somatic.snvs.vcf.gz', var_dir / 'somatic.snvs.vcf.gz.tbi', var_dir / 'somatic.indels.vcf.gz', var_dir / 'somatic.indels.vcf.gz.tbi'])
        if cfg.get('isOutputCallableRegions'):
            reg_dir = run_dir / 'results' / 'regions'
            required.extend([reg_dir / 'somatic.callable.regions.bed.gz', reg_dir / 'somatic.callable.regions.bed.gz.tbi'])
    #2. 모든 파일이 존재하고 비어 있지 않은지 확인함.
    missing = [str(p) for p in required if not (p.is_file() and p.stat().st_size > 0)]
    if missing:
        raise RuntimeError(f"Expected output files missing or empty: {missing}")
    #3. 검증 통과 시 True를 반환함.
    return True
# pdata['verified'] = verify_expected_outputs_v01(indata['cfg'])


def cleanup_run_dir_v01(run_dir, retain_temp=False):
    """성공 검증 후 workspace/, runWorkflow.py, 설정 pickle, workflow.*.txt를 삭제함."""
    #1. 보존 옵션이 켜져 있으면 아무것도 지우지 않음.
    if retain_temp:
        return []
    #2. 중간 디렉터리와 워크플로 제어 파일만 안전하게 삭제함.
    root = Path(run_dir)
    removed = []
    targets = [root / 'workspace', root / 'runWorkflow.py', root / 'runWorkflow.py.config.pickle']
    targets.extend(sorted(root.glob('workflow.*.txt')))
    for target in targets:
        if target.is_dir():
            shutil.rmtree(str(target))
            removed.append(str(target))
        elif target.is_file() or target.is_symlink():
            target.unlink()
            removed.append(str(target))
    #3. 삭제된 경로 목록을 반환함.
    return removed
# pdata['removed'] = cleanup_run_dir_v01('/path/to/runDir', False)


def execute_fast_strelka_v01(cfg, paths, jobs=None, mem_gb=None, cpu_percent=None, mem_percent=None, simd=None, retain_temp=None, dry_run=False, quiet=False, verbose=False):
    """설정을 받아 fast-strelka2-engine 워크플로를 실행·검증·정리하고 종료 코드를 반환함."""
    #1. 실행 디렉터리와 자원 한도를 준비함.
    run_dir = Path(cfg['runDir'])
    (run_dir / 'results' / 'variants').mkdir(parents=True, exist_ok=True)
    (run_dir / 'results' / 'stats').mkdir(parents=True, exist_ok=True)
    (run_dir / 'workspace').mkdir(parents=True, exist_ok=True)
    cfg_run = dict(cfg)
    if simd is not None:
        cfg_run['simd'] = simd
    eff_retain = cfg.get('isRetainTempFiles', False) if retain_temp is None else retain_temp
    eff_cp = cfg.get('cpuPercent', params['default-cpu-percent']) if cpu_percent is None else cpu_percent
    eff_mp = cfg.get('memPercent', params['default-mem-percent']) if mem_percent is None else mem_percent
    res = detect_host_resources_v01()
    limits = compute_resource_limits_v01(res, jobs=jobs, mem_gb=mem_gb, cpu_percent=eff_cp, mem_percent=eff_mp)
    #2. WGS germline이면 동적 서열 오류율 추정을 먼저 실행함.
    error_models = None
    if cfg_run['mode'] == 'germline' and cfg_run.get('isEstimateSequenceError'):
        if dry_run:
            if not quiet:
                print('[dryRun] Would run WGS sequence error estimation.', flush=True)
        else:
            error_models = run_sequence_error_estimation_v01(cfg_run, paths, limits['jobs'], quiet=quiet)
    #3. 모드에 맞는 fast-strelka2-engine 명령어를 구성함.
    if cfg_run['mode'] == 'germline':
        cmd = build_germline_engine_cmd_v01(cfg_run, paths, limits, error_model_files=error_models, verbose=verbose)
    else:
        cmd = build_somatic_engine_cmd_v01(cfg_run, paths, limits, verbose=verbose)
    if dry_run:
        if not quiet:
            print('[dryRun] ' + ' '.join(cmd), flush=True)
        return 0
    #4. 엔진을 실행하고 성공 시 출력 검증 후 중간산출물을 삭제함.
    exit_path = run_dir / 'workflow.exitcode.txt'
    if not quiet:
        print(f"[fast-strelka2] Running {cfg_run['mode']} engine (jobs={limits['jobs']}, mem_gb={limits['mem_gb']}, simd={cfg_run.get('simd', 'auto')})...", flush=True)
    proc = subprocess.run(cmd, stdout=(subprocess.DEVNULL if quiet else None), stderr=(subprocess.PIPE if quiet else None), text=True)
    if proc.returncode != 0:
        exit_path.write_text(f'{proc.returncode}\n', encoding='utf-8')
        if quiet and proc.stderr:
            sys.stderr.write(proc.stderr)
        return proc.returncode
    verify_expected_outputs_v01(cfg_run)
    exit_path.write_text('0\n', encoding='utf-8')
    cleanup_run_dir_v01(run_dir, retain_temp=eff_retain)
    if not quiet:
        print(f"[fast-strelka2] Completed successfully: {run_dir / 'results' / 'variants'}", flush=True)
    #5. 정상 종료 코드를 반환함.
    return 0
# pdata['rc'] = execute_fast_strelka_v01(indata['cfg'], pdata['paths'])


def write_run_workflow_script_v01(cfg, lib_dir):
    """설정을 pickle로 저장하고 Strelka2 호환 Python 3 runWorkflow.py를 생성함."""
    #1. 실행 디렉터리와 설정 pickle 파일 경로를 준비함.
    run_dir = Path(cfg['runDir'])
    run_dir.mkdir(parents=True, exist_ok=True)
    script_path = run_dir / params['workflow-script-name']
    pickle_path = run_dir / (params['workflow-script-name'] + '.config.pickle')
    if script_path.exists():
        raise FileExistsError(f"Run directory already contains workflow script file '{script_path}'. Each analysis must be configured in a separate directory.")
    with pickle_path.open('wb') as pf:
        pickle.dump(cfg, pf, protocol=pickle.HIGHEST_PROTOCOL)
    #2. Strelka2 runWorkflow.py 옵션을 모두 지원하는 Python 3 실행 스크립트를 기록함.
    content = f"""#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import argparse
import os
from pathlib import Path
import pickle
import sys
sys.path.insert(0, {repr(str(lib_dir))})
import fast_strelka_common as fsc
def main():
    parser = argparse.ArgumentParser(description='fast_strelka2 workflow runner (Strelka2 v2.9.10 compatible)')
    parser.add_argument('-m', '--mode', choices=['local', 'sge'], required=True, help='select run mode (local|sge)')
    parser.add_argument('-q', '--queue', default=None, help='scheduler queue name (ignored in local fast engine)')
    parser.add_argument('-j', '--jobs', default=None, help='number of threads or unlimited')
    parser.add_argument('-g', '--memGb', default=None, help='memory limit in GB or unlimited')
    parser.add_argument('-d', '--dryRun', action='store_true', default=False, help='print command without running')
    parser.add_argument('--quiet', action='store_true', default=False, help='suppress stdout logging')
    parser.add_argument('-e', '--mailTo', action='append', default=None, help='accepted for Strelka2 CLI compatibility')
    parser.add_argument('--rescore', action='store_true', default=False, help='accepted for Strelka2 CLI compatibility')
    parser.add_argument('--maxTaskRuntime', default=None, help='accepted for Strelka2 CLI compatibility')
    parser.add_argument('--cpu-percent', dest='cpu_percent', type=float, default=None, help='max CPU percent (default from configure)')
    parser.add_argument('--mem-percent', dest='mem_percent', type=float, default=None, help='max RAM percent (default from configure)')
    parser.add_argument('--simd', choices=['auto', 'scalar', 'sse42', 'avx2', 'avx512'], default=None, help='override SIMD backend')
    parser.add_argument('--retainTempFiles', action='store_true', default=None, help='retain workspace and workflow control files')
    parser.add_argument('--verbose', action='store_true', default=False, help='emit timing diagnostics')
    parser.add_argument('--version', action='version', version='2.9.10')
    args = parser.parse_args()
    cfg_path = Path(__file__).resolve().parent / 'runWorkflow.py.config.pickle'
    with cfg_path.open('rb') as cf:
        cfg = pickle.load(cf)
    paths = fsc.get_install_paths_v01(os.path.join({repr(str(Path(lib_dir).parents[1]))}, 'bin', 'fast-strelka2'))
    rc = fsc.execute_fast_strelka_v01(cfg, paths, jobs=args.jobs, mem_gb=args.memGb, cpu_percent=args.cpu_percent, mem_percent=args.mem_percent, simd=args.simd, retain_temp=args.retainTempFiles, dry_run=args.dryRun, quiet=args.quiet, verbose=args.verbose)
    raise SystemExit(rc)
if __name__ == '__main__':
    main()
"""
    with script_path.open('w', encoding='utf-8') as sf:
        sf.write(content)
    mode = script_path.stat().st_mode
    script_path.chmod(mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    #3. 생성된 실행 스크립트 경로를 반환함.
    return str(script_path)
# pdata['workflow_script'] = write_run_workflow_script_v01(indata['cfg'], '/opt/fast-strelka2/lib/python')
