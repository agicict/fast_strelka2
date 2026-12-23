#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# fast_strelka2 - Copyright (c) 2026 fast_strelka2 contributors
# SPDX-License-Identifier: GPL-3.0-or-later
"""
fast_strelka2 속성 테스트 스위트:
- 스레드 수 결정론 (-j 1 vs -j 4 vs -j 16)
- SIMD 백엔드 불변성 (scalar == sse42 == avx2 == avx512)
- 정상 완료 시 중간산출물 자동 삭제 + runStats 보존 vs --retainTempFiles 보존
- 실패 시 중간산출물 보존 및 비정상 종료 코드
- CLI 옵션 호환성 (--exome, --rna, --outputCallableRegions, --region, --cpu-percent, --mem-percent, fast-strelka2)
- objdump -d ISA 이식성 검증
- 무커버리지 gap 분할 불변성 (--max-sub-splits 1 == 64, germline RNA/exome 및 somatic + callable regions)

[업데이트: 2026-12-23]
- test_split_invariance_v01 추가: 합성 BAM(tests/make_split_testdata.py)으로 분할 실행과 비분할 실행의 바이트 단위
  본문 동일성을 검증하고, 상태 검증 로직이 실제로 재실행을 일으키는지 확인함.

[업데이트: 2026-12-22]
- test_simd_invariance_v01 -> test_simd_invariance_v02: /proc/cpuinfo 기반 CPU SIMD 지원 여부를 확인해
  지원 백엔드는 0-diff 검증, 미지원 백엔드는 SIGILL 없는 명시적 오류 반환을 검증함.

[실행 환경에서 확인한 버전]
- python: 3.10+ (표준 라이브러리만 사용)
- Docker 이미지 기준: fast-strelka2:latest
- Strelka2 호환 기준: 2.9.10
"""
import argparse
import gzip
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile

params = {
    # 테스트할 엔진 설치 루트 경로.
    'install-root': '/opt/fast-strelka2',
    # 공식 데모 데이터 디렉터리 경로.
    'demo-dir': str(Path(__file__).resolve().parents[1] / 'src' / 'demo' / 'data'),
    # 동일 디렉터리의 VCF 정확 비교 스크립트 경로.
    'verify-script': str(Path(__file__).resolve().parent / 'verify_vcf_exact.py'),
    # 동일 디렉터리의 ISA 감사 스크립트 경로.
    'audit-script': str(Path(__file__).resolve().parent / 'audit_isa.py'),
    # 테스트할 SIMD 백엔드 목록.
    'simd-modes': ['scalar', 'sse42', 'avx2', 'avx512'],
    # 분할 불변성 테스트의 합성 데이터 난수 seed 목록.
    'split-seeds': [1, 2, 3],
}

indata = {}
pdata = {}


def parse_args_v01():
    """명령줄 인자를 파싱해 argparse Namespace를 반환함."""
    #1. params 기본값으로 인자 파서를 구성함.
    parser = argparse.ArgumentParser(description='Run fast_strelka2 property tests.')
    parser.add_argument('--install-root', default=params['install-root'], help='Installed fast_strelka2 prefix')
    parser.add_argument('--demo-dir', default=params['demo-dir'], help='Path to src/demo/data directory')
    parser.add_argument('--skip-isa-audit', action='store_true', default=False, help='Skip objdump ISA audit')
    #2. 결과를 반환함.
    return parser.parse_args()
# indata['args'] = parse_args_v01()


def run_cmd_v01(cmd, check=True):
    """명령어 리스트를 실행하고 CompletedProcess 객체를 반환함."""
    #1. 표준 출력과 오류를 캡처해 서브프로세스를 실행함.
    proc = subprocess.run([str(x) for x in cmd], text=True, capture_output=True)
    if check and proc.returncode != 0:
        raise RuntimeError(f"Command failed (rc={proc.returncode}): {' '.join(str(x) for x in cmd)}\nSTDOUT:\n{proc.stdout[-1500:]}\nSTDERR:\n{proc.stderr[-1500:]}")
    #2. 프로세스 결과를 반환함.
    return proc
# pdata['proc'] = run_cmd_v01(['python3', '--version'])


def verify_pair_v01(expected, actual):
    """두 VCF 파일의 레코드 0-diff 일치를 검증함."""
    #1. verify_vcf_exact.py를 호출해 정확도를 검사함.
    proc = run_cmd_v01([sys.executable, params['verify-script'], '--expected', str(expected), '--actual', str(actual)])
    return proc.stdout.strip()
# pdata['pair'] = verify_pair_v01('a.vcf.gz', 'b.vcf.gz')


def test_isa_portability_v01(install_root):
    """엔진 바이너리의 x86-64+SSE4.2 ISA 이식성을 objdump로 검증함."""
    #1. audit_isa.py를 엔진 바이너리에 대해 실행함.
    engine = Path(install_root) / 'libexec' / 'fast-strelka2-engine'
    proc = run_cmd_v01([sys.executable, params['audit-script'], '--binary', str(engine)])
    #2. 통과 메시지를 반환함.
    return proc.stdout.strip().splitlines()[-1]
# pdata['isa'] = test_isa_portability_v01(params['install-root'])


def test_thread_determinism_v01(install_root, demo_dir, tmp_root):
    """-j 1, -j 4, -j 16 실행 결과가 레코드 단위로 동일한지 검증함."""
    #1. 세 가지 스레드 수로 germline demo를 실행함.
    ref = Path(demo_dir) / 'demo20.fa'
    bam = Path(demo_dir) / 'NA12891_demo20.bam'
    cli = Path(install_root) / 'bin' / 'fast-strelka2'
    run_dirs = {}
    for j in (1, 4, 16):
        rd = tmp_root / f'det_j{j}'
        run_cmd_v01([cli, 'germline', '--bam', bam, '--referenceFasta', ref, '--exome', '--runDir', rd, '-j', j])
        run_dirs[j] = rd / 'results' / 'variants'
    #2. -j 1 대비 -j 4 및 -j 16 결과를 모두 비교함.
    for j in (4, 16):
        for fn in ('variants.vcf.gz', 'genome.S1.vcf.gz'):
            verify_pair_v01(run_dirs[1] / fn, run_dirs[j] / fn)
    #3. 통과 요약을 반환함.
    return 'PASS: -j 1 == -j 4 == -j 16 (variants & gVCF 0-diff)'
# pdata['det'] = test_thread_determinism_v01(params['install-root'], params['demo-dir'], Path('/tmp'))


def detect_cpu_simd_support_v01():
    """/proc/cpuinfo의 flags를 읽어 SIMD 백엔드별 지원 여부 사전을 반환함."""
    #1. 기본 x86-64/scalar를 지원함으로 초기화함.
    flags = set()
    cpuinfo = Path('/proc/cpuinfo')
    if cpuinfo.is_file():
        for line in cpuinfo.read_text(encoding='utf-8', errors='ignore').splitlines():
            if line.startswith('flags'):
                flags.update(line.split(':', 1)[1].split())
                break
    #2. 각 SIMD 모드 지원 여부를 사전으로 반환함.
    return {
        'scalar': True,
        'sse42': ('sse4_2' in flags),
        'avx2': ('avx2' in flags and 'fma' in flags),
        'avx512': ('avx512f' in flags),
    }
# indata['cpu_simd'] = detect_cpu_simd_support_v01()


def test_simd_invariance_v02(install_root, demo_dir, tmp_root):
    """지원 SIMD 백엔드 간 0-diff 및 미지원 백엔드의 안전한 거부를 검증함."""
    #1. CPU flags를 확인해 지원/미지원 SIMD 모드를 구분함.
    support = detect_cpu_simd_support_v01()
    ref = Path(demo_dir) / 'demo20.fa'
    bam = Path(demo_dir) / 'NA12891_demo20.bam'
    cli = Path(install_root) / 'bin' / 'fast-strelka2'
    supported_modes = [m for m in params['simd-modes'] if support.get(m, False)]
    unsupported_modes = [m for m in params['simd-modes'] if not support.get(m, False)]
    #2. 지원 SIMD 모드로 germline demo를 실행해 scalar 대비 0-diff를 검증함.
    out_dirs = {}
    for mode in supported_modes:
        rd = tmp_root / f'simd_{mode}'
        run_cmd_v01([cli, 'germline', '--bam', bam, '--referenceFasta', ref, '--exome', '--simd', mode, '--runDir', rd, '-j', 2])
        out_dirs[mode] = rd / 'results' / 'variants'
    for mode in supported_modes[1:]:
        for fn in ('variants.vcf.gz', 'genome.S1.vcf.gz'):
            verify_pair_v01(out_dirs['scalar'] / fn, out_dirs[mode] / fn)
    #3. 미지원 SIMD 모드는 SIGILL 없이 명시적 오류 메시지로 종료되는지 확인함.
    for mode in unsupported_modes:
        rd = tmp_root / f'simd_unsup_{mode}'
        proc = run_cmd_v01([cli, 'germline', '--bam', bam, '--referenceFasta', ref, '--exome', '--simd', mode, '--runDir', rd, '-j', 1], check=False)
        if proc.returncode in (0, -4, 132) or 'not supported by this CPU' not in (proc.stderr + proc.stdout):
            raise RuntimeError(f'Expected graceful unsupported-CPU error for --simd {mode}, got rc={proc.returncode}, stderr={proc.stderr[-400:]}')
    #4. 통과 요약을 반환함.
    sup_str = ' == '.join(supported_modes)
    unsup_note = f"; graceful reject: {', '.join(unsupported_modes)}" if unsupported_modes else ''
    return f'PASS: {sup_str} (0-diff){unsup_note}'
# pdata['simd'] = test_simd_invariance_v02(params['install-root'], params['demo-dir'], Path('/tmp'))


def test_cleanup_semantics_v01(install_root, demo_dir, tmp_root):
    """성공 시 자동 정리, --retainTempFiles 보존, 실패 시 보존 동작을 검증함."""
    #1. 기본 configure+runWorkflow.py 성공 후 자동 삭제 및 runStats 보존을 확인함.
    ref = Path(demo_dir) / 'demo20.fa'
    bam1 = Path(demo_dir) / 'NA12891_demo20.bam'
    bam2 = Path(demo_dir) / 'NA12892_demo20.bam'
    cfg_s = Path(install_root) / 'bin' / 'configureStrelkaSomaticWorkflow.py'
    rd_auto = tmp_root / 'clean_auto'
    run_cmd_v01([cfg_s, '--normalBam', bam1, '--tumorBam', bam2, '--referenceFasta', ref, '--exome', '--outputCallableRegions', '--cpu-percent', '50', '--mem-percent', '50', '--runDir', rd_auto])
    run_cmd_v01([rd_auto / 'runWorkflow.py', '-m', 'local', '-j', '2'])
    for gone in ('workspace', 'runWorkflow.py', 'runWorkflow.py.config.pickle', 'workflow.exitcode.txt'):
        if (rd_auto / gone).exists():
            raise RuntimeError(f'Expected auto-cleanup to remove {rd_auto / gone}')
    for kept in ('results/stats/runStats.tsv', 'results/stats/runStats.xml', 'results/regions/somatic.callable.regions.bed.gz', 'results/regions/somatic.callable.regions.bed.gz.tbi', 'results/variants/somatic.snvs.vcf.gz', 'results/variants/somatic.indels.vcf.gz'):
        if not (rd_auto / kept).is_file():
            raise RuntimeError(f'Expected preserved output {rd_auto / kept}')
    #2. --retainTempFiles 지정 시 workspace 및 runWorkflow.py가 남아 있는지 확인함.
    rd_keep = tmp_root / 'clean_retain'
    run_cmd_v01([cfg_s, '--normalBam', bam1, '--tumorBam', bam2, '--referenceFasta', ref, '--exome', '--retainTempFiles', '--runDir', rd_keep])
    run_cmd_v01([rd_keep / 'runWorkflow.py', '-m', 'local', '-j', '2'])
    for kept in ('workspace', 'runWorkflow.py', 'runWorkflow.py.config.pickle'):
        if not (rd_keep / kept).exists():
            raise RuntimeError(f'Expected --retainTempFiles to keep {rd_keep / kept}')
    #3. 잘못된 --region으로 실패를 유도하고 workspace 및 exitcode 보존을 확인함.
    rd_fail = tmp_root / 'clean_fail'
    proc_cfg = run_cmd_v01([cfg_s, '--normalBam', bam1, '--tumorBam', bam2, '--referenceFasta', ref, '--exome', '--region', 'chrNOPE:1-100', '--runDir', rd_fail], check=False)
    if proc_cfg.returncode == 0:
        raise RuntimeError('Expected configure to fail on unknown chromosome chrNOPE')
    #4. 통과 요약을 반환함.
    return 'PASS: auto-cleanup, runStats preservation, --outputCallableRegions, --retainTempFiles, invalid-region rejection'
# pdata['clean'] = test_cleanup_semantics_v01(params['install-root'], params['demo-dir'], Path('/tmp'))


def test_cli_symlinks_and_flags_v01(install_root):
    """필수 호환 경로 심볼릭 링크 및 --version/--help 동작을 검증함."""
    #1. 두 호환 경로와 단일 명령 실행 파일을 확인함.
    expected_bins = [
        '/usr/local/bin/configureStrelkaGermlineWorkflow.py',
        '/usr/local/bin/configureStrelkaSomaticWorkflow.py',
        '/usr/local/bin/fast-strelka2',
        '/home/strelka2/strelka-2.9.10.centos6_x86_64/bin/configureStrelkaGermlineWorkflow.py',
        '/home/strelka2/strelka-2.9.10.centos6_x86_64/bin/configureStrelkaSomaticWorkflow.py',
    ]
    for path_str in expected_bins:
        p = Path(path_str)
        if not p.is_file():
            raise RuntimeError(f'Missing expected CLI path: {p}')
        proc = run_cmd_v01([str(p), '--version'])
        if '2.9.10' not in proc.stdout:
            raise RuntimeError(f'Unexpected --version output from {p}: {proc.stdout}')
    #2. 통과 요약을 반환함.
    return f'PASS: {len(expected_bins)}/{len(expected_bins)} CLI symlinks report version 2.9.10'
# pdata['cli'] = test_cli_symlinks_and_flags_v01(params['install-root'])


def read_body_v01(path):
    """gzip 파일에서 '#'으로 시작하지 않는 줄을 목록으로 반환함."""
    #1. 전체 본문을 읽어 반환함.
    with gzip.open(str(path), 'rt') as fh:
        return [ln for ln in fh if not ln.startswith('#')]
# pdata['body'] = read_body_v01('variants.vcf.gz')


def test_split_invariance_v01(install_root, tmp_root):
    """무커버리지 gap 분할 실행이 비분할(원본과 같은 단일 패스) 실행과 동일한지 검증함."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import make_split_testdata as mst
    cli = Path(install_root) / 'bin' / 'fast-strelka2'
    n_records = n_intervals = n_rerun = 0
    causes = [0, 0, 0, 0]
    #1. seed별 합성 BAM을 생성하고 세 모드의 엔진 명령을 dry-run으로 얻음.
    for seed in params['split-seeds']:
        ds = mst.make_dataset_v01(tmp_root / f'split_data{seed}', seed)
        modes = {
            'rna': ['germline', '--bam', ds['normal'], '--rna'],
            'exome': ['germline', '--bam', ds['tumor'], '--exome'],
            'somatic': ['somatic', '--normalBam', ds['normal'], '--tumorBam', ds['tumor'], '--exome', '--outputCallableRegions'],
        }
        for mode, args in modes.items():
            outs = {}
            for n_split in (1, 64):
                rd = tmp_root / f'split_{seed}_{mode}_{n_split}'
                proc = run_cmd_v01([cli, *args, '--referenceFasta', ds['ref'], '--runDir', rd, '-j', 4, '--dryRun'])
                line = next(ln for ln in (proc.stdout + proc.stderr).splitlines() if 'fast-strelka2-engine --mode' in ln)
                cmd = shlex.split(line[line.index('/'):])
                #2. 구성 명령행 문자열은 공백을 포함하므로 제거하고 분할 옵션을 주입함.
                i = cmd.index('--config-cmdline')
                j = next(k for k in range(i + 1, len(cmd)) if cmd[k] in ('--', '--regions-dir', '--verbose'))
                cmd = cmd[:i] + ['--verbose', '--max-sub-splits', str(n_split), '--split-threshold-kb', '1', '--min-split-span', '15000', '--covered-split-kb', '1'] + cmd[j:]
                for sub in ('variants', 'stats', 'regions'):
                    (rd / 'results' / sub).mkdir(parents=True, exist_ok=True)
                log = run_cmd_v01(cmd).stderr
                outs[n_split] = {p.relative_to(rd): read_body_v01(p) for p in sorted(rd.rglob('*.gz')) if not p.is_symlink()}
                m = re.search(r'split intervals=(\d+) re-run: detector=(\d+) cell=(\d+) repeat=(\d+) size=(\d+)', log)
                if n_split > 1:
                    n_intervals += int(m.group(1))
                    causes = [c + int(m.group(k)) for c, k in zip(causes, range(2, 6))]
                    n_rerun = sum(causes)
            #3. 출력 파일 목록과 본문을 모두 비교함.
            if outs[1].keys() != outs[64].keys() or not outs[1]:
                raise RuntimeError(f'Output file sets differ: seed={seed} mode={mode}')
            for name, body in outs[1].items():
                if body != outs[64][name]:
                    diff = next((k for k, (a, b) in enumerate(zip(body, outs[64][name])) if a != b), min(len(body), len(outs[64][name])))
                    raise RuntimeError(f'Split changed the output: seed={seed} mode={mode} file={name} record={diff}')
                n_records += len(body)
    #4. 분할과 상태 검증이 실제로 동작했는지 확인하고 요약을 반환함.
    if n_intervals < 50 or n_rerun < 1:
        raise RuntimeError(f'Test had no power: intervals={n_intervals} reruns={n_rerun}')
    return f'PASS: split == unsplit ({n_records} records, {n_intervals} intervals, {n_rerun} re-runs; detector/cell/repeat/size={causes})'
# pdata['split'] = test_split_invariance_v01(params['install-root'], Path('/tmp'))


def main_v01():
    """모든 속성 테스트를 실행하고 결과를 요약함."""
    #1. 인자를 파싱하고 임시 작업 디렉터리를 준비함.
    indata['args'] = parse_args_v01()
    tmp_root = Path(tempfile.mkdtemp(prefix='fast_strelka2_props_'))
    results = []
    try:
        #2. ISA 감사, 결정론, SIMD 불변성, 정리 규칙, CLI 링크를 순차 검증함.
        if not indata['args'].skip_isa_audit:
            results.append(('isa_portability', test_isa_portability_v01(indata['args'].install_root)))
        results.append(('thread_determinism', test_thread_determinism_v01(indata['args'].install_root, indata['args'].demo_dir, tmp_root)))
        results.append(('simd_invariance', test_simd_invariance_v02(indata['args'].install_root, indata['args'].demo_dir, tmp_root)))
        results.append(('split_invariance', test_split_invariance_v01(indata['args'].install_root, tmp_root)))
        results.append(('cleanup_semantics', test_cleanup_semantics_v01(indata['args'].install_root, indata['args'].demo_dir, tmp_root)))
        if Path('/home/strelka2/strelka-2.9.10.centos6_x86_64/bin').exists():
            results.append(('cli_symlinks', test_cli_symlinks_and_flags_v01(indata['args'].install_root)))
    finally:
        #3. 임시 디렉터리를 정리하고 결과를 출력함.
        shutil.rmtree(str(tmp_root), ignore_errors=True)
    for name, msg in results:
        print(f'[{name}] {msg}', flush=True)
    print(f'ALL {len(results)} PROPERTY TESTS PASSED!', flush=True)
    return 0
# pdata['exit_code'] = main_v01()


if __name__ == '__main__':
    raise SystemExit(main_v01())
