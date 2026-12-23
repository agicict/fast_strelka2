#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# fast_strelka2 - Copyright (c) 2026 fast_strelka2 contributors
# SPDX-License-Identifier: GPL-3.0-or-later
"""
Strelka2 v2.9.10 호환 Germline 워크플로 설정 스크립트 (Python 3).

- 기존 configureStrelkaGermlineWorkflow.py의 모든 옵션을 동일 이름으로 제공함.
- 실행 시 fast-strelka2-engine을 호출하는 Python 3 runWorkflow.py를 생성함.

[실행 환경에서 확인한 버전]
- python: 3.10+ (표준 라이브러리만 사용)
- fast-strelka2-engine: 2.9.10
- Strelka2 호환 기준: 2.9.10
"""
import argparse
import os
from pathlib import Path
import sys

SCRIPT_DIR = Path(__file__).resolve().parent
LIB_DIR = SCRIPT_DIR.parent / 'lib' / 'python'
sys.path.insert(0, str(LIB_DIR))
import fast_strelka_common as fsc

params = {
    # 기본 워크플로 출력 폴더 이름.
    'default-run-dir': 'StrelkaGermlineWorkflow',
    # 기본 INI 섹션 이름.
    'ini-section': 'StrelkaGermline',
    # 호환 버전 문자열.
    'version': '2.9.10',
}

indata = {}
pdata = {}


def parse_args_v01(argv=None):
    """명령줄 인자를 파싱해 argparse Namespace를 반환함."""
    #1. Strelka2 v2.9.10 및 fast_strelka2 확장 옵션을 등록함.
    parser = argparse.ArgumentParser(description='Version: 2.9.10\nConfigure fast_strelka2 germline small variant calling workflow.', formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--version', action='version', version=params['version'])
    parser.add_argument('--config', dest='userConfigPath', default=None, metavar='FILE', help='provide a configuration file to override defaults in global config file')
    parser.add_argument('--allHelp', dest='isAllHelp', action='store_true', default=False, help='show all extended/hidden options')
    wf = parser.add_argument_group('Workflow options')
    wf.add_argument('--bam', dest='bamList', action='append', metavar='FILE', default=None, help='Sample BAM or CRAM file (may be specified more than once)')
    wf.add_argument('--referenceFasta', dest='referenceFasta', metavar='FILE', default=None, help='samtools-indexed reference fasta file [required]')
    wf.add_argument('--ploidy', dest='ploidyFilename', metavar='FILE', default=None, help='Tabix-indexed ploidy VCF file')
    wf.add_argument('--noCompress', dest='noCompressBed', metavar='FILE', default=None, help='Tabix-indexed BED of regions excluded from gVCF compression')
    wf.add_argument('--callContinuousVf', dest='callContinuousVf', action='append', metavar='CHROM', default=None, help='Call variants on CHROM without ploidy prior')
    wf.add_argument('--rna', dest='isRNA', action='store_true', default=False, help='Set options for RNA-Seq input')
    wf.add_argument('--exome', '--targeted', dest='isExome', action='store_true', default=False, help='Set options for exome or targeted input')
    wf.add_argument('--indelCandidates', dest='indelCandidatesList', action='append', metavar='FILE', default=None, help='Tabix-indexed candidate indel VCF file')
    wf.add_argument('--forcedGT', dest='forcedGTList', action='append', metavar='FILE', default=None, help='Tabix-indexed forced genotype VCF file')
    wf.add_argument('--callRegions', dest='callRegionsBed', metavar='FILE', default=None, help='Tabix-indexed BED file of call regions')
    wf.add_argument('--runDir', dest='runDir', metavar='DIR', default=params['default-run-dir'], help='Workflow output directory')
    ext = parser.add_argument_group('Extended options')
    ext.add_argument('--scanSizeMb', dest='scanSizeMb', type=int, metavar='INT', default=12, help='Maximum segment size in Mb (default: 12)')
    ext.add_argument('--region', dest='regionStrList', action='append', metavar='REGION', default=None, help='Limit analysis to genomic region(s)')
    ext.add_argument('--callMemMb', dest='callMemMbOverride', type=int, metavar='INT', default=None, help='Accepted for compatibility')
    ext.add_argument('--retainTempFiles', dest='isRetainTempFiles', action='store_true', default=False, help='Keep workspace and workflow control files after success')
    ext.add_argument('--disableEVS', dest='isEVS', action='store_false', default=True, help='Disable empirical variant scoring (EVS)')
    ext.add_argument('--reportEVSFeatures', dest='isReportEVSFeatures', action='store_true', default=False, help='Report all EVS features in VCF output')
    ext.add_argument('--snvScoringModelFile', dest='snvScoringModelFile', metavar='FILE', default=None, help='Custom SNV scoring model JSON')
    ext.add_argument('--indelScoringModelFile', dest='indelScoringModelFile', metavar='FILE', default=None, help='Custom indel scoring model JSON')
    ext.add_argument('--disableSequenceErrorEstimation', dest='isEstimateSequenceError', action='store_false', default=True, help='Disable dynamic WGS sequence error estimation')
    ext.add_argument('--useAllDataForSequenceErrorEstimation', dest='isErrorEstimationFromAllData', action='store_true', default=False, help='Use all data for WGS sequence error estimation')
    ext.add_argument('--cpu-percent', dest='cpuPercent', type=float, default=fsc.params['default-cpu-percent'], help='Default max CPU percent (default: 100)')
    ext.add_argument('--mem-percent', dest='memPercent', type=float, default=fsc.params['default-mem-percent'], help='Default max RAM percent (default: 80)')
    ext.add_argument('--simd', dest='simd', choices=['auto', 'scalar', 'sse42', 'avx2', 'avx512'], default=fsc.params['default-simd'], help='SIMD kernel backend (default: auto)')
    #2. 인자가 없으면 도움말을 표시함.
    raw = sys.argv[1:] if argv is None else argv
    if not raw:
        parser.print_help()
        raise SystemExit(2)
    args = parser.parse_args(raw)
    if args.isAllHelp:
        parser.print_help()
        raise SystemExit(2)
    #3. 파싱 결과를 반환함.
    return args
# indata['args'] = parse_args_v01()


def build_config_v01(args, paths):
    """Namespace와 설치 경로를 받아 검증된 Germline 설정 사전을 반환함."""
    #1. 기본 INI 및 사용자 --config INI 설정을 병합함.
    global_ini = Path(__file__).resolve().with_name('configureStrelkaGermlineWorkflow.py.ini')
    ini = fsc.load_ini_section_v01(global_ini, params['ini-section'])
    if args.userConfigPath:
        if not Path(args.userConfigPath).is_file():
            raise FileNotFoundError(f"Can't find config file: '{args.userConfigPath}'")
        ini.update(fsc.load_ini_section_v01(args.userConfigPath, params['ini-section']))
    #2. 필수 입력(BAM, 참조 FASTA) 및 보조 탭익스 파일을 검증함.
    if not args.bamList:
        raise ValueError('No input sample alignment files specified (--bam).')
    if not args.referenceFasta:
        raise ValueError('No reference fasta file specified (--referenceFasta).')
    ref_fasta = str(Path(args.referenceFasta).expanduser().resolve())
    ref_order, ref_sizes = fsc.read_fai_contigs_v01(ref_fasta)
    bams = [fsc.check_alignment_file_v01(b, 'input') for b in args.bamList]
    fsc.validate_bam_ref_contigs_v01(bams, ref_order, ref_sizes)
    ploidy = fsc.check_tabix_file_v01(args.ploidyFilename, 'ploidy file')
    nocomp = fsc.check_tabix_file_v01(args.noCompressBed, 'no-compress bed')
    call_reg = fsc.check_tabix_file_v01(args.callRegionsBed, 'call-regions bed')
    indel_cands = [fsc.check_tabix_file_v01(v, 'candidate indel vcf') for v in (args.indelCandidatesList or [])]
    forced_gt = [fsc.check_tabix_file_v01(v, 'forced genotype vcf') for v in (args.forcedGTList or [])]
    regions = fsc.expand_regions_v01(args.regionStrList)
    fsc.validate_region_chroms_v01(regions, ref_sizes)
    #3. 모드별(RNA/Exome/WGS) 기본 모델과 필터 스위치를 결정함.
    is_rna = bool(args.isRNA)
    is_exome = bool(args.isExome)
    is_evs = bool(args.isEVS) and (not is_exome)
    is_high_depth = not (is_exome or is_rna)
    is_err_est = bool(args.isEstimateSequenceError) and (not is_exome) and (not is_rna)
    if is_err_est and not fsc.check_error_est_feasible_v01(ref_sizes):
        sys.stderr.write('WARNING: Cannot estimate sequence errors from data due to small or overly fragmented reference sequence. Sequence error estimation disabled.\n')
        is_err_est = False
    snv_model = args.snvScoringModelFile or (paths['rna_snv_model'] if is_rna else paths['germline_snv_model'])
    indel_model = args.indelScoringModelFile or (paths['rna_indel_model'] if is_rna else paths['germline_indel_model'])
    #4. 통합 설정 사전을 반환함.
    return {
        'mode': 'germline',
        'runDir': str(Path(args.runDir).expanduser().resolve()),
        'referenceFasta': ref_fasta,
        'bamList': bams,
        'ploidyFilename': ploidy,
        'noCompressBed': nocomp,
        'callContinuousVf': list(args.callContinuousVf or []),
        'callRegionsBed': call_reg,
        'indelCandidatesList': indel_cands,
        'forcedGTList': forced_gt,
        'expandedRegions': regions,
        'isRNA': is_rna,
        'isExome': is_exome,
        'isEVS': is_evs,
        'isHighDepthFilter': is_high_depth,
        'isEstimateSequenceError': is_err_est,
        'isErrorEstimationFromAllData': bool(args.isErrorEstimationFromAllData),
        'isReportEVSFeatures': bool(args.isReportEVSFeatures),
        'isRetainTempFiles': bool(args.isRetainTempFiles),
        'scanSizeMb': int(args.scanSizeMb),
        'maxIndelSize': int(ini.get('maxIndelSize', 49)),
        'minMapq': int(ini.get('minMapq', 20)),
        'extraVariantCallerArguments': ini.get('extraVariantCallerArguments', ''),
        'snvScoringModelFile': str(Path(snv_model).resolve()) if snv_model else None,
        'indelScoringModelFile': str(Path(indel_model).resolve()) if indel_model else None,
        'thetaParamFile': paths['theta_file'],
        'indelErrorRateDefault': paths['indel_error_default'],
        'cpuPercent': float(args.cpuPercent),
        'memPercent': float(args.memPercent),
        'simd': args.simd,
        'configCmdlineStr': ' '.join(sys.argv),
    }
# pdata['cfg'] = build_config_v01(indata['args'], pdata['paths'])


def main_v01():
    """설정을 검증하고 runWorkflow.py를 생성한 뒤 종료 코드를 반환함."""
    #1. 인자 파싱 및 설정 검증을 수행함.
    indata['args'] = parse_args_v01()
    pdata['paths'] = fsc.get_install_paths_v01(__file__)
    pdata['cfg'] = build_config_v01(indata['args'], pdata['paths'])
    #2. runWorkflow.py 스크립트를 생성하고 안내 메시지를 출력함.
    pdata['workflow'] = fsc.write_run_workflow_script_v01(pdata['cfg'], str(LIB_DIR))
    sys.stdout.write(f"\nSuccessfully created workflow run script.\nTo execute the workflow, run the following script and set appropriate options:\n\n{pdata['workflow']}\n")
    return 0
# pdata['exit_code'] = main_v01()


if __name__ == '__main__':
    try:
        raise SystemExit(main_v01())
    except (OSError, ValueError, FileExistsError, FileNotFoundError) as exc:
        sys.stderr.write(f'ERROR: {exc}\n')
        raise SystemExit(2)
