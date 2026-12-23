#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# fast_strelka2 - Copyright (c) 2026 fast_strelka2 contributors
# SPDX-License-Identifier: GPL-3.0-or-later
"""
Strelka2 v2.9.10 호환 Somatic 워크플로 설정 스크립트 (Python 3).

- 기존 configureStrelkaSomaticWorkflow.py의 모든 옵션을 동일 이름으로 제공함.
- 실행 시 fast-strelka2-engine을 호출하는 Python 3 runWorkflow.py를 생성함.

[실행 환경에서 확인한 버전]
- python: 3.10+ (표준 라이브러리만 사용)
- fast-strelka2-engine: 2.9.10
- Strelka2 호환 기준: 2.9.10
"""
import argparse
from pathlib import Path
import sys

SCRIPT_DIR = Path(__file__).resolve().parent
LIB_DIR = SCRIPT_DIR.parent / 'lib' / 'python'
sys.path.insert(0, str(LIB_DIR))
import fast_strelka_common as fsc

params = {
    # 기본 워크플로 출력 폴더 이름.
    'default-run-dir': 'StrelkaSomaticWorkflow',
    # 기본 INI 섹션 이름.
    'ini-section': 'StrelkaSomatic',
    # 호환 버전 문자열.
    'version': '2.9.10',
}

indata = {}
pdata = {}


def parse_args_v01(argv=None):
    """명령줄 인자를 파싱해 argparse Namespace를 반환함."""
    #1. Strelka2 v2.9.10 및 fast_strelka2 확장 옵션을 등록함.
    parser = argparse.ArgumentParser(description='Version: 2.9.10\nConfigure fast_strelka2 somatic small variant calling workflow.', formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--version', action='version', version=params['version'])
    parser.add_argument('--config', dest='userConfigPath', default=None, metavar='FILE', help='provide a configuration file to override defaults in global config file')
    parser.add_argument('--allHelp', dest='isAllHelp', action='store_true', default=False, help='show all extended/hidden options')
    wf = parser.add_argument_group('Workflow options')
    wf.add_argument('--normalBam', dest='normalBamList', action='append', metavar='FILE', default=None, help='Normal sample BAM or CRAM file')
    wf.add_argument('--tumorBam', '--tumourBam', dest='tumorBamList', action='append', metavar='FILE', default=None, help='Tumor sample BAM or CRAM file [required]')
    wf.add_argument('--referenceFasta', dest='referenceFasta', metavar='FILE', default=None, help='samtools-indexed reference fasta file [required]')
    wf.add_argument('--outputCallableRegions', dest='isOutputCallableRegions', action='store_true', default=False, help='Output BED file describing somatic callable regions')
    wf.add_argument('--exome', '--targeted', dest='isExome', action='store_true', default=False, help='Set options for exome or targeted input')
    wf.add_argument('--indelCandidates', dest='indelCandidatesList', action='append', metavar='FILE', default=None, help='Tabix-indexed candidate indel VCF file')
    wf.add_argument('--forcedGT', dest='forcedGTList', action='append', metavar='FILE', default=None, help='Tabix-indexed forced genotype VCF file')
    wf.add_argument('--callRegions', dest='callRegionsBed', metavar='FILE', default=None, help='Tabix-indexed BED file of call regions')
    wf.add_argument('--runDir', dest='runDir', metavar='DIR', default=params['default-run-dir'], help='Workflow output directory')
    ext = parser.add_argument_group('Extended options')
    ext.add_argument('--noiseVcf', dest='noiseVcfList', action='append', metavar='FILE', default=None, help='Noise VCF file (may be specified multiple times)')
    ext.add_argument('--scanSizeMb', dest='scanSizeMb', type=int, metavar='INT', default=12, help='Maximum segment size in Mb (default: 12)')
    ext.add_argument('--region', dest='regionStrList', action='append', metavar='REGION', default=None, help='Limit analysis to genomic region(s)')
    ext.add_argument('--callMemMb', dest='callMemMbOverride', type=int, metavar='INT', default=None, help='Accepted for compatibility')
    ext.add_argument('--retainTempFiles', dest='isRetainTempFiles', action='store_true', default=False, help='Keep workspace and workflow control files after success')
    ext.add_argument('--disableEVS', dest='isEVS', action='store_false', default=True, help='Disable empirical variant scoring (EVS)')
    ext.add_argument('--reportEVSFeatures', dest='isReportEVSFeatures', action='store_true', default=False, help='Report all EVS features in VCF output')
    ext.add_argument('--snvScoringModelFile', dest='snvScoringModelFile', metavar='FILE', default=None, help='Custom somatic SNV scoring model JSON')
    ext.add_argument('--indelScoringModelFile', dest='indelScoringModelFile', metavar='FILE', default=None, help='Custom somatic indel scoring model JSON')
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
    """Namespace와 설치 경로를 받아 검증된 Somatic 설정 사전을 반환함."""
    #1. 기본 INI 및 사용자 --config INI 설정을 병합함.
    global_ini = Path(__file__).resolve().with_name('configureStrelkaSomaticWorkflow.py.ini')
    ini = fsc.load_ini_section_v01(global_ini, params['ini-section'])
    if args.userConfigPath:
        if not Path(args.userConfigPath).is_file():
            raise FileNotFoundError(f"Can't find config file: '{args.userConfigPath}'")
        ini.update(fsc.load_ini_section_v01(args.userConfigPath, params['ini-section']))
    #2. 필수 입력(tumor BAM, 참조 FASTA) 및 선택 입력(normal BAM, 탭익스 파일)을 검증함.
    if not args.tumorBamList:
        raise ValueError('No tumor sample BAM/CRAM files specified (--tumorBam).')
    if len(args.tumorBamList) > 1:
        raise ValueError('More than one tumor sample BAM/CRAM files specified.')
    if args.normalBamList and len(args.normalBamList) > 1:
        raise ValueError('More than one normal sample BAM/CRAM files specified.')
    if not args.referenceFasta:
        raise ValueError('No reference fasta file specified (--referenceFasta).')
    ref_fasta = str(Path(args.referenceFasta).expanduser().resolve())
    ref_order, ref_sizes = fsc.read_fai_contigs_v01(ref_fasta)
    normal_bams = [fsc.check_alignment_file_v01(b, 'normal') for b in (args.normalBamList or [])]
    tumor_bams = [fsc.check_alignment_file_v01(b, 'tumor') for b in args.tumorBamList]
    fsc.validate_bam_ref_contigs_v01(normal_bams + tumor_bams, ref_order, ref_sizes)
    call_reg = fsc.check_tabix_file_v01(args.callRegionsBed, 'call-regions bed')
    indel_cands = [fsc.check_tabix_file_v01(v, 'candidate indel vcf') for v in (args.indelCandidatesList or [])]
    forced_gt = [fsc.check_tabix_file_v01(v, 'forced genotype vcf') for v in (args.forcedGTList or [])]
    noise_vcfs = [fsc.check_tabix_file_v01(v, 'noise vcf') for v in (args.noiseVcfList or [])]
    regions = fsc.expand_regions_v01(args.regionStrList)
    fsc.validate_region_chroms_v01(regions, ref_sizes)
    #3. 모델 경로와 INI 기본 파라미터를 확정함.
    is_exome = bool(args.isExome)
    snv_model = args.snvScoringModelFile or paths['somatic_snv_model']
    indel_model = args.indelScoringModelFile or paths['somatic_indel_model']
    #4. 통합 설정 사전을 반환함.
    return {
        'mode': 'somatic',
        'runDir': str(Path(args.runDir).expanduser().resolve()),
        'referenceFasta': ref_fasta,
        'normalBamList': normal_bams,
        'tumorBamList': tumor_bams,
        'callRegionsBed': call_reg,
        'indelCandidatesList': indel_cands,
        'forcedGTList': forced_gt,
        'noiseVcfList': noise_vcfs,
        'expandedRegions': regions,
        'isExome': is_exome,
        'isEVS': bool(args.isEVS),
        'isHighDepthFilter': not is_exome,
        'isOutputCallableRegions': bool(args.isOutputCallableRegions),
        'isReportEVSFeatures': bool(args.isReportEVSFeatures),
        'isRetainTempFiles': bool(args.isRetainTempFiles),
        'scanSizeMb': int(args.scanSizeMb),
        'maxIndelSize': int(ini.get('maxIndelSize', 49)),
        'depthFilterMultiple': ini.get('depthFilterMultiple', '3.0'),
        'snvMaxFilteredBasecallFrac': ini.get('snvMaxFilteredBasecallFrac', '0.4'),
        'snvMaxSpanningDeletionFrac': ini.get('snvMaxSpanningDeletionFrac', '0.75'),
        'indelMaxWindowFilteredBasecallFrac': ini.get('indelMaxWindowFilteredBasecallFrac', '0.3'),
        'ssnvPrior': ini.get('ssnvPrior', '0.0001'),
        'sindelPrior': ini.get('sindelPrior', '0.000001'),
        'ssnvNoise': ini.get('ssnvNoise', '0.0000000005'),
        'sindelNoiseFactor': ini.get('sindelNoiseFactor', '2.2'),
        'ssnvNoiseStrandBiasFrac': ini.get('ssnvNoiseStrandBiasFrac', '0.0'),
        'minTier1Mapq': int(ini.get('minTier1Mapq', 20)),
        'minTier2Mapq': int(ini.get('minTier2Mapq', 0)),
        'ssnvQuality_LowerBound': ini.get('ssnvQuality_LowerBound', '15'),
        'sindelQuality_LowerBound': ini.get('sindelQuality_LowerBound', '40'),
        'ssnvContamTolerance': ini.get('ssnvContamTolerance', '0.15'),
        'indelContamTolerance': ini.get('indelContamTolerance', '0.15'),
        'extraVariantCallerArguments': ini.get('extraVariantCallerArguments', ''),
        'snvScoringModelFile': str(Path(snv_model).resolve()) if snv_model else None,
        'indelScoringModelFile': str(Path(indel_model).resolve()) if indel_model else None,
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
