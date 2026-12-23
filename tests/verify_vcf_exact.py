#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# fast_strelka2 - Copyright (c) 2026 fast_strelka2 contributors
# SPDX-License-Identifier: GPL-3.0-or-later
"""
원본 Strelka2 v2.9.10과 fast-strelka2의 VCF/gVCF/BED 출력 동일성을 검증함.
실행환경에 따라 변하는 메타 헤더(##fileDate, ##startTime, ##cmdline, ##reference)를
제외한 모든 헤더 라인과 전체 데이터 레코드(CHROM~SAMPLE)가 완전히 일치해야 통과함.

[환경 버전]
- python: 3.x (표준 라이브러리만 사용)
"""
import argparse
import gzip
import json
import sys
from pathlib import Path

params = {
    # 비교에서 제외할 실행환경 가변 메타 헤더 접두어 목록.
    'ignored-header-prefixes': ('##fileDate=', '##startTime=', '##cmdline=', '##reference='),
    # 출력할 최대 불일치 예시 수.
    'max-mismatches': 10,
}

indata = {}
pdata = {}


def parse_args_v01():
    """명령줄 인자를 파싱하여 Namespace를 반환함."""
    #1. 기준 파일과 비교 대상 파일 인자를 정의함.
    parser = argparse.ArgumentParser(description='Strelka2 VCF/gVCF/BED 출력 동일성 검증 도구')
    parser.add_argument('--expected', type=Path, required=True, help='원본 Strelka2 결과 파일 (.gz 또는 평문)')
    parser.add_argument('--actual', type=Path, required=True, help='fast-strelka2 결과 파일 (.gz 또는 평문)')
    parser.add_argument('--kind', choices=('vcf', 'bed'), default='vcf', help='파일 형식 (vcf 또는 bed)')
    parser.add_argument('--ignore-source-version', action='store_true', help='##source_version= 헤더도 제외함')
    parser.add_argument('--json-out', type=Path, default=None, help='검증 결과를 저장할 JSON 경로')
    return parser.parse_args()
# indata['args'] = parse_args_v01()


def open_text_auto_v01(path):
    """파일 확장자에 따라 gzip 또는 일반 텍스트 읽기 핸들을 반환함."""
    #1. .gz/.bgz 확장자면 gzip 텍스트 모드로 열고, 아니면 일반 모드로 엶.
    if path.suffix in ('.gz', '.bgz'):
        return gzip.open(path, 'rt', encoding='utf-8', newline='')
    return path.open('rt', encoding='utf-8', newline='')
# indata['fh'] = open_text_auto_v01(Path('test.vcf.gz'))


def is_ignored_header_v01(line, prefixes):
    """헤더 행이 제외 대상 접두어에 해당하는지 불리언을 반환함."""
    #1. 제외할 메타 헤더 접두어와 일치하는지 확인함.
    return line.startswith(prefixes)
# pdata['ignored'] = is_ignored_header_v01('##fileDate=20261222\n', params['ignored-header-prefixes'])


def compare_files_v01(expected_path, actual_path, kind, ignore_source_version):
    """두 파일을 스트리밍 비교하고 상세 통계 사전을 반환함."""
    #1. 파일 존재 여부를 확인함.
    if not expected_path.is_file():
        raise FileNotFoundError(f'기준 파일이 없습니다: {expected_path}')
    if not actual_path.is_file():
        raise FileNotFoundError(f'비교 파일이 없습니다: {actual_path}')
    prefixes = params['ignored-header-prefixes']
    if ignore_source_version:
        prefixes = prefixes + ('##source_version=',)
    #2. 헤더를 필터링하며 레코드 단위로 비교함.
    stats = {
        'expected': str(expected_path),
        'actual': str(actual_path),
        'kind': kind,
        'expected_headers': 0,
        'actual_headers': 0,
        'expected_records': 0,
        'actual_records': 0,
        'header_mismatches': [],
        'record_mismatches': [],
        'pass': False,
    }
    with open_text_auto_v01(expected_path) as ef, open_text_auto_v01(actual_path) as af:
        exp_headers = []
        act_headers = []
        exp_first_rec = None
        act_first_rec = None
        if kind == 'vcf':
            for line in ef:
                if line.startswith('#'):
                    if not is_ignored_header_v01(line, prefixes):
                        exp_headers.append(line)
                else:
                    exp_first_rec = line
                    break
            for line in af:
                if line.startswith('#'):
                    if not is_ignored_header_v01(line, prefixes):
                        act_headers.append(line)
                else:
                    act_first_rec = line
                    break
        stats['expected_headers'] = len(exp_headers)
        stats['actual_headers'] = len(act_headers)
        if exp_headers != act_headers:
            for idx in range(max(len(exp_headers), len(act_headers))):
                el = exp_headers[idx].rstrip('\r\n') if idx < len(exp_headers) else '<EOF>'
                al = act_headers[idx].rstrip('\r\n') if idx < len(act_headers) else '<EOF>'
                if el != al and len(stats['header_mismatches']) < params['max-mismatches']:
                    stats['header_mismatches'].append({'index': idx, 'expected': el, 'actual': al})
        #3. 첫 번째 레코드부터 파일 끝까지 전수 비교함.
        exp_next = exp_first_rec if kind == 'vcf' else ef.readline()
        act_next = act_first_rec if kind == 'vcf' else af.readline()
        if exp_next == '':
            exp_next = None
        if act_next == '':
            act_next = None
        rec_idx = 0
        mismatch_count = 0
        while exp_next is not None or act_next is not None:
            if exp_next is not None:
                stats['expected_records'] += 1
            if act_next is not None:
                stats['actual_records'] += 1
            if exp_next != act_next:
                mismatch_count += 1
                if len(stats['record_mismatches']) < params['max-mismatches']:
                    stats['record_mismatches'].append({
                        'record_index': rec_idx,
                        'expected': (exp_next.rstrip('\r\n')[:240] if exp_next is not None else '<EOF>'),
                        'actual': (act_next.rstrip('\r\n')[:240] if act_next is not None else '<EOF>'),
                    })
            rec_idx += 1
            e_line = ef.readline()
            a_line = af.readline()
            exp_next = e_line if e_line != '' else None
            act_next = a_line if a_line != '' else None
        stats['total_record_mismatches'] = mismatch_count
    #4. 헤더와 전체 데이터 레코드가 모두 일치할 때만 pass로 판정함.
    stats['pass'] = (exp_headers == act_headers) and (stats['total_record_mismatches'] == 0)
    return stats
# pdata['result'] = compare_files_v01(Path('a.vcf.gz'), Path('b.vcf.gz'), 'vcf', False)


def main_v01():
    """검증을 실행하고 결과 요약 출력 후 일치 시 0, 불일치 시 1을 반환함."""
    #1. 인자를 파싱하고 파일 비교를 수행함.
    indata['args'] = parse_args_v01()
    args = indata['args']
    pdata['result'] = compare_files_v01(args.expected, args.actual, args.kind, args.ignore_source_version)
    res = pdata['result']
    #2. 필요 시 JSON 보고서를 저장하고 요약을 출력함.
    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(json.dumps(res, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    status = 'PASS' if res['pass'] else 'FAIL'
    print(f'[{status}] expected={res["expected"]} actual={res["actual"]} headers={res["expected_headers"]}/{res["actual_headers"]} records={res["expected_records"]}/{res["actual_records"]} mismatches={res["total_record_mismatches"]}', flush=True)
    for hm in res['header_mismatches']:
        print(f'  HEADER[{hm["index"]}] EXP: {hm["expected"]}', flush=True)
        print(f'  HEADER[{hm["index"]}] ACT: {hm["actual"]}', flush=True)
    for rm in res['record_mismatches']:
        print(f'  REC[{rm["record_index"]}] EXP: {rm["expected"]}', flush=True)
        print(f'  REC[{rm["record_index"]}] ACT: {rm["actual"]}', flush=True)
    return 0 if res['pass'] else 1
# pdata['exit'] = main_v01()


if __name__ == '__main__':
    raise SystemExit(main_v01())
