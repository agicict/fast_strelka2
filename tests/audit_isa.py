#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# fast_strelka2 - Copyright (c) 2026 fast_strelka2 contributors
# SPDX-License-Identifier: GPL-3.0-or-later
"""
바이너리 디스어셈블리(objdump -d)에서 비허용 AVX/AVX2/FMA/AVX-512 명령어 유출을 검사함.

- 기본 빌드 플래그는 -march=x86-64 -msse4.2 -mpopcnt임.
- 런타임 디스패치 심볼(avx2/avx512 포함 함수) 외부에 AVX 계열 명령어가 있으면 실패함.

[실행 환경에서 확인한 버전]
- python: 3.10+ (표준 라이브러리만 사용)
- binutils objdump: unknown (실행 환경 버전 사용)
"""
import argparse
import re
import subprocess
import sys

params = {
    # 검사할 ELF 실행 파일 경로.
    'binary': '/opt/fast-strelka2/libexec/fast-strelka2-engine',
    # AVX 계열 명령어를 허용하는 심볼 이름 정규식 패턴.
    'allowed-symbol-pattern': r'(?:k[0-9]+[a-z]*_avx|avx2|avx512|AVX2|AVX512)',
    # objdump 실행 파일 이름.
    'objdump-bin': 'objdump',
}

indata = {}
pdata = {}


def parse_args_v01():
    """명령줄 인자를 읽어 argparse Namespace를 반환함."""
    #1. params 기본값을 사용해 인자 파서를 구성함.
    parser = argparse.ArgumentParser(description='Audit x86-64 ISA portability via objdump -d.')
    parser.add_argument('--binary', default=params['binary'], help='ELF binary path to audit')
    parser.add_argument('--allowed-symbol-pattern', default=params['allowed-symbol-pattern'], help='Regex for symbols allowed to contain AVX/AVX2/AVX-512 instructions')
    parser.add_argument('--objdump-bin', default=params['objdump-bin'], help='objdump executable name or path')
    #2. 파싱 결과를 반환함.
    return parser.parse_args()
# indata['args'] = parse_args_v01()


def run_disassembly_v01(binary, objdump_bin):
    """바이너리 경로와 objdump 이름을 받아 디스어셈블리 텍스트를 반환함."""
    #1. objdump -d -C 명령으로 전체 디스어셈블리를 추출함.
    cmd = [objdump_bin, '-d', '-C', binary]
    proc = subprocess.run(cmd, text=True, capture_output=True, check=True)
    #2. 표준 출력 문자열을 반환함.
    return proc.stdout
# indata['disasm'] = run_disassembly_v01(params['binary'], params['objdump-bin'])


def audit_instructions_v01(disasm_text, allowed_pattern):
    """디스어셈블리 텍스트와 허용 심볼 정규식을 받아 위반 목록과 통계를 반환함."""
    #1. 심볼 헤더와 AVX/FMA/AVX-512 명령어 패턴을 컴파일함.
    sym_re = re.compile(r'^[0-9a-fA-F]+ <([^>]+)>:')
    insn_re = re.compile(r'^\s*[0-9a-fA-F]+:\s+(?:[0-9a-fA-F]{2}\s+)+\s*([a-zA-Z0-9_]+)\s*(.*)$')
    allow_re = re.compile(allowed_pattern)
    avx_reg_re = re.compile(r'%(?:[yz]mm[0-9]+|k[0-7](?![a-zA-Z0-9_]))')
    avx_mnem_re = re.compile(r'^(?:vzeroupper|vzeroall|vmov|vadd|vsub|vmul|vdiv|vfmadd|vfmsub|vfnmadd|vfnmsub|vpadd|vpsub|vpcmpeq|vpcmpgt|vperm|vextract|vinsert|vbroadcast|vblend|vand|vor|vxor|vpxor|vpor|vpand|vcvt|vmax|vmin|vcmp|vreduce|vround|vpshuf|vshuf|vgath|vscat|vtest|vpmul|vpack|vunpack|vpbroadcast|vpinsr|vpextr)')
    #2. 라인별로 현재 심볼과 명령어를 검사하고 위반 항목을 수집함.
    current_sym = '<unknown>'
    current_allowed = False
    violations = []
    allowed_symbols = set()
    allowed_insns = 0
    total_insns = 0
    for line in disasm_text.splitlines():
        sm = sym_re.match(line)
        if sm:
            current_sym = sm.group(1)
            current_allowed = bool(allow_re.search(current_sym))
            continue
        im = insn_re.match(line)
        if not im:
            continue
        total_insns += 1
        mnem, ops = im.group(1), im.group(2)
        if avx_reg_re.search(ops) or avx_mnem_re.match(mnem):
            if current_allowed:
                allowed_symbols.add(current_sym)
                allowed_insns += 1
            else:
                violations.append({'symbol': current_sym, 'insn': f'{mnem} {ops}'.strip()})
    #3. 감사 결과를 사전으로 반환함.
    return {'total_insns': total_insns, 'allowed_insns': allowed_insns, 'allowed_symbols': sorted(allowed_symbols), 'violations': violations}
# pdata['audit'] = audit_instructions_v01(indata['disasm'], params['allowed-symbol-pattern'])


def main_v01():
    """인자를 파싱하고 ISA 이식성 감사를 수행한 뒤 종료 코드를 반환함."""
    #1. 명령줄 옵션을 params에 반영함.
    indata['args'] = parse_args_v01()
    params['binary'] = indata['args'].binary
    params['allowed-symbol-pattern'] = indata['args'].allowed_symbol_pattern
    params['objdump-bin'] = indata['args'].objdump_bin
    #2. 디스어셈블리 추출 및 AVX 유출 여부를 검사함.
    print(f"[audit_isa] Inspecting: {params['binary']}", flush=True)
    indata['disasm'] = run_disassembly_v01(params['binary'], params['objdump-bin'])
    pdata['audit'] = audit_instructions_v01(indata['disasm'], params['allowed-symbol-pattern'])
    res = pdata['audit']
    print(f"[audit_isa] total_insns={res['total_insns']} allowed_avx_insns={res['allowed_insns']} allowed_symbols={len(res['allowed_symbols'])} violations={len(res['violations'])}", flush=True)
    for sym in res['allowed_symbols']:
        print(f"  [OK-DISPATCH] {sym}", flush=True)
    #3. 위반이 있으면 최대 25건을 출력하고 1을 반환함.
    if res['violations']:
        print('[audit_isa] FAIL: Unexpected AVX/AVX2/AVX-512 instructions outside dispatched symbols:', flush=True)
        for v in res['violations'][:25]:
            print(f"  {v['symbol']}: {v['insn']}", flush=True)
        return 1
    print('[audit_isa] PASS: Zero AVX/AVX2/AVX-512 leaks outside dispatched SIMD symbols.', flush=True)
    return 0
# pdata['exit_code'] = main_v01()


if __name__ == '__main__':
    raise SystemExit(main_v01())
