# fast_strelka2

**Strelka2 v2.9.10**의 단일 프로세스 멀티스레드 C++17 고성능 드롭인(drop-in) 대체 구현체입니다.  
기존 Strelka2 v2.9.10의 CLI 인터페이스와 출력 형식을 그대로 유지하면서, `pyflow` 다중 프로세스 오버헤드를 제거하고 **정밀 추측 구간 분할(Speculative Sub-Splitting)**, **유휴 스레드 협업(`HelperPool`)**, **런타임 SIMD 디스패치(`SSE4.2`/`AVX2`/`AVX-512`)**, **병렬 `libdeflate` BGZF 압축**을 적용하여 분석 속도를 크게 향상시켰습니다.

> **⚠️ 중요 주의사항 (결과 일치 비보장 및 사전 검증 필수)**
>
> `fast_strelka2`는 Strelka2 v2.9.10과의 **0-diff(레코드 단위 완전 일치)**를 목표로 설계·검증되었으나, **모든 입력 데이터·옵션 조합·하드웨어·OS/컴파일러 환경에서 원본 Strelka2와 100% 동일한 출력을 절대적으로 보장하지는 않습니다.**
> - CPU 아키텍처(SSE4.2/AVX2/AVX-512), FMA 반올림, `glibc`/`libm` 버전, 특수한 리드 패턴 또는 미검증 옵션 조합에 따라 경계 사이트에서 미세한 차이가 발생할 수 있습니다.
> - **실제 연구·프로덕션 파이프라인에 적용하기 전에 반드시 사용자의 서버 환경과 대표 샘플에서 원본 Strelka2 v2.9.10과 직접 비교 검증(`tests/verify_vcf_exact.py` 등)을 수행하시기 바랍니다.**
> - 본 소프트웨어는 **Illumina, Inc.의 공식 프로젝트가 아닌 비공식 파생 프로젝트(GPLv3)**이며, 연구 목적(Research Use Only)으로 제공됩니다.

---

## 1. 기반 버전 및 개발 참여 AI 모델

- **기반 원본 버전**: **Strelka2 v2.9.10** ([Illumina/strelka](https://github.com/Illumina/strelka), GNU GPLv3)
- **개발 참여 AI 모델**:
  - **초안 (아키텍처 설계·초기 엔진·SIMD·병렬 I/O 구축)**: `Gemini Neon-xhigh`
  - **개선 및 검토 (정밀 추측 분할·`HelperPool`·핫패스 최적화·성능 분석)**: `Opus5.6-high`
  - **마무리 (적대적 코드 감사·동시성/정확성/UB 버그 수정·변이 테스트 반례 구축·최종 검증)**: `Gemini Neon-Xhigh`

---

## 2. 성능 향상 (Speedup)

### 2.1 동일 서버 단독 실행 기준 (원본 Strelka2 v2.9.10 `-j 144` 대비)

144-core x86-64 서버(Intel Xeon Gold, AVX-512F, 로컬 NVMe 출력)에서 동일 입력을 단독 실행한 실제 대기 시간(wall-clock) 비교입니다.

| 분석 유형 | 원본 Strelka2 v2.9.10 (`-j 144`) | `fast_strelka2` (초안, 비분할 115T) | `fast_strelka2` (최종, 144T) | 원본 대비 실사용 가속 |
|---|---:|---:|---:|---:|
| **Human RNA-seq** (Germline `--rna`) | 424.7s | 78.6s (5.4×) | **40.3s** | **10.5×** |
| **Mouse RNA-seq** (Germline `--rna`) | 213.7s | 82.1s (2.6×) | **52.4s** | **4.1×** |
| **Human WES** (Somatic `--exome`) | 123.3s | 76.0s (1.6×) | **52.5s** | **2.4×** |

- **총 CPU 시간**: Human RNA-seq에서 원본의 약 40%(181분 → 72분), WES Somatic에서 약 88%(122분 → 108분)로 감소했습니다. WES의 속도 향상은 주로 구간 분할 및 유휴 스레드 병렬화에서 발생합니다.
- **15개 실샘플 전체 확장 검증** (Human RNA 5종, Mouse RNA 5종, Human WES Somatic 5쌍):
  - 초안(비분할) 대비 최종 버전(추측 분할 + `HelperPool` + 핫패스 최적화)은 샘플별 **1.39× ~ 3.56×**, 15개 샘플 wall 합계 **`1,912.9s → 991.2s` (1.93×)** 추가 가속을 달성했습니다.
- **단일 스레드 최장 구간(straggler) 최적화**: 주요 병목 4개 구간에서 **1.47× ~ 3.14×** (최대 `1,039.8s → 331.6s`) 단축했습니다.
- **Docker 이미지 크기**: 멀티스테이지 독립 이미지 **345 MB** (원본 CentOS 기반 이미지 약 520 MB 대비 **-34%**).

> 체감 가속 배수는 서버 코어 수, 스토리지 I/O 속도(로컬 NVMe vs 네트워크 스토리지), 샘플 내 고발현 단일 유전자(straggler) 비중 등에 따라 달라집니다.

---

## 3. 실측 오차 및 이론적 오차 상한 (Accuracy & Error Bounds)

### 3.1 실측 오차 (Empirical Verification)

실행별 메타데이터 헤더(`fileDate`, `cmdline` 등)를 제외한 모든 VCF/gVCF 레코드와 callable BED를 원본 Strelka2 v2.9.10 출력과 1:1 비교한 결과입니다.

| 검증 범위 | 검증 규모 | 불일치 건수 |
|---|---|---:|
| 공식 데모 4종 (Germline WGS/Exome 2-sample, Somatic WGS/Exome) | 9 VCF, 246 레코드 | **0 (0-diff)** |
| 실샘플 15개 (Human RNA 5, Mouse RNA 5, Human WES Somatic 5쌍) | 30 VCF, 82,833,212 레코드 | **0 (0-diff)** |
| WES `--outputCallableRegions` | SNV · Indel · Callable BED | **0 (0-diff)** |
| 스레드 결정론 (`-j 1 / 4 / 16 / 144`) 및 SIMD 4종 (`scalar`/`sse42`/`avx2`/`avx512`) | 동일 입력 교차 비교 | **0 (0-diff)** |
| 단위/속성/변이 테스트 (`ctest` 10/10, `test_properties.py` 6/6, 변이 테스트 3/3 검출) | 합성 데이터 18,233 레코드 | **PASS** |

- **누적 검증 레코드**: **총 82,833,458개 레코드에서 실측 오차 0건 (`0.000000%`)**.

### 3.2 이론적 오차의 상한 (Theoretical Error Bounds)

`fast_strelka2`는 원본의 확률 모델을 근사(approximation)하지 않으며, 모든 알고리즘 최적화는 수학적 동등성을 유지하도록 설계되었습니다. 그럼에도 아래 요인에 의한 이론적 오차 상한을 명시합니다.

| 영역 | 이론적 오차 상한 | 상세 근거 |
|---|---|---|
| **구간 분할 (`maxSubSplits`)** | **0 (Exact)** | Germline은 무커버리지 gap을 넘는 5종 상태(`ActiveRegionDetector` 좌표 + `2 × maxIndelSize` 좌측 정렬 마진, `(read_id % 1000, pos % 1000)` 변이 셀, read id 카운터, `ReferenceRepeatFinder` 링, 최대 read 크기/indel span)를 유전체 순서로 검증하고, 동등성 증명 실패 시 실제 선행 상태로 재실행합니다. Somatic은 양쪽 ±2,000 bp 겹침 분할 후 `max(800 + 2·readSize + 3·indelSpan, 800 + 2·maxRefSpan) > 2000`이거나 버퍼 드롭/`--max-input-depth` 발생 시 비분할 실행으로 폴백합니다. |
| **유휴 스레드 협업 (`HelperPool`)** | **0 (Exact)** | read별 재정렬 결과(`RealignWrites`)를 수집해 원래 read 순서대로만 반영하므로 스레드 수와 무관하게 결정론적입니다. |
| **부분 정렬 (`sort_prefix.hh`)** | **0 (Exact)** | `libstdc++` introsort의 파티션 구조를 유지해 동점 원소 순서까지 `std::sort`와 동일하게 보존합니다(디버그 모드/비호환 표준 라이브러리에서는 `std::sort`로 폴백). |
| **SIMD 부동소수점 연산 (K1~K4)** | **단일 연산 $\le 0.5\text{–}1\text{ ULP}$**<br>**깊이 $D$ 누적 시 최악 $O(D \cdot \varepsilon)$** | IEEE-754 `float32`($\varepsilon \approx 1.19 \times 10^{-7}$), `double`($\varepsilon \approx 2.22 \times 10^{-16}$) 기준. 벡터 수평 합산 순서 및 FMA 반올림 차이로 인해 매우 높은 깊이(예: $D \ge 1{,}000$)의 로그 우도 합에서 $\sim 10^{-4}$ 수준의 미세 차이가 이론적으로 가능하며, 정수 반올림 경계(`x.500000`)나 필터 임계값에 정확히 걸리는 극소수 사이트에서는 **±1 Phred 정수 단위**의 변동이 이론적으로 발생할 수 있습니다. |
| **OS / `libm` 초월함수 차이** | **함수 호출당 $\le 0.5\text{–}1\text{ ULP}$** | 원본 CentOS 6(`glibc 2.12`)과 Ubuntu 22.04(`glibc 2.35`) 간 `exp`/`log`/`log1p` 구현 차이로 인한 마지막 비트(1 ULP) 차이는 플랫폼 특성상 배제할 수 없습니다. |

---

## 4. 설치 및 빌드 방법

### 4.1 Docker 빌드 (권장)

```bash
git clone https://github.com/agicict/fast_strelka2.git
cd fast_strelka2
docker build -t fast-strelka2:latest .
```

- 컨테이너 내부에 Strelka2 v2.9.10과 동일한 CLI 경로(`/usr/local/bin/` 및 `/home/strelka2/strelka-2.9.10.centos6_x86_64/bin/`)가 자동 구성됩니다.
- 빌드 시 `-march=native`를 사용하지 않고 `-march=x86-64 -msse4.2 -mpopcnt`를 기본으로 사용하므로, **SSE4.2 이상을 지원하는 모든 x86-64 서버**에서 `SIGILL` 없이 동작합니다.

### 4.2 네이티브 빌드 (Linux / Ubuntu 22.04+)

필수 패키지: `gcc-12`/`g++-12`, `cmake` (3.22+), `ninja-build`, `libboost-*-dev` (1.74+), `rapidjson-dev`, `libdeflate-dev`, `libjemalloc-dev`, `htslib` (1.21+, `--with-libdeflate`), `python3` (3.10+).

```bash
./build_native.sh /opt/fast-strelka2
export PATH="/opt/fast-strelka2/bin:${PATH}"
```

---

## 5. 사용 설명서 (Usage)

기존 Strelka2 v2.9.10의 2단계 워크플로(`configureStrelka*.py` → `runWorkflow.py`)와 단일 명령(`fast-strelka2`)을 모두 지원합니다.

### 5.1 Germline RNA-seq (Strelka2 호환 2단계)

```bash
docker run --rm --user $(id -u):$(id -g) -e HOME=/tmp \
  -v /path/to/bam_dir:/bam:ro \
  -v /path/to/ref_dir:/ref:ro \
  -v /tmp/out_rna:/out \
  fast-strelka2:latest bash -c '
    configureStrelkaGermlineWorkflow.py \
      --bam /bam/sample.sorted.bam \
      --rna \
      --referenceFasta /ref/genome.fa \
      --scanSizeMb 12 \
      --cpu-percent 100 \
      --mem-percent 80 \
      --simd auto \
      --runDir /out/run_rna
    /out/run_rna/runWorkflow.py -m local -j 64 --verbose
  '
```

### 5.2 Somatic WES (단일 명령 `fast-strelka2`)

```bash
docker run --rm --user $(id -u):$(id -g) -e HOME=/tmp \
  -v /path/to/wes_dir:/wes:ro \
  -v /path/to/ref_dir:/ref:ro \
  -v /tmp/out_wes:/out \
  fast-strelka2:latest \
  fast-strelka2 somatic \
    --normalBam /wes/normal.bam \
    --tumorBam /wes/tumor.bam \
    --referenceFasta /ref/genome.fa \
    --exome \
    --outputCallableRegions \
    --scanSizeMb 12 \
    --cpu-percent 100 \
    --mem-percent 80 \
    --simd auto \
    --runDir /out/run_wes \
    --verbose
```

### 5.3 주요 확장 옵션 (`fast_strelka2` 전용)

기존 Strelka2 v2.9.10의 모든 표준 옵션(`--bam`, `--normalBam`, `--tumorBam`, `--rna`, `--exome`, `--callRegions`, `--indelCandidates`, `--forcedGT`, `--ploidy`, `--noCompress`, `--noiseVcf`, `--outputCallableRegions`, `--retainTempFiles`, `--reportEVSFeatures`, `--scanSizeMb`, `--region` 등)을 그대로 지원하며, 아래 옵션을 추가로 제공합니다.

| 옵션 | 기본값 | 설명 |
|---|---|---|
| `--cpu-percent <1-100>` | `100` | cgroup / CPU affinity 기준 사용할 최대 CPU 비율 (`-j`로 스레드 수 직접 지정 가능) |
| `--mem-percent <1-100>` | `80` | 출력 버퍼 및 병렬 압축에 허용할 최대 메모리 비율 |
| `--simd <auto\|scalar\|sse42\|avx2\|avx512>` | `auto` | 런타임 SIMD 커널 선택 (`auto`는 CPU 기능 자동 감지) |
| `--max-sub-splits <N>` | `64` | 12 Mb canonical segment 내부 최대 분할 수 (`1` 지정 시 분할 비활성화) |
| `--retainTempFiles` | 꺼짐 | 기본은 성공 검증 후 `workspace/` 등 중간파일 자동 삭제 (`results/stats/runStats.{tsv,xml}`은 항상 보존) |

### 5.4 출력 디렉터리 구조

```text
runDir/
└── results/
    ├── stats/
    │   ├── runStats.tsv
    │   └── runStats.xml
    ├── variants/
    │   ├── variants.vcf.gz(.tbi)          # Germline
    │   ├── genome.S1.vcf.gz(.tbi)         # Germline gVCF
    │   ├── genome.vcf.gz(.tbi)            # -> genome.S1.vcf.gz 심볼릭 링크
    │   ├── somatic.snvs.vcf.gz(.tbi)      # Somatic SNV
    │   └── somatic.indels.vcf.gz(.tbi)    # Somatic Indel
    └── regions/                           # --outputCallableRegions 지정 시
        └── somatic.callable.regions.bed.gz(.tbi)
```

---

## 6. 자체 검증 및 테스트 방법

새 서버에 배포한 뒤 아래 명령으로 ISA 이식성, 스레드 결정론, SIMD 불변성, 분할 불변성 및 원본 대비 0-diff를 직접 검증할 수 있습니다.

```bash
# 1) 속성 테스트 6종 (ISA 이식성, 스레드 결정론, SIMD 4종, 분할 불변성, 정리 동작, CLI 링크)
docker run --rm --user $(id -u):$(id -g) -e HOME=/tmp \
  -v $(pwd):/src:ro \
  fast-strelka2:latest python3 /src/tests/test_properties.py

# 2) 원본 Strelka2 출력과 0-diff 직접 비교
python3 tests/verify_vcf_exact.py \
  --expected /path/to/original_strelka2/results/variants/variants.vcf.gz \
  --actual   /path/to/fast_strelka2/results/variants/variants.vcf.gz
```

---

## 7. 주의사항 및 알려진 한계 (Limitations & Caveats)

1. **서버 환경별 사전 검증 필수**: 본 도구는 기존 Strelka2 v2.9.10과의 일치를 목표로 개발되었으나, 하드웨어·OS·입력 데이터에 따라 차이가 발생할 수 있으므로 반드시 사용 환경에서 원본과 비교 검증 후 사용하시기 바랍니다.
2. **분할 최적화 미적용 모드**: 다음 옵션 사용 시 정확성 보장을 위해 추측 구간 분할(`maxSubSplits`)이 자동으로 비활성화되며(비분할 모드), 단일 세그먼트 병렬화 이득이 줄어듭니다.
   - 다중 샘플 Germline (`--bam` 2개 이상)
   - 보조 VCF/BED 입력(`--indelCandidates`, `--forcedGT`, `--noiseVcf`, `--callRegions`, `--ploidy`, `--noCompress` 등)
   - Realigned BAM 출력
   - Somatic `--max-input-depth` 활성화 시 (겹침 분할 자동 비활성화)
3. **WGS 실데이터 검증 범위**: 대용량 Whole-Genome Sequencing(WGS) 실데이터는 본 배포 전 대규모 벤치마크를 수행하지 않았으며 공식 데모 수준만 확인했습니다. WGS 적용 시 사전 검증을 권장합니다.
4. **자원 사용량 및 공용 서버 주의**: 기본값이 `--cpu-percent 100`, `--mem-percent 80`입니다. 다중 코어(예: 144 스레드) 환경에서 RNA-seq 실행 시 최대 약 **19~20 GiB RSS**(WES 약 3~4 GiB)를 사용할 수 있으며, 공용 서버에서는 `--cpu-percent` 또는 `-j`와 `--mem-percent`를 적절히 제한해 사용하시기 바랍니다.
5. **스토리지 권장사항**: 입력 BAM/FASTA는 읽기 전용 공유 스토리지를 그대로 사용할 수 있으나, `--runDir` 출력 경로는 로컬 NVMe(`/tmp` 등)를 사용할 때 최상의 성능을 냅니다.
6. **CPU 최소 요구사항**: `x86-64` + `SSE4.2` + `POPCNT` 지원이 필요합니다. ARM64(`aarch64`)는 현재 지원하지 않습니다.

---

## 8. 라이선스 및 인용 (License & Citation)

- **라이선스**: 본 프로젝트는 원본 Strelka2 v2.9.10과 동일하게 **GNU General Public License v3.0 or later (GPLv3+)** 로 배포됩니다. 자세한 내용은 [LICENSE](LICENSE) 및 [COPYRIGHT.txt](COPYRIGHT.txt)를 참고하십시오.
- **인용**: `fast_strelka2`를 연구에 활용하실 경우 원 알고리즘 논문인 Strelka2 논문을 함께 인용해 주시기 바랍니다.
  > Kim, S., Scheffler, K., Halpern, A.L. *et al.* Strelka2: fast and accurate calling of germline and somatic variants. *Nature Methods* **15**, 591–594 (2018). https://doi.org/10.1038/s41592-018-0051-x
