# Multi-stage standalone Dockerfile for fast_strelka2 (fast-strelka2:latest)
# Standalone build based on Strelka2 v2.9.10 (GPLv3); portable x86-64+SSE4.2 base with runtime SIMD dispatch.

FROM ubuntu:22.04 AS builder

ARG DEBIAN_FRONTEND=noninteractive
ARG HTSLIB_VER=1.21

RUN apt-get update && apt-get install -y --no-install-recommends \
    ca-certificates \
    curl \
    bzip2 \
    gcc-12 \
    g++-12 \
    cmake \
    ninja-build \
    make \
    pkg-config \
    autoconf \
    automake \
    libtool \
    libboost-program-options-dev \
    libboost-filesystem-dev \
    libboost-system-dev \
    libboost-date-time-dev \
    libboost-regex-dev \
    libboost-iostreams-dev \
    libboost-serialization-dev \
    libboost-dev \
    rapidjson-dev \
    libdeflate-dev \
    zlib1g-dev \
    libbz2-dev \
    liblzma-dev \
    libcurl4-openssl-dev \
    libssl-dev \
    libjemalloc-dev \
    && rm -rf /var/lib/apt/lists/* \
    && update-alternatives --install /usr/bin/gcc gcc /usr/bin/gcc-12 100 \
    && update-alternatives --install /usr/bin/g++ g++ /usr/bin/g++-12 100

RUN curl -sL "https://github.com/samtools/htslib/releases/download/${HTSLIB_VER}/htslib-${HTSLIB_VER}.tar.bz2" -o /tmp/htslib.tar.bz2 \
    && mkdir -p /tmp/htslib-src \
    && tar xjf /tmp/htslib.tar.bz2 -C /tmp/htslib-src --strip-components=1 \
    && cd /tmp/htslib-src \
    && ./configure --prefix=/opt/htslib --with-libdeflate --enable-plugins=no \
    && make -j$(nproc) \
    && make install \
    && rm -rf /tmp/htslib.tar.bz2 /tmp/htslib-src

ENV PKG_CONFIG_PATH="/opt/htslib/lib/pkgconfig"
ENV LD_LIBRARY_PATH="/opt/htslib/lib"

COPY CMakeLists.txt /src/
COPY third_party /src/third_party
COPY src/c++ /src/src/c++
COPY src/fast_engine /src/src/fast_engine

RUN cmake -S /src -B /build -G Ninja \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_INSTALL_PREFIX=/opt/fast-strelka2 \
        -DFAST_STRELKA_USE_LTO=ON \
        -DFAST_STRELKA_BUILD_TESTS=OFF \
    && cmake --build /build -j$(nproc) \
    && cmake --install /build

FROM ubuntu:22.04 AS runtime

ARG DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y --no-install-recommends \
    ca-certificates \
    libboost-program-options1.74.0 \
    libboost-filesystem1.74.0 \
    libboost-system1.74.0 \
    libboost-date-time1.74.0 \
    libboost-regex1.74.0 \
    libboost-iostreams1.74.0 \
    libboost-serialization1.74.0 \
    libdeflate0 \
    libjemalloc2 \
    zlib1g \
    libbz2-1.0 \
    liblzma5 \
    libcurl4 \
    libssl3 \
    python3 \
    python3-tqdm \
    binutils \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /opt/htslib /opt/htslib
COPY --from=builder /opt/fast-strelka2 /opt/fast-strelka2
COPY bin /opt/fast-strelka2/bin
COPY lib /opt/fast-strelka2/lib
COPY share /opt/fast-strelka2/share

RUN echo "/opt/htslib/lib" > /etc/ld.so.conf.d/htslib.conf \
    && ldconfig \
    && chmod 755 /opt/fast-strelka2/bin/configureStrelkaGermlineWorkflow.py \
                 /opt/fast-strelka2/bin/configureStrelkaSomaticWorkflow.py \
                 /opt/fast-strelka2/bin/fast-strelka2 \
    && chmod -R a+rX /opt/fast-strelka2 /opt/htslib \
    && mkdir -p /usr/local/bin /home/strelka2/strelka-2.9.10.centos6_x86_64/bin \
    && for f in configureStrelkaGermlineWorkflow.py configureStrelkaSomaticWorkflow.py fast-strelka2; do \
         ln -sf "/opt/fast-strelka2/bin/$f" "/usr/local/bin/$f"; \
         ln -sf "/opt/fast-strelka2/bin/$f" "/home/strelka2/strelka-2.9.10.centos6_x86_64/bin/$f"; \
       done \
    && for f in configureStrelkaGermlineWorkflow.py.ini configureStrelkaSomaticWorkflow.py.ini; do \
         ln -sf "/opt/fast-strelka2/bin/$f" "/usr/local/bin/$f"; \
         ln -sf "/opt/fast-strelka2/bin/$f" "/home/strelka2/strelka-2.9.10.centos6_x86_64/bin/$f"; \
       done

ENV PATH="/opt/fast-strelka2/bin:/opt/htslib/bin:${PATH}"
ENV LD_LIBRARY_PATH="/opt/htslib/lib:${LD_LIBRARY_PATH}"

CMD ["fast-strelka2", "--help"]
