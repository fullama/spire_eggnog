FROM python:3.12-slim-bookworm

ARG EMAPPER_TAG=v3.0.0-beta6
ARG DIAMOND_VERSION=2.1.24
ARG MMSEQS_VERSION=18-8cc5c
ARG HMMER_VERSION=3.4
ARG PRODIGAL_VERSION=2.6.3

ENV PATH=/opt/diamond:/opt/mmseqs/bin:/opt/hmmer/bin:/opt/prodigal:$PATH \
    LANG=C.UTF-8 \
    LC_ALL=C.UTF-8

RUN apt-get update -qq \
 && apt-get install -y --no-install-recommends ca-certificates curl gcc g++ make zlib1g-dev libgomp1 procps \
 && rm -rf /var/lib/apt/lists/*

RUN mkdir -p /opt/diamond \
 && curl -fsSL https://github.com/bbuchfink/diamond/releases/download/v${DIAMOND_VERSION}/diamond-linux64.tar.gz \
    | tar -xz -C /opt/diamond \
 && curl -fsSL https://github.com/soedinglab/MMseqs2/releases/download/${MMSEQS_VERSION}/mmseqs-linux-avx2.tar.gz \
    | tar -xz -C /opt \
 && mkdir -p /opt/prodigal \
 && curl -fsSL https://github.com/hyattpd/Prodigal/releases/download/v${PRODIGAL_VERSION}/prodigal.linux -o /opt/prodigal/prodigal \
 && chmod +x /opt/prodigal/prodigal

RUN mkdir -p /tmp/hmmer \
 && curl -fsSL http://eddylab.org/software/hmmer/hmmer-${HMMER_VERSION}.tar.gz | tar -xz -C /tmp/hmmer --strip-components=1 \
 && cd /tmp/hmmer && ./configure --prefix=/opt/hmmer > /dev/null && make -j"$(nproc)" > /dev/null && make install > /dev/null \
 && rm -rf /tmp/hmmer

RUN pip install --no-cache-dir "cython>=3.0" \
 && pip install --no-cache-dir https://github.com/eggnogdb/eggnog-mapper/archive/refs/tags/${EMAPPER_TAG}.tar.gz

RUN emapper.py --version || true \
 && diamond --version && mmseqs version && prodigal -v 2>&1 | head -2 \
 && python -c "import eggnogmapper.annotator._codec, eggnogmapper.annotator._collect_inner"
