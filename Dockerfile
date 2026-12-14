FROM rust:1-bookworm AS builder

WORKDIR /build
COPY Cargo.toml Cargo.lock ./
COPY src ./src
RUN cargo build --release --locked --bin rustaroo

FROM rust:1-bookworm AS cdhit-builder

RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates curl zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /build
RUN curl -fsSLo cd-hit.tar.gz https://deb.debian.org/debian/pool/main/c/cd-hit/cd-hit_4.8.1.orig.tar.gz \
    && echo "f8bc3cdd7aebb432fcd35eed0093e7a6413f1e36bbd2a837ebc06e57cdb20b70  cd-hit.tar.gz" | sha256sum -c - \
    && tar -xzf cd-hit.tar.gz --strip-components=1

COPY docker/cdhit/ ./
RUN patch --batch --fuzz=0 -p1 < word_index.patch \
    && make -j2 openmp=yes zlib=yes cd-hit cd-hit-est CXXFLAGS="-O3 -fno-fast-math -ffp-contract=off" \
    && g++ -O2 -fopenmp -DWITH_ZLIB test_index.cpp cdhit-common.o cdhit-utility.o -lz -o test-index \
    && ./test-index \
    && install -Dm 0755 -t /out cd-hit cd-hit-est \
    && install -Dm 0644 -t /out/source cd-hit.tar.gz word_index.patch word_index.h test_index.cpp license.txt

FROM debian:bookworm-slim

RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates cd-hit mafft \
    && rm -rf /var/lib/apt/lists/*

COPY --from=cdhit-builder /out/cd-hit /usr/lib/cd-hit/cd-hit
COPY --from=cdhit-builder /out/cd-hit-est /usr/lib/cd-hit/cd-hit-est
COPY --from=cdhit-builder /out/source /usr/src/cd-hit
COPY Dockerfile /usr/src/cd-hit/Dockerfile
COPY --from=builder /build/target/release/rustaroo /usr/local/bin/rustaroo
COPY LICENSE src/reference/LICENSE.rustaroo /usr/share/licenses/rustaroo/

LABEL org.opencontainers.image.title="Rustaroo" \
      org.opencontainers.image.description="Rustaroo with CD-HIT and MAFFT" \
      org.opencontainers.image.source="https://github.com/TheoAspey/Rustaroo" \
      org.opencontainers.image.licenses="MIT AND GPL-2.0-or-later"

WORKDIR /data
ENTRYPOINT ["rustaroo"]
CMD ["--help"]
