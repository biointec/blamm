# syntax=docker/dockerfile:1
ARG VARIANT=cpu
ARG PAYLOAD=compiled

FROM scratch AS cpu-runtime
FROM ubuntu:22.04 AS cpu-build
ENV CUDA_ENABLED=OFF LINK_FLAGS=-static

# Install just the CUDA runtime and cuBLAS in the final GPU image.
FROM nvidia/cuda:12.8.1-base-ubuntu22.04 AS cuda12-runtime
RUN apt-get update && apt-get install -y --no-install-recommends libcublas-12-8 \
    && rm -rf /var/lib/apt/lists/*

FROM cuda12-runtime AS cuda12-build
RUN apt-get update && apt-get install -y --no-install-recommends \
    cuda-nvcc-12-8 cuda-cccl-12-8 libcublas-dev-12-8 \
    && rm -rf /var/lib/apt/lists/*
ENV CUDA_ENABLED=ON LINK_FLAGS="-static-libstdc++ -static-libgcc"

FROM ${VARIANT}-build AS compiled
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential ca-certificates cmake libopenblas-dev python3 zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY CMakeLists.txt LICENSE ./
COPY cmake/ cmake/
COPY src/ src/
COPY tests/ tests/
COPY example/ example/
ENV OPENBLAS_NUM_THREADS=1
RUN cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
        -DBLAMM_CUDA="$CUDA_ENABLED" -DBLAMM_FUSED_CUDA="$CUDA_ENABLED" \
        -DBLA_VENDOR=OpenBLAS -DBLA_STATIC=ON \
        -DZLIB_LIBRARY="/usr/lib/$(gcc -dumpmachine)/libz.a" \
        -DCMAKE_EXE_LINKER_FLAGS="$LINK_FLAGS" -DCMAKE_SKIP_RPATH=ON \
        -DCMAKE_REQUIRE_FIND_PACKAGE_Python3=ON \
    && cmake --build build --parallel 2 \
    && ctest --test-dir build -L cpu --output-on-failure --no-tests=error \
    && cmake --install build --prefix /opt/blamm --strip
RUN for pkg in libopenblas-dev zlib1g libc6 libstdc++6; do \
        cp "/usr/share/doc/$pkg/copyright" "/opt/blamm/share/doc/BLAMM/$pkg.copyright" || exit 1; \
    done

# Release publishing reuses the tested archive without compiling it again.
FROM scratch AS archive
COPY bin/blamm /opt/blamm/bin/blamm
COPY share/doc/BLAMM/ /opt/blamm/share/doc/BLAMM/
FROM ${PAYLOAD} AS payload

FROM ${VARIANT}-runtime
LABEL org.opencontainers.image.source="https://github.com/biointec/blamm"
COPY --from=payload /opt/blamm/ /opt/blamm/
ENV PATH="/opt/blamm/bin:${PATH}" OPENBLAS_NUM_THREADS=1
WORKDIR /data
ENTRYPOINT ["/opt/blamm/bin/blamm"]
CMD ["--help"]
