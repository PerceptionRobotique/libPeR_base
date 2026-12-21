# libPeR_base: camera model conversions of "On camera model conversions"
# (Goichon, Caron, Vasseur, Kanehiro, ICRA 2024), built headless with ViSP 3.5 / OpenCV 4.5.
#
# Build:   docker build -t libper:demo .
#
# Run the demo (CPU only, no data needed): runs the upstream conversion examples, then
# docker/demo/paper_conversions with the paper's camera parameters (Sec. IV-A) and prints
# "[demo] RESULT: PASS|FAIL":
#          docker run --rm libper:demo
#
# Keep the residual files (per-ray errors, as plotted in Fig. 1):
#          docker run --rm -v "$PWD/out:/out" -e PER_DEMO_OUT=/out libper:demo
#
# Other entry points (binaries in /opt/libper/bin):
#          docker run --rm libper:demo FisheyeEquidistant2OmniCameraModelConversion
#          docker run --rm libper:demo pointPerspectiveProjection

FROM ubuntu:22.04

ARG JOBS=3
ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential cmake pkg-config \
        libvisp-dev libopencv-dev libxml2-dev \
    && rm -rf /var/lib/apt/lists/*

COPY . /opt/libper/src
WORKDIR /opt/libper

# Library (installed to /usr/local), then the upstream examples and the paper check,
# which are stand-alone CMake projects using find_package(PER).
RUN cmake -S src -B build -DCMAKE_BUILD_TYPE=Release \
    && cmake --build build -j"${JOBS}" \
    && cmake --install build \
    && ldconfig \
    && cmake -S src/example -B build-examples -DCMAKE_BUILD_TYPE=Release \
    && cmake --build build-examples -j"${JOBS}" \
    && cmake -S src/docker/demo -B build-demo -DCMAKE_BUILD_TYPE=Release \
    && cmake --build build-demo -j"${JOBS}" \
    && mkdir -p bin \
    && find build-examples build-demo -type f -executable -not -path '*CMakeFiles*' -exec cp {} bin/ \; \
    && ls bin

ENV PATH=/opt/libper/bin:${PATH}

RUN useradd -m -u 1000 per
USER per
WORKDIR /home/per

CMD ["/opt/libper/src/docker/run_demo.sh"]
