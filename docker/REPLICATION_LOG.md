---
venue: ICRA
year: 2024
repo: PerceptionRobotique__libPeR_base
url: https://github.com/PerceptionRobotique/libPeR_base
commit: e98edf7
paper: On camera model conversions
languages: C++
ros: none
upstream_docker: none
replication_files: Dockerfile, docker/run_demo.sh, docker/demo/CMakeLists.txt, docker/demo/paper_conversions.cpp
base_image: ubuntu:22.04
gpu_required: "no"
data: none (camera parameters printed in the paper, Sec. IV-A and Table II)
demo: runs the 3 upstream conversion examples, then the 3 conversions of Sec. IV-A with the paper's camera parameters and checks 11 converted parameters against the paper
run_command: docker build -t osrr/perceptionrobotique__libper_base:demo . && docker run --rm --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void osrr/perceptionrobotique__libper_base:demo
result: partial
result_detail: "Sec. IV-A conversions reproduced: equidistant->UCM alpha 499.4629, xi 1.78412, residual 0.066 px (paper 499.4629, 1.7841, 0.06); UCM->PolyCart a0 131.4596 (paper 131.4600), a2 -0.0018565 vs printed -0.0018 (misses the pre-set 5e-5 tolerance by 6.5e-6, demo prints FAIL); rational->Brown-Conrady k1/k2/k3 0.11199/-0.10981/0.051453 (Table II 0.112/-0.110/5.145e-2); 10 of 11 checks pass; visual SLAM part (Sec. IV-B, 15 GB dataset) not run"
fixes: none needed in upstream code; added a standalone CMake project for the paper check because the examples hard-code other cameras; example/CMakeLists.txt refers to a missing saveAndLoadColoredPointCloud folder (silently skipped)
image_size: 1.81 GB
build_minutes: 3
work_minutes: 40
date: "2026-12-21"
---

# libPeR_base — On camera model conversions (ICRA 2024)

## Summary

libPeR is a C++ camera-model library (MIS/UPJV and CNRS-AIST JRL). The ICRA 2024 paper by Goichon, Caron, Vasseur and Kanehiro adds closed-form / least-squares conversions between camera models (`prCameraModelConvert`), evaluated in Sec. IV-A on three cases, and a visual SLAM application in Sec. IV-B. The library builds on Ubuntu 22.04 with apt ViSP 3.5.0 / OpenCV 4.5.4 with no fix. A headless program (`docker/demo/paper_conversions.cpp`) runs the three Sec. IV-A conversions with the camera parameters printed in the paper and compares 11 converted values with the paper. Ten checks agree to better than 0.35 %; the eleventh, the Cartesian polynomial coefficient a2 = -0.0018565 vs the paper's printed -0.0018, misses the tolerance I set before the run (abs. 5e-5) by 6.5e-6, so the demo prints `[demo] RESULT: FAIL`. The printed -0.0018 looks like a truncation of -0.00186 (rounding would give -0.0019), but that is a guess. The SLAM experiment (StellaVSLAM on the 15 GB CD-MaJ dataset) is not in this repository and was not run, so the result is `partial`.

## Repository

- Library: `modules/core` (camera models, `prCameraModelConvert`), `modules/io` (XML), `modules/acquisition_representation`, `features`, `estimation`, `sensor_pose_estimation` (direct visual alignment on spherical images).
- Paper method: `modules/core/src/prCameraModelConvert.cpp`
  - `convert(prFisheyeEquidistant&, prOmni&, FoV, ...)` (line 195): equidistant → UCM, least squares over rays sampled every 1° (`nblig = round(FoV)+1`, line 198).
  - `convert(prOmni&, prPolyCart&, FoV, ...)`: UCM → Cartesian polynomial (a0, a2).
  - `convert_distortions(prCameraModel*, prCameraModel*, FoV, ...)` (line 252): rational polynomial → Brown-Conrady (k1, k2, k3; p1, p2 copied, line 287).
- Examples (separate CMake project, `find_package(PER)` after install): `FisheyeEquidistant2OmniCameraModelConversion`, `Omni2PolyCartCameraModelConversion`, `RationalPolynomial2PlumbBoCameraModelConversion`, plus two later OpenCV-fisheye conversions and two API examples. Each hard-codes a camera; the paper's camera for Sec. IV-A.1 and IV-A.2 is only in comments (the active ones are a Flir GS3 + Fujinon and a PanoraMIS camera). The Sec. IV-A.3 example uses the paper's Azure Kinect values.
- No Dockerfile, no data needed (the inputs are camera parameters). No ROS, no GPU, no neural networks.
- Paper text: HAL hal-04528418 (open access), extracted with `pdftotext` for reference.

## Steps

1. Read README, CMake files, examples, and the paper (HAL PDF). Targets chosen from Sec. IV-A (all three conversion cases) and Table II.
2. **Pass criterion, written before the first run** (in `paper_conversions.cpp`):
   - A, equidistant → UCM (Prophesee 640×480, k = 15 µm, f = 2.7 mm, FoV 185°, u0 = 320, v0 = 240): αu within 0.5 % of 499.4629, ξ within 0.5 % of 1.7841, reported residual ≤ 0.1 px (paper 0.06 px).
   - B, UCM → Cartesian polynomial (OCamCalib images, UCM αu = 259.889, αv = 259.335, u0 = 514.168, v0 = 382.797, ξ = 0.975, FoV 180°): a0 within 0.5 % of 131.4600; |a2 − (−0.0018)| ≤ 5e-5; a0 within 1 % of the OCamCalib reference a0* = 131.0074.
   - C, rational polynomial → Brown-Conrady (Azure Kinect color, Table II factory values, FoV 90°): k1, k2, k3 within 5 % of 0.112, −0.110, 5.145e-2; p1, p2 unchanged.
   - PASS only if all 11 checks pass.
3. `Dockerfile`: `ubuntu:22.04` + apt `libvisp-dev` (3.5.0, the version the README says was tested), `libopencv-dev` (4.5.4), `libxml2-dev`; library built with `cmake --build -j3` (build arg `JOBS=3`), installed to `/usr/local`, then `example/` and `docker/demo/` built as stand-alone projects; binaries copied to `/opt/libper/bin`; non-root `USER per`. Built the first time, ~3 min, only warnings (unused `width`/`height` in an example).
4. `example/CMakeLists.txt` lists `saveAndLoadColoredPointCloud`, which does not exist; the `per_add_subdirectory` macro skips it because `per_core_extended` is not a target, so it is harmless.
5. Run 1 and run 2 (residual files saved to a mounted folder) with `--cpus=3 -e NVIDIA_VISIBLE_DEVICES=void`: identical output (deterministic); both end with `[demo] RESULT: FAIL (1 parameter check(s) outside tolerance)`, the a2 check. Criterion not changed.
6. Read the residual definition: `residual = sqrt(Σ e_i²) / N` (`prCameraModelConvert.cpp:247`), i.e. RMS/√N, not a mean. Computed from the saved per-ray residual file of case A: mean |e| = 0.55 px, median 0.31 px, max 3.90 px at the −92.5° edge (Fig. 1 shows errors up to ~4 px at the outer ring, so the shape matches). The paper's "average residual error ... 0.06 pixels" equals the code's quantity (0.066), not the mean per-ray error. Also, the code samples N = round(185)+1 = 186 rays, the paper says N = 184.

## Result

Excerpt of the run 2 output (paper check part):

```
[demo] A) Equidistant fisheye -> UCM (paper Sec. IV-A.1)
[demo]   input  equidistant: alpha = 180 u0 = 320 v0 = 240
[demo]   output UCM: alpha_u = 499.46287 alpha_v = 499.46287 u0 = 320 v0 = 240 xi = 1.7841156 ; residual rows = 186
[demo]   alpha_u    ours = 499.4629       paper = 499.4629     rel.diff = 6.94e-06 % (tol 0.5 %) OK
[demo]   xi         ours = 1.784116       paper = 1.7841       rel.diff = 0.000873 % (tol 0.5 %) OK
[demo]   residual   ours = 0.066356       paper = 0.06         (must be <= 0.1) OK
[demo] B) UCM -> Cartesian polynomial (paper Sec. IV-A.2)
[demo]   output PolyCart: u0 = 514.17 v0 = 382.8 a0 = 131.46 a1 = 0 a2 = -0.0018565 a3 = 0 a4 = 0 ; mean residual = 0.10448
[demo]   a0         ours = 131.4596       paper = 131.46       rel.diff = 0.000333 % (tol 0.5 %) OK
[demo]   a2         ours = -0.001856497   paper = -0.0018      abs.diff = 5.65e-05 (tol 5e-05) FAIL
[demo]   a0 vs ref  ours = 131.4596       paper = 131.0074     rel.diff = 0.345 % (tol 1 %) OK
[demo] C) Rational polynomial -> Brown-Conrady (paper Sec. IV-A.3, Table II)
[demo]   output: k1 = 0.112 k2 = -0.11 k3 = 0.0515 p1 = -1.53e-06 p2 = -0.000309 k4..k6 = 0 0 0 ; mean residual = 0.573 px
[demo]   k1         ours = 0.1119861      paper = 0.112        rel.diff = 0.0124 % (tol 5 %) OK
[demo]   k2         ours = -0.1098145     paper = -0.11        rel.diff = 0.169 % (tol 5 %) OK
[demo]   k3         ours = 0.05145292     paper = 0.05145      rel.diff = 0.00568 % (tol 5 %) OK
[demo]   p1         ours = -1.525864e-06  paper = -1.526e-06   abs.diff = 1.36e-10 (tol 1e-09) OK
[demo]   p2         ours = -0.0003088274  paper = -0.0003088   abs.diff = 2.74e-08 (tol 1e-07) OK
[demo] RESULT: FAIL (1 parameter check(s) outside tolerance)
```

| Case (paper section) | Quantity | Paper | Ours |
| --- | --- | --- | --- |
| Equidistant → UCM (IV-A.1) | αu = αv | 499.4629 | 499.46287 |
| | ξ | 1.7841 | 1.7841156 |
| | "average residual" [px] | 0.06 | 0.066 (code: √Σe²/N); mean \|e\| 0.55, max 3.90 at edge |
| UCM → Cartesian poly (IV-A.2) | a0 | 131.4600 (OCamCalib ref 131.0074) | 131.4596 |
| | a2 | −0.0018 | −0.0018565 |
| Rational → Brown-Conrady (Table II, Converted) | k1 | 0.112 | 0.11199 |
| | k2 | −0.110 | −0.10981 |
| | k3 | 5.145e-2 | 5.1453e-2 |
| | p1, p2 | −1.526e-6, −3.088e-4 (copied) | −1.5259e-6, −3.0883e-4 |

The unchanged upstream examples also run (first part of the run 1 output): the active Flir GS3 + Fujinon case gives ξ = 1.78412 and αu = 681.086 (same ξ as the paper, since ξ depends only on the FoV for an equidistant lens), and `RationalPolynomial2PlumbBoCameraModelConversion` prints k1 = 0.111986, k2 = −0.109815, k3 = 0.0514529, the same as case C.

## How to reproduce

```bash
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/PerceptionRobotique__libPeR_base.git
cd PerceptionRobotique__libPeR_base
docker build --build-arg JOBS=3 -t osrr/perceptionrobotique__libper_base:demo .
docker run --rm --cpus=3 osrr/perceptionrobotique__libper_base:demo
# keep the per-ray residual files (Fig. 1 style data):
mkdir -p out && chmod 777 out
docker run --rm --cpus=3 -v "$PWD/out:/out" -e PER_DEMO_OUT=/out osrr/perceptionrobotique__libper_base:demo
```

No data download is needed. The demo exits with status 1 because of the a2 check (see above).

## Limitations / notes

- Sec. IV-B (RGB/RGBD visual SLAM with StellaVSLAM on the 15 GB CD-MaJ dataset, Table III) is not part of this repository and was not run; this is the main reason for `partial`.
- The calibrations the paper compares against (MIXEDVISION, OCamCalib in MATLAB, Table I) are not reproduced; their results are used only as printed inputs (case B input UCM) or reference values.
- a2: our −0.0018565 vs printed −0.0018. Is the paper's value truncated rather than rounded (rounding would print −0.0019)? Not confirmed. The OCamCalib reference a2* is printed as −0.0018 too.
- The paper's 0.06 px "average residual" for case A is the code's √Σe²/N, not the mean per-ray error (0.55 px); and the code uses 186 rays where the paper says 184. Both are observations from `prCameraModelConvert.cpp:198,247`.
- Results are deterministic (two runs identical). Build: 3 parallel jobs; runs: `--cpus=3`, CPU only (`NVIDIA_VISIBLE_DEVICES=void`).

## Reviewer note (2026-12-21)

Checked: the run 2 output prints the Sec. IV-A parameter checks (e.g. Brown-Conrady k1 0.1119861 / k2 −0.1098145 / k3 0.05145292 against 0.112 / −0.11 / 0.05145, p1/p2 within tolerance) and `RESULT: FAIL (1 parameter check(s) outside tolerance)`, the a2 check. In `modules/core/src/prCameraModelConvert.cpp`, line 198 sets the ray count to `round(theoreticalFOV)+1` and line 247 computes the residual as `sqrt(residual)/(double)nblig`, so the paper's "average residual" is sqrt(Σe²)/N, not a mean per-ray error, as stated.

The result stays `partial`: the three camera-model conversions of Sec. IV-A reproduce the printed parameters closely (one value, a2, misses the pre-set tolerance narrowly, possibly from truncation in the paper), but the visual SLAM experiment of Sec. IV-B (Table III) is not in this repository and was not run, and the source calibrations were not redone.
