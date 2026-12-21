#!/bin/bash
# Headless demo for "On camera model conversions" (ICRA 2024) with libPeR.
# 1) runs the three upstream conversion examples unchanged (their own hard-coded cameras);
# 2) runs docker/demo/paper_conversions with the paper's camera parameters and
#    prints "[demo] RESULT: PASS|FAIL".
# Residual files go to $PER_DEMO_OUT (default: a fresh temporary directory).
set -u
BIN_DIR="${PER_BIN_DIR:-/opt/libper/bin}"
if [ -z "${PER_DEMO_OUT:-}" ]; then
  PER_DEMO_OUT="$(mktemp -d)"
fi
export PER_DEMO_OUT
mkdir -p "$PER_DEMO_OUT"
cd "$PER_DEMO_OUT" || exit 1

for ex in FisheyeEquidistant2OmniCameraModelConversion Omni2PolyCartCameraModelConversion \
          RationalPolynomial2PlumbBoCameraModelConversion; do
  echo "[demo] ===== upstream example: $ex ====="
  if ! "$BIN_DIR/$ex"; then
    echo "[demo] upstream example $ex exited with an error"
  fi
  mv -f residuals.txt "residuals_example_${ex}.txt" 2>/dev/null || true
done

echo "[demo] ===== paper parameter check (Sec. IV-A) ====="
"$BIN_DIR/paper_conversions"
status=$?
echo "[demo] residual files in $PER_DEMO_OUT:"
ls "$PER_DEMO_OUT"
exit $status
