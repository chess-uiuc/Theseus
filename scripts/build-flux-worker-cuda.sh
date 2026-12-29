#!/usr/bin/env bash
# Run in the site's existing CUDA/MPI/dependency environment before submitting tests.
set -euxo pipefail
: "${THESEUS_SOURCE:?}" "${FLUX_SOURCE:?}" "${TPL_PATH:?}" "${CUDA_ARCH:?}" "${PYTHON:?}"
: "${CAMPAIGN_ROOT:?Use a new absolute directory for builds and results}"
: "${CC:?Load the site compiler environment first}" "${CXX:?Load the site compiler environment first}"
export THESEUS_BUILD="${THESEUS_BUILD:-$CAMPAIGN_ROOT/build-flux-cuda}"
flux_prefix="$CAMPAIGN_ROOT/flux-install"
cmake -S "$FLUX_SOURCE" -B "$CAMPAIGN_ROOT/flux-build" \
  -DCMAKE_BUILD_TYPE=Debug -DCMAKE_CXX_COMPILER="$CXX" -DCMAKE_C_COMPILER="$CC" \
  -DCMAKE_PREFIX_PATH="$TPL_PATH" -DCMAKE_INSTALL_PREFIX="$flux_prefix" \
  -DFLUX_WITH_PRECICE=OFF -DFLUX_BUILD_REFERENCE=OFF -DBUILD_TESTING=OFF
cmake --build "$CAMPAIGN_ROOT/flux-build" --parallel "${BUILD_JOBS:-4}"
cmake --install "$CAMPAIGN_ROOT/flux-build"
cmake -S "$THESEUS_SOURCE" -B "$THESEUS_BUILD" \
  -DCMAKE_BUILD_TYPE=Debug -DCMAKE_CXX_COMPILER="$CXX" -DCMAKE_C_COMPILER="$CC" \
  -DCMAKE_PREFIX_PATH="$flux_prefix;$TPL_PATH" -DPython3_EXECUTABLE="$PYTHON" \
  -DCMAKE_CUDA_ARCHITECTURES="$CUDA_ARCH" -DENABLE_CUDA=ON \
  -DAXISYMMETRIC=ON -DTHESEUS_WITH_PLATO=ON -DTHESEUS_WITH_FLUX=ON \
  -DTHESEUS_TEST_FLUX_COUPLING=ON -DSUBCELL_FV_BLENDING=ON -DSUTHERLAND=OFF \
  -DENABLE_TIMERS=ON -DENABLE_TIMER_BARRIER=ON -DENABLE_TIMER_SYNC_DEVICE=ON \
  -DTHESEUS_BUILD_KERNEL_STRESS=ON
cmake --build "$THESEUS_BUILD" --parallel "${BUILD_JOBS:-4}" --target \
  theseus electrical_conductivity_tests_standard compact_conductivity_sampler_tests \
  electromagnetic_power_source_tests electromagnetic_power_host_caller_tests em_exchange_stress_tests
