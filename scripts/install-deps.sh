#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="${ROOT_DIR:-$(pwd)}"
TPL_DIR="${TPL_DIR:-$ROOT_DIR/tpl}"
SRC_DIR="${SRC_DIR:-$TPL_DIR/src}"
BUILD_DIR="${BUILD_DIR:-$TPL_DIR/build}"
PREFIX="${PREFIX:-$TPL_DIR/install}"
LOG_DIR="${LOG_DIR:-$TPL_DIR/logs}"

INSTALL_GKLIB="${INSTALL_GKLIB:-YES}"
INSTALL_METIS="${INSTALL_METIS:-YES}"
INSTALL_HYPRE="${INSTALL_HYPRE:-YES}"
INSTALL_MFEM="${INSTALL_MFEM:-YES}"
INSTALL_PLATO="${INSTALL_PLATO:-NO}"
INSTALL_DATABASE="${INSTALL_DATABASE:-NO}"
INSTALL_FLUX="${INSTALL_FLUX:-NO}"
GKLIB_PREFIX="${GKLIB_PREFIX:-$PREFIX}"

for setting in INSTALL_GKLIB INSTALL_METIS INSTALL_HYPRE INSTALL_MFEM INSTALL_PLATO INSTALL_DATABASE INSTALL_FLUX; do
  case "${!setting}" in
    YES|NO) ;;
    *) echo "ERROR: $setting must be YES or NO" >&2; exit 2 ;;
  esac
done

# Explicit selection overrides the default package set. Existing INSTALL_* flags
# remain supported when --only is absent.
action="${1:-all}"
if [[ $# -gt 0 ]]; then shift; fi
case "$action" in
  prepare|build|all) ;;
  *) echo "Usage: $0 [prepare|build|all] [--only package[,package...]]" >&2; exit 2 ;;
esac
if [[ $# -gt 0 ]]; then
  if [[ $# -ne 2 || "$1" != --only || -z "$2" ]]; then
    echo "Usage: $0 [prepare|build|all] [--only package[,package...]]" >&2
    exit 2
  fi
  INSTALL_GKLIB=NO INSTALL_METIS=NO INSTALL_HYPRE=NO INSTALL_MFEM=NO
  INSTALL_PLATO=NO INSTALL_DATABASE=NO INSTALL_FLUX=NO
  IFS=',' read -r -a requested_packages <<< "$2"
  for package in "${requested_packages[@]}"; do
    case "$package" in
      gklib|GKlib) INSTALL_GKLIB=YES ;;
      metis|METIS) INSTALL_METIS=YES ;;
      hypre) INSTALL_HYPRE=YES ;;
      mfem) INSTALL_MFEM=YES ;;
      plato) INSTALL_PLATO=YES ;;
      database) INSTALL_DATABASE=YES ;;
      flux|Flux) INSTALL_FLUX=YES ;;
      *) echo "ERROR: Unknown package '$package' in --only" >&2; exit 2 ;;
    esac
  done
fi

selected_packages=()
[[ "$INSTALL_GKLIB" == NO ]] || selected_packages+=(GKlib)
[[ "$INSTALL_METIS" == NO ]] || selected_packages+=(METIS)
[[ "$INSTALL_HYPRE" == NO ]] || selected_packages+=(hypre)
[[ "$INSTALL_MFEM" == NO ]] || selected_packages+=(mfem)
[[ "$INSTALL_PLATO" == NO ]] || selected_packages+=(plato)
[[ "$INSTALL_DATABASE" == NO ]] || selected_packages+=(database)
[[ "$INSTALL_FLUX" == NO ]] || selected_packages+=(Flux)

JOBS="${JOBS:-4}"
DEVICE="${DEVICE:-cpu}"       # cpu, cuda, hip
CUDA_ARCH="${CUDA_ARCH:-75}"
HIP_ARCH="${HIP_ARCH:-}"

export CC="${CC:-mpicc}"
export CXX="${CXX:-mpicxx}"
export FC="${FC:-mpif90}"

GKLIB_REPO="${GKLIB_REPO:-https://github.com/KarypisLab/GKlib.git}"
GKLIB_REF="${GKLIB_REF:-master}"

METIS_REPO="${METIS_REPO:-https://github.com/KarypisLab/METIS.git}"
METIS_REF="${METIS_REF:-master}"

HYPRE_REPO="${HYPRE_REPO:-https://github.com/hypre-space/hypre.git}"
HYPRE_REF="${HYPRE_REF:-master}"

MFEM_REPO="${MFEM_REPO:-https://github.com/mfem/mfem.git}"
MFEM_REF="${MFEM_REF:-master}"

PLATO_REPO="${PLATO_REPO:-https://github.com/chess-uiuc/plato.git}"
PLATO_REF="${PLATO_REF:-main}"

THERMO_DATABASE_REPO="${THERMO_DATABASE_REPO:-https://github.com/chess-uiuc/database.git}"
THERMO_DATABASE_REF="${THERMO_DATABASE_REF:-main}"

# There is no published default repository for the extracted Flux library yet.
# Set FLUX_REPO to a local Git repository (or its eventual remote location).
FLUX_REPO="${FLUX_REPO:-}"
FLUX_REF="${FLUX_REF:-HEAD}"
FLUX_BUILD_TYPE="${FLUX_BUILD_TYPE:-Release}"
if [[ "$INSTALL_FLUX" == YES && "$action" != build && -z "$FLUX_REPO" ]]; then
  echo "ERROR: Set FLUX_REPO to the Flux Git repository when preparing Flux." >&2
  exit 2
fi

mkdir -p "$SRC_DIR" "$BUILD_DIR" "$PREFIX" "$LOG_DIR"

STAMP="$(date +%Y%m%d-%H%M%S)"
MANIFEST="$LOG_DIR/deps-build-$STAMP.txt"

log() {
  echo "$*" | tee -a "$MANIFEST"
}

run_logged() {
  local name="$1"
  shift
  log ""
  log "### $name"
  log "PWD: $(pwd)"
  log "COMMAND: $*"
  "$@" 2>&1 | tee "$LOG_DIR/${STAMP}-${name}.log"
}

record_system_info() {
  {
    echo "Dependency build manifest"
    echo "Date: $(date)"
    echo "Host: $(hostname)"
    echo "ROOT_DIR: $ROOT_DIR"
    echo "TPL_DIR: $TPL_DIR"
    echo "SRC_DIR: $SRC_DIR"
    echo "BUILD_DIR: $BUILD_DIR"
    echo "PREFIX: $PREFIX"
    echo "LOG_DIR: $LOG_DIR"
    echo "JOBS: $JOBS"
    for setting in INSTALL_GKLIB INSTALL_METIS INSTALL_HYPRE INSTALL_MFEM INSTALL_PLATO INSTALL_DATABASE INSTALL_FLUX; do
      echo "$setting: ${!setting}"
    done
    echo "FLUX_REPO: $FLUX_REPO"
    echo "FLUX_REF: $FLUX_REF"
    echo "FLUX_BUILD_TYPE: $FLUX_BUILD_TYPE"
    echo "DEVICE: $DEVICE"
    echo "CUDA_ARCH: $CUDA_ARCH"
    echo "HIP_ARCH: $HIP_ARCH"
    echo "CC: $CC"
    echo "CXX: $CXX"
    echo ""
    echo "Tool versions:"
    command -v "$CC" >/dev/null 2>&1 && "$CC" --version | head -n 1 || true
    command -v "$CXX" >/dev/null 2>&1 && "$CXX" --version | head -n 1 || true
    command -v cmake >/dev/null 2>&1 && cmake --version | head -n 1 || true
    command -v git >/dev/null 2>&1 && git --version || true
    command -v nvcc >/dev/null 2>&1 && nvcc --version | tail -n 1 || true
    command -v hipcc >/dev/null 2>&1 && hipcc --version | head -n 1 || true
    echo ""
  } | tee "$MANIFEST"
}

clone_or_update() {
  local repo="$1"
  local ref="$2"
  local dir="$3"

  if [[ ! -d "$dir/.git" ]]; then
    run_logged "clone-$(basename "$dir")" git clone "$repo" "$dir"
  fi

  cd "$dir"
  run_logged "fetch-$(basename "$dir")" git fetch "$repo" "$ref"
  run_logged "checkout-$(basename "$dir")" git checkout --detach FETCH_HEAD
  # run_logged "fetch-$(basename "$dir")" git fetch --all --tags
  # run_logged "checkout-$(basename "$dir")" git checkout "$ref"

  log ""
  log "Repo provenance: $dir"
  log "Remote:"
  git remote -v | tee -a "$MANIFEST"
  log "HEAD:"
  git rev-parse HEAD | tee -a "$MANIFEST"
  log "Describe:"
  git describe --tags --always --dirty 2>/dev/null | tee -a "$MANIFEST" || true
  log "Status:"
  git status --short | tee -a "$MANIFEST"
  cd - >/dev/null
}

build_gklib() {
  local src="$SRC_DIR/GKlib"

  cd "$src"

  run_logged "gklib-distclean" make distclean || true
  run_logged "gklib-config" make config shared=0 cc="$CC" prefix="$PREFIX"
  run_logged "gklib-build" make -j "$JOBS"
  run_logged "gklib-install" make install

  cd - >/dev/null
}

build_metis() {
  local src="$SRC_DIR/METIS"

  cd "$src"

  run_logged "metis-distclean" make distclean || true
  #  gklib_path="$SRC_DIR/GKlib"
  if [[ ! -f "$GKLIB_PREFIX/include/GKlib.h" ]]; then
    echo "ERROR: METIS requires installed GKlib; set GKLIB_PREFIX to its installation prefix." >&2
    exit 1
  fi
  run_logged "metis-config" make config shared=0 cc="$CC" prefix="$PREFIX" gklib_path="$GKLIB_PREFIX"
  run_logged "metis-build" make -j "$JOBS"
  run_logged "metis-install" make install

  cd - >/dev/null
}

build_plato() {
    local src="$SRC_DIR/plato"

    cd "$src"

    run_logged "plato-distclean" make distclean || true
    run_logged "plato-autogen" ./autogen.sh
    run_logged "plato-config" ./configure --prefix="$PREFIX"
    run_logged "plato-build" make
    run_logged "plato-install" make install

    cd - >/dev/null
}

build_thermo_database() {
    local src="$SRC_DIR/database"
    cd $SRC_DIR
    local asrc="$(pwd)"

    cd "$PREFIX"
    ln -sf "${asrc}/database" .
    cd - >/dev/null
}

build_hypre() {
  local src="$SRC_DIR/hypre/src"

  cd "$src"

  local opts=(
    "--with-MPI"
    "--disable-fortran"
    "--prefix=$PREFIX"
    "--enable-mixedint"
    "--without-umpire"
  )

  case "$DEVICE" in
    cpu)
      ;;
    cuda)
      # opts+=("--with-cuda" "--with-gpu-arch=$CUDA_ARCH" "--with-umpire-include=${PREFIX}/include" "--with-umpire-lib-dirs=${PREFIX}/lib" "--with-umpire-libs=\"umpire camp\"")
      opts+=("--with-cuda" "--with-gpu-arch=$CUDA_ARCH")
      ;;
    hip)
      opts+=("--with-hip" "--enable-mixedint")
      if [[ -n "$HIP_ARCH" ]]; then
        opts+=("--with-gpu-arch=$HIP_ARCH")
      fi
      ;;
    *)
      echo "ERROR: unknown DEVICE=$DEVICE. Use cpu, cuda, or hip."
      exit 1
      ;;
  esac

  log ""
  log "HYPRE configure options:"
  printf '  %q\n' ./configure "${opts[@]}" | tee -a "$MANIFEST"

  run_logged "hypre-configure" ./configure "${opts[@]}"
  run_logged "hypre-build" make -j "$JOBS"
  run_logged "hypre-install" make install

  cd - >/dev/null
}

build_mfem() {
  local src="$SRC_DIR/mfem"
  local build="$BUILD_DIR/mfem"

  rm -rf "$build"
  mkdir -p "$build"

  cd "$build"

  local opts=(
    "$src"
    "-DCMAKE_INSTALL_PREFIX=$PREFIX"
    "-DCMAKE_PREFIX_PATH=$PREFIX${CMAKE_PREFIX_PATH:+;$CMAKE_PREFIX_PATH}"
    "-DMFEM_USE_MPI=YES"
    "-DMFEM_USE_METIS_5=YES"
  )
  if [[ -n "${METIS_DIR:-}" ]]; then opts+=("-DMETIS_DIR=$METIS_DIR"); fi
  if [[ -n "${HYPRE_DIR:-}" ]]; then opts+=("-DHYPRE_DIR=$HYPRE_DIR"); fi

  case "$DEVICE" in
    cpu)
      ;;
    cuda)
      opts+=("-DMFEM_USE_CUDA=YES" "-DMFEM_CUDA_ARCH=$CUDA_ARCH" "-DCUDA_ARCH=$CUDA_ARCH")
      ;;
    hip)
      opts+=("-DMFEM_USE_HIP=YES")
      ;;
  esac

  log ""
  log "MFEM CMake options:"
  printf '  %q\n' cmake "${opts[@]}" | tee -a "$MANIFEST"

  run_logged "mfem-cmake" cmake "${opts[@]}"
  run_logged "mfem-build" make -j "$JOBS"
  run_logged "mfem-install" make install

  cd - >/dev/null
}

build_flux() {
  # Flux workers use host execution, including with a CUDA-enabled MFEM.
  # Use the same installed MFEM/MPI as Theseus; do not build a second MFEM.
  run_logged "flux-cmake" cmake -S "$SRC_DIR/Flux" -B "$BUILD_DIR/Flux" \
    "-DCMAKE_BUILD_TYPE=$FLUX_BUILD_TYPE" \
    "-DCMAKE_C_COMPILER=$CC" "-DCMAKE_CXX_COMPILER=$CXX" \
    "-DCMAKE_INSTALL_PREFIX=$PREFIX" \
    "-DCMAKE_PREFIX_PATH=$PREFIX${CMAKE_PREFIX_PATH:+;$CMAKE_PREFIX_PATH}" \
    -DFLUX_WITH_PRECICE=OFF -DFLUX_BUILD_REFERENCE=OFF -DBUILD_TESTING=OFF
  run_logged "flux-build" cmake --build "$BUILD_DIR/Flux" --parallel "$JOBS"
  run_logged "flux-install" cmake --install "$BUILD_DIR/Flux"
}

record_final_summary() {
  log ""
  log "Installed TPL prefix:"
  log "$PREFIX"
  log ""
  log "Use for your application:"
  log "  -DCMAKE_PREFIX_PATH=$PREFIX"
  log ""
  log "Manifest:"
  log "$MANIFEST"
}

prepare_sources() {
  record_system_info

  for package in "${selected_packages[@]}"; do
    case "$package" in
      GKlib) clone_or_update "$GKLIB_REPO" "$GKLIB_REF" "$SRC_DIR/GKlib" ;;
      METIS) clone_or_update "$METIS_REPO" "$METIS_REF" "$SRC_DIR/METIS" ;;
      hypre) clone_or_update "$HYPRE_REPO" "$HYPRE_REF" "$SRC_DIR/hypre" ;;
      mfem) clone_or_update "$MFEM_REPO" "$MFEM_REF" "$SRC_DIR/mfem" ;;
      plato) clone_or_update "$PLATO_REPO" "$PLATO_REF" "$SRC_DIR/plato" ;;
      database) clone_or_update "$THERMO_DATABASE_REPO" "$THERMO_DATABASE_REF" "$SRC_DIR/database" ;;
      Flux) clone_or_update "$FLUX_REPO" "$FLUX_REF" "$SRC_DIR/Flux" ;;
    esac
  done

  # This file identifies the exact sources and build configuration.
  {
    for setting in INSTALL_GKLIB INSTALL_METIS INSTALL_HYPRE INSTALL_MFEM INSTALL_PLATO INSTALL_DATABASE INSTALL_FLUX; do
      printf '%s=%s\n' "$setting" "${!setting}"
    done
    printf 'CMAKE_PREFIX_PATH=%s\nGKLIB_PREFIX=%s\nMETIS_DIR=%s\nHYPRE_DIR=%s\n' \
      "${CMAKE_PREFIX_PATH:-}" "$GKLIB_PREFIX" "${METIS_DIR:-}" "${HYPRE_DIR:-}"
    for name in "${selected_packages[@]}"; do
      printf '%s %s\n' \
        "$name" \
        "$(git -C "$SRC_DIR/$name" rev-parse HEAD)"
    done

    printf 'FLUX_REPO=%s\nFLUX_REF=%s\nFLUX_BUILD_TYPE=%s\n' "$FLUX_REPO" "$FLUX_REF" "$FLUX_BUILD_TYPE"
    printf 'DEVICE=%s\nCUDA_ARCH=%s\nHIP_ARCH=%s\n' \
      "$DEVICE" "$CUDA_ARCH" "$HIP_ARCH"

    printf 'CC=%s\nCXX=%s\nFC=%s\n' "$CC" "$CXX" "$FC"
    for compiler in "$CC" "$CXX" "$FC"; do
      if command -v "$compiler" >/dev/null 2>&1; then "$compiler" --version; fi
    done

    # Include MPI implementation details when available.
    if command -v ompi_info >/dev/null 2>&1; then
      ompi_info --version
    fi
    if command -v mpichversion >/dev/null 2>&1; then
      mpichversion
    fi

    if [[ "$DEVICE" == cuda ]]; then
      nvcc --version
    elif [[ "$DEVICE" == hip ]]; then
      hipcc --version
    fi
  } > "$TPL_DIR/deps-cache-input.txt"

  cat "$TPL_DIR/deps-cache-input.txt"
}

build_sources() {
  for package in "${selected_packages[@]}"; do
    if [[ ! -d "$SRC_DIR/$package" ]]; then
      echo "ERROR: Missing prepared sources for $package: $SRC_DIR/$package. Run prepare for the selected packages." >&2
      exit 1
    fi
    case "$package" in
      GKlib) build_gklib ;;
      METIS) build_metis ;;
      hypre) build_hypre ;;
      mfem) build_mfem ;;
      plato) build_plato ;;
      database) build_thermo_database ;;
      Flux) build_flux ;;
    esac
  done
  record_final_summary
}

case "$action" in
  prepare)
    prepare_sources
    ;;
  build)
    # Use the sources already fetched by the prepare step.
    # Do not fetch again: these commits identify the cache.
    record_system_info
    build_sources
    ;;
  all)
    prepare_sources
    build_sources
    ;;
  *)
    echo "Usage: $0 [prepare|build|all]" >&2
    exit 1
    ;;
esac
