#!/usr/bin/env bash
# Shared native build entry point for developers and pip (PEP 517/660).
set -euo pipefail
ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT_DIR"

action="${FPM_ACTION:-build}"
case "$action" in
  build|run|test|install) ;;
  *) echo "Unknown FPM_ACTION: $action" >&2; exit 2 ;;
esac
if [[ "$action" == test ]]; then
  FPM_PROFILE="${FPM_PROFILE:-${PROFILE:-debug}}"
else
  FPM_PROFILE="${FPM_PROFILE:-${PROFILE:-release}}"
fi
profile="${INSTALL_PROFILE:-auto}"
if [[ "$profile" == auto ]]; then
  # The active target system takes precedence over the login hostname.
  case ":${LOADEDMODULES:-}:" in
    *:SysA/*:*) profile=camphor ;;
    *:SysB/*:*|*:SysCL/*:*) profile=laurel ;;
    *:SysC/*:*) profile=cinnamon ;;
    *:SysG/*:*) profile=gardenia ;;
    *)
      case "$(hostname -s)" in
        camphor*) profile=camphor ;;
        laurel*) profile=laurel ;;
        cinnamon*) profile=cinnamon ;;
        gardenia*) profile=gardenia ;;
        *) profile=generic ;;
      esac ;;
  esac
fi
if [[ ! "$profile" =~ ^[a-zA-Z0-9_-]+$ || "$profile" == common || "$profile" == intel || ! -f "env/$profile.env" ]]; then
  echo "Unknown INSTALL_PROFILE: $profile (see env/README.md)" >&2
  exit 2
fi
source env/common.env
source "env/$profile.env"
if [[ "${USE_MODULES:-0}" == 1 ]]; then
  if ! type module >/dev/null 2>&1 && [[ -f /usr/share/Modules/init/bash ]]; then
    source /usr/share/Modules/init/bash
  fi
  if ! type module >/dev/null 2>&1; then
    echo "Profile $profile needs Modules; load the compiler and use USE_MODULES=0, or select generic." >&2
    exit 2
  fi
  # Deliberately keep Sys*: selecting a compiler must not switch the scheduler.
  IFS=: read -r -a loaded_modules <<< "${LOADEDMODULES:-}"
  for item in "${loaded_modules[@]}"; do
    case "$item" in PrgEnv*) module unload "$item" ;; esac
  done
  read -r -a requested_modules <<< "${MODULES_TO_LOAD}"
  module load "${requested_modules[@]}"
  module list
fi
# Programming-environment modules may export FC for a different compiler family.
# Use fpm's explicit override, otherwise the selected profile's compiler.
compiler="${FPM_FC:-${GRAIN_DEFAULT_FC}}"
flags="${FPM_FFLAGS-${FFLAGS}}"
link_flags="${FPM_LDFLAGS-${LDFLAGS:-}}"
case "${MPI:-0}" in
  0) ;;
  1)
    if [[ -z "${FPM_FC:-}" ]]; then
      case "$GRAIN_DEFAULT_FC" in
        ifx) compiler=mpiifx ;;
        *) compiler=mpifort ;;
      esac
    fi
    flags="${flags:+$flags }-DGRAIN_MPI"
    ;;
  *) echo 'MPI must be 0 or 1.' >&2; exit 2 ;;
esac
command -v "${FPM:-fpm}" >/dev/null || { echo "fpm is required" >&2; exit 2; }
command -v "$compiler" >/dev/null || { echo "Fortran compiler not found: $compiler" >&2; exit 2; }
cmd=("${FPM:-fpm}" "$action" --compiler "$compiler" --profile "$FPM_PROFILE")
[[ -z "$flags" ]] || cmd+=(--flag "$flags")
[[ -z "$link_flags" ]] || cmd+=(--link-flag "$link_flags")
[[ "$action" != install ]] || cmd+=(--prefix "${PREFIX:-${HOME}/.local}")
printf '[GRAIN] environment=%s compiler=%s profile=%s flags=%s\n' "$profile" "$compiler" "$FPM_PROFILE" "$flags"
# Prevent fpm's own OpenMP affinity from pinning every compiler/test to one CPU.
export OMP_PROC_BIND="${OMP_PROC_BIND:-false}"
exec "${cmd[@]}" "$@"
