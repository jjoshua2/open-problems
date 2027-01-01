#!/usr/bin/env bash
# Run a command so that it cannot read this user's files, reach the network or see other processes,
# without root: new user, mount, network and PID namespaces (unshare -rmnpf). Inside, $HOME,
# /scratch/$USER, /tmp, /var/tmp, /dev/shm and /run/user/<uid> are empty; only the paths named come
# back, at the same place: <rw dir> writable, each --ro path read-only. Every process the command
# starts ends with it (its own PID namespace). GPUs stay usable (/dev is untouched).
#
#   maintainer/jail.sh <rw dir> [--ro <path>]... -- <command> [args]
#
# The command starts in <rw dir> with an empty environment except PATH, HOME=<rw dir>/.home,
# TMPDIR=<rw dir>/.tmp, and CUDA_VISIBLE_DEVICES, XLA_PYTHON_CLIENT_PREALLOCATE,
# XLA_PYTHON_CLIENT_MEM_FRACTION, OPENBLAS_NUM_THREADS and OMP_NUM_THREADS (each passed through when set).
# OPENBLAS_NUM_THREADS (2026-12-29): without it OpenBLAS sizes its buffers to every core of a large host and aborts
# with "too many memory regions" (Open Problems #428 on a host with many cores).
set -euo pipefail
rw=$(realpath "$1"); shift
ro=()
while [[ ${1-} == --ro ]]; do ro+=("$(realpath "$2")"); shift 2; done
[[ ${1-} == -- ]] && shift
(( $# )) || { echo "usage: jail.sh <rw dir> [--ro <path>]... -- <command> [args]" >&2; exit 2; }
exec env HIDE_HOME="$HOME" HIDE_USER="$(id -un)" HIDE_UID="$(id -u)" ${CUDA_VISIBLE_DEVICES+JAIL_CVD="$CUDA_VISIBLE_DEVICES"} \
  ${XLA_PYTHON_CLIENT_PREALLOCATE+JAIL_XPA="$XLA_PYTHON_CLIENT_PREALLOCATE"} \
  ${XLA_PYTHON_CLIENT_MEM_FRACTION+JAIL_XMF="$XLA_PYTHON_CLIENT_MEM_FRACTION"} \
  ${OPENBLAS_NUM_THREADS+JAIL_OBT="$OPENBLAS_NUM_THREADS"} ${OMP_NUM_THREADS+JAIL_OMP="$OMP_NUM_THREADS"} \
  unshare -rmnpf --mount-proc bash -c '
set -euo pipefail
rw=$1; n=$2; shift 2; ro=("${@:1:$n}"); shift "$n"
keep=("$rw" "${ro[@]}")
# 1. park every kept path on a tmpfs at /mnt, 2. cover the private directories with empty tmpfs,
# 3. mount the kept paths back where they were, read-only except rw, 4. drop the parking place.
mount -t tmpfs park /mnt
for i in "${!keep[@]}"; do mkdir "/mnt/$i"; mount --rbind "${keep[$i]}" "/mnt/$i"; done
for d in "$HIDE_HOME" "/scratch/$HIDE_USER" /tmp /var/tmp /dev/shm "/run/user/$HIDE_UID"; do
  [[ -d $d ]] && mount -t tmpfs -o mode=755 jail "$d"
done
for i in "${!keep[@]}"; do mkdir -p "${keep[$i]}"; mount --rbind "/mnt/$i" "${keep[$i]}"; done
for p in "${ro[@]}"; do mount -o remount,bind,ro "$p"; done
umount -l /mnt
mkdir -p "$rw/.home" "$rw/.tmp"
cd "$rw"
exec env -i PATH=/usr/local/bin:/usr/bin:/bin HOME="$rw/.home" TMPDIR="$rw/.tmp" \
  ${JAIL_CVD+CUDA_VISIBLE_DEVICES="$JAIL_CVD"} ${JAIL_XPA+XLA_PYTHON_CLIENT_PREALLOCATE="$JAIL_XPA"} \
  ${JAIL_XMF+XLA_PYTHON_CLIENT_MEM_FRACTION="$JAIL_XMF"} ${JAIL_OBT+OPENBLAS_NUM_THREADS="$JAIL_OBT"} \
  ${JAIL_OMP+OMP_NUM_THREADS="$JAIL_OMP"} "$@"
' jail "$rw" "${#ro[@]}" "${ro[@]}" "$@"
