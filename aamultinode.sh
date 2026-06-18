#!/usr/bin/env bash

echo "Started on host: ${HOSTNAME}."

LUSTRE_APPS="/lustre_archive/apps/tdsoft"
AADIR="${LUSTRE_APPS}/aamulti"
AAEXE="${AADIR}/build/astro-accelerate"
AACFG="${AADIR}/configs/gmrt.txt"

source "${LUSTRE_APPS}/env.sh"
"${AAEXE}" "${AACFG}"
