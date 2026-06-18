#!/usr/bin/env bash

echo " ________  ________  _____ ______   ___  ___  ___   _________  ___    "
echo "│╲   __  ╲│╲   __  ╲│╲   _ ╲  _   ╲│╲  ╲│╲  ╲│╲  ╲ │╲___   ___╲╲  ╲    "
echo "╲ ╲  ╲│╲  ╲ ╲  ╲│╲  ╲ ╲  ╲╲╲__╲ ╲  ╲ ╲  ╲╲╲  ╲ ╲  ╲╲│___ ╲  ╲_╲ ╲  ╲   "
echo " ╲ ╲   __  ╲ ╲   __  ╲ ╲  ╲╲│__│ ╲  ╲ ╲  ╲╲╲  ╲ ╲  ╲    ╲ ╲  ╲ ╲ ╲  ╲  "
echo "  ╲ ╲  ╲ ╲  ╲ ╲  ╲ ╲  ╲ ╲  ╲    ╲ ╲  ╲ ╲  ╲╲╲  ╲ ╲  ╲____╲ ╲  ╲ ╲ ╲  ╲ "
echo "   ╲ ╲__╲ ╲__╲ ╲__╲ ╲__╲ ╲__╲    ╲ ╲__╲ ╲_______╲ ╲_______╲ ╲__╲ ╲ ╲__╲"
echo "    ╲│__│╲│__│╲│__│╲│__│╲│__│     ╲│__│╲│_______│╲│_______│╲│__│  ╲│__│"
echo "                                                                       "
echo
echo "Multi-beam version of AstroAccelerate, designed for SPOTLIGHT."
echo "Copyright (c) 2025, The SPOTLIGHT Team."
echo "This version of AA: https://github.com/nsmspotlight/aamulti"
echo "The original version of AA: https://github.com/AstroAccelerateOrg/astro-accelerate"
echo
echo

LUSTRE_APPS="/lustre_archive/apps/tdsoft"
AADIR="${LUSTRE_APPS}/aamulti"
AANODE="${AADIR}/aamultinode.sh"
HOSTS="${AADIR}/configs/hosts.txt"
RANKS="${AADIR}/configs/ranks.txt"

source "${LUSTRE_APPS}/env.sh"
mpirun \
  -np 16 \
  --hostfile "${HOSTS}" \
  --map-by "rankfile:file=${RANKS}" \
  "${AANODE}"
