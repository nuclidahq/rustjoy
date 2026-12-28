#!/bin/bash
# Make src/rustjoy/kernels.txt: the results of the small numeric routines of
# NJOY2016, for the unit tests (see tools/kernels.f90).
#
# Usage: tools/kernels.sh NJOY2016_DIR WORK_DIR > src/rustjoy/kernels.txt
#
# NJOY2016_DIR is a checkout of commit ab27c64, and WORK_DIR a new directory.
# The routines are private in their modules: the copies of the source files
# here have a line that makes them public.
set -e
N=$(cd "$1/src" && pwd); W=$2; T=$(cd "$(dirname "$0")" && pwd)
if [ -e "$W" ]; then echo "$W exists; give a new directory" >&2; exit 1; fi
mkdir -p "$W"; cd "$W"
copy() {  # copy FILE [routine,routine...]
  sed "0,/^ *private *$/s/^ *private *$/   private\n   ${2:+public::$2}/" "$N/$1.f90" > "$1.f90"
  USED="$USED $1.f90"
}
copy vers; copy locale; copy phys; copy mainio; copy util; copy mathm
copy endf
copy samm sinsix,pf
copy broadr hnabb
copy reconr facts,facphi,unfac,gnrl,w
copy heatr df,sed,bacha,break
copy thermr terp,form
copy unresr uunfac,uw
copy purr unfac2,uw2,fsort,fsrch
copy leapr besk1,bfact,terps,bt,sumh,formf
copy groupr bach,terpu
copy errorr efacphi,efacts,eunfac
copy acecm
gfortran -O0 -fwrapv -w -o kernels $USED "$T/kernels.f90" >&2
./kernels
