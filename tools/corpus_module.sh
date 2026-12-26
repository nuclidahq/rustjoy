#!/bin/bash
# Build the test corpora of one module, as tools/ci_module.sh does, without
# running anything. Used by the "pure-libm platforms" workflow, which runs the
# corpora on several operating systems (see tools/platform_digest.py).
#
# Usage: tools/corpus_module.sh MODULE NJOY2016_DIR OUT_DIR
#
# Each corpus goes to OUT_DIR/SET, where SET is the name that ci_module.sh
# gives it (for example thermr and thermr-var). Keep the corpus commands the
# same as in ci_module.sh. The text cases (make_variants_text.py) are not here:
# text does not depend on the libm.
set -e
M=$1
N=$(cd "$2" && pwd); O=$3
R=$(cd "$(dirname "$0")/.." && pwd)
if [ -e "$O" ]; then echo "$O exists; give a new directory" >&2; exit 1; fi
mkdir -p "$O"; O=$(cd "$O" && pwd)
T="$O/.tmp"

case $M in
  reconr)
    python3 "$R/tools/build_corpus.py" "$N" "$O/reconr"
    python3 "$R/tools/make_variants.py" "$O/reconr" 02_1_a 18_1_a 36_1_a 82_2_a 19_1_a 26_1_a 81_1_a 60_1_a 21_1
    python3 "$R/tools/make_synthetic.py" "$N" "$O/reconr"
    ;;
  broadr)
    python3 "$R/tools/build_corpus.py" "$N" "$O/broadr" --module broadr
    BB="01_1 36_1_a 19_1 28_1_a 60_1_a 02_1 02_1_a"
    mkdir -p "$O/broadr-var"
    for b in $BB; do cp -a "$O/broadr/$b" "$O/broadr-var/"; done
    python3 "$R/tools/make_variants_broadr.py" "$O/broadr-var" $BB --multi 02_1 1056
    ;;
  leapr)
    python3 "$R/tools/build_corpus.py" "$N" "$O/leapr" --module leapr
    python3 "$R/tools/make_variants_leapr.py" "$O/leapr-var"
    ;;
  dtfr)
    python3 "$R/tools/build_corpus.py" "$N" "$O/dtfr" --module dtfr
    python3 "$R/tools/make_variants_dtfr.py" "$N" "$T/dtfr-work" "$O/dtfr-var"
    ;;
  mixr|resxsr|powr)
    python3 "$R/tools/make_variants_$M.py" "$N" "$O/$M-var"
    ;;
  heatr|moder|thermr|unresr|gaspr|purr|gaminr|groupr|errorr|covr|plotr|matxsr|wimsr|ccccr)
    python3 "$R/tools/build_corpus.py" "$N" "$O/$M" --module "$M"
    python3 "$R/tools/make_variants_$M.py" "$N" "$O/$M-var"
    ;;
  viewr)
    python3 "$R/tools/build_corpus.py" "$N" "$O/viewr" --module viewr
    python3 "$R/tools/make_variants_viewr.py" "$O/viewr-var"
    ;;
  acer)
    python3 "$R/tools/build_corpus.py" "$N" "$O/acer" --module acer
    python3 "$R/tools/make_variants_acer.py" "$N" "$O/acer" "$O/acer-var"
    ;;
  *) echo "unknown module: $M" >&2; exit 2;;
esac
echo "corpora: $(cd "$O" && ls -d */ | tr -d / | tr '\n' ' ')"
