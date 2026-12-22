#!/bin/zsh
# usage: slice_test.sh <workdir>  - slices all plates of both projects with the installed Bambu Studio, two at a time per nozzle
W=$1; D=${0:A:h}/../out/print; D=${D:A}
one() { mkdir -p $W/sl$1_$2; /Applications/BambuStudio.app/Contents/MacOS/BambuStudio --debug 2 --slice $2 --export-3mf s.3mf --outputdir $W/sl$1_$2 $D/moskvich408_1-24_P2S_$1mm.3mf > $W/sl$1_$2/log.txt 2>&1; echo "nozzle $1 plate $2 rc $?"; }
for n in 0.4 0.2; do ( one $n 1 ) & ( for p in 2 3 4 5; do one $n $p; done ) & done; wait
