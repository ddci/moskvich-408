#!/bin/zsh
# final_renders.sh - 4K studio renders of the car, then the print kit
cd ${0:A:h}; P=../.venv/bin/python; O=../out/renders
$P render.py 192 3840x2160 $O front34 rear34 front34r side front rear top detail_front detail_rear interior wheel low
$P kitrender.py 96 2560x1600 $O front34 rear34 exploded plates
