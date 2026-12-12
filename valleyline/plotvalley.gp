#!/usr/bin/env gnuplot -c
# Examples:
#   ../plotvalley.gp -39.97698974609375 "2024-01-07-mace-128-L2_epoch-199.model"
#   ../plotvalley.gp -41.27811186081246 "2024-01-07-mace-128-L2_epoch-199.model
#   with D3 van der Waals correction"
## 
eng= ARG1 + 0.0
set terminal postscript eps enhanced color 'Times-Roman,18'
set output 'plotvalley.eps'
set encoding iso_8859_1
set format x '%.1f'
set xtics 0.1
set xrange [0:0.5]
set key left top
set ylabel '{/Times-Italic E} - {/Times-Italic E}^0 [eV]'
set lmargin 9

set size 0.5,1
set multiplot
set origin 0.0, 0.4
set size 0.5,0.6
set yrange [-0.07:0.12]
set format y '%.2f'
set ytics 0.02
set label 1 ARG2 at 0.02,0.06 noenhanced font  'Times-Roman,12'
plot 'bto.dat' index 0 u 1:($2-eng) t '[001]' w lp lw 3 dt(2,2),\
     ''        index 1 u 1:($2-eng) t '[110]' w lp lw 3 dt(5,2),\
     ''        index 2 u 1:($2-eng) t '[111]' w lp lw 3

set origin 0.0, 0.0
unset yrange
set size 0.5,0.44
set xlabel '{/Times-Italic u} [\305]'
set ylabel "normalized displacement\n for [001] distortion"
set nokey
set yrange [-0.6:0.8]
set format y '%.1f'
set ytics 0.2
unset label 1
set label 2 'Ba'          at 0.02, 0.3  tc lt 4
set label 3 'Ti'          at 0.02, 0.65 tc lt 6
set label 4 'O_I, O_{II}' at 0.02,-0.3  tc lt 8
set label 5 'O_{III}'     at 0.02,-0.45 tc lt 7
plot 'bto.dat' index 0 u 1:3 w lp lw 3 lt 4,\
     ''        index 0 u 1:4 w lp lw 3 lt 6 dt(5,2),\
     ''        index 0 u 1:5 w lp lw 3 lt 7 dt(2,2),\
     ''        index 0 u 1:7 w lp lw 3 lt 8 dt(5,2,2,2)

#    ''        index 0 u 1:6 w lp lw 3 lt 5,\
set nomultiplot
unset multiplot
set output
!epstopdf plotvalley.eps
#Local variables:
#  compile-command: "./plotvalley.gp"
#End:
