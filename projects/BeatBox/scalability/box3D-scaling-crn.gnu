set term post eps color 'Times-Roman' 24
#set term pbm medium color 
#set term png medium
set key top left Left
set logscale x
set xlabel 'Number of processors'
set xtics 1,4,1024
set logscale y
set ylabel 'Speedup'
set ytics 1,4,1024
plot \
     'box3D-scaling-crn.txt' u 1:1 tit 'ideal' w l lt -1, \
     'box3D-scaling-crn.txt' u 1:2 tit 'optimized' w lp lt 1, \
     'box3D-scaling-crn.txt' u 1:3 tit 'non-optimized' w lp lt 3
