%.pdf: %.eps
	$(COMMENT)
	epstopdf.pl --autorotate=All --outfile=$@  $<

#box3D-scaling-crn.png: box3D-scaling-crn.gnu box3D-scaling-crn.txt
#box3D-scaling-crn.ppm: box3D-scaling-crn.gnu box3D-scaling-crn.txt
box3D-scaling-crn.eps: box3D-scaling-crn.gnu box3D-scaling-crn.txt
	gnuplot $< > $@
