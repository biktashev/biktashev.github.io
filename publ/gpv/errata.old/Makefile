SHELL = /bin/csh

gpeq.html: gpeq.tex gpeq.aux
	if (-e gpeq) /bin/rm -r gpeq
	l2h -split 0 gpeq

gpeq.aux: gpeq.tex
	late gpeq
