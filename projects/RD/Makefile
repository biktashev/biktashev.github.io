report.pdf: ~/Grants/2009/RD/FinalReport/Submitted/report.pdf
	cp -p $< $@
.PHONY: update
update:
	rsync -vazu index.html report.pdf vadim@vadim.maths.liv.ac.uk:public_html/projects/RD/
