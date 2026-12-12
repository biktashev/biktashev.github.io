br.ps: REVISED/brprep.ps
	cp $< $@
br.pdf: br.ps
	ps2pdf $< $@
br.ps.gz: br.ps
	Gzip $<
