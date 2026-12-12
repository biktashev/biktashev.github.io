
#================================================
COMMENT=@echo make $@ because of $?
#COMMENT=-ls -lt $@ $+


%.eps: %.png
	pngtopnm $< | pnmtops -noturn -rle > $@

#================================================
bkl0.fc: bkl0.task
	bklrun.pl $+ $@
#bkl1.fc: bkldebug.pl bkl1.task bkl0.fc 
bkl1.fc: bkl1.task bkl0.fc 
	bklrun.pl $+ $@
bkl2.fc: bkl2.task bkl1.fc 
	bklrun.pl $+ $@
bkl-recon.eps: bkl-recon.pl  ${foreach n,0 1 2,bkl$n-recon.dat}
	bklrun.pl $+ > $@

bkl0-%.png: bkl0-0000%.png b-g.mx
	pngtopnm $< | ppm2ppm b-g.mx | pnmtopng > $@
bkl1-%.png: bkl1-0000%.png b-g.mx
	pngtopnm $< | ppm2ppm b-g.mx | pnmtopng > $@
bkl2-%.png: bkl2-0000%.png b-g.mx
	pngtopnm $< | ppm2ppm b-g.mx | pnmtopng > $@
ALLBKL=${foreach s,0 1 2,${foreach n,00 01 02 03 04 05 06 07 08 09 10 11,bkl$s-$n.eps}}
.PHONY: allbkl
allbkl: ${ALLBKL}


#================================================
fhn0.fc: fhn0.task
	fhnrun.pl $+ $@
#fhn1.fc: fhndebug.pl fhn1.task fhn0.fc 
fhn1.fc: fhn1.task fhn0.fc 
	${COMMENT}
	fhnrun.pl $+ $@
fhn2.fc: fhn2.task fhn1.fc 
	${COMMENT}
	fhnrun.pl $+ $@
fhn-recon.eps: fhn-recon.pl  ${foreach n,0 1 2,fhn$n-recon.dat}
	   $+ > $@

fhn0-%.png: fhn0-0000%.png b-g.mx
	pngtopnm $< | ppm2ppm b-g.mx | pnmtopng > $@
fhn1-%.png: fhn1-0000%.png b-g.mx
	pngtopnm $< | ppm2ppm b-g.mx | pnmtopng > $@
fhn2-%.png: fhn2-0000%.png b-g.mx
	pngtopnm $< | ppm2ppm b-g.mx | pnmtopng > $@
ALLFHN=${foreach s,0 1 2,${foreach n,00 01 02 03 04 05 06 07 08 09 10 11,fhn$s-$n.eps}}
.PHONY: allfhn
allfhn: ${ALLFHN}



# fhn1long.fc: fhnrun.pl fhn1long.task fhn1.fc 
# 	$+ $@
# fhn-flower.eps: fhn-flower.pl fhn1long-recon.dat
# 	   $+ > $@


#================================================
bkl-cruder.fc: bklrun.pl bkl-cruder.task bkl0.fc
	      $+ $@
bkl-crude.fc: bklrun.pl bkl-crude.task bkl0.fc
	      $+ $@
bkl-crudish.fc: bklrun.pl bkl-crudish.task bkl-crude.fc
	      $+ $@
bkl-middle.fc: bklrun.pl bkl-middle.task bkl-crude.fc
	      $+ $@
bkl-finish.fc: bklrun.pl bkl-finish.task bkl-middle.fc
	      $+ $@
bkl-fine.fc: bklrun.pl bkl-fine.task bkl-crude.fc
	      $+ $@
bkl-super.fc: bklrun.pl bkl-super.task bkl-fine.fc
	      $+ $@
bkl-%-uncut.dat: uncut.pl bkl-%-tip.dat
	$+ > $@
bkl-%-linfit.dat: bkl-%-uncut.dat
	tail -50 $< | linfit | tee $@

bkl-stepx.dat: ${wildcard bkl-*.task} 
	grep 'nx,ny' $+ > $@
bkl-omg.dat: ${wildcard bkl-*-linfit.dat} 
	cat $+ > $@
bkl-conv-stepx.dat: bkl-stepx.dat bkl-omg.dat
	paste $+ | perl -ape 's/^.*://; s/nx,ny\s*\(Number of gridpoints in each direction\)//; s/,/ /g;' | sort | tee $@

#bkl-conv-stepx-c.dat:
#	echo made "by hand, using 'quotient' with lambda<0.001"
# - abandoned, accuracy insufficient to get usable results

STEPT=1 13 16 19 22 25 28 31 34
STEPTTIPS=${foreach n,${STEPT},0.$n-tip.dat}
STEPTUNCS=${foreach n,${STEPT},0.$n-uncut.dat}
STEPTFITS=${foreach n,${STEPT},0.$n-linfit.dat}
# .PHONY: test
# test:
# 	@echo STEPT = ${STEPT}
# 	@echo STEPTTIPS = ${STEPTTIPS}
# 	@echo STEPTFITS = ${STEPTFITS}

$(STEPTIPS): bkl-conv-stept.pl
0.%-uncut.dat: uncut.pl 0.%-tip.dat
	$+ > $@
.PHONY: alluncs
alluncs: ${STEPTUNCS}

0.%-linfit.dat: 0.%-uncut.dat
	tail -50 $< | linfit | tee $@

stept-omg.dat: $(STEPTFITS)
	cat $+ > $@
stept-ts.dat:
	for n in ${STEPT}; do echo 0.$$n >> $@; done

bkl-conv-stept.dat: $(STEPTFITS)
	grep . $+ | perl -ape 's/-linfit.dat:/ /;' | tee $@


# Boxsize 20 -> 30
dr0.fc: dr0.task bkl1.fc
	bklrun.pl $+ $@
# Stepx 1/5 -> 1/8
dr1.fc: dr1.task dr0.fc
	bklrun.pl $+ $@
# a: 0.52 -> 0.48
dr2.fc: dr2.task dr1.fc
	bklrun.pl $+ $@
dr2a.fc: dr2.task dr2.fc
	bklrun.pl $+ $@
# a: 0.48 -> 0.46
dr3.fc: dr3.task dr2a.fc
	bklrun.pl $+ $@
dr3a.fc: dr3.task dr3.fc
	bklrun.pl $+ $@
dr3b.fc: dr3.task dr3a.fc
	bklrun.pl $+ $@
dr3c.fc: dr3.task dr3b.fc
	bklrun.pl $+ $@
# a: 0.46 -> 0.456
dr4.fc: dr4.task dr3c.fc
	bklrun.pl $+ $@
dr4a.fc: dr4.task dr4.fc
	bklrun.pl $+ $@
# Shift the 2nd pinning point to make wavelet orthogonal to the boundary
dr4M.fc: dr4M.task dr4a.fc
	bklrun.pl $+ $@
dr4Ma.fc: dr4Ma.task dr4M.fc
	bklrun.pl $+ $@
dr4Mb.fc: dr4Mb.task dr4Ma.fc
	bklrun.pl $+ $@
dr4Mc.fc: dr4Mc.task dr4Mb.fc
	bklrun.pl $+ $@
dr4Md.fc: dr4Md.task dr4Mc.fc
	bklrun.pl $+ $@
dr4Me.fc: dr4Me.task dr4Md.fc
	bklrun.pl $+ $@
dr4Mf.fc: dr4Mf.task dr4Me.fc
	bklrun.pl $+ $@
455Mf.fc: 455Mf.task dr4Mf.fc
	bklrun.pl $+ $@


# Do the linear modes by pressing the buttons
a456.fc: a456.task dr4a.fc
	bklrun.pl $+ $@
a456a.fc: a456.task a456.fc
	bklrun.pl $+ $@
a456b.fc: a456b.task a456a.fc
	bklrun.pl $+ $@

# a: 0.456 -> 0.455
dr5.fc: dr5.task dr4a.fc
	${COMMENT}
	bklrun.pl $+ $@
# Do the linear modes by pressing the buttons
455.fc: bklrun.pl a455.task dr5.fc
	${COMMENT}
	$+ $@
a455a.fc: bklrun.pl a455a.task a455.fc
	${COMMENT}
	$+ $@

# a: 0.455 -> 0.454
dr6.fc: dr6.task dr5.fc
	${COMMENT}
	bklrun.pl $+ $@
dr6a.fc: dr6.task dr6.fc
	${COMMENT}
	bklrun.pl $+ $@
# Do the linear modes by pressing the buttons
a454.fc: a454.task dr6a.fc
	${COMMENT}
	bklrun.pl $+ $@
a454a.fc: a454a.task a454.fc
	${COMMENT}
	bklrun.pl $+ $@

# a-omega graphs
a-om.eps: a-om.gnu fig35b/a-om.dat
	gnuplot $< > $@
a-om1.eps: a-om1.gnu fig35/a-om.dat fig35b/a-om.dat
	gnuplot $< > $@
a-om23.eps: a-om23.gnu fig35/a-om.dat fig35b/a-om.dat
	gnuplot $< > $@
a-om4.3.eps: a-om4.3.gnu fig35/a-om.dat e fig35b/a-om.dat e
	cat $+ | gnuplot > $@
a-cy.eps: a-cy.gnu fig35/a-om.dat e fig35b/a-om.dat e
	cat $+ | gnuplot > $@
a-cy2.eps: a-cy2.gnu fig35/a-om.dat e fig35b/a-om.dat e
	cat $+ | gnuplot > $@

# Make selected linear modes for L=35 series
L35a456.fc: L35a456.task fig35b/fc456.dat
	${COMMENT}
	bklrun.pl $+ $@
L35a453.fc: L35a453.task fig35b/fc453.dat
	${COMMENT}
	bklrun.pl $+ $@
L35a430.fc: L35a430.task fig35b/fc430.dat
	${COMMENT}
	bklrun.pl $+ $@
L35a480.fc: L35a480.task fig35b/fc480.dat
	${COMMENT}
	bklrun.pl $+ $@

L35a440.fc: L35a440.task fig35b/fc440.dat
	${COMMENT}
	bklrun.pl $+ $@
L35a440a.fc: L35a440.task L35a440.fc
	${COMMENT}
	bklrun.pl $+ $@
L35a440b.fc: L35a440.task L35a440a.fc
	${COMMENT}
	bklrun.pl $+ $@

L35a450.fc: L35a450.task fig35b/fc450.dat
	${COMMENT}
	bklrun.pl $+ $@
L35a450a.fc: L35a450.task L35a450.fc
	${COMMENT}
	bklrun.pl $+ $@
L35a450b.fc: L35a450.task L35a450a.fc
	${COMMENT}
	bklrun.pl $+ $@

L35a460.fc: L35a460.task fig35b/fc460.dat
	${COMMENT}
	bklrun.pl $+ $@
L35a460a.fc: L35a460.task L35a460.fc
	${COMMENT}
	bklrun.pl $+ $@
L35a460b.fc: L35a460.task L35a460a.fc
	${COMMENT}
	bklrun.pl $+ $@

L35a470.fc: L35a470.task fig35b/fc470.dat
	${COMMENT}
	bklrun.pl $+ $@
L35a470a.fc: L35a470.task L35a470.fc
	${COMMENT}
	bklrun.pl $+ $@
L35a470b.fc: L35a470.task L35a470a.fc
	${COMMENT}
	bklrun.pl $+ $@

# Selected pictures of RFs: L=30
# %.red %.grn %.blu: %.pnm

# a456rf%.eps: a456rf%.ppm
# 	pnmtops -noturn -rle $< > $@
# #	ppm2ppm colorinvert.mx $< | pnmtops -noturn -rle > $@
# a456rf%.ppm: a456rfr%.pgm a456rfg%.pgm a456rfb%.pgm
# 	rgb3toppm $+ > $@
# a456rfr%.pgm: a456%.red
# 	k_pgm2pgm 'fabs(2*X-255)' $< > $@
# a456rfb%.pgm: a456%.grn
# 	k_pgm2pgm 'fabs(2*X-255)' $< > $@
# a456rfg%.pgm: a456%.blu
# 	k_pgm2pgm '0' $< > $@
# 	ppmtorgb3 $<
# a456%.pnm: a456b/rf000%.png
# 	pngtopnm $< > $@

# a454rf%.eps: a454rf%.ppm
# 	pnmtops -noturn -rle $< > $@
# #	ppm2ppm colorinvert.mx $< | pnmtops -noturn -rle > $@
# a454rf%.ppm: a454rfr%.pgm a454rfg%.pgm a454rfb%.pgm
# 	rgb3toppm $+ > $@
# a454rfr%.pgm: a454%.red
# 	k_pgm2pgm 'fabs(2*X-255)' $< > $@
# a454rfb%.pgm: a454%.grn
# 	k_pgm2pgm 'fabs(2*X-255)' $< > $@
# a454rfg%.pgm: a454%.blu
# 	k_pgm2pgm '0' $< > $@
# %.red %.grn %.blu: %.pnm
# 	ppmtorgb3 $<
# a454%.pnm: a454a/rf000%.png
# 	pngtopnm $< > $@

# # Selected pictures of RFs: L=35
# %.red %.grn %.blu: %.pnm
# L35a456rf%.eps: L35a456rf%.ppm
# 	pnmtops -noturn -rle $< > $@
# L35a456rf%.ppm: L35a456rfr%.pgm L35a456rfg%.pgm L35a456rfb%.pgm
# 	rgb3toppm $+ > $@
# L35a456rfr%.pgm: L35a456%.red
# 	k_pgm2pgm 'fabs(2*X-255)' $< > $@
# L35a456rfb%.pgm: L35a456%.grn
# 	k_pgm2pgm 'fabs(2*X-255)' $< > $@
# L35a456rfg%.pgm: L35a456%.blu
# 	k_pgm2pgm '0' $< > $@
# L35a456%.pnm: L35a456/rf000%.png
# 	pngtopnm $< > $@

# Selected pictures of RFs: L=35, another name convention
%.red: %.pnm
	ppmtorgb3 $<; rm $*.blu $*.grn
%.grn: %.pnm
	ppmtorgb3 $<; rm $*.red $*.blu
%.blu: %.pnm
	ppmtorgb3 $<; rm $*.red $*.grn
# E.g. 
# L35a456rf%.eps: L35a456rf%.ppm
# 	pnmtops -noturn -rle $< > $@
%.eps: %.ppm
	pnmtops -noturn -rle $< > $@
%.ppm: %.rpgm %.gpgm %.bpgm
	rgb3toppm $+ > $@
%.rpgm: %.red
	k_pgm2pgm 'fabs(2*X-255)' $< > $@
%.bpgm: %.grn
	k_pgm2pgm 'fabs(2*X-255)' $< > $@
%.gpgm: %.blu
	k_pgm2pgm '0' $< > $@

PROFSEL=${foreach a,430 440 450 453 456 460 470 480,L35a${a}rf}
L35a430rf.pnm: L35a430/rf000110.png
	pngtopnm $< > $@
L35a440rf.pnm: L35a440/rf000020.png
	pngtopnm $< > $@
L35a450rf.pnm: L35a450a/rf000006.png
	pngtopnm $< > $@
L35a453rf.pnm: L35a453/rf000102.png
	pngtopnm $< > $@
L35a456rf.pnm: L35a456/rf000102.png
	pngtopnm $< > $@
L35a460rf.pnm: L35a460a/rf000006.png
	pngtopnm $< > $@
L35a470rf.pnm: L35a470a/rf000004.png
	pngtopnm $< > $@
L35a480rf.pnm: L35a480/rf000166.png
	pngtopnm $< > $@

# And their vertical profiles
%.rprof: %.rpgm
	yprof $< $@
%.bprof: %.bpgm
	yprof $< $@

YPROFS=${foreach p,$(PROFSEL),$p.rprof $p.bprof}
.PHONY: yprofs
yprofs: $(YPROFS)
#.PHONY: test
# test:
# 	@echo $(PROFEXP)
# 	@echo $(YPROFS)
# 	@echo ${subst x,X,fxt on the strxt}
PROFEPS=${foreach p,${PROFSEL},${p}prof.eps}
.PHONY: profeps
profeps: ${PROFEPS}
%prof.eps: prof.gnu %.rprof e %.bprof e
	cat $+ | gnuplot > $@

#===================================================
ALL-L35=${foreach a,430 440 450 453 456 460 470 480,L35a$a.eps}
.PHONY: all-l35
all-l35: $(ALL-L35)
.PHONY: test
test:
	@echo ${ALL-L35}
L35a%.png: L35a%/000020.png b-g.mx
	pngtopnm $< | ppm2ppm b-g.mx | pnmtopng > $@

#===================================================
#fhnfine.fc: fhnfine.task fhn2.fc
#	fhnrun.pl $+ $@

# # 473 sec
# fhndrift.fc: fhndrift.task fhn0.fc
# 	fhnrun.pl $+ $@

# # 123 sec
# fhndriftlab.fc: fhndriftlab.task fhn1.fc
# 	fhnrun.pl $+ $@
# # 244 sec
# fhndrlab200.fc: fhndrlab200.task fhndriftlab.fc
# 	fhnrun.pl $+ $@

# 462 sec
fhndrcmv.fc: fhndrcmv.task fhn0.fc
	fhnrun.pl $+ $@
fhns.fc: fhns.task fhn0.fc
	fhnrun.pl $+ $@
# 202 sec
fhndrcmvs.fc: fhndrcmvs.task fhns.fc
	fhnrun.pl $+ $@
# 325 sec
fhndrlab.fc: fhndrlab.task fhn0.fc
	fhnrun.pl $+ $@
fhndrxy.eps: fhndrxy.gnu fhndrlab/tip.dat e fhndrcmv/recon.dat e fhndrcmvs/recon.dat e
	cat $+ | gnuplot > $@
fhndrtx.eps: fhndrtx.gnu fhndrlab/tip.dat e fhndrcmv/recon.dat e fhndrcmvs/recon.dat e
	cat $+ | gnuplot > $@
