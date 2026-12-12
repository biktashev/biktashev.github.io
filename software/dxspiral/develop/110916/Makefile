# ====================================================================== #
# This file is part of DXSpiral, version 1.1 last updated Fri 16 Sep 2011 11:57:44 BST #
#                                                                        #
# DXSpiral is free software: you can redistribute it and/or modify       #
# it under the terms of the GNU General Public License as published by   #
# the Free Software Foundation, either version 3 of the License, or      #
# (at your option) any later version.                                    #
#                                                                        #
# DXSpiral is distributed in the hope that it will be useful,            #
# but WITHOUT ANY WARRANTY; without even the implied warranty of         #
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the          #
# GNU General Public License for more details.                           #
#                                                                        #
# You should have received a copy of the GNU General Public License      #
# along with DXSpiral.  If not, see <http://www.gnu.org/licenses/>.      #
# ====================================================================== #
# ARPACK information
ARPACKDIR = $(HOME)/lib/arpack/
ARPACKLIB = arpack_


#########################
# Other system-dependent tuning

SYSTEM = $(shell uname)
ifeq ($(SYSTEM),Darwin)
  # debugging on
  OPT=-g -O0
  # debugging off, optimize
  # OPT=-O3
  CC = gcc
  CC_COMPILE_FLAGS  := -c $(OPT)  -arch i386 -Wall -I/usr/X11R6/include
  # on some of my macs, libjpeg versions are hopelessly confused so link explicitly to the static one
  LIBS = -L/usr/X11R6/lib -L$(ARPACKDIR) -lGL -lX11 -lXext -lm -lm /usr/local/lib/libjpeg.a  -l$(ARPACKLIB)
  LDFLAGS = -arch i386
  F77 = gfortran
  F77_COMPILE_FLAGS = -c $(OPT)
else
ifeq ($(SYSTEM),SunOS)
  # define your own:
  CC = gcc
  CC_COMPILE_FLAGS  := -g -c -O0 -I$(HOME)/include/  
  LIBS = -L/usr/X11R6/lib -L$(ARPACKDIR) -L$(HOME)/lib/ -lGL -lX11 -lXext -lm -lm -ljpeg  -l$(ARPACKLIB)
  LDFLAGS = 
  F77 = g77
  F77_COMPILE_FLAGS = -g -c -O0 
else
  # define your own:
  CC = gcc
  CC_COMPILE_FLAGS  := -g -c -O0  
  LIBS = -L/usr/X11R6/lib -L$(ARPACKDIR) -lGL -lX11 -lXext -lm -lm -ljpeg  -l$(ARPACKLIB)
  LDFLAGS = 
  F77 = gfortran
  F77_COMPILE_FLAGS = -g -c -O0 
endif
endif




# END OF SYSTEM DEPENDENT TUNING

###############
# General rules 

%.o: %.c 
	$(CC) $(CC_COMPILE_FLAGS) $<

###################
# The constituent programs
ALL=dxnon dxlin dxint ez2dx dxarch dxtime dxomega dxcrop dxflip dxreport
.PHONY: all install
all: $(ALL)
	$(MAKE) $+
install: $(ALL)
	cp -pr $+ ~/bin/

dxlin: $(ARPACKDIR)/lib$(ARPACKLIB).a
dxnon: $(ARPACKDIR)/lib$(ARPACKLIB).a
dxtime: $(ARPACKDIR)/lib$(ARPACKLIB).a

dxnon: dxnon.o bm.o c16.o comp.o fornberg.o io.o matrix.o model.o newton.o raster.o sol.o xgraph.o
	$(F77) $+ $(LDFLAGS) $(LIBS) -o $@
dxlin: dxlin.o arnoldi.o bm.o c16.o ccomp.o cio.o comp.o craster.o csol.o fornberg.o io.o matrix.o model.o raster.o sol.o xgraph.o
	$(F77) $+ $(LDFLAGS) $(LIBS) -o $@ 
dxint: dxint.o c16.o cio.o comp.o craster.o csol.o fornberg.o io.o model.o raster.o sol.o xgraph.o
	$(F77) $+ $(LDFLAGS) $(LIBS) -o $@
ez2dx: ez2dx.o io.o model.o raster.o sol.o xgraph.o
	$(F77) $+ $(LDFLAGS) $(LIBS) -o $@
dxarch: dxarch.o io.o model.o raster.o sol.o xgraph.o 
	$(F77) $+ $(LDFLAGS) $(LIBS) -o $@ 
dxtime: dxtime.o bm.o comp.o fornberg.o io.o model.o raster.o sol.o xgraph.o
	$(F77) $+ $(LDFLAGS) $(LIBS) -o $@
dxomega: dxomega.o bm.o comp.o fornberg.o io.o model.o sol.o
	$(F77) $+ $(LDFLAGS) $(LIBS) -o $@
dxflip: dxflip.o io.o model.o raster.o sol.o xgraph.o 
	$(F77) $+ $(LDFLAGS) $(LIBS) -o $@
dxcrop: dxcrop.o io.o model.o raster.o sol.o xgraph.o 
	$(F77) $+ $(LDFLAGS) $(LIBS) -o $@
dxreport: dxreport.o comp.o fornberg.o io.o model.o raster.o sol.o xgraph.o
	$(F77) $+ $(LDFLAGS) $(LIBS) -o $@


arnoldi.o: arnoldi.c dx.h extern.h sol.h csol.h c16.h arlapack.h arnoldi.h bm.h ccomp.h comp.h io.h myalloc.h
bm.o: bm.c dx.h extern.h sol.h csol.h c16.h arlapack.h bm.h io.h myalloc.h
c16.o: c16.c c16.h extern.h
ccomp.o: ccomp.c dx.h extern.h sol.h csol.h c16.h arlapack.h bm.h comp.h fornberg.h io.h myalloc.h
cio.o: cio.c dx.h extern.h sol.h csol.h c16.h model.h fhn.h bkl.h myalloc.h io.h cio.h
comp.o: comp.c dx.h extern.h sol.h csol.h c16.h arlapack.h bm.h comp.h fornberg.h io.h model.h fhn.h myalloc.h
craster.o: craster.c dx.h extern.h sol.h csol.h c16.h io.h myalloc.h xgraph.h raster.h craster.h
csol.o: csol.c dx.h extern.h sol.h csol.h c16.h io.h myalloc.h
dxarch.o: dxarch.c dx.h extern.h sol.h csol.h c16.h bm.h comp.h io.h matrix.h model.h fhn.h bkl.h myalloc.h newton.h raster.h
dxflip.o: dxflip.c dx.h extern.h sol.h csol.h c16.h io.h raster.h
dxint.o: dxint.c dx.h extern.h sol.h csol.h c16.h bm.h cio.h comp.h io.h matrix.h model.h fhn.h bkl.h myalloc.h newton.h raster.h
dxlin.o: dxlin.c dx.h extern.h sol.h csol.h c16.h arnoldi.h bm.h ccomp.h cio.h comp.h io.h matrix.h model.h fhn.h bkl.h myalloc.h newton.h raster.h
dxreport.o: dxreport.c dx.h extern.h sol.h csol.h c16.h bm.h comp.h io.h matrix.h model.h fhn.h bkl.h myalloc.h newton.h raster.h
dxnon.o: dxnon.c dx.h extern.h sol.h csol.h c16.h bm.h comp.h io.h matrix.h model.h fhn.h bkl.h myalloc.h newton.h raster.h
dxomega.o: dxomega.c dx.h extern.h sol.h csol.h c16.h bm.h comp.h io.h matrix.h model.h fhn.h bkl.h myalloc.h newton.h raster.h
dxtime.o: dxtime.c dx.h extern.h sol.h csol.h c16.h bm.h comp.h io.h matrix.h model.h fhn.h bkl.h myalloc.h newton.h raster.h
ez2dx.o: ez2dx.c dx.h extern.h sol.h csol.h c16.h io.h model.h fhn.h bkl.h myalloc.h newton.h raster.h
fornberg.o: fornberg.c fornberg.h
io.o: io.c dx.h extern.h sol.h csol.h c16.h model.h fhn.h bkl.h myalloc.h io.h
matrix.o: matrix.c dx.h extern.h sol.h csol.h c16.h bm.h fornberg.h io.h matrix.h model.h fhn.h bkl.h myalloc.h arlapack.h
model.o: model.c dx.h extern.h sol.h csol.h c16.h myalloc.h io.h model.h fhn.h bkl.h fhn.c bkl.c
newton.o: newton.c dx.h extern.h sol.h csol.h c16.h arlapack.h bm.h comp.h io.h myalloc.h newton.h
raster.o: raster.c dx.h extern.h sol.h csol.h c16.h io.h model.h fhn.h bkl.h myalloc.h xgraph.h raster.h
sol.o: sol.c dx.h extern.h sol.h csol.h c16.h io.h myalloc.h
xgraph.o: xgraph.c dx.h extern.h sol.h csol.h c16.h io.h xgraph.h



#######################################
# Some test runs

# Test 1: Barkley model, start from an EZSPIRAL final condition
.PHONY: test1 test1-2dx test1-non test1-lin test1-int
test1: test1-2dx test1-omg test1-non test1-lin test1-int
# Convert EZSPIRAL final condition into DXSpiral initial approximation
test1-2dx: ez2dx test1-2dx.task EZSPIRAL/fc.dat
	$+ test1
# Estimate the omega
test1-omg: dxomega test1/ez2dx.dat
	$+ test1
# Solve the nonlinear problem
test1-non: dxnon test1-non.task test1/spiral-omega.dat
	$+ test1
# Solve the linear problem
test1-lin: dxlin test1-lin.task
	$+ test1
# Calculate some of the integrals
test1-int: dxint test1/RF1.dat
	$< test1

# Test 2: FHN model, start from EZRide final condition
.PHONY: test2 test2-2dx test2-non test2-lin test2-int test2-crop
test2: test2-2dx test2-non test2-lin test2-int
# Convert EZRide data (including omega) into DXSpiral initial approximation
test2-2dx: ez2dx test2-2dx.task EZRide/fhn1/fc.dat EZRide/fhn1/quot.dat
	$+ test2
# Solve the nonlinear problem and continue it to a different disk radius
test2-non: dxnon test2-non.task test2/ez2dx.dat
	$+ test2
# Solve the linear problem
test2-lin: dxlin test2-lin.task
	$+ test2
# Calculate some of the integrals
test2-int: dxint test2/RF1.dat
	$< test2

# Test 3: FHN model, start from scratch
.PHONY: test3 test3-arch test3-time1 test3-time2 test3-time3 test3-omega test3-non1 test3-non2 test3-lin test3-int
test3: test3-arch test3-time1 test3-time2 test3-time3 test3-omega test3-non1 test3-non2 test3-lin test3-int
# Create cross-field initial approximation (slightly twisted as 1/lambda!=0)
test3-arch: dxarch test3-arch.task fhn1.rec
	$+ test3
# Let the spiral wave form, rename result to avoid it being overwritten
test3-time1: dxtime test3-time1.task test3/arch.dat 
	$+ test3
	mv test3/time.dat test3/time1.dat
# Squeeze it into a smaller disk to force it rotate around centre
test3-time2: dxtime test3-time2.task test3/time1.dat 
	$+ test3
	mv test3/time.dat test3/time2.dat
# Let it establish in the smaller disk
test3-time3: dxtime test3-time3.task test3/time2.dat 
	$+ test3
	mv test3/time.dat test3/time3.dat
# Estimate omega
test3-omega: dxomega test3/time3.dat
	$+ test3
# Solve nonlinear problem and continue to a bigger disk
test3-non1: dxnon test3-non1.task test3/spiral-omega.dat
	$+ test3
	mv test3/spiral.dat test3/spiral1.dat
# Refine the r-grid
test3-non2: dxnon test3-non2.task test3/spiral1.dat
	$+ test3
# Solve the linear problem
test3-lin: dxlin test3-lin.task
	$+ test3
# Calculate some of the integrals
test3-int: dxint test3/RF1.dat
	$< test3

#######################################
.PHONY: clean tidy
clean:	tidy
	rm -f *.jpg */*.jpg
	rm -f *.max */*.max
	rm -f *.org */*.org
	rm -f core *~ .*~ */*~ */.*~	
tidy:
	rm -f *.o 

