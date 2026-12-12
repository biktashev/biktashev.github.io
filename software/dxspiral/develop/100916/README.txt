DXSpiral

Version 0.0

Copyright 2010 by
D. Barkley, V. N. Biktashev, I. V. Biktasheva, G. V. Bordyugov, A. J. Foulkes

This is a toolkit for spiral waves in a disk, on a polar grid. The
primary purpose was calculation of response functions (critical
eigenmodes of the adjoint linearized operator), but the toolkit
includes other components which may be useful independently. Principal
algorithms are described in Phys Rev E 79:056702, 2009 by the above
authors. More details are in dxdoc.pdf.

License: see license.txt in the same directory as this file. 

Pre-requisits: gcc, gfortran, ARPACK, libjpeg, libX11, libGL


INSTALLATION
============

1) This toolkit depends on a specialized third-part software, ARPACK
(http://www.caam.rice.edu/software/ARPACK/) which is distributed under
its own license. Before installing DXSpiral, ARPACK should be
installed according to its instructions. The information about ARPACK
should be taken into account when tuning DXSpiral, namely: the
location of the top ARPACK directory, the name of the arpack library
(which depends on the platform name you used to tune ARPACK) and the
Fortrant compiler used to build it. 

NB one thing that is not immediately obvious from ARPACK's README
document: in addition to ARPACK's ARmake.inc, ARPACK's Makefile also
must be edited, to include the following line:
 
PRECISIONS = single double complex complex16 ddrv zdrv

otherwise the library build will be incomplete and insufficient for
DXSpiral's needs. Don't forget also about UTIL/second.f. 

2) Edit DXSpiral's Makefile to tune it to your system: 

- Specify the ARPACK dependent information. In the Makefile provided,
it is assumed that ARPACK is installed in ~/lib/arpack, the resulting
library file is called libarpack_.a (i.e. PLAT variable was set to
empty in ARMake.inc) and it was built using gfortran. Modify these
lines according to your situation.

- Specify other system-dependent settings,  such as C compiler used
(it should be compatible with the Fortran compiler), location of
system libraries and compilation flags. 
These settings are all at the top of Makefile,
above the line "# END OF SYSTEM DEPENDENT TUNING". 

3) Say

make all

to make all the binary executables (in the current release, nine of them).

TESTS
=====

There is a number of tests which can be run to ensure that the
software behaves as expected. They are made via phony targets in
Makefile. That is, to run the tests, say

make test1
make test2
make test3

Each of the tests consists of the number of steps, involving different
components of the toolkit. The tests may be used as templates for your
own calculations. Detailed instructions of how the individual programs
work are in "dxdoc" document.

INSTALLATION
============

There is no "make install" command here. Just copy the binaries to
where you want them to be, and call them from wherever you want them
to be executed.


BUGS 
==== 

We do noto promise anything, but if you have found a bug or have a
suggestion regarding this software, you can email to vnb at liv dot ac
dot uk, with subject line "dxspiral"
