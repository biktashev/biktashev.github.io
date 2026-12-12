/* ====================================================================== */
/* This file is part of DXSpiral, version 1.1 last updated Thu 15 Sep 2011 21:16:24 BST */
/*                                                                        */
/* DXSpiral is free software: you can redistribute it and/or modify       */
/* it under the terms of the GNU General Public License as published by   */
/* the Free Software Foundation, either version 3 of the License, or      */
/* (at your option) any later version.                                    */
/*                                                                        */
/* DXSpiral is distributed in the hope that it will be useful,            */
/* but WITHOUT ANY WARRANTY; without even the implied warranty of         */
/* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the          */
/* GNU General Public License for more details.                           */
/*                                                                        */
/* You should have received a copy of the GNU General Public License      */
/* along with DXSpiral.  If not, see <http://www.gnu.org/licenses/>.      */
/* ====================================================================== */
/* Raster graphics: screen and files */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <jpeglib.h>

#include "dx.h"
#include "sol.h"
#include "csol.h"
#include "io.h"
#include "myalloc.h"
#include "xgraph.h"
#include "raster.h"
#define OWN
#include "craster.h"

/* Make pictures of the real and imaginary parts of complex solution */
extern int csol_raster(CSol *cs, char *filenamestem, char *msg) {
  Sol *s;
  char fname[1024];

  if (!(s = sol_alloc (cs->nv, cs->nt, cs->nr))) return 0;

  s = csol_get_re_sol (cs);
  sprintf (fname, "%s-re", filenamestem);
  if (!sol_raster (s, fname, msg, 1)) return 0;
  sol_free (s);

  s = csol_get_im_sol (cs);
  sprintf (fname, "%s-im", filenamestem);
  if (!sol_raster (s, fname, msg, 1)) return 0;
  sol_free (s);
  return 1;
}


