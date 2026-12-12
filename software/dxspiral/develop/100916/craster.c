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


