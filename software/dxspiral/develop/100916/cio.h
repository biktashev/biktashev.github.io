/* I/o routines involving complex solutions */

#ifndef __CIO_H__
#define __CIO_H__
#include "extern.h"

#include <stdio.h>
#include <time.h>

EXTERN CSol *csol_read (char *cs_file);
EXTERN int csol_write(CSol *s,char *fc_file);
EXTERN int csol_export_r_avg(CSol *cs, char *filename);

#endif /* __CIO_H__ */
