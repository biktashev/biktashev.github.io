/* ====================================================================== */
/* This file is part of DXSpiral, version 1.1 last updated Fri  9 Sep 2011 16:43:30 BST */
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
