/* Graphic output: screen and files */

#ifndef __RASTER_H__
#define __RASTER_H__
#include "extern.h"

EXTERN int sol_raster ( Sol *s, char *filenamestem, char *msg, int autoscale);
EXTERN int csol_raster(CSol *s, char *filenamestem, char *msg);

#endif /* __RASTER_H__ */
