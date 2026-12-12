#ifndef __XGRAPH_H__
#define __XGRAPH_H__

#include "extern.h"

EXTERN void xdraw (char *filenamestem, int rastersize, 
  unsigned char *rframe, unsigned char *gframe, unsigned char *bframe);

EXTERN int xdraw_ini (int rastersize, char *name);

EXTERN void xquit (void);

EXTERN int xon; 


#endif /* __XGRAPH_H__ */
	

