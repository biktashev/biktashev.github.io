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
/* Graphic output: screen and files */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <jpeglib.h>

#include "dx.h"
#include "sol.h"
#include "csol.h"
#include "io.h"
#include "model.h"
#include "myalloc.h"
#include "xgraph.h"
#define OWN
#include "raster.h"

/* On the safe side here; compress the output files if needed */
#define JPG_QUALITY (100)

void greyscale (double min, double max, double val, unsigned char *ptr);
void write_jpeg (JSAMPLE *pointer, char *filename, int quality, int height, int width);

/* If nonzero, we want to have screen graphics in X11 */
int xgraphics=1;

/* Make pictures of the real solution */
/* X-window title = filenamestem + msg */
int sol_raster ( Sol *s, char *filenamestem, char *msg, int autoscale) {
  int nr   = s->nr;
  int nv  = s->nv;
  /* Size of jpeg and/or x11 graphical output.     */
  /* On the safe side: make r-grid fully resolved; */
  /* scale and compress the output files if needed */
  int raster_size = 2*nr+1;
  int raster_area = raster_size*raster_size;
  int frame_size= raster_area*sizeof(unsigned char);
  int i, j, k, index, index3;
  unsigned char *frame, *rframe=NULL, *gframe=NULL, *bframe=NULL;
  double *dframe;
  #define INF_VAL __DBL_MAX__
  double val, min, max=-INF_VAL;
  char fname[1024];
  char wname[1024];
  char rlabel[80], glabel[80], blabel[80];
  FILE *fp;

  if (!(frame =(unsigned char*) MALLOC (frame_size))) return 0;
  if (!(dframe=(double*)        MALLOC (raster_area*sizeof(double))))        return 0;
  if (xgraphics) { 
    if (!(rframe=(unsigned char*) CALLOC (raster_area,sizeof(unsigned char)))) return 0;
    if (!(gframe=(unsigned char*) CALLOC (raster_area,sizeof(unsigned char)))) return 0;
    if (!(bframe=(unsigned char*) CALLOC (raster_area,sizeof(unsigned char)))) return 0;
  }

  /* nv components of reaction-diffusion equation */
  for (k=0; k<nv; k++) {

    COMMENT(5,"Center value for %s is %g\n",filenamestem,s->u0[k]);

    if (autoscale) {
      /* Will look for maximal and minimal value for grey-scale encoding */
      /* Let 0 always to be at 50% gray, so min=-max */
      max =-INF_VAL;
    }
    for (j=0, index=0; j<raster_size; j++) { 
      for (i=0; i<raster_size; i++, index++) {
	/* the frames are in "raster" top-down coords */
	dframe[index] = sol_get_u_xy (s, i, raster_size-1-j, raster_size, k);
	if (autoscale) {
	  val = fabs(dframe[index]);
	  if (val > max && val != UNDEF_VAL) max = val;
	}
      }
    }
    if (autoscale) {
      min=-max;
      /* Will need to know the scale of visualization to interpret the picture */
      sprintf (fname, "%s-%d.max", filenamestem, k);
      COMMENT(5,"Writing max to %s\n",fname);
      fp=outfile(fname,"wt");
      fprintf(fp,"%lg\n",max);
      fclose(fp);
    } else {
      /* Use the model-specific standard; not need to write them to file */
      min=limits[k].min;
      max=limits[k].max;
    }
    
    /* Make the corners outside the disk white */
    for (i = 0; i < raster_area; i++)
      if (dframe[i] == UNDEF_VAL)
	dframe[i] = max;
      
    /* Prepare for the jpeg export */
    sprintf (fname, "%s-%d.jpg", filenamestem, k);
    index=index3=0;
    for (i=0; i<raster_size; i++)
      for (j=0; j<raster_size; j++) 
	greyscale(min, max, dframe[index++], &frame[index3++]);

    /* Export jpeg */
    COMMENT(5,"Writing jpeg to %s\n",fname);
    write_jpeg(frame, fname, JPG_QUALITY, raster_size, raster_size);

    /* Make color layer if doing on-screen graphics */
    if (xgraphics) { 
      if (k==color[0]) {
	memcpy(rframe,frame,frame_size);
	sprintf(rlabel,"%d[%.2g:%.2g]",k,min,max);
      }
      if (k==color[1]) {
	memcpy(gframe,frame,frame_size);
	sprintf(glabel,"%d[%.2g:%.2g]",k,min,max);
      }
      if (k==color[2]) {
	memcpy(bframe,frame,frame_size);
	sprintf(blabel,"%d[%.2g:%.2g]",k,min,max);
      }
    }
  }
  
  /* Now we are ready to draw on screen */
  if (xgraphics) { 
    sprintf(wname,"%s%s %s %s %s",filenamestem,msg,rlabel,glabel,blabel);
    xdraw (wname, raster_size, rframe, gframe, bframe);
    free (rframe);
    free (gframe);
    free (bframe);
  }
  free (frame);
  free (dframe);
  return 1;
}


/***************************************************/
void greyscale (double min, double max, double val, unsigned char *ptr) {
  *ptr = (val<min) ?
    0 :
    (val>max) ?
    255 :
    (unsigned char)((val-min)/(max-min)*255.0);
}


void write_jpeg (JSAMPLE *pointer, char *filename, int quality, int height, int width) {
  int colors_per_pixel = 1;
  int row_stride = width * colors_per_pixel;
  int g_jpeg_color_scheme = JCS_GRAYSCALE;
  JSAMPROW row_pointer[1];
  struct jpeg_compress_struct cinfo;
  struct jpeg_error_mgr jerr;
  FILE *fp;

  cinfo.err = jpeg_std_error (&jerr);
  jpeg_create_compress (&cinfo);
  fp = outfile (filename, "wb");
  jpeg_stdio_dest (&cinfo, fp);
  cinfo.image_height = height;
  cinfo.image_width = width;
  cinfo.input_components = colors_per_pixel;
  cinfo.in_color_space = g_jpeg_color_scheme;
  jpeg_set_defaults (&cinfo);
  jpeg_set_quality (&cinfo, quality, TRUE);
  jpeg_start_compress (&cinfo, TRUE);
  while (cinfo.next_scanline < cinfo.image_height) {
    row_pointer[0] = & pointer[cinfo.next_scanline*row_stride];
    jpeg_write_scanlines (&cinfo, row_pointer, 1);
  }
  jpeg_finish_compress (&cinfo);
  jpeg_destroy_compress (&cinfo);
  fclose (fp);
}
