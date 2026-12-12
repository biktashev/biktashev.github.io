/* ====================================================================== */
/* This file is part of DXSpiral, version 1.1 last updated Fri 16 Sep 2011 11:57:44 BST */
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
/* Low-level routines for X11 graphics */

#include <stdlib.h>
#include <GL/gl.h>
#include <GL/glx.h>

#include "dx.h"
#include "io.h"
#define OWN
#include "xgraph.h"

/* Global objects for this file only */

static int xon=0;	    /* X11 graphics has been successfully initialized */
#define WINX        -2      /* Window location, in pixels, from screen left */
#define WINY         0      /* Window location, in pixels, from screen top. */
#define WM_CTRLS_POS 0      /* If WM_CTRL_POS is 0 then the window is placed
			     * at (WINX, WINY). If WM_CTRL_POS is 1 then WINX
			     * and WINY are ignored and the location is
			     * determined by the window manager. */
#define WINSIZE      400    /* Window is square of this size in pixels. */
#define PLOT_SIZE    1.0    /* This controls the size of the simulation
			     * volume in the view port: >1.0 for larger
			     * size, <1.0 for smaller size. */
#define BACKGROUND   1.0    /* Background color (R=G=B=BACKGROUND, so 0.0 gives
			       BLACK, 1.0 gives WHITE) */
#define TRUE             1   
#define FALSE            0

#define GLRECT(x1,y1,x2,y2)  glRectf((x1),(y1),(x2),(y2))
#define GLCOLOR3(r,g,b)      glColor3ub((r),(g),(b))

static Display     *theDisplay=NULL;
static Window      theWindow;
static GLXContext  theGLXContext;

static double        plot_length[2];   /* Lengths of the simulation volume in
					graphics coordinates (see
					xdraw_ini()). */
static double      half_width, 
                   half_height;

static int xdraw_ini (int rastersize, char *name);
static int InitX (int winx, int winy, int width, int height, char *name);
static void QuitX (void);
static int setColor (int i, int j, unsigned char *r,  unsigned char *g,
		     unsigned char *b, int rastersize);
static Bool WaitForNotify(Display *d, XEvent *e, char *arg);

/* macro for 2D array indexing - proper order */
#define INDEX(i,j,base) ((j)*(base)+(i))

/* Draw the picture in the X11 window, initializing it if necessary */
void xdraw (char *name, int rastersize, 
	   unsigned char *r, unsigned char *g, unsigned char *b) {
  int i,j;
  double x1, x2, y1, y2, rect_h;
  static XTextProperty         theWindowName, theIconName;
  if (!xgraphics) return;		/* we don't want it   */
  if (!xon) xdraw_ini(rastersize,name); /* try to start it    */
  if (!xon) return;			/* could not start it */

  rect_h=plot_length[0]/(rastersize-1);
  XStringListToTextProperty(&name,1,&theWindowName);
  XStringListToTextProperty(&name,1,&theIconName);
  XSetWMName(theDisplay, theWindow, &theWindowName);
  XSetWMIconName(theDisplay, theWindow, &theIconName);
  /* fprintf(stderr,"window name should be renewed to: '%s'\n",name); */

  glClear(GL_COLOR_BUFFER_BIT);    
  GLCOLOR3(0,0,255);
  GLRECT(-half_width, -half_height, half_width, half_height); 
  y1 = -half_height;  
  y2 = y1 + rect_h;
  for(j=1;j<rastersize;j++) {
    x1 = -half_width;
    x2 = x1 + rect_h;
    for(i=1;i<rastersize;i++) {
      /* the frames are in "raster" top-down coords */
      if(setColor(i,rastersize-1-j,r,g,b,rastersize)) GLRECT(x1,y1,x2,y2);
      x1 += rect_h; 
      x2 += rect_h;
    }
    y1 += rect_h; 
    y2 += rect_h;
  }
  glXSwapBuffers(theDisplay,theWindow); 
  XFlush(theDisplay);
}
/* ========================================================================= */

/* as it says on the tin */
static int setColor (int i, int j, unsigned char *r,  unsigned char *g,
		     unsigned char *b, int rastersize) {
  GLbyte red   = r[INDEX(i,j,rastersize)];
  GLbyte green = g[INDEX(i,j,rastersize)];
  GLbyte blue  = b[INDEX(i,j,rastersize)];
  glColor3ub(red, green, blue);
  return(1);
}
/* ========================================================================= */

/* Initialize everything necessary for plotting - higher level view */
/* Virtually identical to ezgraphGL.c from EZSPIRAL                 */
int xdraw_ini (int rastersize, char *name) {

  /* The lengths of the simulation area in graphics coordinates are set.  I
   * choose to have the largest plot_length=1.  Thus the simulation area lies
   * inside the unit square in graphics coordinates. */
  plot_length[0] = 1.0;
  plot_length[1] = 1.0;
  
  half_width  = 0.5*plot_length[0];
  half_height = 0.5*plot_length[1];

  /* Create X window and prepares for use by OpenGL */
  if (0==InitX(WINX,WINY,WINSIZE*plot_length[0],WINSIZE*plot_length[1],name)) {
    xgraphics=0; /* give up after the first attempt ? */
    xon=0;
    return 0;
  }
  xon=1;

  /* Set the shade model to Flat. The default Smooth (GL_SMOOTH) 
   * can take too long on some systems and I see no difference. */
  glShadeModel(GL_FLAT); 

  /* Makes little difference. */
  glEnable(GL_DITHER); 

  /* Set the background color.  Here: red=green=blue=BACKGROUND.  One can
   * set any values one chooses so long as 0 <= red, green, blue <=1 */
  glClearColor(BACKGROUND,BACKGROUND,BACKGROUND,0.0); 

  glMatrixMode (GL_PROJECTION);
  glLoadIdentity ();
  glOrtho (-PLOT_SIZE*half_width,  PLOT_SIZE*half_width, 
	   -PLOT_SIZE*half_height, PLOT_SIZE*half_height, -20., 20.); 
  glMatrixMode (GL_MODELVIEW);
  glViewport (0, 0, WINSIZE, WINSIZE);

  return 1;
}
/* ========================================================================= */


/* Initializes X11 and opens a window - lower level view */
/* Virtually identical to ezgraphGL.c from EZSPIRAL      */
static int InitX (int winx, int winy, int width, int height, char *name) {

  static XVisualInfo           *theVisualInfo;
  static Colormap              theColormap;
  static int                   theScreen; 
  static int                   theDepth;
  static int                   theDWidth;
  static int                   theDHeight;
  static char                  *theDisplayName = NULL;
  static XEvent                event;
  static Atom                  del_atom;
  static XSizeHints            theSizeHints;
  static XSetWindowAttributes  theSWA;
  static XTextProperty         theWindowName, theIconName;
  static int                   num1,num2;
  static int list[] = {GLX_RGBA,
		       GLX_DOUBLEBUFFER,
		       GLX_RED_SIZE, 1,
		       GLX_GREEN_SIZE, 1,
		       GLX_BLUE_SIZE, 1,
		       GLX_DEPTH_SIZE, 1,
		       None } ;

  /* DB: DOUBLE is the important one.  Perhaps need to add error checking when
   * DOUBLE_BUFFER not available.  In the aux library the first entry in list
   * was GLX_LEVEL, 0, */

  /* Open the display */
  if ((theDisplay = XOpenDisplay(NULL)) == NULL) {
    COMMENT(0,
	    "ERROR: Could not open a connection to X on display %s\n",
	    XDisplayName(theDisplayName));
    return 0;
  } else {
    /* some OS's do not like when program exits without closing the display */
    atexit(QuitX);
  }
  if (!glXQueryExtension(theDisplay, &num1, &num2)) {
    COMMENT(0,
	    "ERROR: No glx extension on display %s\n",
	    XDisplayName(theDisplayName));
    return 0;
  }

  theScreen     = DefaultScreen(theDisplay);
  theDepth      = DefaultDepth (theDisplay, theScreen);
  theDWidth     = DisplayWidth (theDisplay, theScreen);
  theDHeight    = DisplayHeight(theDisplay, theScreen);

  if (!(theVisualInfo = glXChooseVisual(theDisplay, theScreen, list))) {
    COMMENT(0, "ERROR: Couldn't find visual");
    return 0;
  }
  if (!(theGLXContext = glXCreateContext(theDisplay, theVisualInfo,
					 None, GL_TRUE))) {
    /* Last parameter indicates that, if possible, then render directly to
     * graphics hardware and bypass the X server. This should be faster. */
    COMMENT(0, "ERROR: Can not create a context!\n");
    return 0;
  }

  theColormap = XCreateColormap(theDisplay,
				RootWindow(theDisplay, theVisualInfo->screen),
				theVisualInfo->visual, AllocNone);
  /* AllocAll would generate a BadMatch.  */

  if (!(theColormap)) {
    COMMENT(0, "ERROR: couldn't create Colormap\n");
    return 0;
  }
  theSWA.colormap = theColormap;
  theSWA.border_pixel = 0;
  theSWA.event_mask = (EnterWindowMask | KeyPressMask | StructureNotifyMask | 
		       ButtonPressMask | ButtonReleaseMask | ExposureMask | 
		       PointerMotionMask);

  while (winx<0) winx+=theDWidth-width;
  while (winy<0) winy+=theDHeight-height;
  theWindow = XCreateWindow(theDisplay,
			    RootWindow(theDisplay, theVisualInfo->screen),
			    winx, winy, width, height, 0,
			    theVisualInfo->depth, InputOutput,
			    theVisualInfo->visual,
			    CWBorderPixel|CWColormap|CWEventMask, &theSWA);

  if (!(theWindow)) {
    COMMENT(0, "ERROR: couldn't create X window\n");
    return 0;
  }

  /* Set standard window properties.  theWindowName and theIconName are set
   * to Name, which unless you change it (in ezgraph.h), it will be
   * EZ-Spiral. */

  XStringListToTextProperty(&name,1,&theWindowName);
  XStringListToTextProperty(&name,1,&theIconName);

  theSizeHints.base_width = width;
  theSizeHints.base_height = height;
  theSizeHints.min_aspect.x = width;   /* Maintain x:y ratio */
  theSizeHints.max_aspect.x = width;
  theSizeHints.min_aspect.y = height;
  theSizeHints.max_aspect.y = height;

  theSizeHints.flags = PSize|PAspect;

  if(!(WM_CTRLS_POS)) theSizeHints.flags |= USPosition;
  /* Setting USPosition here seems to make the WM honor the x and y
   * specified by XCreateWindow above.  Not setting this should give control
   * of position to the WM.  Note that the root window of an application is
   * special in that the WM has special privileges over its properties so
   * this may not work on all platforms.  */

  XSetWMProperties(theDisplay, theWindow, &theWindowName, &theIconName,
		   NULL, 0, &theSizeHints, NULL, NULL);

  /* Express interest in WM killing this application  */
  if ((del_atom = XInternAtom(theDisplay, "WM_DELETE_WINDOW", TRUE)) != None) {
    XSetWMProtocols(theDisplay, theWindow, &del_atom, 1); 
  }

  XMapWindow(theDisplay, theWindow);
  XIfEvent(theDisplay, &event, WaitForNotify, (char *)theWindow);

  glXMakeCurrent(theDisplay, theWindow, theGLXContext);

  /* Print useful information. DB: I suggest printing this at this at least once */
  if(verbose>4) {
    printf("%s version %d of the X Window System, X%d R%d\n",
	   ServerVendor    (theDisplay),
	   VendorRelease   (theDisplay),
	   ProtocolVersion (theDisplay),
	   ProtocolRevision(theDisplay));

    if(theDepth==1) {
      printf("Color plane depth...........%d (monochrome)\n", theDepth);
    }
    else {
      printf("Color plane depth...........%d \n",             theDepth);
    }

    printf("Display Width...............%d \n", theDWidth);
    printf("Display Height..............%d \n", theDHeight);
    printf("The display %s\n", XDisplayName(theDisplayName));
  }
  return 1;
}
/* ========================================================================= */

/* Should always close display on exit; some OS's dislike if you don't */
void QuitX (void) {
  if (theDisplay) XCloseDisplay (theDisplay);
  return;
}
/* ========================================================================= */


/*  DB: As seen in the Porting Guide. */
static Bool WaitForNotify(Display *d, XEvent *e, char *arg) {
  return (e->type == MapNotify) && (e->xmap.window == (Window)arg);
}
/* ========================================================================= */

