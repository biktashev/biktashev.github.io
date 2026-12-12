/* To be used in the beginning of a proper *.h file.                */
/* EXTERN objects in that file will be extern unless OWN is defined */

#ifdef EXTERN
#undef EXTERN
#endif

#ifndef OWN
#define EXTERN extern
#else
#define EXTERN
#endif
