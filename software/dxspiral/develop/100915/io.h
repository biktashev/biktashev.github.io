/* Generic i/o routines */

#ifndef __IO_H__
#define __IO_H__
#include "extern.h"

#include <stdio.h>
#include <time.h>

#define DBLFMT "%-20.15g"
#define INTFMT "%-20d"
#define COMMENT(level,...) ((level<=verbose)?comment(__FILE__, __LINE__, level, __VA_ARGS__):nocomment())
EXTERN void nocomment(void);
EXTERN void comment(char *filename, int line, int level, char *fmt, ...);
EXTERN FILE *outfile(char *name, char *mode);
EXTERN int read_nontask(char *task_file);
EXTERN int read_lintask(char *task_file);
EXTERN Sol *sol_read(char *ic_file);
EXTERN int sol_write(Sol *s,char *fc_file);
EXTERN int sol_export_r_avg(Sol *s, char *filename);
EXTERN int next_int(FILE *fp, char *filename, int *addr, char *varname);
EXTERN int next_double(FILE *fp, char *filename, double *addr, char *varname);
EXTERN int next_four(FILE *fp, char *filename,
	      double *addr0, double *addr1, double *addr2, double *addr3, 
	      char *varnames);

#endif /* __IO_H__ */
