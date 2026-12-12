/* Memory allocation with error reporting */

#ifndef __MYALLOC_H__
#define __MYALLOC_H__

#include <stdlib.h>

void *MYALLOC_PTR;
#define MALLOC(size) ((MYALLOC_PTR=malloc(size))?(MYALLOC_PTR):(COMMENT(0,"could not malloc %lu bytes in file %s line %d\n",size,__FILE__,__LINE__),NULL))

void *MYCALLOC_PTR;
#define CALLOC(count,size) ((MYCALLOC_PTR=calloc(count,size))?(MYCALLOC_PTR):(COMMENT(0,"could not calloc %d items of %lu bytes in file %s line %d\n",count,size,__FILE__,__LINE__),NULL))

#endif /* __MYALLOC_H__ */
