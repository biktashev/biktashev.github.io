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
/* Memory allocation with error reporting */

#ifndef __MYALLOC_H__
#define __MYALLOC_H__

#include <stdlib.h>

void *MYALLOC_PTR;
#define MALLOC(size) ((MYALLOC_PTR=malloc(size))?(MYALLOC_PTR):(COMMENT(0,"could not malloc %lu bytes in file %s line %d\n",size,__FILE__,__LINE__),NULL))

void *MYCALLOC_PTR;
#define CALLOC(count,size) ((MYCALLOC_PTR=calloc(count,size))?(MYCALLOC_PTR):(COMMENT(0,"could not calloc %d items of %lu bytes in file %s line %d\n",count,size,__FILE__,__LINE__),NULL))

#endif /* __MYALLOC_H__ */
