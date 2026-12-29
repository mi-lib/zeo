/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_ph3d_list - list of polyhedra.
 */

#include <zeo/zeo_ph3d.h>

/* destroy a list of 3D polyhedra. */
void zPH3DListDestroy(zPH3DList *list)
{
  zPH3DListCell *cp;

  while( !zListIsEmpty( list ) ){
    zListDeleteHead( list, &cp );
    zPH3DDestroy( &cp->data );
    zFree( cp );
  }
}
