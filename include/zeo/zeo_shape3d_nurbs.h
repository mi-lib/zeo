/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_shape3d_nurbs - 3D shapes: NURBS (for class abstraction).
 */

#ifdef ZEO_SHAPE_DECL_METHOD
zShape3D *allocNURBS(int size1, int size2, int dim1, int dim2);
#else

#ifndef __ZEO_SHAPE3D_NURBS_H__
#define __ZEO_SHAPE3D_NURBS_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/* methods for abstraction */
__ZEO_EXPORT zShape3DCom zeo_shape3d_nurbs_com;

#define zShape3DNURBS(shape) ( (zNURBS3D*)(shape)->body )

__ZEO_EXPORT zShape3D *zShape3DNURBSAlloc(zShape3D *shape, int size1, int size2, int dim1, int dim2);

__END_DECLS

#ifdef __cplusplus
inline zShape3D *zShape3D::allocNURBS(int size1, int size2, int dim1, int dim2){ zShape3D shape; return zShape3DNURBSAlloc( &shape, size1, size2, dim1, dim2 ) ? shape.moveto( *this ) : NULL; }
#endif /* __cplusplus */

#endif /* __ZEO_SHAPE3D_NURBS_H__ */

#endif /* ZEO_SHAPE_DECL_METHOD */
