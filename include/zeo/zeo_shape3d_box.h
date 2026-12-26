/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_shape3d_box - 3D shapes: box.
 */

#ifdef ZEO_SHAPE_DECL_METHOD
zShape3D *createBox(const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, double depth, double width, double height);
zShape3D *createBox(const zVec3D &center, const zVec3D &ax, const zVec3D &ay, const zVec3D &az, double depth, double width, double height);
zShape3D *createBox(const zVec3D *center, double depth, double width, double height);
zShape3D *createBox(const zVec3D &center, double depth, double width, double height);
zShape3D *createBox(const zAABox3D *aabox);
zShape3D *createBox(const zAABox3D &aabox);
#else

#ifndef __ZEO_SHAPE3D_BOX_H__
#define __ZEO_SHAPE3D_BOX_H__

/* NOTE: never include this header file in user programs. */

__BEGIN_DECLS

/*! \brief convert a box to a polyhedron.
 *
 * zBox3DToPH() converts a box \a box to a polyhedron \a ph as a
 * polygon by allocating memories for eight vertices and twelve
 * polygons. The order of the vertices is according to zBox3DVert().
 *
 * \a ph should be initialized in advance.
 * \return
 * zBox3DToPH() returns a pointer \a ph.
 * \sa
 * zBox3DVert
 */
__ZEO_EXPORT zPH3D *zBox3DToPH(const zBox3D *box, zPH3D *ph);

/*! \brief convert a box to a NURBS surface.
 *
 * zBox3DToNURBS() converts a box \a box to a closed NURBS surface \a nurbs, which exactly
 * represents the original shape. \a nurbs is allocated inside.
 * \return
 * zBox3DToNURBS() returns a pointer \a nurbs if it succeeds. Otherwise, it returns the null pointer.
 */
__ZEO_EXPORT zNURBS3D *zBox3DToNURBS(const zBox3D *box, zNURBS3D *nurbs);

/*! \brief print a 3D box out to a file in a ZTK format. */
__ZEO_EXPORT void zBox3DFPrintZTK(FILE *fp, const zBox3D *box);

/* methods for abstraction */
__ZEO_EXPORT zShape3DCom zeo_shape3d_box_com;

#define zShape3DBox(s) ( (zBox3D*)(s)->body )

/*! \brief create a 3D shape as a box. */
__ZEO_EXPORT zShape3D *zShape3DBoxCreate(zShape3D *shape, const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, double depth, double width, double height);
/*! \brief create a 3D shape as a box as an axis-aligned box. */
__ZEO_EXPORT zShape3D *zShape3DBoxCreateAlign(zShape3D *shape, const zVec3D *center, double depth, double width, double height);
/*! \brief create a 3D shape as a box by referring an axis-aligned box. */
__ZEO_EXPORT zShape3D *zShape3DBoxCreateFromAABox(zShape3D *shape, const zAABox3D *aabox);

__END_DECLS

#ifdef __cplusplus
inline zShape3D *zShape3D::createBox(const zVec3D *center, const zVec3D *ax, const zVec3D *ay, const zVec3D *az, double depth, double width, double height){ zShape3D shape; return zShape3DBoxCreate( &shape, center, ax, ay, az, depth, width, height ) ? shape.moveto( *this ) : NULL; }
inline zShape3D *zShape3D::createBox(const zVec3D &center, const zVec3D &ax, const zVec3D &ay, const zVec3D &az, double depth, double width, double height){ zShape3D shape; return zShape3DBoxCreate( &shape, &center, &ax, &ay, &az, depth, width, height ) ? shape.moveto( *this ) : NULL; }
inline zShape3D *zShape3D::createBox(const zVec3D *center, double depth, double width, double height){ zShape3D shape; return zShape3DBoxCreateAlign( &shape, center, depth, width, height ) ? shape.moveto( *this ) : NULL; }
inline zShape3D *zShape3D::createBox(const zVec3D &center, double depth, double width, double height){ zShape3D shape; return zShape3DBoxCreateAlign( &shape, &center, depth, width, height ) ? shape.moveto( *this ) : NULL; }
inline zShape3D *zShape3D::createBox(const zAABox3D *aabox){ zShape3D shape; return zShape3DBoxCreateFromAABox( &shape, aabox ) ? shape.moveto( *this ) : NULL; }
inline zShape3D *zShape3D::createBox(const zAABox3D &aabox){ zShape3D shape; return zShape3DBoxCreateFromAABox( &shape, &aabox ) ? shape.moveto( *this ) : NULL; }
#endif /* __cplusplus */

#endif /* __ZEO_SHAPE3D_BOX_H__ */

#endif /* ZEO_SHAPE_DECL_METHOD */
