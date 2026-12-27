/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_bv3d_boundingellips - 3D bounding volume: bounding ellipsoid.
 */

#ifndef __ZEO_BV3D_BOUNDINGELLIPS_H__
#define __ZEO_BV3D_BOUNDINGELLIPS_H__

/* NOTE: never include this header file in user programs. */

#include <zeo/zeo_shape3d.h>

__BEGIN_DECLS

/*! \brief bounding ellipsoid of 3D points.
 *
 * zVec3DDataBoundingEllips() computes the bounding ellipsoid, which is also known as smallest enclosing
 * ellipsoid or minimum-volume enclosing ellipsoid, of a set of 3D points \a data. The result is put into
 * \a be, whose three radii are different from each other in general. They are in descending order.
 *
 * If all points are on a plane, a line or a point, \a be is the smallest enclosing ellipse, line segment
 * or point, respectively, and the radii along the other axes are zero.
 * \return
 * zVec3DDataBoundingEllips() returns a pointer \a be if it succeeds. If \a data is empty or it fails to
 * allocate memory, it returns the null pointer.
 * \notes
 * If a radius of \a be is zero, functions to compute the closest point on it and the distance from it are
 * not available.
 * \sa
 * zVec3DDataBoundingBall, zVec3DDataOBB
 */
__ZEO_EXPORT zEllips3D *zVec3DDataBoundingEllips(zVec3DData *data, zEllips3D *be);

__END_DECLS

#ifdef __cplusplus
inline zEllips3D *zVec3DData::boundingEllips(zEllips3D *be){ return zVec3DDataBoundingEllips( this, be ); }
#endif /* __cplusplus */

#endif /* __ZEO_BV3D_BOUNDINGELLIPS_H__ */
