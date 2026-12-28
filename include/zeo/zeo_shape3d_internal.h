/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 */
/*! \file zeo_shape3d_internal.h
 * \brief internal functions of 3D shapes.
 * \author Zhidao
 *
 * The functions declared in this file are used only inside Zeo. This file is not included by zeo.h, and
 * the specifications of the functions can be changed without keeping compatibility.
 */

#ifndef __ZEO_SHAPE3D_INTERNAL_H__
#define __ZEO_SHAPE3D_INTERNAL_H__

#include <zeo/zeo_shape3d.h>

__BEGIN_DECLS

/* cylindrical coordinates of a point about the axis of a solid of revolution. */
typedef struct{
  zVec3D axis;   /* unit vector along the axis */
  zVec3D radvec; /* radial component vector of the point, which is not normalized */
  double l;      /* length of the axis */
  double d;      /* axial coordinate of the point from the bottom */
  double r;      /* radial coordinate of the point */
} _zAxisymCoord3D;

/* compute the cylindrical coordinates of a point about the axis from bottom to top. */
void _zAxisymCoord3DDecompPoint(_zAxisymCoord3D *coord, const zVec3D *bottom, const zVec3D *top, const zVec3D *point);

/* move a point by dr in the radial direction and by dd in the axial direction. If the point is on the
 * axis, a direction perpendicular to the axis is chosen as the radial one. */
zVec3D *_zAxisymCoord3DMovePoint(const _zAxisymCoord3D *coord, const zVec3D *point, double dr, double dd, zVec3D *moved);

__END_DECLS

#endif /* __ZEO_SHAPE3D_INTERNAL_H__ */
