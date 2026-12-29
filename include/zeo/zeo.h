/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)

 Zeo is a handy library for computational geometry and optics
 including:
 - color, optics, and texture computations
 - 2D/3D vectors and matrices
 - 6D spatial vectors and matrices
 - 2D/3D frame and coordinate transformation
 - Euler parameter (unit quaternion)
 - 3D shape elements (plane, edge and triangle)
 - 3D point cloud operations (principal component analysis, read/write of PCD format file, vicinity search, normal vector estimation, iterative closest point method)
 - 3D shape primitives (box, sphere, cylinder, cone, ellipsoid, elliptic cylinder, polyhedron)
 - multiple 3D shapes
 - read/write of PLY/STL/OBJ/DAE format files
 - NURBS curve / surface
 - trianglation of non-convex
 - bounding volume (AABB, OBB, bounding ball, convex-hull)
 - 2D Delaunay triangulation and Voronoi diagram
 - 3D Delaunay tetrahedralization and Voronoi diagram
 - collision checking (GJK, Muller-Preparata)
 - B-Rep (boundary representation) and boolean operations
 - elevation map
 */

#ifndef __ZEO_H__
#define __ZEO_H__

#include <zeo/zeo_mat6d.h>
#include <zeo/zeo_multishape3d.h>
#include <zeo/zeo_bv3d.h>
#include <zeo/zeo_nurbs3d_fit.h>
#include <zeo/zeo_vec3d_profile.h>
#include <zeo/zeo_voronoi2d.h>
#include <zeo/zeo_voronoi3d.h>
#include <zeo/zeo_brep.h>
#include <zeo/zeo_cc3d.h>
#include <zeo/zeo_mapnet.h>

#endif /* __ZEO_H__ */
