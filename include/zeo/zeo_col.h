/* Zeo - Z/Geometry and optics computation library.
 * Copyright (C) 2005 Tomomichi Sugihara (Zhidao)
 *
 * zeo_col - collision checking.
 */

#ifndef __ZEO_COL_H__
#define __ZEO_COL_H__

#include <zeo/zeo_bv2d.h>
#include <zeo/zeo_bv3d.h>

__BEGIN_DECLS

/*! \brief tolerance of collision checking relative to the size of the problem. */
#define ZEO_COL_RTOL ( 8 * DBL_EPSILON )

/*! \brief status of the intersection of two sets.
 *
 * zIntersectStatus tells how two sets intersect with each other.
 */
typedef enum{
  ZEO_INTERSECT_FAILURE = -1, /*!< failure of the computation, e.g., memory allocation */
  ZEO_INTERSECT_EMPTY = 0,    /*!< the sets do not intersect */
  ZEO_INTERSECT_DEGENERATE,   /*!< the sets intersect, but the intersection has no volume (no area in 2D) */
  ZEO_INTERSECT_SOLID         /*!< the intersection has a volume (an area in 2D) */
} zIntersectStatus;

/* In the collision checking functions zColChk...(), two shapes are regarded to be in collision with
 * each other if the signed distance between them is less than \a margin. The signed distance is the
 * Euclidean distance between them if they are apart from each other, and the negative of the
 * penetration depth, namely, the length of the shortest translation to separate them, if they
 * intersect. Hence, two shapes touching each other are not in collision if \a margin is zero, and a
 * negative \a margin allows shallow penetrations. The same rule is applied to checking if a point is
 * inside of a shape by z...PointIsInside(). */

/*! \brief collision and intersection between an edge and a plane.
 *
 * zColChkEdgePlane3D() checks if an edge \a edge and a plane \a plane are in collision with each
 * other within a margin \a margin.
 *
 * zIntersectEdgePlane3D() calculates the all intersection points between \a edge and \a plane,
 * sets them into the array \a ip and returns the number of them.
 * The following three cases can happen.
 *  1. \a edge and \a plane does not intersect. In this case, \a ip is not treated, and the function
 *     returns 0.
 *  2. \a edge and \a plane intersect at one point. In this case, the point is set into the first
 *     component of \a ip, and the function returns 1.
 *  3. \a edge is perfectly on \a plane. In this case, though infinite number of intersection points
 *     exist, the function only sets the two endpoints of \a edge into the first and second
 *     components of \a ip.
 * An endpoint of \a edge is regarded to be on \a plane if the distance between them is within the
 * rounding error, namely, ZEO_COL_RTOL times the size of the problem. If only one of the endpoints is on
 * \a plane, it is the intersection point.
 * Consequently, the number of intersection points is at most two, so that the size of \a ip
 * has to be more than or equal to two.
 * \return
 * zColChkEdgePlane3D() returns the true value if \a edge and \a plane are in collision with each
 * other. Otherwise, the false value is returned.
 *
 * zIntersectEdgePlane3D() returns the number of intersection points, 0, 1, or 2.
 */
__ZEO_EXPORT bool zColChkEdgePlane3D(const zEdge3D *edge, const zPlane3D *plane, double margin);
__ZEO_EXPORT int zIntersectEdgePlane3D(const zEdge3D *edge, const zPlane3D *plane, zVec3D ip[]);

/*! \brief intersection between two 3D planes.
 *
 * zIntersectPlane3D() finds the intersection line of a pair of 3D planes \a plane1 and \a plane2.
 * The result is put into \a line if it exists. A point on the line is put into \a origin, which
 * \a line refers to as its origin. Hence, \a origin has to be kept while \a line is used.
 * \return
 * zIntersectPlane3D() basically returns the number of the intersection lines. In ordinary cases,
 * the line is uniquely determined, and thus, 1 is returned.
 * If the two planes are identical, the intersection is not uniquely determined. In this case,
 * -1 is returned.
 * If the two planes are not identical but parallel, the intersection does not exist. In this case,
 * 0 is returned.
 * In the above two exceptional cases, nothing happens on \a origin and \a line.
 */
__ZEO_EXPORT int zIntersectPlane3D(const zPlane3D *plane1, const zPlane3D *plane2, zVec3D *origin, zLine3D *line);

/*! \brief collision and intersection of plane, edge and triangle.
 *
 * zColChkTriPlane3D() checks if 3D triangle \a tri and 3D plane \a plane are in collision with each
 * other within a margin \a margin.
 * zIntersectTriPlane3D() calculates all the intersection points between \a tri and \a plane, sets
 * them into the array \a ip and returns the number of them.
 * In the case that \a tri is perfectly on \a plane, though infinite number of intersection points
 * exist, the function only sets the three vertices of \a tri into the first three components of
 * \a ip. Consequently, the number of intersection points is at most three, so that the size
 * of \a ip has to be more than or equal to three.
 *
 * zColChkEdgeTri3D() checks if 3D edge \a edge and 3D triangle \a tri are in collision with each
 * other within a margin \a margin.
 * zIntersectEdgeTri3D() calculates all the intersection points between \a edge and \a tri and sets
 * them into \a ip.
 * In the case that \a edge and \a tri are on the same plane, though infinite number of intersection points
 * may exist, the function only sets the two endpoints of the part of \a edge included in \a tri into the
 * first and second components of \a ip. Consequently, the number of intersection points is at most two,
 * so that the size of \a ip has to be more than or equal to two.
 *
 * zColChkTri3D() checks if two 3D triangles \a tri1 and \a tri2 are in collision with each other
 * within a margin \a margin.
 * zIntersectTri3D() calculates all the intersection points between \a tri1 and \a tri2 and sets
 * them into \a ip.
 * If the intersection is a line segment, its two endpoints are set.
 * In the case that \a tri1 and \a tri2 are on the same plane, though infinite number of intersection points
 * may exist, the function only sets the vertices of the intersection, which is a convex polygon in general,
 * into \a ip in the order along its boundary. Consequently, the number of intersection points is at most
 * six, so that the size of \a ip has to be more than or equal to six.
 *
 * Vertices are regarded to be on a plane or an edge within the same rounding error as that of
 * zIntersectEdgePlane3D(). zIntersectEdgeTri3D() returns zero if \a tri is degenerate, and so does
 * zIntersectTri3D() if both \a tri1 and \a tri2 are degenerate.
 * \return
 * zColChkTriPlane3D(), zColChkEdgeTri3D() and zColChkTri3D() return the true value if the given
 * two elements are in collision with each other. Otherwise, the false value is returned.
 *
 * zIntersectTriPlane3D(), zIntersectEdgeTri3D() and zIntersectTri3D() return the number of
 * intersection points.
 */
__ZEO_EXPORT bool zColChkTriPlane3D(const zTri3D *tri, const zPlane3D *plane, double margin);
__ZEO_EXPORT int zIntersectTriPlane3D(const zTri3D *tri, const zPlane3D *plane, zVec3D ip[]);
__ZEO_EXPORT bool zColChkEdgeTri3D(const zEdge3D *edge, const zTri3D *tri, double margin);
__ZEO_EXPORT int zIntersectEdgeTri3D(const zEdge3D *edge, const zTri3D *tri, zVec3D ip[]);
__ZEO_EXPORT bool zColChkTri3D(const zTri3D *tri1, const zTri3D *tri2, double margin);
__ZEO_EXPORT int zIntersectTri3D(const zTri3D *tri1, const zTri3D *tri2, zVec3D ip[]);

/*! \brief check if convex hulls of two sets of 3D points are in collision with each other.
 *
 * zColChkVec3DData() checks if the convex hulls of two sets of 3D points \a data1 and \a data2 are in
 * collision with each other within a margin \a margin. If \a margin is positive, the pair of points
 * found by zGJK() is put into \a p1 and \a p2. Otherwise, that found by zGJKDepth() is put into them.
 * The null pointer can be given for \a p1 and \a p2. If both are the null pointer and \a margin is not
 * positive, it is faster since the pair of points is not computed.
 *
 * zColChkVec3DArray() does the same check for two arrays of 3D points \a v1 and \a v2, the numbers of
 * which are \a n1 and \a n2, respectively.
 * \return
 * zColChkVec3DData() and zColChkVec3DArray() return the true value if the convex hulls are in collision
 * with each other. Otherwise, they return the false value.
 */
__ZEO_EXPORT bool zColChkVec3DData(zVec3DData *data1, zVec3DData *data2, double margin, zVec3D *p1, zVec3D *p2);
__ZEO_EXPORT bool zColChkVec3DArray(zVec3D v1[], int n1, zVec3D v2[], int n2, double margin, zVec3D *p1, zVec3D *p2);

__END_DECLS

#ifdef __cplusplus
/* C++ aliases: check() for zColChk...() and intersect() for zIntersect...(). Those which output polyhedra or
 * polygons destroy the previous contents of them. */
namespace zeo { namespace col {
inline bool check(const zEdge3D *edge, const zPlane3D *plane, double margin){ return zColChkEdgePlane3D( edge, plane, margin ); }
inline bool check(const zTri3D *tri, const zPlane3D *plane, double margin){ return zColChkTriPlane3D( tri, plane, margin ); }
inline bool check(const zEdge3D *edge, const zTri3D *tri, double margin){ return zColChkEdgeTri3D( edge, tri, margin ); }
inline bool check(const zTri3D *tri1, const zTri3D *tri2, double margin){ return zColChkTri3D( tri1, tri2, margin ); }
inline bool check(zVec3DData *data1, zVec3DData *data2, double margin, zVec3D *p1 = NULL, zVec3D *p2 = NULL){ return zColChkVec3DData( data1, data2, margin, p1, p2 ); }
inline bool check(zVec3D v1[], int n1, zVec3D v2[], int n2, double margin, zVec3D *p1 = NULL, zVec3D *p2 = NULL){ return zColChkVec3DArray( v1, n1, v2, n2, margin, p1, p2 ); }
inline int intersect(const zEdge3D *edge, const zPlane3D *plane, zVec3D ip[]){ return zIntersectEdgePlane3D( edge, plane, ip ); }
inline int intersect(const zTri3D *tri, const zPlane3D *plane, zVec3D ip[]){ return zIntersectTriPlane3D( tri, plane, ip ); }
inline int intersect(const zEdge3D *edge, const zTri3D *tri, zVec3D ip[]){ return zIntersectEdgeTri3D( edge, tri, ip ); }
inline int intersect(const zTri3D *tri1, const zTri3D *tri2, zVec3D ip[]){ return zIntersectTri3D( tri1, tri2, ip ); }
inline int intersect(const zPlane3D *plane1, const zPlane3D *plane2, zVec3D *origin, zLine3D *line){ return zIntersectPlane3D( plane1, plane2, origin, line ); }
} } /* namespace zeo::col */
#endif /* __cplusplus */

#include <zeo/zeo_col_box3d.h> /* axis-aligned bounding box (AABB) and oriented bounding box (OBB) */
#include <zeo/zeo_col_minkowski.h> /* Minkowski sum */
#include <zeo/zeo_col_gjk.h> /* Gilbert-Johnson-Keerthi algorithm */
#include <zeo/zeo_col_mpr.h> /* Minkowski Portal Refinement algorithm */
#include <zeo/zeo_col_ph3d.h> /* polyhedra */
#include <zeo/zeo_col_pg2d.h> /* polygons */

#endif /* __ZEO_COL_H__ */
